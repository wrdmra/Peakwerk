"""Zuordnung über alle Spektren einer Probe: 1H-Multipletts, 13C, DEPT, HSQC, HMBC, COSY.

Ergebnis je Kohlenstoff: Multiplizität (C, CH, CH2, CH3), direkt gebundene Protonen (HSQC),
HMBC-Kontakte; je Protonensignal: Kohlenstoff, COSY-Partner, HMBC-Kohlenstoffe.
"""

from __future__ import annotations

import copy
from dataclasses import dataclass, field

import numpy as np

from . import core, core2d
from . import literature as lit

H_TOL, C_TOL_HSQC, C_TOL_HMBC = 0.03, 0.6, 1.0


@dataclass
class Carbon:
    ppm: float
    mult: str = "?"  # C, CH, CH2, CH3, ?
    source: str = ""  # woher die Multiplizität stammt
    protons: list[int] = field(default_factory=list)  # Indizes der H-Signale (HSQC)
    hmbc: list[int] = field(default_factory=list)  # H-Signale mit HMBC-Kontakt
    groups: list[str] = field(default_factory=list)

    @property
    def nh(self) -> int:
        return {"C": 0, "CH": 1, "CH2": 2, "CH3": 3}.get(self.mult, 0)


@dataclass
class Proton:
    mult: core.Multiplet
    carbon: int | None = None  # Index in carbons
    cosy: list[int] = field(default_factory=list)
    hmbc: list[int] = field(default_factory=list)  # Indizes der Kohlenstoffe

    @property
    def ppm(self) -> float:
        return self.mult.center


@dataclass
class SampleAssignment:
    carbons: list[Carbon]
    protons: list[Proton]
    used: list[str]  # verwendete Spektren
    notes: list[str]

    def formula_hint(self) -> str:
        """Zählung der C und der C-gebundenen H (Symmetrie: gleichwertige C erscheinen nur einmal)."""
        n = {m: sum(c.mult == m for c in self.carbons) for m in ("CH3", "CH2", "CH", "C", "?")}
        nh_c = sum(c.nh for c in self.carbons)
        nh_all = sum(round(p.mult.nh or 0) for p in self.protons)
        parts = [f"{n[k]} {k}" for k in ("CH3", "CH2", "CH", "C") if n[k]] + ([f"{n['?']} unbestimmt"] if n["?"] else [])
        s = f"{len(self.carbons)} C-Signale: " + ", ".join(parts) + f" → {nh_c} C-gebundene H (je Signal)"
        if nh_all:
            s += f"; 1H-Integral gesamt {nh_all} H"
            if nh_all > nh_c and not n["?"]:
                s += f" → {nh_all - nh_c} H an Heteroatomen oder durch Symmetrie mehrfach"
        return s

    def text(self) -> str:
        lines = [self.formula_hint(), ""]
        for c in self.carbons:
            hs = ", ".join(f"{self.protons[i].ppm:.2f}" for i in c.protons) or "—"
            hm = ", ".join(f"{self.protons[i].ppm:.2f}" for i in c.hmbc) or "—"
            lines.append(f"δC {c.ppm:7.2f}  {c.mult:4}  H: {hs:22}  HMBC von H: {hm}")
        return "\n".join(lines)


def _nearest(xs: list[float], x: float, tol: float) -> int | None:
    if not xs:
        return None
    i = int(np.argmin([abs(v - x) for v in xs]))
    return i if abs(xs[i] - x) <= tol else None


def _h_index(protons: list[Proton], x: float) -> int | None:
    """Protonensignal, dessen Bereich x enthält (sonst das nächste innerhalb 2·H_TOL)."""
    for i, p in enumerate(protons):
        if p.mult.lo - H_TOL <= x <= p.mult.hi + H_TOL:
            return i
    return _nearest([p.ppm for p in protons], x, H_TOL * 2)


def _sign_at(spec: core.Spectrum, x: float, rel: float, tol: float = 0.03) -> int:
    """Vorzeichen eines DEPT-Signals bei x; 0, wenn es unter ``rel``·größtes Signal liegt
    (Reste von Cq bzw. von CH2/CH3 im DEPT-90 sind klein)."""
    sl = spec.window(x - tol, x + tol)
    y = spec.real[sl]
    v = float(y[np.argmax(np.abs(y))])
    return int(np.sign(v)) if abs(v) > max(6 * spec.noise(), rel * float(np.abs(spec.real).max())) else 0


def align(spec: core.Spectrum, targets: list[float], span: float = 0.5) -> float:
    """Verschiebt ``spec`` so, dass seine Signale bestmöglich auf ``targets`` fallen (DEPT hat kein
    Lösungsmittelsignal zum Referenzieren). Gibt die Verschiebung zurück."""
    step = abs(spec.ppm[1] - spec.ppm[0])
    shifts = np.arange(-span, span + step, step)
    x, y = spec.ppm[::-1], np.abs(spec.real[::-1])  # np.interp braucht aufsteigendes x
    t = np.asarray(targets)
    score = [float(np.interp(t - d, x, y).sum()) for d in shifts]
    d = float(shifts[int(np.argmax(score))])
    spec.ppm = spec.ppm + d
    return d


_FITS = {"CH": {1, 2}, "CH2": {2, 4}, "CH3": {3, 6, 9}}  # H-Zahlen, die zur Multiplizität passen (Symmetrie)


def _misfit(mult: str, nh: int) -> int:
    """0: passt, 1: möglich (ein diastereotopes CH2-Proton), 2: passt nicht."""
    if mult not in _FITS or not nh or nh in _FITS[mult]:
        return 0
    return 1 if (mult == "CH2" and nh == 1) else 2


def assign(h1: core.Spectrum | None, c13: core.Spectrum | None, dept135: core.Spectrum | None = None,
           dept90: core.Spectrum | None = None, hsqc: core2d.Spectrum2D | None = None,
           hmbc: core2d.Spectrum2D | None = None, cosy: core2d.Spectrum2D | None = None,
           mults: list[core.Multiplet] | None = None, levels: dict | None = None) -> SampleAssignment:
    """``levels``: Konturschwellen je 2D-Spektrum (wie in der Ansicht eingestellt), sonst automatisch."""
    used, notes = [], []
    levels = levels or {}

    def peaks2d(s: core2d.Spectrum2D) -> list[core2d.CrossPeak]:
        lv = levels.get(id(s)) or max(8 * s.noise(), 0.02 * float(np.abs(s.data).max()))
        return core2d.pick_peaks(s, lv)

    # Protonen
    protons: list[Proton] = []
    if h1 is not None:
        used.append("1H")
        ms = mults if mults else core.auto_analyse(h1)
        protons = [Proton(m) for m in sorted(ms, key=lambda m: -m.center)]

    # Kohlenstoffe aus dem 13C-Spektrum (ohne Lösungsmittel), sonst aus HSQC/HMBC
    carbons: list[Carbon] = []
    if c13 is not None:
        used.append("13C")
        key = core.solvent_key(c13.solvent)
        solv = core.SOLVENTS[key]["13C"] if key else []
        pk = core.pick_peaks(c13, snr=6, min_rel=0.02)
        carbons = [Carbon(p.ppm) for p in pk if not any(abs(p.ppm - s) < 1.0 for s in solv)]

    hsqc_pk = peaks2d(hsqc) if hsqc is not None else []
    if hsqc is not None:
        used.append("HSQC" + (" (editiert)" if hsqc.signed else ""))
    if not carbons and hsqc_pk:  # kein 13C: Kohlenstoffe aus dem HSQC (nur protonierte)
        for p in hsqc_pk:
            if _nearest([c.ppm for c in carbons], p.f1, C_TOL_HSQC) is None:
                carbons.append(Carbon(p.f1))
        notes.append("Kein 13C-Spektrum: nur protonierte Kohlenstoffe aus dem HSQC.")

    # Multiplizität aus DEPT (unabhängig vom HSQC); DEPT erst auf das 13C ausrichten
    dept135, dept90 = copy.copy(dept135), copy.copy(dept90)  # align verschiebt: nicht die geöffneten Spektren ändern
    for d in (dept135, dept90):
        if d is not None and carbons:
            align(d, [c.ppm for c in carbons])
    if dept135 is not None:
        used.append("DEPT-135" + (" + DEPT-90" if dept90 is not None else ""))
        for c in carbons:
            s135 = _sign_at(dept135, c.ppm, 0.03)
            s90 = _sign_at(dept90, c.ppm, 0.2) if dept90 is not None else 0
            c.mult = "CH2" if s135 < 0 else "C" if s135 == 0 else (
                ("CH" if s90 > 0 else "CH3") if dept90 is not None else "CH/CH3")
            c.source = "DEPT"

    # HSQC: jedes H-Signal bekommt genau einen Kohlenstoff – den des stärksten passenden Kreuzpeaks
    # (Multiplett-Linien, Satelliten und Artefakte erzeugen mehrere Kreuzpeaks je Signal)
    best: dict[int, tuple[float, int, int]] = {}  # H-Index → (|Höhe|, C-Index, Vorzeichen)
    sign_c: dict[int, tuple[float, int]] = {}
    for p in hsqc_pk:
        hi = _h_index(protons, p.f2)
        cands = [i for i, c in enumerate(carbons) if abs(c.ppm - p.f1) <= C_TOL_HSQC and c.mult != "C"]
        if not cands:
            continue
        nh = round(protons[hi].mult.nh or 0) if hi is not None else 0
        # passende Multiplizität vor kleinerem Abstand (trennt z. B. CH 45.1 und CH2 45.0)
        ci = min(cands, key=lambda i: (_misfit(carbons[i].mult, nh), abs(carbons[i].ppm - p.f1)))
        h = abs(p.height)
        if ci not in sign_c or h > sign_c[ci][0]:
            sign_c[ci] = (h, int(np.sign(p.height)))
        if hi is not None and (hi not in best or h > best[hi][0]):
            best[hi] = (h, ci, int(np.sign(p.height)))
    for hi, (_, ci, _) in best.items():
        protons[hi].carbon = ci
        carbons[ci].protons.append(hi)

    # Multiplizität ohne DEPT: editiertes HSQC (negativ = CH2) und Integrale
    for ci, c in enumerate(carbons):
        if c.source == "DEPT":
            continue
        nh = sum(round(protons[i].mult.nh or 0) for i in c.protons)
        if hsqc is not None and hsqc.signed and ci in sign_c:
            c.mult = "CH2" if sign_c[ci][1] < 0 else ("CH3" if nh % 3 == 0 and nh else "CH" if nh else "CH/CH3")
            c.source = "HSQC editiert"
        elif hsqc is not None:
            if not c.protons:
                c.mult = "C"
            elif len(c.protons) == 2:
                c.mult = "CH2"  # zwei verschiedene H an einem C: diastereotope CH2-Protonen
            else:
                c.mult = "CH3" if nh % 3 == 0 else "CH" if nh in (1, 2) else "?"
            c.source = "HSQC + Integral"

    # HMBC: Fernkontakte H → C (2–3 Bindungen)
    if hmbc is not None:
        used.append("HMBC")
        for p in peaks2d(hmbc):
            ci = _nearest([c.ppm for c in carbons], p.f1, C_TOL_HMBC)
            hi = _h_index(protons, p.f2)
            if ci is None or hi is None or protons[hi].carbon == ci:  # 1J-Rest nicht als Fernkontakt
                continue
            if hi not in carbons[ci].hmbc:
                carbons[ci].hmbc.append(hi)
            if ci not in protons[hi].hmbc:
                protons[hi].hmbc.append(ci)

    # COSY: H–H-Kopplungspartner
    if cosy is not None:
        used.append("COSY")
        for p in peaks2d(cosy):
            a, b = _h_index(protons, p.f2), _h_index(protons, p.f1)
            if a is None or b is None or a == b:
                continue
            for x, y in ((a, b), (b, a)):
                if y not in protons[x].cosy:
                    protons[x].cosy.append(y)

    # Gruppenvorschläge nach Verschiebung, gefiltert nach Multiplizität
    for c in carbons:
        cands = [g for a, b, g in lit.GROUPS["13C"] if a <= c.ppm <= b]
        if c.mult == "C":
            cands = [g for g in cands if not g.startswith(("CH", "O-CH3", "N-CH", "Si-CH3"))] or cands
        elif c.mult in ("CH", "CH2", "CH3"):
            cands = [g for g in cands if "C=O" not in g and "Cq" not in g and "ipso" not in g and "Nitril" not in g] or cands
        c.groups = cands
    for p in protons:
        p.hmbc.sort(key=lambda i: -carbons[i].ppm)
        p.cosy.sort(key=lambda i: -protons[i].ppm)
    for c in carbons:
        c.protons.sort(key=lambda i: -protons[i].ppm)
        c.hmbc.sort(key=lambda i: -protons[i].ppm)
    if not carbons:
        notes.append("Weder 13C noch HSQC: keine Kohlenstoffzuordnung möglich.")
    return SampleAssignment(carbons, protons, used, notes)
