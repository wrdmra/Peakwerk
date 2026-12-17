"""1H-Spektrum aus einer SMILES-Struktur simulieren (Spektrum 1. Ordnung, Lorentz-Linien), ohne Oberfläche.

Je Äquivalenzklasse (``chem.environments``): Verschiebung, H-Zahl, Kopplungen über 3 Bindungen (H–C–C–H) zu den
H der Nachbar-C, bei Aromaten zusätzlich meta (4J). Multiplett = Produkt der Aufspaltungen je Partnergruppe.

shortcut: erste Ordnung, kein Spinsystem-Vollrechner (AB, ABX, AA'BB' werden nur als Dubletts/Multipletts nach
n+1 gezeichnet, ein Hinweis steht bei Δν/J < 3); δ = Median der Umgebung aus ``bereiche.json`` (nmrshiftdb2; fein, grob, sonst Bereichsmitte) (Umgebungen mit
gleichem Median fallen zusammen); J sind Mittelwerte
(Vinyl: Ring cis 10 Hz, sonst trans 16 Hz, ohne Stereo-Auswertung; geminale H gleicher Klasse und Fernkopplungen
außer aromatisch meta fehlen; Heteroaromaten wie Benzol); austauschbare H (OH, NH, SH) breites Singulett ohne
Kopplung; nachrüsten mit einer Spin-Hamilton-Rechnung, wenn Dacheffekte stören.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from math import comb

import numpy as np

from .. import chem
from . import bereiche, core

J_ALIPH, J_ORTHO, J_META, J_CIS, J_TRANS, J_ALDEHYD = 7.0, 7.8, 1.8, 10.0, 16.0, 2.5
BREIT_HZ = 25.0  # Halbwertsbreite austauschbarer H
_NAMEN = {1: "d", 2: "t", 3: "q", 4: "quint", 5: "sext", 6: "sept"}


@dataclass
class SimEnv:
    atoms: tuple[int, ...]  # Atome (C bzw. O/N/S) der Klasse
    label: str
    delta: float  # ppm
    n: int  # H-Zahl
    text: str  # z. B. "dd, J = 7,8/1,8 Hz"
    groups: list[tuple[int, float]] = field(default_factory=list)  # (Zahl Nachbar-H, J in Hz)
    lines: list[tuple[float, float]] = field(default_factory=list)  # (ppm, relative Höhe, Summe 1)
    exchangeable: bool = False
    note: str = ""

    def span(self) -> tuple[float, float]:
        xs = [x for x, _ in self.lines]
        return min(xs), max(xs)


@dataclass
class Simulation:
    ppm: np.ndarray
    y: np.ndarray  # Fläche je ppm = H-Zahl (Einheit: H/ppm)
    envs: list[SimEnv]
    mhz: float
    hints: list[str] = field(default_factory=list)

    def env_at(self, x: float, tol_hz: float = 6.0) -> SimEnv | None:
        """Umgebung, deren Multiplett (± tol_hz) bei x liegt; bei mehreren die nächste."""
        t = tol_hz / self.mhz
        hit = [e for e in self.envs if e.span()[0] - t <= x <= e.span()[1] + t]
        return min(hit, key=lambda e: abs(e.delta - x), default=None)


def _in_ring(mol: chem.Mol, a: int, b: int) -> bool:
    """Liegt die Bindung a–b in einem Ring (b ohne diese Bindung von a aus erreichbar)?"""
    seen, todo = {a}, [n for n, _ in mol.atoms[a].nbrs if n != b]
    while todo:
        i = todo.pop()
        if i == b:
            return True
        if i not in seen:
            seen.add(i)
            todo += [n for n, _ in mol.atoms[i].nbrs]
    return False


def _couplings(mol: chem.Mol, c: int) -> list[tuple[int, int, float]]:
    """(Klasse des Partners, Zahl H, J) für das H-tragende Atom c; gleiche Klasse koppelt nicht (magnetisch äquivalent)."""
    cls, a, out = mol.classes, mol.atoms[c], []
    parts: dict[int, list[int]] = {}
    for j, _ in a.nbrs:
        if mol.atoms[j].el == "C" and mol.atoms[j].h and cls[j] != cls[c]:
            parts.setdefault(cls[j], []).append(j)
    for k, js in parts.items():
        b, order = mol.atoms[js[0]], dict(a.nbrs)[js[0]]
        nh = sum(mol.atoms[j].h for j in js)
        if chem._is_carbonyl(mol, c) or chem._is_carbonyl(mol, js[0]):  # Aldehyd-H
            out.append((k, nh, J_ALDEHYD))
        elif a.arom and b.arom:
            out.append((k, nh, J_ORTHO))
        elif order == 2 and b.h == 2:  # CH=CH2: dd (cis und trans)
            out += [(k, 1, J_CIS), (k, 1, J_TRANS)]
        elif order == 2 and a.h == 2:  # =CH2: beide H als ein Signal, cis/trans gemittelt
            out.append((k, nh, (J_CIS + J_TRANS) / 2))
        elif order == 2:
            out.append((k, nh, J_CIS if _in_ring(mol, c, js[0]) else J_TRANS))
        else:
            out.append((k, nh, J_ALIPH))
    if a.arom and a.el == "C":  # meta (4J) über einen aromatischen Zwischenatom
        meta: dict[int, set[int]] = {}
        for x, _ in a.nbrs:
            if mol.atoms[x].arom:
                for k, _ in mol.atoms[x].nbrs:
                    if k != c and mol.atoms[k].arom and mol.atoms[k].h and cls[k] != cls[c] and k not in dict(a.nbrs):
                        meta.setdefault(cls[k], set()).add(k)
        out += [(k, sum(mol.atoms[i].h for i in ks), J_META) for k, ks in meta.items()]
    return out


def _merge(groups: list[tuple[int, float]]) -> list[tuple[int, float]]:
    """Gruppen mit gleichem J (auf 0,1 Hz) zusammenfassen, größtes J zuerst."""
    m: dict[float, int] = {}
    for n, J in groups:
        m[round(J, 1)] = m.get(round(J, 1), 0) + n
    return sorted(((n, J) for J, n in m.items()), key=lambda g: -g[1])


def _text(groups: list[tuple[int, float]]) -> str:
    if not groups:
        return "s"
    if any(n > 6 for n, _ in groups):
        return "m, J ≈ " + "/".join(f"{J:.1f}" for _, J in groups).replace(".", ",") + " Hz"
    return "".join(_NAMEN[n] for n, _ in groups) + ", J = " + "/".join(f"{J:.1f}" for _, J in groups).replace(".", ",") + " Hz"


def _lines(groups: list[tuple[int, float]]) -> list[tuple[float, float]]:
    """Linien (Versatz in Hz, relative Höhe) als Faltung der Binomialmuster je Gruppe."""
    out = {0.0: 1.0}
    for n, J in groups:
        new: dict[float, float] = {}
        for off, w in out.items():
            for k in range(n + 1):
                x = round(off + (k - n / 2) * J, 4)
                new[x] = new.get(x, 0.0) + w * comb(n, k)
        out = new
    tot = sum(out.values())
    return sorted((x, w / tot) for x, w in out.items())


def environments(mol: chem.Mol, mhz: float, exchange: bool = False) -> list[SimEnv]:
    """Simulierte Umgebungen (nach δ absteigend). ``exchange``: OH/NH/SH weglassen (D2O, CD3OD)."""
    envs = [e for e in chem.environments(mol, "1H") if not (exchange and e.exchangeable)]
    delta: dict[int, float] = {}  # Klasse -> δ
    for e in envs:
        c = e.atoms[0]
        d = None
        if not e.exchangeable:  # Median aus nmrshiftdb2: feiner Schlüssel, dann grober; sonst Mitte des Bereichs
            d = (bereiche.median("1H", chem._fkey(mol, c) + chem._flag(mol, c), True)
                 or bereiche.median("1H", chem._skey(mol, c) + chem._flag(mol, c)))
        delta[mol.classes[c]] = (e.lo + e.hi) / 2 if d is None else d
    out = []
    for e in envs:
        c = e.atoms[0]
        d = delta[mol.classes[c]]
        if e.exchangeable:
            out.append(SimEnv(e.atoms, e.label, d, e.n, "s (breit)", [], [(d, 1.0)], True))
            continue
        raw = _couplings(mol, c)
        note = ""
        for k, n, J in raw:
            if k in delta and abs(delta[k] - d) * mhz < 3 * J:
                note = "höhere Ordnung, Darstellung ungefähr"
                break
        groups = _merge([(n, J) for _, n, J in raw if n])
        out.append(SimEnv(e.atoms, e.label, d, e.n, _text(groups), groups,
                          [(d + x / mhz, w) for x, w in _lines(groups)], False, note))
    return sorted(out, key=lambda x: -x.delta)


def simulate(mol: chem.Mol, mhz: float, fwhm_hz: float = 1.0, ppm: np.ndarray | None = None,
             exchange: bool = False) -> Simulation:
    """Spektrum auf der Achse ``ppm`` (Vorgabe: gesamter Bereich mit 0,2 Hz Schritt); Fläche je Umgebung = H-Zahl."""
    envs = environments(mol, mhz, exchange)
    if ppm is None:
        lo = min((e.span()[0] for e in envs), default=0.0) - 1.0
        hi = max((e.span()[1] for e in envs), default=10.0) + 1.0
        ppm = np.arange(hi, lo, -0.2 / mhz)
    hz = ppm * mhz
    y = np.zeros_like(hz)
    for e in envs:
        hw = (BREIT_HZ if e.exchangeable else fwhm_hz) / 2
        for x, w in e.lines:
            y += e.n * w * mhz * hw / np.pi / ((hz - x * mhz) ** 2 + hw ** 2)
    hints = sorted({f"{e.label}: {e.note}" for e in envs if e.note})
    return Simulation(ppm, y, envs, mhz, hints)


def fit_scale(spec, mults=None) -> float:
    """Faktor, mit dem ``Simulation.y`` (H/ppm) auf die Einheit des gemessenen Spektrums passt: Integral je H aus den
    Multipletts (Median, robust gegen Überlagerung), ohne Multipletts zuerst automatisch ausgewertet; Einheit von
    ``core.integrate`` ist die Punktsumme, daher mal Punktabstand in ppm."""
    mults = mults or core.auto_analyse(spec)
    per_h = [m.integral / m.nh for m in mults if m.nh and m.integral > 0]
    return float(np.median(per_h)) * abs(float(spec.ppm[1] - spec.ppm[0])) if per_h else 1.0
