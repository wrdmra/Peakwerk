"""Literaturdaten einlesen und mit dem Spektrum abgleichen; Peaks Strukturgruppen zuordnen."""

from __future__ import annotations

import re
from dataclasses import dataclass, field

import numpy as np

from . import bereiche
from .core import SOLVENTS, Spectrum, integrate, pick_peaks, solvent_key


@dataclass
class LitSignal:
    lo: float
    hi: float
    kind: str = ""
    js: list[float] = field(default_factory=list)
    n: float | None = None  # Anzahl H (1H) bzw. C (13C)
    # Ergebnis des Abgleichs
    found: bool = False
    found_ppm: float | None = None
    measured_n: float | None = None
    span: tuple[int, int] = (0, 0)  # Stelle im gelesenen Text
    note: str = ""  # Inhalt der Klammer

    @property
    def center(self) -> float:
        return (self.lo + self.hi) / 2

    def label(self) -> str:
        pos = f"{self.center:.2f}" if self.lo == self.hi else f"{self.hi:.2f}–{self.lo:.2f}"
        extra = ", ".join(x for x in [self.kind, ", ".join(f"{j:g}" for j in self.js) and
                                       "J = " + ", ".join(f"{j:g}" for j in self.js),
                                       f"{self.n:g}" if self.n else ""] if x)
        return f"{pos} ({extra})" if extra else pos


# Vorzeichen gehört zur Zahl (19F, 31P, TMS-Nähe); der Bindestrich eines Bereichs steht dahinter
_ENTRY = re.compile(r"(?<![\d.])([−-]?\d{1,3}[.,]\d+)\s*(?:[–—−-]\s*([−-]?\d{1,3}[.,]\d+))?\s*(?:\(((?:[^()]|\([^()]*\))*)\))?")
_NUM = r"\d+(?:\.\d+)?(?![.\d]|\s*[HC]\b)"  # nicht die „2“ aus „J = 8,1, 2H“
_J = re.compile(rf"J[^=()]{{0,12}}=\s*({_NUM}(?:\s*(?:,|/|and|und)\s*{_NUM})*)")
_KIND = re.compile(r"^(?:(?:br|app(?:arent)?)\.?\s*)*(?:s|d|t|q|p|m|quint|sext|sept|hept|[dtq]{2,4})\b", re.I)


def parse(text: str) -> list[LitSignal]:
    """Liest z. B. ``1H NMR (400 MHz, CDCl3) δ 7.21 (d, J = 8.1 Hz, 2H), 3.45–3.40 (m, 1H)``
    oder ``13C NMR δ 181.2, 140.9, 129.4 (2C)``."""
    off = 0
    for mark in ("δ", "delta", "ppm:"):
        if mark in text:
            off = text.index(mark) + len(mark)
            text = text[off:]
            break
    out = []
    for m in _ENTRY.finditer(text):
        a, b = (float(g.replace(",", ".").replace("−", "-")) if g else None for g in m.group(1, 2))
        b = a if b is None else b
        inner = m.group(3) or ""
        before = text[:m.start()]
        if before.count("(") > before.count(")"):  # Zahl in einer Klammer, z. B. „d (2JPP = 19.4)“
            continue
        if "MHz" in inner:
            continue
        if re.search(r"J[^=()]{0,12}=\s*\d+,\d", inner):  # Dezimalkomma
            inner = re.sub(r"(?<=\d),(?=\d)", ".", inner)
        s = LitSignal(min(a, b), max(a, b), span=(off + m.start(), off + m.end()), note=inner)
        parts = [p.strip() for p in inner.split(",")]
        if parts and _KIND.match(parts[0]):
            s.kind = parts[0]
        nm = (re.search(r"(\d+(?:\.\d+)?)\s*[HC]\b", inner) or
              re.search(r"(?<![\w.])(\d+)\s*[x×]\s*(?:Ar-?)?C", inner))
        if nm:
            s.n = float(nm.group(1))
        s.js = [float(x) for g in _J.findall(inner) for x in re.findall(r"\d+(?:\.\d+)?", g)]
        out.append(s)
    return out


@dataclass
class MatchResult:
    signals: list[LitSignal]
    extra: list[float]  # starke Peaks ohne Literatursignal (ppm)
    verdict: str
    detail: str


def match(spec: Spectrum, lit: list[LitSignal], tol: float | None = None) -> MatchResult:
    """Prüft jedes Literatursignal im Spektrum und vergleicht bei 1H die Integrale."""
    h = spec.nucleus == "1H"
    tol = tol if tol is not None else (0.03 if h else 0.5)
    noise = spec.noise()
    peaks = pick_peaks(spec, snr=8 if h else 5)
    top = max((p.height for p in peaks), default=0.0)
    peaks = [p for p in peaks if p.height > 0.02 * top]  # Verunreinigungen und Rauschen zählen nicht als Treffer
    windows = []
    for s in lit:
        half = sum(s.js) / 2 / spec.mhz if (h and s.lo == s.hi) else 0.0  # halbe Multiplettbreite
        a, b = s.lo - tol - half, s.hi + tol + half
        windows.append((a, b))
        inside = [p for p in peaks if a <= p.ppm <= b]
        sl = spec.window(a, b)
        s.found = bool(inside) and float(spec.real[sl].max()) > 5 * noise
        s.found_ppm = (max(inside, key=lambda p: p.height).ppm if not h else
                       float(np.average([p.ppm for p in inside], weights=[p.height for p in inside]))) if inside else None
    if h and any(s.n for s in lit):
        ints = [integrate(spec, a, b) if s.found else 0.0 for s, (a, b) in zip(lit, windows)]
        total_lit = sum(s.n or 0 for s in lit if s.found)
        total = sum(i for i, s in zip(ints, lit) if s.n)
        for s, i in zip(lit, ints):
            if s.found and s.n and total > 0:
                s.measured_n = round(i / total * total_lit, 2)
    # starke Peaks, die keine Literaturstelle erklärt (Lösungsmittel, Wasser, TMS ausgenommen)
    ignore = [0.0]
    key = solvent_key(spec.solvent)
    if key:
        ignore += SOLVENTS[key].get(spec.nucleus, []) + (SOLVENTS[key]["water"] if h else [])
    margin = 0.05 if h else 1.0
    extra = [p.ppm for p in peaks if p.height > 0.1 * top
             and not any(a - margin <= p.ppm <= b + margin for a, b in windows)
             and not any(abs(p.ppm - x) < (0.05 if h else 1.5) for x in ignore)]
    extra = _cluster(extra, 0.1 if h else 0.3)

    n_found = sum(s.found for s in lit)
    bad_int = [s for s in lit if s.measured_n is not None and s.n and abs(s.measured_n - s.n) > 0.3 + 0.25 * s.n]
    detail = [f"{n_found} von {len(lit)} Literatursignalen gefunden."]
    if bad_int:
        detail.append("Integral weicht ab bei: " + ", ".join(f"{s.center:.2f} ({s.measured_n:.1f} statt {s.n:g})"
                                                               for s in bad_int) + ".")
    if extra:
        detail.append("Zusätzliche starke Signale: " + ", ".join(f"{x:.2f}" for x in extra) + " ppm.")
    if not lit:
        verdict = "Keine Literaturdaten erkannt"
    elif n_found == len(lit) and not bad_int and not extra:
        verdict = "Verbindung bestätigt"
    elif n_found >= 0.85 * len(lit) and len(bad_int) <= 1 and len(extra) <= 2:
        verdict = "Wahrscheinlich – bitte Abweichungen prüfen"
    else:
        verdict = "Passt nicht"
    return MatchResult(lit, extra, verdict, " ".join(detail))


def _cluster(xs: list[float], gap: float) -> list[float]:
    out: list[list[float]] = []
    for x in sorted(xs, reverse=True):
        if out and out[-1][-1] - x < gap:
            out[-1].append(x)
        else:
            out.append([x])
    return [round(float(np.mean(c)), 2) for c in out]


# ---------------------------------------------------------------- Strukturgruppen nach Verschiebung

# (von, bis, Gruppe) – typische Bereiche, z. B. Pretsch, Structure Determination of Organic Compounds
GROUPS = {
    "1H": [
        (0.0, 0.3, "Si-CH3 / Cyclopropyl"),
        (0.7, 1.1, "CH3 aliphatisch"),
        (1.1, 1.6, "CH2 aliphatisch / CH3 an CH"),
        (1.4, 2.0, "CH aliphatisch"),
        (1.8, 2.2, "CH3-C=C / CH3 an Acetat"),
        (2.0, 2.7, "CH3/CH2 neben C=O"),
        (2.2, 2.6, "Ar-CH3 / Ar-CH2"),
        (2.2, 2.9, "N-CH2 / N-CH3 (Amin)"),
        (2.4, 3.1, "C≡C-H"),
        (3.2, 3.5, "O-CH3 (Ether)"),
        (3.4, 4.0, "CH-O / CH2-O (Alkohol, Ether)"),
        (3.7, 3.9, "O-CH3 (Ester, Ar-OMe)"),
        (3.9, 4.4, "CH2-O-C(=O) (Ester)"),
        (4.5, 6.5, "Alken =C-H"),
        (6.5, 8.2, "Aromat Ar-H"),
        (7.5, 9.2, "Heteroaromat / Ar-H neben N"),
        (9.4, 10.2, "Aldehyd CHO"),
        (10.0, 13.5, "Carbonsäure COOH / H-Brücke"),
        (4.0, 7.0, "Phenol OH (breit, variabel)"),
        (1.0, 5.5, "OH / NH (breit, variabel)"),
        (5.5, 8.5, "Amid NH"),
    ],
    "13C": [
        (-5, 5, "Si-CH3"),
        (8, 30, "CH3 aliphatisch"),
        (15, 45, "CH2 / CH aliphatisch"),
        (25, 50, "Cq aliphatisch / N-CH3"),
        (35, 60, "N-CH2 / N-CH"),
        (50, 60, "O-CH3"),
        (55, 90, "C-O (Alkohol, Ether, Ester)"),
        (65, 90, "C≡C"),
        (100, 150, "Alken C=C"),
        (110, 160, "Aromat"),
        (145, 170, "Aromat C-O / C-N (ipso)"),
        (115, 125, "Nitril C≡N"),
        (155, 160, "Carbamat / Harnstoff"),
        (160, 175, "Ester / Lacton / Amid C=O"),
        (170, 185, "Carbonsäure C=O"),
        (190, 205, "Aldehyd C=O"),
        (195, 220, "Keton C=O"),
    ],
}


def assign(spec: Spectrum, ppms: list[float]) -> list[tuple[float, list[str]]]:
    """Mögliche Strukturgruppen je Verschiebung, die zur Bereichsmitte nächste zuerst."""
    table = GROUPS.get(spec.nucleus, [])
    key = solvent_key(spec.solvent)
    out = []
    for x in ppms:
        hits = sorted((abs(x - (a + b) / 2) / (b - a), g) for a, b, g in table if a <= x <= b)
        names = bereiche.gruppen(spec.nucleus, x) or [g for _, g in hits]  # Statistik aus nmrshiftdb2, sonst Tabelle
        if key and any(abs(x - s) < (0.03 if spec.nucleus == "1H" else 0.5) for s in SOLVENTS[key].get(spec.nucleus, [])):
            names.insert(0, f"Lösungsmittel ({spec.solvent})")
        if key and spec.nucleus == "1H" and any(abs(x - s) < 0.05 for s in SOLVENTS[key]["water"]):
            names.insert(0, "Wasser")
        out.append((x, names))
    return out
