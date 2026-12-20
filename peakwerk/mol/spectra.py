"""Vorhergesagte Spektren zu einem ``core.Molecule`` (ohne Oberfläche): ¹H, ¹³C, Isotopenmuster, IR-Gruppenbanden,
dazu der Vergleich mit gemessenen Peaks. Die Strukturlogik liegt in ``nmr/simulate.py``, ``nmr/hose.py``, ``ms/core.py``
und ``ir/structure.py``; hier wird nur zusammengefügt. Kein RDKit, kein Netz."""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .. import chem
from ..ir import structure
from ..ms import core as mscore
from ..nmr import hose, simulate

ADDUCTS = ("[M]+", "[M+H]+", "[M+Na]+")

# erwartete Bandenlagen je grobe Gruppe (cm⁻¹, von, bis); Details nach Art der Gruppe
# shortcut: Mittelwerte aus gängigen IR-Tabellen, keine Abhängigkeit von Nachbargruppen (Konjugation, Ringspannung), bei Bedarf feiner
_IR = {
    "C=O": {"Keton": (1705, 1725), "Aldehyd": (1720, 1740), "Säure": (1700, 1725), "Ester": (1735, 1750),
            "Amid": (1630, 1690), "": (1650, 1800)},
    "O–H": {"Alkohol/Säure/Phenol": (3200, 3600)},
    "N–H": {"Amin/Amid": (3250, 3500)},
    "C≡N": {"Nitril": (2210, 2260)},
    "C≡C": {"Alkin": (2100, 2260)},
    "Aromat": {"Aromat": (1450, 1610)},
    "C–O": {"Alkohol/Ether/Ester": (1000, 1300)},
    "NO2": {"Nitro": (1500, 1570)},
}


@dataclass
class Signal:
    delta: float  # ppm
    n: int  # Zahl der H bzw. C
    label: str  # Umgebung, z. B. "CH3 an C"
    mult: str = ""  # nur ¹H, z. B. "dd, J = 7,8/1,8 Hz"
    atoms: tuple[int, ...] = ()  # Schweratome der Klasse (Index im ``chem.Mol``)
    lines: list[tuple[float, float]] = field(default_factory=list)  # (ppm, Höhe, Summe = n), nur ¹H
    sd: float | None = None  # nur ¹³C: Streuung der Tabelle (ppm)
    source: str = ""  # nur ¹³C: "Schalentabelle" oder "Bereichsmitte"


def _mol(m) -> chem.Mol:
    return chem.parse_smiles(m.smiles)


def predict_1h(m, mhz: float = 400.0, exchange: bool = False) -> list[Signal]:
    """¹H-Signale (δ absteigend) aus ``simulate.environments`` (δ aus der ¹H-Schalentabelle, Multiplett 1. Ordnung bzw. Spinsystem)."""
    return [Signal(e.delta, e.n, e.label, e.text, e.atoms, [(x, e.n * w) for x, w in e.lines])
            for e in simulate.environments(_mol(m), mhz, exchange)]


def predict_13c(m) -> list[Signal]:
    """¹³C-Signale (δ absteigend), je Äquivalenzklasse eines: Schalentabelle ``hose``, ohne Treffer Mitte des Bereichs aus ``chem``."""
    mol = _mol(m)
    hs = {p["atom"]: p for p in hose.predict(mol)}
    out = []
    for e in chem.environments(mol, "13C"):
        p = hs.get(e.atoms[0])
        # Schale 0 (nur das Atom) ist keine Aussage (Aceton-C=O hätte 145 ppm), dann besser die Bereichsmitte
        if p and p["shift"] is not None and p["sphere"] >= 1:
            out.append(Signal(p["shift"], e.n, e.label, "", e.atoms, [], p["sd"], "Schalentabelle"))
        else:
            out.append(Signal((e.lo + e.hi) / 2, e.n, e.label, "", e.atoms, [], None, "Bereichsmitte"))
    return sorted(out, key=lambda s: -s.delta)


def ms_pattern(m, adducts: tuple[str, ...] = ADDUCTS, min_rel: float = 0.005) -> dict[str, list[tuple[float, float]]]:
    """Isotopenmuster je Ion als ``(m/z, relative Intensität)`` (größter Peak = 1, Peaks unter ``min_rel`` weggelassen)."""
    f = mscore.parse_formula(m.formula)
    out = {}
    for a in adducts:
        try:
            out[a] = [(mz, p) for mz, p in mscore.isotope_pattern(f, a, min_rel=min_rel) if p >= min_rel]
        except (ValueError, KeyError):  # Addukt nicht möglich
            continue
    return out


def ir_bands(m) -> list[dict]:
    """Erwartete Gruppenbanden: ``{"group", "detail", "lo", "hi", "center"}`` (cm⁻¹), nach Wellenzahl absteigend."""
    out = []
    for g, detail in structure.expected(m.smiles).items():
        t = _IR[g]
        lo, hi = t.get(detail) or t.get("") or next(iter(t.values()))
        out.append({"group": g, "detail": detail, "lo": lo, "hi": hi, "center": (lo + hi) / 2})
    return sorted(out, key=lambda b: -b["center"])


def pick_peaks(x: np.ndarray, y: np.ndarray, rel: float = 0.05, merge: float = 0.0) -> list[float]:
    """Lage der lokalen Maxima über ``rel`` · Höchstwert; ``merge`` > 0 fasst Maxima näher als ``merge`` zu ihrer Mitte zusammen
    (Multipletts bei ¹H). Nur numpy."""
    y = np.asarray(y, float)
    x = np.asarray(x, float)
    if y.size < 3 or not np.isfinite(y).any():
        return []
    top = float(np.nanmax(y))
    i = np.flatnonzero((y[1:-1] > y[:-2]) & (y[1:-1] >= y[2:]) & (y[1:-1] > rel * top)) + 1
    xs = sorted(float(v) for v in x[i])
    if not merge or not xs:
        return xs
    groups = [[xs[0]]]
    for v in xs[1:]:
        if v - groups[-1][-1] <= merge:
            groups[-1].append(v)
        else:
            groups.append([v])
    return [(g[0] + g[-1]) / 2 for g in groups]


def compare(pred_signals: list[Signal], measured_peaks_ppm: list[float], tol: float) -> list[dict]:
    """Je Signal der nächste Messpeak: ``{"index", "delta", "peak", "diff"}`` (``peak``/``diff`` = ``None`` ohne Peak innerhalb ``tol``;
    ``diff`` = gemessen − vorhergesagt). Zuordnung gierig nach kleinstem Abstand, jeder Peak höchstens einmal.
    # shortcut: keine Optimierung der Gesamtzuordnung (Hungarian) und keine Intensitäts-/H-Zahl-Prüfung, bei dichten Spektren nachrüsten"""
    pairs = sorted((abs(p - s.delta), i, j) for i, s in enumerate(pred_signals) for j, p in enumerate(measured_peaks_ppm))
    got: dict[int, int] = {}
    used: set[int] = set()
    for d, i, j in pairs:
        if d > tol:
            break
        if i not in got and j not in used:
            got[i] = j
            used.add(j)
    return [{"index": i, "delta": s.delta, "peak": measured_peaks_ppm[got[i]] if i in got else None,
             "diff": measured_peaks_ppm[got[i]] - s.delta if i in got else None}
            for i, s in enumerate(pred_signals)]
