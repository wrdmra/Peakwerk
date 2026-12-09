"""Massenspektrometrie ohne GUI: exakte Masse, Addukte, ppm-Abweichung, Isotopenmuster, Summenformelsuche,
Massenspektrum (CSV) lesen und Peaks finden."""

from __future__ import annotations

import os
import re
from dataclasses import dataclass
from itertools import product
from pathlib import Path

import numpy as np

ELECTRON = 0.000548579909
# Isotope (Masse, Häufigkeit), erstes = monoisotopisch; Werte nach IUPAC/NIST
ISOTOPES: dict[str, list[tuple[float, float]]] = {
    "H": [(1.00782503207, 0.999885), (2.0141017778, 0.000115)],
    "C": [(12.0, 0.9893), (13.0033548378, 0.0107)],
    "N": [(14.0030740048, 0.99636), (15.0001088982, 0.00364)],
    "O": [(15.99491461956, 0.99757), (16.99913170, 0.00038), (17.9991610, 0.00205)],
    "F": [(18.99840322, 1.0)],
    "Na": [(22.9897692809, 1.0)],
    "Si": [(27.9769265325, 0.92223), (28.976494700, 0.04685), (29.97377017, 0.03092)],
    "P": [(30.97376163, 1.0)],
    "S": [(31.97207100, 0.9499), (32.97145876, 0.0075), (33.96786690, 0.0425), (35.96708076, 0.0001)],
    "Cl": [(34.96885268, 0.7576), (36.96590259, 0.2424)],
    "K": [(38.96370668, 0.932581), (40.96182576, 0.067302)],
    "Br": [(78.9183371, 0.5069), (80.9162906, 0.4931)],
    "I": [(126.904473, 1.0)],
}
MONO = {el: iso[0][0] for el, iso in ISOTOPES.items()}
VALENCE = {"H": 1, "F": 1, "Cl": 1, "Br": 1, "I": 1, "Na": 1, "K": 1, "C": 4, "Si": 4, "N": 3, "P": 3, "O": 2, "S": 2}

# Name, Formeländerung gegenüber M, Ladung
ADDUCTS: list[tuple[str, dict[str, int], int]] = [
    ("[M+H]+", {"H": 1}, 1), ("[M+Na]+", {"Na": 1}, 1), ("[M+K]+", {"K": 1}, 1),
    ("[M+NH4]+", {"N": 1, "H": 4}, 1), ("[M]+", {}, 1), ("[M+2H]2+", {"H": 2}, 2),
    ("[M-H]-", {"H": -1}, -1), ("[M+Cl]-", {"Cl": 1}, -1), ("[M]-", {}, -1),
]


def parse_formula(text: str) -> dict[str, int]:
    """'C13H18O2' → {'C': 13, 'H': 18, 'O': 2}; Leerzeichen erlaubt, mehrfach genannte Elemente werden addiert."""
    s = text.replace(" ", "")
    n: dict[str, int] = {}
    pos = 0
    for m in re.finditer(r"([A-Z][a-z]?)(\d*)", s):
        if m.start() != pos or m.group(1) not in ISOTOPES:
            raise ValueError(f"Summenformel nicht lesbar: {text!r}")
        n[m.group(1)] = n.get(m.group(1), 0) + int(m.group(2) or 1)
        pos = m.end()
    if pos != len(s) or not n:
        raise ValueError(f"Summenformel nicht lesbar: {text!r}")
    return n


def hill(f: dict[str, int]) -> str:
    keys = [k for k in f if f[k]]
    order = (["C", "H"] if "C" in keys else []) + sorted(k for k in keys if k not in ("C", "H") or "C" not in keys)
    return "".join(f"{k}{f[k] if f[k] != 1 else ''}" for k in order if f.get(k))


def mass(f: dict[str, int]) -> float:
    return sum(MONO[el] * k for el, k in f.items())


def average_mass(f: dict[str, int]) -> float:
    """Molmasse (g/mol) aus den mittleren Atommassen (Isotope nach Häufigkeit gewichtet)."""
    return sum(k * sum(m * p for m, p in ISOTOPES[el]) / sum(p for _, p in ISOTOPES[el]) for el, k in f.items())


def dbe(f: dict[str, int]) -> float:
    return 1 + sum(k * (VALENCE[el] - 2) for el, k in f.items()) / 2


def adduct(name: str) -> tuple[dict[str, int], int]:
    for n, d, z in ADDUCTS:
        if n == name:
            return d, z
    raise KeyError(name)


def ion(f: dict[str, int], name: str) -> dict[str, int]:
    d, _ = adduct(name)
    out = dict(f)
    for el, k in d.items():
        out[el] = out.get(el, 0) + k
    if any(v < 0 for v in out.values()):
        raise ValueError(f"{name} nicht möglich für {hill(f)}")
    return out


def mz(f: dict[str, int], name: str) -> float:
    """m/z des Ions (Elektronenmasse berücksichtigt)."""
    _, z = adduct(name)
    return (mass(ion(f, name)) - z * ELECTRON) / abs(z)


def ppm(found: float, calc: float) -> float:
    return (found - calc) / calc * 1e6


def hrms_line(f: dict[str, int], name: str, found: float | None, method: str = "ESI") -> str:
    """Zeile für den Experimentalteil, z. B. 'HRMS (ESI): m/z [M+Na]+ calcd for C13H18NaO2 229.1199, found 229.1201.'"""
    calc = mz(f, name)
    s = f"HRMS ({method}): m/z {name} calcd for {hill(ion(f, name))} {calc:.4f}"
    return s + (f", found {found:.4f} (Δ {ppm(found, calc):+.1f} ppm)." if found else ".")


EA_ELEMENTS = ("C", "H", "N", "S")
EA_TOL = 0.4  # übliche Zeitschriftenregel: gefunden innerhalb ± 0,4 % (absolut) vom berechneten Wert


def with_solvate(f: dict[str, int], solvate: str = "") -> dict[str, float]:
    """Formel plus Solvat, z. B. '0.5 H2O' oder '1/3 CH2Cl2' (Anteil, Leerzeichen, Formel); leer = ohne."""
    out: dict[str, float] = dict(f)
    s = solvate.strip().replace(",", ".")
    if not s:
        return out
    m = re.fullmatch(r"(\d+(?:\.\d+)?(?:/\d+)?)?\s*([A-Za-z0-9]+)", s)
    if not m:
        raise ValueError(f"Solvat nicht lesbar: {solvate!r} (z. B. 0.5 H2O)")
    n = m.group(1) or "1"
    k = float(n.split("/")[0]) / float(n.split("/")[1]) if "/" in n else float(n)
    for el, c in parse_formula(m.group(2)).items():
        out[el] = out.get(el, 0) + k * c
    return out


def composition(f: dict[str, float]) -> dict[str, float]:
    """Massenanteile in % (mittlere Atommassen)."""
    w = {el: k * sum(m * p for m, p in ISOTOPES[el]) / sum(p for _, p in ISOTOPES[el]) for el, k in f.items()}
    tot = sum(w.values())
    return {el: 100 * v / tot for el, v in w.items()}


def ea_line(f: dict[str, int], found: dict[str, float], solvate: str = "") -> str:
    """'Anal. calcd for C13H18O2: C 75.69, H 8.80. Found: C 75.52, H 8.91.' – nur gemessene Elemente aus CHNS,
    ohne Messwerte C, H und (falls enthalten) N/S."""
    g = with_solvate(f, solvate)
    comp = composition(g)
    els = [e for e in EA_ELEMENTS if e in found] or [e for e in EA_ELEMENTS if g.get(e)]
    name = hill(f) + (f"·{solvate.strip()}" if solvate.strip() else "")
    s = f"Anal. calcd for {name}: " + ", ".join(f"{e} {comp.get(e, 0.0):.2f}" for e in els) + "."
    if found:
        s += " Found: " + ", ".join(f"{e} {found[e]:.2f}" for e in els if e in found) + "."
    return s


def ea_check(f: dict[str, int], found: dict[str, float], solvate: str = "") -> dict[str, tuple[float, float, bool]]:
    """Je gemessenem Element: (berechnet, Abweichung gefunden − berechnet, innerhalb ± 0,4)."""
    comp = composition(with_solvate(f, solvate))
    return {e: (comp.get(e, 0.0), v - comp.get(e, 0.0), abs(v - comp.get(e, 0.0)) <= EA_TOL) for e, v in found.items()}


def isotope_pattern(f: dict[str, int], name: str | None = None, min_rel: float = 1e-4,
                    merge: float = 0.005) -> list[tuple[float, float]]:
    """Isotopenmuster als (m/z, relative Intensität, größter Peak = 1). Linien näher als ``merge`` (Da) werden
    zusammengefasst (Feinstruktur bei üblicher Auflösung nicht getrennt)."""
    g = ion(f, name) if name else dict(f)
    z = abs(adduct(name)[1]) if name else 1
    dist = [(0.0, 1.0)]
    for el, k in g.items():
        for _ in range(k):
            new: dict[int, list[float]] = {}
            for m0, p0 in dist:
                for m1, p1 in ISOTOPES[el]:
                    key = round((m0 + m1) / merge)
                    e = new.setdefault(key, [0.0, 0.0])
                    e[0] += (m0 + m1) * p0 * p1
                    e[1] += p0 * p1
            top = max(p for _, p in new.values())
            dist = [(s / p, p) for s, p in new.values() if p > top * min_rel * 0.01]
    top = max(p for _, p in dist)
    e = ELECTRON * (adduct(name)[1] if name else 0)
    return sorted(((m - e) / z, p / top) for m, p in dist if p / top >= min_rel)


def _nominal(pattern: list[tuple[float, float]], n: int = 3) -> list[float]:
    """Relative Intensitäten von M, M+1, M+2 … (nach ganzzahliger Masse zusammengefasst)."""
    m0 = pattern[0][0] if pattern else 0.0
    out = [0.0] * n
    for m, p in pattern:
        k = round(m - m0)
        if 0 <= k < n:
            out[k] += p
    s = out[0] or 1.0
    return [v / s for v in out]


@dataclass
class Candidate:
    formula: dict[str, int]
    mz: float
    ppm: float
    dbe: float
    iso: float | None = None  # mittlere Abweichung M+1/M+2 vom gemessenen Muster (Anteil), wenn Spektrum da

    @property
    def text(self) -> str:
        return hill(self.formula)


def search(found: float, name: str, tol_ppm: float = 5.0, elements: str = "CHNO",
           limits: dict[str, int] | None = None, observed: list[tuple[float, float]] | None = None,
           max_n: int = 30) -> list[Candidate]:
    """Summenformeln des neutralen M, deren Ion ``name`` bei ``found`` liegt (± ``tol_ppm``).
    Regeln (Kind & Fiehn 2007, vereinfacht): DBE ganzzahlig ≥ 0, H/C 0,2–3,1, N/C ≤ 1,3, O/C ≤ 1,2.
    Mit ``observed`` (Peaks des Spektrums) wird das Isotopenmuster M, M+1, M+2 verglichen."""
    limits = {"C": 80, "N": 8, "O": 16, "S": 3, "P": 2, "F": 10, "Cl": 4, "Br": 4, "I": 3, "Si": 2,
              "Na": 1, "K": 1} | (limits or {})
    d, z = adduct(name)
    target = found * abs(z) + z * ELECTRON - mass(d)  # Masse des neutralen M
    els = [e for e in parse_formula(elements) if e != "H"]
    if "C" not in els:
        raise ValueError("Kohlenstoff muss erlaubt sein")
    tol = target * tol_ppm * 1e-6
    others = [e for e in els if e != "C"]
    out = []
    for combo in product(*[range(limits.get(e, 4) + 1) for e in others]):
        f0 = dict(zip(others, combo))
        m_rest = mass(f0)
        if m_rest > target:
            continue
        for c in range(1, limits["C"] + 1):
            rem = target - m_rest - 12.0 * c
            if rem < -tol:
                break
            h = round(rem / MONO["H"])
            if h < 0:
                continue
            f = {"C": c, "H": h, **{k: v for k, v in f0.items() if v}}
            dm = mass(f) - target
            if abs(dm) > tol:
                continue
            u = dbe(f)
            if u < 0 or u != int(u) or not 0.2 <= h / c <= 3.1 or f.get("N", 0) > 1.3 * c or f.get("O", 0) > 1.2 * c:
                continue
            try:
                calc = mz(f, name)
            except ValueError:
                continue
            out.append(Candidate(f, calc, ppm(found, calc), u))
    if observed:
        obs = _observed_pattern(observed, found, abs(z))
        for cand in out:
            calc = _nominal(isotope_pattern(cand.formula, name))
            cand.iso = float(np.mean([abs(a - b) for a, b in zip(obs[1:], calc[1:])]))
        out.sort(key=lambda c: (c.iso or 0) * 50 + abs(c.ppm))  # 2 % Musterabweichung ≈ 1 ppm
    else:
        out.sort(key=lambda c: abs(c.ppm))
    return out[:max_n]


def _observed_pattern(peaks: list[tuple[float, float]], found: float, z: int, tol: float = 0.02) -> list[float]:
    """Gemessene relative Intensitäten bei M, M+1/z, M+2/z (stärkster Peak im Fenster ± ``tol``)."""
    out = []
    for k in range(3):
        target = found + k * 1.00336 / z
        near = [i for m, i in peaks if abs(m - target) < tol]
        out.append(max(near) if near else 0.0)
    s = out[0] or 1.0
    return [v / s for v in out]


# ----------------------------------------------------------------------------- Spektrum

def read_spectrum(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Zwei Spalten m/z, Intensität (CSV/TXT, Tab, ';' oder ','; auch Dezimalkomma). Kopfzeilen werden übersprungen."""
    rows = []
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        # shortcut: ',' trennt nur, wenn weder Tab noch ';' vorkommt; sonst ist ',' Dezimalkomma (wie IR-Einfügen)
        sep = "\t" if "\t" in line else ";" if ";" in line else "," if "," in line else None
        cells = line.split(sep)
        if sep != ",":
            cells = [c.replace(",", ".") for c in cells]
        try:
            rows.append((float(cells[0]), float(cells[1])))
        except (ValueError, IndexError):
            continue
    if len(rows) < 2:
        raise ValueError(f"Keine zwei Zahlenspalten in {path}")
    a = np.array(sorted(rows))
    return a[:, 0], a[:, 1]


def is_centroid(x: np.ndarray) -> bool:
    """Strichspektrum (Peakliste) statt Profil: wenige Punkte oder sehr ungleichmäßige Abstände."""
    x = np.asarray(x, dtype=float)
    if len(x) < 50:
        return True
    d = np.diff(x)
    return bool(np.median(d) > 0 and d.max() > 50 * np.median(d) and len(x) < 5000)


def pick(x: np.ndarray, y: np.ndarray, rel: float = 0.01) -> list[tuple[float, float]]:
    """Peaks (m/z, Intensität) über ``rel`` × Maximum. Profil: lokale Maxima mit Schwerpunkt der oberen Hälfte."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    top = float(y.max()) if len(y) else 0.0
    if is_centroid(x):
        return [(float(a), float(b)) for a, b in zip(x, y) if b >= rel * top]
    out = []
    for i in range(1, len(y) - 1):
        if y[i] >= rel * top and y[i] > y[i - 1] and y[i] >= y[i + 1]:
            lo, hi = i, i
            while lo > 0 and y[lo - 1] > y[i] / 2:
                lo -= 1
            while hi < len(y) - 1 and y[hi + 1] > y[i] / 2:
                hi += 1
            w = y[lo:hi + 1]
            out.append((float(np.average(x[lo:hi + 1], weights=w)), float(y[i])))
    return out


# Rust-Port aus rust/ms-rs (alle aufgezeichneten Fälle gleich, ADR-006); ohne Build gelten die Fassungen oben.
try:  # APROGRAM_PYTHON_ONLY=1: nur Python, z. B. zum Aufzeichnen des Originals für rust-anything
    import ms_rs as _rs
except ImportError:
    _rs = None
if _rs is not None and not os.environ.get("APROGRAM_PYTHON_ONLY"):
    parse_formula = _rs.parse_formula  # noqa: F811
    hill = _rs.hill  # noqa: F811
    mass = _rs.mass  # noqa: F811
    average_mass = _rs.average_mass  # noqa: F811
    dbe = _rs.dbe  # noqa: F811
    adduct = _rs.adduct  # noqa: F811
    ion = _rs.ion  # noqa: F811
    mz = _rs.mz  # noqa: F811
    ppm = _rs.ppm  # noqa: F811
    hrms_line = _rs.hrms_line  # noqa: F811
    with_solvate = _rs.with_solvate  # noqa: F811
    composition = _rs.composition  # noqa: F811
    ea_line = _rs.ea_line  # noqa: F811
    ea_check = _rs.ea_check  # noqa: F811
    isotope_pattern = _rs.isotope_pattern  # noqa: F811

    def search(found: float, name: str, tol_ppm: float = 5.0, elements: str = "CHNO",  # noqa: F811
               limits: dict[str, int] | None = None, observed: list[tuple[float, float]] | None = None,
               max_n: int = 30) -> list[Candidate]:
        res = _rs.search(found, name, tol_ppm, elements, limits, observed, max_n)
        return [Candidate(**c["attrs"]) for c in res]

    def is_centroid(x) -> bool:  # noqa: F811
        return _rs.is_centroid(np.asarray(x, dtype=float).tolist())

    def pick(x, y, rel: float = 0.01) -> list[tuple[float, float]]:  # noqa: F811
        return _rs.pick(np.asarray(x, dtype=float).tolist(), np.asarray(y, dtype=float).tolist(), rel)
