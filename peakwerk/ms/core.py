"""Massenspektrometrie ohne GUI: exakte Masse, Addukte, ppm-Abweichung, Isotopenmuster, Summenformelsuche,
Massenspektrum (CSV) lesen und Peaks finden."""

from __future__ import annotations

import math
import os
import re
from dataclasses import dataclass
from itertools import product
from pathlib import Path

import numpy as np

from .. import elemente, tabelle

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
    # Erstes Isotop = häufigstes („monoisotopische“ Masse wie bei Cl, Br und in ChemDraw/HRMS-Tabellen üblich).
    # Werte nach IUPAC/NIST (AME2016, Häufigkeiten in %/100); für Organometalle und Salze.
    "B": [(11.00930536, 0.801), (10.01293695, 0.199)],
    "Li": [(7.0160034366, 0.9241), (6.0151228874, 0.0759)],
    "Mg": [(23.985041697, 0.7899), (24.985836976, 0.1000), (25.982592968, 0.1101)],
    "Fe": [(55.93493633, 0.91754), (53.93960899, 0.05845), (56.93539284, 0.02119), (57.93327443, 0.00282)],
    "Cu": [(62.92959772, 0.6915), (64.92778970, 0.3085)],
    "Zn": [(63.92914201, 0.4917), (65.92603381, 0.2773), (66.92712775, 0.0404), (67.92484455, 0.1845),
           (69.9253192, 0.0061)],
    "Ge": [(73.921177761, 0.3650), (69.92424875, 0.2057), (71.922075826, 0.2745), (72.923458956, 0.0775),
           (75.921402726, 0.0773)],
    "As": [(74.92159457, 1.0)],
    "Se": [(79.9165218, 0.4961), (73.922475934, 0.0089), (75.919213704, 0.0937), (76.919914154, 0.0763),
           (77.91730928, 0.2377), (81.9166995, 0.0873)],
    "Pd": [(105.9034804, 0.2733), (101.9056022, 0.0102), (103.9040305, 0.1114), (104.9050796, 0.2233),
           (107.9038916, 0.2646), (109.9051722, 0.1172)],
    "Sn": [(119.90220163, 0.3258), (111.90482387, 0.0097), (113.9027827, 0.0066), (114.903344699, 0.0034),
           (115.90174280, 0.1454), (116.90295398, 0.0768), (117.90160657, 0.2422), (118.90331117, 0.0859),
           (121.9034438, 0.0463), (123.9052766, 0.0579)],
    "Sb": [(120.903812, 0.5721), (122.9042132, 0.4279)],
    "Te": [(129.9062227, 0.3408), (119.9040593, 0.0009), (121.9030435, 0.0255), (122.9042698, 0.0089),
           (123.9028171, 0.0474), (124.9044299, 0.0707), (125.9033109, 0.1884), (127.9044613, 0.3174)],
    "Pb": [(207.9766521, 0.524), (203.9730436, 0.014), (205.9744653, 0.241), (206.9758969, 0.221)],
    # Markierte Atome (SMILES [2H], [13C], [15N], [18O]); in Formeln als D bzw. [13C], [15N], [18O]
    "D": [(2.01410177812, 1.0)],
    "13C": [(13.0033548378, 1.0)],
    "15N": [(15.0001088982, 1.0)],
    "18O": [(17.9991610, 1.0)],
} | elemente.ISOTOPES  # die übrigen Elemente
MONO = {el: iso[0][0] for el, iso in ISOTOPES.items()}
VALENCE = {"H": 1, "F": 1, "Cl": 1, "Br": 1, "I": 1, "Na": 1, "K": 1, "C": 4, "Si": 4, "N": 3, "P": 3, "O": 2, "S": 2,
           "D": 1, "B": 3, "Li": 1, "Mg": 2, "Fe": 2, "Cu": 2, "Zn": 2, "Pd": 2, "Ge": 4, "Sn": 4, "Pb": 4, "As": 3, "Sb": 3,
           "Se": 2, "Te": 2} | elemente.VALENCE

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
    for m in re.finditer(r"(\[\d+[A-Z][a-z]?\]|[A-Z][a-z]?)(\d*)", s):  # [13C] = markiertes Atom
        el = m.group(1).strip("[]")
        if m.start() != pos or el not in ISOTOPES:
            raise ValueError(f"Summenformel nicht lesbar: {text!r}")
        n[el] = n.get(el, 0) + int(m.group(2) or 1)
        pos = m.end()
    if pos != len(s) or not n:
        raise ValueError(f"Summenformel nicht lesbar: {text!r}")
    return n


def hill(f: dict[str, int]) -> str:
    keys = [k for k in f if f[k]]
    first = [k for k in ("C", "13C", "H", "D") if k in keys] if "C" in keys or "13C" in keys else []
    order = first + sorted(k for k in keys if k not in first)
    return "".join(f"{k if k[0].isalpha() else f'[{k}]'}{f[k] if f[k] != 1 else ''}" for k in order if f.get(k))


def mass(f: dict[str, int]) -> float:
    return sum(MONO[el] * k for el, k in f.items())


def average_mass(f: dict[str, int]) -> float:
    """Molmasse (g/mol) aus den mittleren Atommassen (Isotope nach Häufigkeit gewichtet)."""
    return sum(k * sum(m * p for m, p in ISOTOPES[el]) / sum(p for _, p in ISOTOPES[el]) for el, k in f.items())


def dbe(f: dict[str, int]) -> float:
    return 1 + sum(k * (VALENCE[el.lstrip("0123456789")] - 2) for el, k in f.items()) / 2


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


def _nominal(pattern: list[tuple[float, float]], n: int = 3, z: int = 1, m0: float | None = None) -> list[float]:
    """Relative Intensitäten von M, M+1, M+2 … (nach ganzzahliger Masse zusammengefasst). ``z``: Ladung, Abstand der
    Isotopenpeaks 1/z; ``m0``: m/z von M, falls es nicht das leichteste Isotopolog ist (Fe, Se, Pd, B)."""
    if m0 is None:
        m0 = pattern[0][0] if pattern else 0.0
    out = [0.0] * n
    for m, p in pattern:
        k = round((m - m0) * z)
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


RATIO_MASS = 200.0  # Da (neutral): darunter keine Verhältnisregeln


def search(found: float, name: str, tol_ppm: float = 5.0, elements: str = "CHNO",
           limits: dict[str, int] | None = None, observed: list[tuple[float, float]] | None = None,
           max_n: int = 30) -> list[Candidate]:
    """Summenformeln des neutralen M, deren Ion ``name`` bei ``found`` liegt (± ``tol_ppm``).
    Regeln: DBE ganzzahlig ≥ 0 (Valenz); ab ``RATIO_MASS`` zusätzlich Elementverhältnisse (Kind & Fiehn 2007,
    vereinfacht): (H + Halogen)/C ≥ 0,2 (Halogen ersetzt H), H/C ≤ 3,1, N/C ≤ 1,3, O/C ≤ 1,2. Darunter gelten die
    Verhältnisse nicht: bei wenigen C-Atomen liegen echte Verbindungen außerhalb (CH4, Harnstoff, Ameisensäure,
    CCl4).
    shortcut: feste Massengrenze; große N-/O-reiche Sonderfälle (z. B. Sprengstoffe über 200 Da) fehlen weiter.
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
            if u < 0 or u != int(u):
                continue
            hx = h + sum(f.get(e, 0) for e in ("F", "Cl", "Br", "I"))
            if target >= RATIO_MASS and not (hx >= 0.2 * c and h <= 3.1 * c and f.get("N", 0) <= 1.3 * c
                                             and f.get("O", 0) <= 1.2 * c):
                continue
            try:
                calc = mz(f, name)
            except ValueError:
                continue
            out.append(Candidate(f, calc, ppm(found, calc), u))
    if observed:
        obs = _observed_pattern(observed, found, abs(z))
        for cand in out:
            calc = _nominal(isotope_pattern(cand.formula, name), z=abs(z), m0=cand.mz)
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

def _average(scans: list[tuple[np.ndarray, np.ndarray]], tol_ppm: float = 10.0) -> tuple[np.ndarray, np.ndarray]:
    """Scans (m/z, Intensität) mitteln: Zentroide verschiedener Scans innerhalb ``tol_ppm`` werden zu einem Peak
    zusammengefasst (intensitätsgewichtetes m/z, Intensität gemittelt über die Scans)."""
    if not scans:
        raise ValueError("Keine MS1-Scans in der Datei")
    mz = np.concatenate([s[0] for s in scans]).astype(float)
    inten = np.concatenate([s[1] for s in scans]).astype(float)
    if not len(mz):  # nur leere Scans
        return mz, inten
    order = np.argsort(mz)
    mz, inten = mz[order], inten[order]
    new = np.r_[True, np.diff(mz) > mz[1:] * tol_ppm * 1e-6]  # Lücke > tol: neuer Peak
    idx = np.cumsum(new) - 1
    total = np.bincount(idx, inten)
    center = np.bincount(idx, mz * inten) / np.where(total > 0, total, 1)
    keep = total > 0
    return center[keep], total[keep] / len(scans)


def _xml_open(path: Path):
    import gzip
    return gzip.open(path, "rb") if Path(path).suffix.lower() == ".gz" else open(path, "rb")


def centroid_profile(x, y, rel: float = 0.0) -> tuple[np.ndarray, np.ndarray]:
    """Profil-Scan zentroidieren: je lokalem Maximum (≥ ``rel`` × Basispeak) intensitätsgewichteter Schwerpunkt der
    Punkte über halber Höhe (gewichtet mit Höhe über der Halbwertslinie, damit der Fensterrand nicht verzerrt); Intensität = Höhe des Maximums."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    if len(y) < 3:
        return x, y.astype("f4")
    top = float(y.max())
    idx = np.flatnonzero((y[1:-1] > y[:-2]) & (y[1:-1] >= y[2:]) & (y[1:-1] > 0) & (y[1:-1] >= rel * top)) + 1
    mz, it = [], []
    for i in idx:
        lo, hi, half = i, i, y[i] / 2
        while lo > 0 and y[lo - 1] > half:
            lo -= 1
        while hi < len(y) - 1 and y[hi + 1] > half:
            hi += 1
        mz.append(float(np.average(x[lo:hi + 1], weights=y[lo:hi + 1] - half)))
        it.append(y[i])
    return np.array(mz, float), np.array(it, "f4")


_ZLIB_CV = ("MS:1000574", "MS:1002746", "MS:1002747", "MS:1002748")
_NUMPRESS = {"MS:1002312": "linear", "MS:1002746": "linear", "MS:1002313": "pic", "MS:1002747": "pic",
             "MS:1002314": "slof", "MS:1002748": "slof"}


def _numpress_ints(buf: bytes) -> list[int]:
    """Halbbyte-Ganzzahlen aus dem Numpress-Strom (je Zahl: Kopf-Nibble = Anzahl führender 0/f-Nibbles, +8 = negativ)."""
    nib = []
    for b in buf:
        nib += (b >> 4, b & 15)
    out, p = [], 0
    while p < len(nib):
        if p == len(nib) - 1 and nib[p] == 8:  # Auffüll-Nibble am Ende
            break
        head = nib[p]
        p += 1
        neg = head > 8
        n = head - 8 if neg else head  # führende Nibbles (0 bzw. f), nicht gespeichert
        if n > 8 or p + 8 - n > len(nib):
            raise ValueError("Numpress-Strom beschädigt")
        r = 0
        for k in range(8 - n):
            r |= nib[p + k] << (4 * k)
        p += 8 - n
        if neg:
            for k in range(n):
                r |= 0xF << (4 * (7 - k))
        out.append(r - (1 << 32) if r >= 1 << 31 else r)
    return out


def numpress_decode(kind: str, raw: bytes) -> np.ndarray:
    """MS-Numpress (Teleman et al. 2014) dekodieren: ``linear`` (MS:1002312), ``pic`` (1002313), ``slof`` (1002314)."""
    import struct
    if kind != "pic" and len(raw) < 8:
        raise ValueError("Numpress-Strom zu kurz")
    if kind == "slof":
        fp = struct.unpack("<d", raw[:8])[0]
        u = np.frombuffer(raw[8:8 + (len(raw) - 8) // 2 * 2], dtype="<u2").astype(float)
        return np.exp(u / fp) - 1.0
    if kind == "pic":
        return np.array(_numpress_ints(raw), float)
    fp = struct.unpack("<d", raw[:8])[0]
    if len(raw) < 12:
        return np.zeros(0)
    first = list(struct.unpack("<i", raw[8:12]))
    if len(raw) >= 16:
        first.append(struct.unpack("<i", raw[12:16])[0])
    ints = first[:]
    for d in _numpress_ints(raw[16:]):
        ex = ints[-1] + (ints[-1] - ints[-2])
        y = (d + ex) & 0xFFFFFFFF
        ints.append(y - (1 << 32) if y >= 1 << 31 else y)
    return np.array(ints, float) / fp


def decode_binary(cv, text: str) -> np.ndarray:
    """mzML-Binärarray: base64, optional zlib und MS-Numpress, sonst 32/64 bit little endian."""
    import base64
    import zlib
    raw = base64.b64decode(text)
    if any(k in cv for k in _ZLIB_CV):
        raw = zlib.decompress(raw)
    kind = next((v for k, v in _NUMPRESS.items() if k in cv), None)
    if kind:
        return numpress_decode(kind, raw)
    return np.frombuffer(raw, dtype="<f8" if "MS:1000523" in cv else "<f4")


def read_mzxml(path: Path, tol_ppm: float = 10.0) -> tuple[np.ndarray, np.ndarray]:
    """mzXML (z. B. Bruker-Export): alle MS1-Scans gemittelt (siehe ``_average``); Profil-Scans
    (``centroided="0"``) werden vorher zentroidiert (``centroid_profile``).

    Chromatogramm, Zeitbereich und MS2: ``peakwerk.ms.lcms.Run``.
    """
    import base64
    import xml.etree.ElementTree as ET
    import zlib

    scans = []
    try:
        for _, el in ET.iterparse(path):
            if el.tag.rsplit("}", 1)[-1] != "scan" or el.get("msLevel", "1") != "1":
                continue
            peaks = next((c for c in el if c.tag.rsplit("}", 1)[-1] == "peaks"), None)
            if peaks is None or not (peaks.text or "").strip():
                continue
            raw = base64.b64decode(peaks.text)
            if peaks.get("compressionType") == "zlib":
                raw = zlib.decompress(raw)
            a = np.frombuffer(raw, dtype=">f8" if peaks.get("precision") == "64" else ">f4").reshape(-1, 2)  # m/z, int
            scans.append(centroid_profile(a[:, 0], a[:, 1]) if el.get("centroided") == "0" else (a[:, 0], a[:, 1]))
            el.clear()
    except (ET.ParseError, zlib.error) as e:
        raise ValueError(f"mzXML nicht lesbar ({Path(path).name}): {e}") from e
    if not scans:
        raise ValueError(f"Keine MS1-Scans in {path}")
    return _average(scans, tol_ppm)


def read_mzml(path: Path, tol_ppm: float = 10.0) -> tuple[np.ndarray, np.ndarray]:
    """mzML (PSI-Standard, auch ``.mzML.gz``): alle MS1-Spektren gemittelt wie bei mzXML; gibt es keines, das erste
    Spektrum mit Daten. Binärarrays: base64, optional zlib und MS-Numpress, 32/64 bit (CV-Begriffe MS:1000521/523, 574,
    514/515, 1002312-14). Profil-Spektren (MS:1000128) werden zentroidiert (``centroid_profile``)."""
    import xml.etree.ElementTree as ET
    import zlib

    def acc(el) -> dict[str, str]:  # CV-Begriffe eines Elements: Accession -> value
        return {c.get("accession", ""): c.get("value", "") for c in el if c.tag.rsplit("}", 1)[-1] == "cvParam"}

    ms1, other = [], []
    try:
        with _xml_open(path) as fh:
            for _, el in ET.iterparse(fh):
                if el.tag.rsplit("}", 1)[-1] != "spectrum":
                    continue
                arrays = {}
                for bda in el.iter():
                    if bda.tag.rsplit("}", 1)[-1] != "binaryDataArray":
                        continue
                    cv = acc(bda)
                    kind = "mz" if "MS:1000514" in cv else "int" if "MS:1000515" in cv else None
                    b = next((c for c in bda if c.tag.rsplit("}", 1)[-1] == "binary"), None)
                    if kind is None or b is None or not (b.text or "").strip():
                        continue
                    arrays[kind] = decode_binary(cv, b.text)
                if len(arrays) == 2 and len(arrays["mz"]) == len(arrays["int"]):
                    sc = acc(el)
                    pair = (arrays["mz"], arrays["int"])
                    if "MS:1000128" in sc:
                        pair = centroid_profile(*pair)
                    (ms1 if sc.get("MS:1000511", "1") == "1" else other).append(pair)
                el.clear()
    except (ET.ParseError, EOFError, OSError, zlib.error, ValueError) as e:
        raise ValueError(f"mzML nicht lesbar ({path.name}): {e}") from e
    if ms1:
        return _average(ms1, tol_ppm)
    if other:
        if len(other) > 1:
            import warnings
            warnings.warn(f"{path.name}: {len(other)} MS2-Spektren, es wird nur das erste gelesen", stacklevel=2)
        return _average(other[:1], tol_ppm)
    raise ValueError(f"Keine Spektren in {path}")


def _pick_block(path, blocks: list, name: str | None):
    """Gewählten Block (unbekannt oder ohne Wahl: der erste) liefern; ohne Wahl sagt eine Warnung, wie viele fehlen."""
    if name is None and len(blocks) > 1:
        import warnings
        warnings.warn(f"{Path(path).name}: {len(blocks)} Spektren, es wird nur das erste gelesen", stacklevel=3)
    return next((b for b in blocks if b[0] == name), blocks[0])[1]


def _unique(names: list[str]) -> list[str]:
    out: list[str] = []
    for n in names:
        k, m = 2, n
        while m in out:
            m, k = f"{n} ({k})", k + 1
        out.append(m)
    return out


def _mgf_blocks(path: Path) -> list[tuple[str, list]]:
    """(Titel, Peaks) je ``BEGIN IONS``-Block mit mindestens einer Zahlenzeile."""
    blocks, rows, title, inside = [], [], "", False
    for line in Path(path).read_text(encoding="utf-8-sig", errors="replace").splitlines():
        line = line.strip()
        if line.upper() == "BEGIN IONS":
            inside, rows, title = True, [], ""
        elif line.upper() == "END IONS":
            inside = False
            if rows:
                blocks.append((title or f"Spektrum {len(blocks) + 1}", rows))
                rows = []
        elif inside and line.upper().startswith("TITLE="):
            title = line[6:].strip()
        elif inside and line and (line[0].isdigit() or line[0] in "+-."):
            cells = line.replace(",", ".").split()
            try:
                rows.append((float(cells[0]), float(cells[1])))
            except (ValueError, IndexError):
                continue
    if rows:  # Datei endet ohne END IONS
        blocks.append((title or f"Spektrum {len(blocks) + 1}", rows))
    return list(zip(_unique([n for n, _ in blocks]), [r for _, r in blocks]))


def read_mgf(path: Path, name: str | None = None) -> tuple[np.ndarray, np.ndarray]:
    """MGF (Mascot Generic Format): ein Spektrum (``BEGIN IONS`` … ``END IONS``), Zeilen „m/z Intensität [Ladung]“.
    ``name`` aus ``measurements``, sonst das erste (bei mehreren mit Warnung)."""
    blocks = _mgf_blocks(path)
    if not blocks:
        raise ValueError(f"Kein Spektrum mit Peaks in {path}")
    a = np.array(sorted(_pick_block(path, blocks, name)))
    return a[:, 0], a[:, 1]


_TABLE = re.compile(r"##(?:PEAK TABLE|XYPOINTS)=\s*\(XY\.\.XY\)[^\n]*\n(.*?)(?=^##|\Z)", re.S | re.M)


def _jcamp_blocks(path: Path) -> list[tuple[str, str]]:
    """(Titel, Blocktext) je Block mit Massen-Peaktabelle; bei nur einem der ganze Text (LINK-Kopf gilt mit)."""
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    if not re.search(r"##DATA TYPE=\s*(LINK\s*,\s*)?MASS SPECTR", text, re.I):
        raise ValueError(f"Kein JCAMP-DX-Massenspektrum: {path}")
    parts = [p for p in re.split(r"(?m)^(?=##TITLE=)", text)
             if _TABLE.search(p) and not re.search(r"##DATA TYPE=(?!\s*MASS)", p, re.I)]
    if len(parts) < 2:
        return [("", text)]
    titles = [(m.group(1).strip() if (m := re.match(r"##TITLE=([^\n]*)", p)) else "") for p in parts]
    return list(zip(_unique([t or f"Spektrum {i}" for i, t in enumerate(titles, 1)]), parts))


def read_jcamp_ms(path: Path, name: str | None = None) -> tuple[np.ndarray, np.ndarray]:
    """JCAMP-DX ``MASS SPECTRUM`` mit ``##PEAK TABLE=(XY..XY)`` oder ``##XYPOINTS=(XY..XY)`` (Paare, getrennt durch
    Leerzeichen, Komma oder Semikolon; XFACTOR/YFACTOR angewendet). ``name`` aus ``measurements``, sonst der erste
    Block (bei mehreren mit Warnung).

    shortcut: nur Peaktabellen, kein komprimiertes ``XYDATA`` (Profil) und keine NTUPLES-Seiten; nachrüsten, wenn
    Profil-MS als JCAMP kommt."""
    text = _pick_block(path, _jcamp_blocks(path), name)
    m = _TABLE.search(text)
    if not m:
        raise ValueError(f"JCAMP-DX ohne Peaktabelle (PEAK TABLE=(XY..XY)) in {path}; komprimiertes XYDATA wird nicht gelesen")

    def factor(key: str) -> float:
        f = re.search(rf"##{key}=\s*([-+0-9.eE]+)", text)
        return float(f.group(1)) if f else 1.0

    v = np.array([float(t) for t in re.split(r"[\s,;]+", m.group(1).strip()) if t])
    if len(v) < 2 or len(v) % 2:
        raise ValueError(f"Peaktabelle in {path} nicht lesbar")
    x, y = v[0::2] * factor("XFACTOR"), v[1::2] * factor("YFACTOR")
    order = np.argsort(x)
    return x[order], y[order]


def measurements(path: Path) -> list[tuple]:
    """(Name, m/z von, bis, Punkte, "m/z") je Spektrum einer MGF-/JCAMP-Datei mit mehreren, sonst []. Wirft nie."""
    suffix = Path(path).name.lower()
    try:
        if suffix.endswith(".mgf"):
            found = [(n, [r[0] for r in rows]) for n, rows in _mgf_blocks(path)]
            if len(found) > 1:
                return [(n, min(x), max(x), len(x), "m/z") for n, x in found]
        elif suffix.endswith((".jdx", ".dx", ".jcamp")):
            blocks = _jcamp_blocks(path)
            if len(blocks) > 1:
                out = []
                for n, _ in blocks:
                    try:
                        x = read_jcamp_ms(path, n)[0]
                        out.append((n, float(x.min()), float(x.max()), len(x), "m/z"))
                    except ValueError:
                        out.append((n, None, None, 0, "m/z"))
                return out
    except (OSError, ValueError):
        pass  # die Meldung kommt beim Lesen
    return []


def _netcdf(path: Path):
    """netCDF-3-Datei öffnen (AIA/ANDI); netCDF-4/HDF5 und Fremdformate werden mit klarer Meldung abgelehnt."""
    from scipy.io import netcdf_file
    with open(path, "rb") as fh:
        magic = fh.read(4)
    if magic[:4] == b"\x89HDF":
        raise ValueError(f"{Path(path).name}: netCDF-4/HDF5 wird nicht unterstützt (nur netCDF-3 / AIA); "
                         "im Gerätehersteller-Programm als AIA/ANDI-CDF (netCDF-3) exportieren")
    if magic[:3] != b"CDF":
        raise ValueError(f"{Path(path).name}: keine netCDF-Datei")
    try:
        return netcdf_file(path, mmap=False)
    except Exception as e:  # scipy wirft je nach Schaden TypeError/ValueError/struct.error
        raise ValueError(f"{Path(path).name}: netCDF-Datei nicht lesbar ({e})") from e


def read_aia_ms(path: Path, tol_ppm: float = 10.0) -> tuple[np.ndarray, np.ndarray]:
    """AIA/ANDI-MS (ASTM E2077, netCDF-3, ``.cdf``): alle Scans gemittelt (``mass_values``, ``intensity_values``,
    Scan-Anfänge in ``scan_index``).

    shortcut: Zentroid-Scans angenommen, Chromatogramm und Zeitbereich über ``lcms.Run``."""
    nc = _netcdf(path)
    try:
        v = nc.variables
        if "mass_values" not in v or "intensity_values" not in v:
            raise ValueError(f"{Path(path).name}: keine AIA-MS-Datei (mass_values/intensity_values fehlen)")
        scale = lambda var: np.asarray(var[:], dtype=float) * float(getattr(var, "scale_factor", 1.0))  # noqa: E731
        mz, inten = scale(v["mass_values"]), scale(v["intensity_values"])
        starts = np.asarray(v["scan_index"][:], dtype=int) if "scan_index" in v else np.array([0])
    finally:
        nc.close()
    if len(mz) != len(inten) or len(mz) == 0:
        raise ValueError(f"{Path(path).name}: AIA-MS ohne Massen")
    starts = starts[(starts >= 0) & (starts < len(mz))]
    parts = np.split(np.arange(len(mz)), starts[1:]) if len(starts) else [np.arange(len(mz))]
    return _average([(mz[i], inten[i]) for i in parts if len(i)], tol_ppm)


def sniff(path: Path) -> bool:
    """True, wenn ``path`` eindeutig ein MS-Format ist: mzML(.gz), mzXML, MGF, JCAMP-DX ``MASS SPECTRUM``, AIA-MS
    (``.cdf`` mit ``mass_values``). Prüft Endung und Dateikopf, wirft nie; CSV/TXT liefert immer False."""
    try:
        path = Path(path)
        if not path.is_file():
            return False
        name = path.name.lower()
        with open(path, "rb") as fh:
            head = fh.read(65536)
        if name.endswith(".mzml.gz"):
            import gzip
            with gzip.open(path, "rb") as g:
                h = g.read(4096)
            return b"<mzML" in h or b"<indexedmzML" in h
        txt = head[:4096].decode("utf-8", errors="ignore")
        if name.endswith(".mzml"):
            return "<mzML" in txt or "<indexedmzML" in txt
        if name.endswith(".mzxml"):
            return "<mzXML" in txt or "<msRun" in txt
        if name.endswith(".mgf"):
            return "BEGIN IONS" in head.decode("utf-8", errors="ignore")
        if name.endswith((".jdx", ".dx", ".jcamp")):
            return re.search(r"##DATA TYPE=\s*(LINK\s*,\s*)?MASS SPECTR", txt, re.I) is not None
        if name.endswith(".cdf"):
            return head[:3] == b"CDF" and b"mass_values" in head
    except Exception:
        pass
    return False


def _cells(line: str) -> list[str]:
    # shortcut: ',' trennt nur, wenn weder Tab noch ';' vorkommt; sonst ist ',' Dezimalkomma (wie IR-Einfügen)
    sep = "\t" if "\t" in line else ";" if ";" in line else "," if "," in line else None
    cells = line.split(sep)
    return cells if sep == "," else [c.replace(",", ".") for c in cells]


def column_count(path: Path) -> int:
    """Zahlenspalten der ersten Datenzeile einer Textdatei (0: andere Formate). ``read_spectrum`` liest davon nur die
    ersten beiden; die Oberfläche weist darauf hin."""
    if Path(path).suffix.lower() not in (".csv", ".txt", ".dat", ".asc", ".xy"):
        return 0
    for line in tabelle.read_text(path).splitlines():
        n = 0
        for i, c in enumerate(_cells(line)):
            try:
                float(c)
                n += 1
            except ValueError:
                if i < 2:  # keine Datenzeile
                    break
        if n >= 2:
            return n
    return 0


def read_spectrum(path: Path, name: str | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Zwei Spalten m/z, Intensität (CSV/TXT, Tab, ';' oder ','; auch Dezimalkomma). Kopfzeilen werden übersprungen.
    Originalformate: mzXML, mzML(.gz), MGF, JCAMP-DX (MASS SPECTRUM), AIA-MS (.cdf) über ``read_*``; Erkennung
    für Drag & Drop: ``sniff``."""
    if Path(path).suffix.lower() == ".mzxml":
        return read_mzxml(path)
    suffix = Path(path).name.lower()
    if suffix.endswith((".mzml", ".mzml.gz")):
        return read_mzml(path)
    if suffix.endswith(".mgf"):
        return read_mgf(path, name)
    if suffix.endswith((".jdx", ".dx", ".jcamp")):
        return read_jcamp_ms(path, name)
    if suffix.endswith(".cdf"):
        return read_aia_ms(path)
    text = tabelle.read_text(path)
    b = tabelle.block(text)
    rows = []
    for line in text.splitlines() if b is None else b.head:
        cells = _cells(line)
        try:
            row = float(cells[0]), float(cells[1])
        except (ValueError, IndexError):
            continue
        if math.isfinite(row[0]) and math.isfinite(row[1]):  # „nan“/„inf“-Zellen der Geräteexporte überspringen
            rows.append(row)
    a = np.array(rows, dtype=float).reshape(-1, 2)
    if b is not None:
        a = np.concatenate([a, b.a[:, :2]])
    if len(a) < 2:
        raise ValueError(f"Keine zwei Zahlenspalten in {path}")
    a = a[np.lexsort((a[:, 1], a[:, 0]))]  # wie sorted(): erst x, dann y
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
try:  # PEAKWERK_PYTHON_ONLY=1: nur Python, z. B. zum Aufzeichnen des Originals für rust-anything
    import ms_rs as _rs
except ImportError:
    _rs = None
if _rs is not None and not os.environ.get("PEAKWERK_PYTHON_ONLY"):
    # nur pick spürbar schneller (spart ca. 500 ms bei Profilen mit 200000 Punkten); parse_formula,
    # isotope_pattern und search bringen im Alltag nichts und bleiben Python
    def pick(x, y, rel: float = 0.01) -> list[tuple[float, float]]:  # noqa: F811
        return _rs.pick(np.asarray(x, dtype=float).tolist(), np.asarray(y, dtype=float).tolist(), rel)
