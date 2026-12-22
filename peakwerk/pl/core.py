"""Fluoreszenz (Photolumineszenz) ohne GUI: Emissionsmaxima, Halbwertsbreite, Stokes-Verschiebung gegen die
Absorption, relative Quantenausbeute gegen einen Standard, Zeile für den Experimentalteil."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ..ms.core import read_spectrum
from ..uv import core as uv
from .. import tabelle

def load(path) -> tuple[np.ndarray, np.ndarray]:
    """nm (aufsteigend) und Intensität je nm. eV und cm⁻¹ laut Spaltenkopf werden mit dem Jacobi-Faktor
    zurückgerechnet. Nicht uv.load: Zählraten bis 100 würden dort als %T umgerechnet."""
    x, y = read_spectrum(path)
    nm, factor = uv.nm_from_head(x, tabelle.column(tabelle.kopf(path), 0))
    if factor is None:
        return nm, y
    keep = np.isfinite(nm)
    nm, y = nm[keep], (y / factor)[keep]
    o = np.argsort(nm, kind="stable")
    return nm[o], y[o]

# Brechungsindex n(D, 20 °C) der üblichen Lösungsmittel
REFRACTIVE = {"H2O": 1.333, "MeOH": 1.329, "EtOH": 1.361, "MeCN": 1.344, "CH2Cl2": 1.424, "CHCl3": 1.446,
              "THF": 1.407, "Toluol": 1.497, "Cyclohexan": 1.426, "Hexan": 1.375, "DMSO": 1.479, "DMF": 1.430,
              "Aceton": 1.359, "Dioxan": 1.422, "Benzol": 1.501, "EtOAc": 1.372}


@dataclass(frozen=True)
class Standard:
    name: str
    solvent: str
    phi: float
    n: float
    note: str = ""  # Herkunft und Streit um den Wert, als Kurzinfo am Standard


# Fluoreszenzstandards (Brouwer, Pure Appl. Chem. 2011, 83, 2213)
STANDARDS = [
    Standard("quinine sulfate", "0.5 M H2SO4", 0.546, 1.346), Standard("quinine sulfate", "0.1 M HClO4", 0.60, 1.333),
    Standard("fluorescein", "0.1 M NaOH", 0.925, 1.334), Standard("rhodamine 6G", "EtOH", 0.95, 1.361),
    Standard("rhodamine 101", "EtOH", 0.913, 1.361), Standard("9,10-diphenylanthracene", "Cyclohexan", 0.97, 1.426),
    Standard("coumarin 153", "EtOH", 0.53, 1.361), Standard("cresyl violet", "MeOH", 0.54, 1.329),
]

# NIR (neue nur hinten anhängen: die Sitzung speichert den Index)
_RURACK = ("Rurack, Spieles, Anal. Chem. 2011, 83, 1232: verdünnt in Ethanol, relativ zu Chininsulfat (SRM 936a) "
           "über Transferstandards. Nur die Zusammenfassung eingesehen; Anregungswellenlänge dort nicht genannt "
           "(innerhalb der Absorptionsbande anregen). Emission spektral korrigieren.")
STANDARDS += [
    Standard("IR-125 (ICG)", "EtOH", 0.132, 1.361, _RURACK + " In DMSO reichen Literaturwerte für ICG von etwa "
             "0,12 bis 0,21."),
    Standard("IR-140", "EtOH", 0.167, 1.361, _RURACK),
    Standard("IR-26", "1,2-Dichlorethan", 0.00048, 1.444,
             "Umstritten: 0,048 ± 0,002 % (Semonin et al., J. Phys. Chem. Lett. 2010, 1, 2445, absolut), 0,11 % (Hatami "
             "et al., Nanoscale 2015, 7, 133, absolut), ältere Angaben bis 0,5 %. Gewählt: Semonin. Nur "
             "Zusammenfassungen eingesehen, Anregungswellenlänge nicht geprüft. Φ damit um mindestens den Faktor 2 "
             "unsicher."),
]


def maxima(x: np.ndarray, y: np.ndarray, lo: float = 250.0, rel: float = 0.1) -> list[uv.Band]:
    """Emissionsmaxima (wie UV/Vis-Banden), aufsteigend; ``lo`` schneidet Streulicht der Anregung ab."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    return uv.bands(x, y, lo, rel)


def fwhm(x: np.ndarray, y: np.ndarray, peak_nm: float) -> float | None:
    """Halbwertsbreite (nm) der Bande um ``peak_nm`` durch lineare Interpolation der Flanken."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    i = int(np.argmin(np.abs(x - peak_nm)))
    half = y[i] / 2
    lo = i
    while lo > 0 and y[lo] > half:
        lo -= 1
    hi = i
    while hi < len(y) - 1 and y[hi] > half:
        hi += 1
    if y[lo] > half or y[hi] > half:
        return None
    a = np.interp(half, [y[lo], y[lo + 1]], [x[lo], x[lo + 1]])
    b = np.interp(half, [y[hi], y[hi - 1]], [x[hi], x[hi - 1]])
    return float(b - a)


def integral(x: np.ndarray, y: np.ndarray, lo: float = 0.0, hi: float = 1e9) -> float:
    """Integrierte Emission im Bereich ``lo``–``hi`` nm (Streulicht der Anregung ausschließen)."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    m = (x >= lo) & (x <= hi)
    return float(np.trapezoid(y[m], x[m])) if m.sum() > 1 else 0.0


def stokes(abs_nm: float, em_nm: float) -> float:
    """Stokes-Verschiebung in cm⁻¹."""
    return 1e7 / abs_nm - 1e7 / em_nm


def quantum_yield(f: float, a: float, n: float, f_ref: float, a_ref: float, n_ref: float, phi_ref: float,
                  corrected: bool = False) -> float:
    """Relative Methode: Φ = Φref · (F/Fref) · (fref/f) · (n²/nref²) mit der Absorptanz f = 1 − 10^−A
    (genauer als A selbst; bei A ≤ 0,1 praktisch gleich). ``corrected``: f ist innerfilterkorrigiert und damit
    proportional zu A; dann gilt für die Probe A·ln 10 statt 1 − 10^−A (sonst wäre die Anregung doppelt korrigiert)."""
    sample = a * np.log(10) if corrected else 1 - 10 ** -a
    return float(phi_ref * (f / f_ref) * ((1 - 10 ** -a_ref) / sample) * (n / n_ref) ** 2)


def _g(x: np.ndarray, mu: float, s1: float, s2: float) -> np.ndarray:
    return np.exp(-0.5 * ((x - mu) / np.where(x < mu, s1, s2)) ** 2)


def cmf(nm: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """CIE-1931-Normspektralwerte (2°) als Mehrfach-Gauß-Näherung (Wyman, Sloan, Shirley, JCGT 2013, 2, 1).
    shortcut: Näherung statt CIE-Tabelle – Weißpunkt auf 0,001 genau, schmale Linien am Spektralfarbenzug bis 0,015
    daneben; für Normgenauigkeit die CIE-Tabelle (5 nm) nachrüsten."""
    x = 1.056 * _g(nm, 599.8, 37.9, 31.0) + 0.362 * _g(nm, 442.0, 16.0, 26.7) - 0.065 * _g(nm, 501.1, 20.4, 26.2)
    y = 0.821 * _g(nm, 568.8, 46.9, 40.5) + 0.286 * _g(nm, 530.9, 16.3, 31.1)
    z = 1.217 * _g(nm, 437.0, 11.8, 36.0) + 0.681 * _g(nm, 459.0, 26.0, 13.8)
    return x, y, z


def cie(x: np.ndarray, y: np.ndarray) -> tuple[float, float] | None:
    """Farbkoordinaten (x, y) des Emissionsspektrums im Bereich 380–780 nm (Untergrund unter 0 abgeschnitten)."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    m = (x >= 380) & (x <= 780)
    if m.sum() < 3:
        return None
    w = np.clip(y[m], 0, None)
    X, Y, Z = (float(np.trapezoid(w * c, x[m])) for c in cmf(x[m]))
    s = X + Y + Z
    return (X / s, Y / s) if s > 0 else None


def srgb(cx: float, cy: float) -> str:
    """Anzeigefarbe '#rrggbb' zu (x, y) bei voller Helligkeit (außerhalb des sRGB-Raums abgeschnitten)."""
    X, Z = cx / cy, (1 - cx - cy) / cy
    rgb = np.array([[3.2406, -1.5372, -0.4986], [-0.9689, 1.8758, 0.0415], [0.0557, -0.2040, 1.0570]]) @ [X, 1.0, Z]
    rgb = np.clip(rgb / max(rgb.max(), 1e-9), 0, 1)
    rgb = np.where(rgb <= 0.0031308, 12.92 * rgb, 1.055 * rgb ** (1 / 2.4) - 0.055)
    return "#" + "".join(f"{int(round(255 * v)):02x}" for v in rgb)


def excitation_match(ex: list[uv.Band], absorb: list[uv.Band], tol: float = 10.0) -> list[tuple[float, float | None]]:
    """Ordnet jedem Anregungsmaximum die nächste Absorptionsbande zu (None, wenn weiter als tol nm entfernt).

    Deckt sich das Anregungsspektrum mit der Absorption, stammt die Emission von der gemessenen Verbindung;
    fehlende Übereinstimmung deutet auf eine emittierende Verunreinigung oder Aggregate.
    """
    out = []
    for b in ex:
        near = min(absorb, key=lambda a: abs(a.nm - b.nm), default=None)
        out.append((b.nm, near.nm if near and abs(near.nm - b.nm) <= tol else None))
    return out


def exp_line(em: list[uv.Band], solvent: str = "", lam_ex: float = 0.0, stokes_cm: float | None = None,
             phi: float | None = None, standard: str = "", cie_xy: tuple[float, float] | None = None,
             ex: list[uv.Band] | None = None) -> str:
    """'Fluorescence (MeCN, λex = 350 nm): λem = 452 nm, Stokes shift 6450 cm⁻¹, ΦF = 0.45 (quinine sulfate)'."""
    if not em:
        return ""
    cond = ", ".join(p for p in (solvent, f"λex = {lam_ex:.0f} nm" if lam_ex else "") if p)
    parts = ["λem = " + ", ".join(f"{b.nm:.0f}" for b in em) + " nm"]
    if ex:
        parts.append("excitation maxima " + ", ".join(f"{b.nm:.0f}" for b in ex) + " nm")
    if stokes_cm is not None:
        parts.append(f"Stokes shift {stokes_cm:.0f} cm⁻¹")
    if phi is not None:
        parts.append(f"ΦF = {phi:.2f}" + (f" ({standard})" if standard else ""))
    if cie_xy:
        parts.append(f"CIE (x, y) = ({cie_xy[0]:.2f}, {cie_xy[1]:.2f})")
    return f"Fluorescence{f' ({cond})' if cond else ''}: " + ", ".join(parts)
