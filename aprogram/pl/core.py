"""Fluoreszenz (Photolumineszenz) ohne GUI: Emissionsmaxima, Halbwertsbreite, Stokes-Verschiebung gegen die
Absorption, relative Quantenausbeute gegen einen Standard, Zeile für den Experimentalteil."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ..ms.core import read_spectrum
from ..uv import core as uv

load = read_spectrum  # nicht uv.load: Zählraten bis 100 würden dort als %T umgerechnet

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


# Fluoreszenzstandards (Brouwer, Pure Appl. Chem. 2011, 83, 2213)
STANDARDS = [
    Standard("quinine sulfate", "0.5 M H2SO4", 0.546, 1.346), Standard("quinine sulfate", "0.1 M HClO4", 0.60, 1.333),
    Standard("fluorescein", "0.1 M NaOH", 0.925, 1.334), Standard("rhodamine 6G", "EtOH", 0.95, 1.361),
    Standard("rhodamine 101", "EtOH", 0.913, 1.361), Standard("9,10-diphenylanthracene", "Cyclohexan", 0.97, 1.426),
    Standard("coumarin 153", "EtOH", 0.53, 1.361), Standard("cresyl violet", "MeOH", 0.54, 1.329),
]


def maxima(x: np.ndarray, y: np.ndarray, lo: float = 250.0, rel: float = 0.1) -> list[uv.Band]:
    """Emissionsmaxima (wie UV/Vis-Banden), aufsteigend; ``lo`` schneidet Streulicht der Anregung ab."""
    return uv.bands(x, y, lo, rel)


def fwhm(x: np.ndarray, y: np.ndarray, peak_nm: float) -> float | None:
    """Halbwertsbreite (nm) der Bande um ``peak_nm`` durch lineare Interpolation der Flanken."""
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
    m = (x >= lo) & (x <= hi)
    return float(np.trapezoid(y[m], x[m])) if m.sum() > 1 else 0.0


def stokes(abs_nm: float, em_nm: float) -> float:
    """Stokes-Verschiebung in cm⁻¹."""
    return 1e7 / abs_nm - 1e7 / em_nm


def quantum_yield(f: float, a: float, n: float, f_ref: float, a_ref: float, n_ref: float, phi_ref: float) -> float:
    """Relative Methode: Φ = Φref · (F/Fref) · (fref/f) · (n²/nref²) mit der Absorptanz f = 1 − 10^−A
    (genauer als A selbst; bei A ≤ 0,1 praktisch gleich)."""
    return phi_ref * (f / f_ref) * ((1 - 10 ** -a_ref) / (1 - 10 ** -a)) * (n / n_ref) ** 2


def exp_line(em: list[uv.Band], solvent: str = "", lam_ex: float = 0.0, stokes_cm: float | None = None,
             phi: float | None = None, standard: str = "") -> str:
    """'Fluorescence (MeCN, λex = 350 nm): λem = 452 nm, Stokes shift 6450 cm⁻¹, ΦF = 0.45 (quinine sulfate)'."""
    if not em:
        return ""
    cond = ", ".join(p for p in (solvent, f"λex = {lam_ex:.0f} nm" if lam_ex else "") if p)
    parts = ["λem = " + ", ".join(f"{b.nm:.0f}" for b in em) + " nm"]
    if stokes_cm is not None:
        parts.append(f"Stokes shift {stokes_cm:.0f} cm⁻¹")
    if phi is not None:
        parts.append(f"ΦF = {phi:.2f}" + (f" ({standard})" if standard else ""))
    return f"Fluorescence{f' ({cond})' if cond else ''}: " + ", ".join(parts)
