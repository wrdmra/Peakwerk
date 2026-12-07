"""UV/Vis ohne GUI: Spektrum lesen (nm, Extinktion oder %T), Banden (λmax), Extinktionskoeffizient nach
Lambert-Beer, Zeile für den Experimentalteil."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks

from ..ms.core import read_spectrum


def load(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Wellenlänge in nm (aufsteigend) und Extinktion. Liegen die x-Werte über 2000, ist es eine Wellenzahl in cm⁻¹
    (wird umgerechnet); Werte bis 100 mit Maximum über 5 gelten als %T."""
    x, y = read_spectrum(path)
    if x.max() > 2000:  # cm⁻¹ → nm
        x, y = 1e7 / x[::-1], y[::-1]
    return x, to_absorbance(y)


def to_absorbance(y: np.ndarray) -> np.ndarray:
    # shortcut: %T an der Größe erkannt (Maximum 5–100); bei Grenzfällen schaltet die Oberfläche um
    if 5 < y.max() <= 100.5 and y.min() >= 0:
        return 2 - np.log10(np.clip(y, 1e-3, None))
    return y


@dataclass
class Band:
    nm: float
    a: float  # Extinktion im Maximum
    eps: float | None = None  # L·mol⁻¹·cm⁻¹

    @property
    def lg_eps(self) -> float | None:
        return float(np.log10(self.eps)) if self.eps and self.eps > 0 else None


def bands(x: np.ndarray, y: np.ndarray, lo: float = 200.0, rel: float = 0.05) -> list[Band]:
    """Maxima oberhalb ``lo`` nm mit Prominenz ≥ ``rel`` × größte Extinktion, aufsteigend nach Wellenlänge.
    Unter 200 nm absorbieren Lösungsmittel und Küvette; die Kante dort ist kein Maximum."""
    m = x >= lo
    xs, ys = x[m], y[m]
    if len(ys) < 3:
        return []
    step = float(np.median(np.diff(xs))) or 1.0
    idx, _ = find_peaks(ys, prominence=rel * float(ys.max()), distance=max(1, int(5 / step)))
    return sorted((Band(float(xs[i]), float(ys[i])) for i in idx), key=lambda b: b.nm)


def epsilon(a: float, conc_mol_l: float, d_cm: float = 1.0) -> float:
    """Lambert-Beer: ε = A / (c · d)."""
    return a / (conc_mol_l * d_cm)


def molar(conc_mg_ml: float | None, molar_mass: float | None, conc_mol_l: float | None) -> float | None:
    """Konzentration in mol/L, entweder direkt oder aus mg/mL und Molmasse."""
    if conc_mol_l:
        return conc_mol_l
    if conc_mg_ml and molar_mass:
        return conc_mg_ml / molar_mass  # mg/mL = g/L
    return None


def exp_line(bands_: list[Band], solvent: str = "") -> str:
    """'UV/Vis (MeCN): λmax (lg ε) = 254 (4.21), 310 nm (3.50).' – ohne ε nur die Wellenlängen."""
    if not bands_:
        return ""
    head = f"UV/Vis{f' ({solvent})' if solvent else ''}: λmax"
    if all(b.lg_eps is not None for b in bands_):
        vals = [f"{b.nm:.0f} ({b.lg_eps:.2f})" for b in bands_]
        vals[-1] = vals[-1].replace(" (", " nm (", 1)
        return f"{head} (lg ε) = {', '.join(vals)}."
    return f"{head} = {', '.join(f'{b.nm:.0f}' for b in bands_)} nm."


def band_gap(x: np.ndarray, y: np.ndarray, peak_nm: float | None = None) -> float | None:
    """Optische Bandlücke (eV) aus der Absorptionskante: Wendetangente an der langwelligen Flanke der Bande bei
    ``peak_nm`` (sonst der stärksten), Schnitt mit der Grundlinie; E = 1239,84 / λ. ``None`` ohne Flanke."""
    i = int(np.argmin(np.abs(x - peak_nm))) if peak_nm else int(np.argmax(y))
    xs, ys = x[i:], y[i:]
    if len(xs) < 5:
        return None
    g = np.gradient(ys, xs)
    j = int(np.argmin(g))  # steilster Abfall
    if g[j] >= 0:
        return None
    base = float(np.percentile(ys, 5))
    edge = xs[j] + (base - ys[j]) / g[j]
    return float(1239.84 / edge) if edge > 0 else None
