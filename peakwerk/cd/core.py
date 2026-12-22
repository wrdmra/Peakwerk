"""Circulardichroismus ohne GUI: Spektrum (nm, CD in mdeg, ΔA oder Δε) lesen, in Δε und molare Elliptizität
umrechnen, Cotton-Effekte (positive und negative Extrema), Dissymmetriefaktor g_abs = Δε/ε, Experimentalzeile."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ..ms.core import read_spectrum
from ..uv import core as uv
from .. import tabelle

def load(path) -> tuple[np.ndarray, np.ndarray]:
    """nm (aufsteigend) und Signal wie in der Datei; eV und cm⁻¹ laut Spaltenkopf werden in nm umgerechnet (CD ist
    keine spektrale Dichte, also ohne Jacobi-Faktor)."""
    x, y = read_spectrum(path)
    nm, _ = uv.nm_from_head(x, tabelle.column(tabelle.kopf(path), 0))
    keep = np.isfinite(nm)
    o = np.argsort(nm[keep], kind="stable")
    return nm[keep][o], y[keep][o]


def file_unit(path) -> str:
    """„mdeg“, „ΔA“ oder „Δε“ laut Spaltenkopf, sonst ""."""
    hy = tabelle.column(tabelle.kopf(path), 1)
    return hy.unit if hy.q == "cd" else ""
MDEG_PER_DA = 32980.0  # θ(mdeg) = 32 980 · ΔA
UNITS = ["mdeg", "ΔA", "Δε"]


def to_delta_eps(y: np.ndarray, unit: str, c_mol_l: float, d_cm: float) -> np.ndarray | None:
    """Δε in L mol⁻¹ cm⁻¹; aus mdeg oder ΔA nur mit Konzentration und Schichtdicke."""
    if unit == "Δε":
        return y
    if not c_mol_l or not d_cm:
        return None
    da = y / MDEG_PER_DA if unit == "mdeg" else y
    return da / (c_mol_l * d_cm)


def molar_ellipticity(delta_eps: np.ndarray) -> np.ndarray:
    """[θ] in deg cm² dmol⁻¹ = 3298,2 · Δε."""
    return 3298.2 * delta_eps


Y_UNITS = {"mdeg": "CD / mdeg", "delta_eps": "Δε / L mol⁻¹ cm⁻¹", "theta": "[θ] / deg cm² dmol⁻¹"}


def shown(y: np.ndarray, unit: str, target: str, c_mol_l: float, d_cm: float) -> np.ndarray | None:
    """Messwerte in der Einheit ``unit`` der Datei als mdeg, Δε oder [θ]; None, wenn c bzw. d dafür fehlen."""
    if target == "mdeg" and unit != "Δε":
        return y * MDEG_PER_DA if unit == "ΔA" else y
    de = to_delta_eps(y, unit, c_mol_l, d_cm)
    if de is None:
        return None
    if target == "mdeg":
        return de * c_mol_l * d_cm * MDEG_PER_DA if c_mol_l and d_cm else None
    return molar_ellipticity(de) if target == "theta" else de


@dataclass
class Band:
    nm: float
    value: float  # Δε (oder Rohwert, wenn keine Umrechnung möglich)
    g: float | None = None


def cotton(x: np.ndarray, y: np.ndarray, lo: float = 190.0, rel: float = 0.05) -> list[Band]:
    """Positive und negative Extrema ab ``lo`` mit Prominenz über ``rel`` × größtem Betrag, nach Wellenlänge."""
    from scipy.signal import find_peaks
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    m = x >= lo
    xs, ys = x[m], y[m]
    if len(xs) < 5:
        return []
    top = float(np.abs(ys).max()) or 1.0
    out = []
    for sign in (1, -1):
        idx, _ = find_peaks(sign * ys, prominence=rel * top, height=rel * top)
        out += [Band(float(xs[i]), float(ys[i])) for i in idx]
    return sorted(out, key=lambda b: b.nm)


def zero_crossings(x: np.ndarray, y: np.ndarray, lo: float = 190.0, rel: float = 0.05) -> list[float]:
    """Nulldurchgänge zwischen deutlichen Signalen entgegengesetzten Vorzeichens (Exziton-Couplet); Rauschen unter
    ``rel`` × Maximum zählt nicht als Vorzeichenwechsel."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    m = x >= lo
    xs, ys = x[m], y[m]
    if not len(ys):
        return []
    sig = np.nonzero(np.abs(ys) > rel * float(np.abs(ys).max()))[0]
    out = []
    for p, q in zip(sig[:-1], sig[1:]):
        if np.sign(ys[p]) == np.sign(ys[q]):
            continue
        k = p + int(np.nonzero(np.sign(ys[p:q + 1]) != np.sign(ys[p]))[0][0])  # erster Punkt mit neuem Vorzeichen
        a, b = k - 1, k
        out.append(float(xs[a] + (xs[b] - xs[a]) * ys[a] / (ys[a] - ys[b])))
    return out


def g_factor(bands: list[Band], absorbance: tuple[np.ndarray, np.ndarray] | None, c_mol_l: float,
             d_cm: float) -> None:
    """g_abs = Δε/ε an jedem Cotton-Effekt; ε aus dem UV/Vis-Spektrum derselben Lösung (A/(c·d))."""
    if absorbance is None or not c_mol_l or not d_cm:
        return
    ax, ay = absorbance
    for b in bands:
        a = float(np.interp(b.nm, ax, ay, left=np.nan, right=np.nan))
        if np.isfinite(a) and a > 0.01:
            b.g = b.value / (a / (c_mol_l * d_cm))


def exp_line(bands: list[Band], solvent: str = "", c_mol_l: float = 0.0, converted: bool = True,
             unit: str = "mdeg") -> str:
    """'CD (MeCN, c = 1.0 × 10^−4 M): λ (Δε) = 254 (+12.3), 290 (−4.5) nm.'"""
    if not bands:
        return ""
    if c_mol_l:
        e = int(np.floor(np.log10(c_mol_l)))
        c = f"c = {c_mol_l / 10 ** e:.1f} × 10^{e} M".replace("-", "−")
    else:
        c = ""
    head = ", ".join(x for x in (solvent.strip(), c) if x)
    q = "Δε" if converted else "ΔA" if unit == "ΔA" else "θ"
    fmt = "+.1e" if q == "ΔA" else "+.1f"  # ΔA liegt bei 1e-4
    vals = ", ".join(f"{b.nm:.0f} ({b.value:{fmt}})".replace("-", "−") for b in bands)
    return f"CD{f' ({head})' if head else ''}: λ ({q}) = {vals} nm."
