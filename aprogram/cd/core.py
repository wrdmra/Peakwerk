"""Circulardichroismus ohne GUI: Spektrum (nm, CD in mdeg, ΔA oder Δε) lesen, in Δε und molare Elliptizität
umrechnen, Cotton-Effekte (positive und negative Extrema), Dissymmetriefaktor g_abs = Δε/ε, Experimentalzeile."""

from __future__ import annotations

import os
from dataclasses import dataclass

import numpy as np

from ..ms.core import read_spectrum

load = read_spectrum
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


@dataclass
class Band:
    nm: float
    value: float  # Δε (oder Rohwert, wenn keine Umrechnung möglich)
    g: float | None = None


def cotton(x: np.ndarray, y: np.ndarray, lo: float = 190.0, rel: float = 0.05) -> list[Band]:
    """Positive und negative Extrema ab ``lo`` mit Prominenz über ``rel`` × größtem Betrag, nach Wellenlänge."""
    from scipy.signal import find_peaks
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)  # auch Listen (rust/cd-rs, ADR-011)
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
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)  # auch Listen (rust/cd-rs, ADR-011)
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


def exp_line(bands: list[Band], solvent: str = "", c_mol_l: float = 0.0, converted: bool = True) -> str:
    """'CD (MeCN, c = 1.0 × 10^−4 M): λ (Δε) = 254 (+12.3), 290 (−4.5) nm.'"""
    if not bands:
        return ""
    if c_mol_l:
        e = int(np.floor(np.log10(c_mol_l)))
        c = f"c = {c_mol_l / 10 ** e:.1f} × 10^{e} M".replace("-", "−")
    else:
        c = ""
    head = ", ".join(x for x in (solvent.strip(), c) if x)
    q = "Δε" if converted else "θ"
    vals = ", ".join(f"{b.nm:.0f} ({b.value:+.1f})".replace("-", "−") for b in bands)
    return f"CD{f' ({head})' if head else ''}: λ ({q}) = {vals} nm."


# Rust-Port aus rust/cd-rs (alle aufgezeichneten Fälle gleich, ADR-006); ohne Build gelten die Fassungen oben.
try:  # APROGRAM_PYTHON_ONLY=1: nur Python, z. B. zum Aufzeichnen des Originals für rust-anything
    import cd_rs as _rs
except ImportError:
    _rs = None
if os.environ.get("APROGRAM_PYTHON_ONLY"):
    _rs = None

if _rs is not None:
    def cotton(x, y, lo: float = 190.0, rel: float = 0.05) -> list[Band]:  # noqa: F811
        x, y = np.asarray(x, dtype=float).tolist(), np.asarray(y, dtype=float).tolist()
        return [Band(**d["attrs"]) for d in _rs.cotton(x, y, lo, rel)]

    def zero_crossings(x, y, lo: float = 190.0, rel: float = 0.05) -> list[float]:  # noqa: F811
        return _rs.zero_crossings(np.asarray(x, dtype=float).tolist(), np.asarray(y, dtype=float).tolist(), lo, rel)
    # exp_line bleibt Python: mit Rust langsamer (rust-anything bench)
