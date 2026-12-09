"""Raman ohne GUI: Spektrum (Raman-Verschiebung in cm⁻¹, Intensität) lesen, Basislinie (SNIP), Banden mit relativer
Intensität und Halbwertsbreite, typische Zuordnungen, D/G-Verhältnis für Kohlenstoffe, Experimentalzeile."""

from __future__ import annotations

import os
from dataclasses import dataclass

import numpy as np
from scipy.signal import find_peaks, peak_widths

from ..ms.core import read_spectrum
from ..xrd.core import background

load = read_spectrum

# Typische Raman-Banden (stark Raman-aktiv, oft IR-schwach); (von, bis, Gruppe)
GROUPS = [
    (100, 400, "Gitterschwingungen / M–Hal, M–M"),
    (400, 700, "M–O, M–N, M–S"),
    (430, 550, "S–S"),
    (570, 705, "C–S"),
    (990, 1010, "Aromat, Ringatmung (monosubst.)"),
    (1000, 1100, "Carbonat / Sulfat (sym. Streck)"),
    (1300, 1400, "Kohlenstoff D-Bande"),
    (1400, 1450, "N=N"),
    (1550, 1620, "Kohlenstoff G-Bande / Aromat C=C"),
    (1620, 1680, "C=C (Alken)"),
    (1650, 1750, "C=O"),
    (2100, 2260, "C≡C / C≡N"),
    (2550, 2600, "S–H"),
    (2600, 2750, "Kohlenstoff 2D-Bande"),
    (2800, 3100, "C–H"),
    (3200, 3600, "O–H / N–H"),
]


def assign(nu: float) -> str:
    return ", ".join(g for lo, hi, g in GROUPS if lo <= nu <= hi)


def baseline(x: np.ndarray, y: np.ndarray, width: float = 150.0) -> np.ndarray:
    """SNIP-Untergrund (Fluoreszenz); ``width`` in cm⁻¹ breiter als jede Bande."""
    return background(x, y, width)


@dataclass
class Band:
    nu: float
    rel: float  # Höhe relativ zur stärksten Bande
    fwhm: float | None

    @property
    def label(self) -> str:
        return "vs" if self.rel >= 0.75 else "s" if self.rel >= 0.5 else "m" if self.rel >= 0.25 else "w"


def bands(x: np.ndarray, y: np.ndarray, lo: float = 100.0, rel: float = 0.05) -> list[Band]:
    """Maxima ab ``lo`` mit Prominenz über ``rel`` × stärkster Bande (Basislinie vorher abziehen)."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    m = x >= lo
    if m.sum() < 5:
        return []
    xs, ys = x[m], y[m]
    top = float(ys.max()) or 1.0
    idx, _ = find_peaks(ys, prominence=rel * top)
    w = peak_widths(ys, idx, rel_height=0.5)[0] if len(idx) else []
    step = float(np.median(np.abs(np.diff(xs))))
    return [Band(float(xs[i]), float(ys[i] / top), float(wi * step)) for i, wi in zip(idx, w)]


def carbon(x: np.ndarray, y: np.ndarray) -> dict | None:
    """D- (1300–1400) und G-Bande (1550–1620 cm⁻¹): Höhenverhältnis ID/IG, dazu I2D/IG, wenn eine 2D-Bande da ist.
    None, wenn eine der beiden fehlt."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    def top(a, b):
        m = (x >= a) & (x <= b)
        if not m.any():
            return None
        k = int(np.argmax(y[m]))
        if k in (0, m.sum() - 1) or y[m][k] < 0.05 * y.max():  # Flanke einer anderen Bande oder zu schwach
            return None
        return float(x[m][k]), float(y[m][k])
    d, g, d2 = top(1300, 1400), top(1550, 1620), top(2600, 2750)
    noise = float(np.std(y[(x > 1800) & (x < 2200)])) if ((x > 1800) & (x < 2200)).sum() > 5 else 0.0
    if not d or not g or g[1] <= 5 * noise or d[1] <= 5 * noise:
        return None
    out = {"D": d[0], "G": g[0], "ID/IG": d[1] / g[1]}
    if d2 and d2[1] > 5 * noise:
        out["2D"], out["I2D/IG"] = d2[0], d2[1] / g[1]
    return out


def ir_compare(bs: list[Band], ir: list[float], tol: float = 10.0) -> tuple[list[float | None], str]:
    """Nächste IR-Bande (±tol cm⁻¹) zu jeder Raman-Bande und ein Hinweis zum Alternativverbot.

    Bei einem Inversionszentrum ist keine Schwingung zugleich IR- und Raman-aktiv; fallen kaum Banden zusammen,
    ist das ein Indiz (kein Beweis) für eine zentrosymmetrische Struktur.
    shortcut: nur Lagevergleich ohne Intensität oder Symmetrierassen, nachrüsten bei Bedarf an Faktorgruppenanalyse.
    """
    match = [min((i for i in ir if abs(i - b.nu) <= tol), key=lambda i: abs(i - b.nu), default=None) for b in bs]
    if not bs or not ir:
        return match, ""
    n = sum(m is not None for m in match)
    s = f"{n} von {len(bs)} Raman-Banden auch im IR (±{tol:.0f} cm⁻¹)"
    if len(bs) >= 4 and len(ir) >= 4 and n <= len(bs) // 10:
        s += " – kaum Koinzidenzen, vereinbar mit einem Inversionszentrum (Alternativverbot)"
    return match, s


def exp_line(bs: list[Band], laser_nm: float = 0.0, conditions: str = "") -> str:
    """'Raman (λexc = 532 nm, solid): ν̃ = 1580 (vs), 1350 (s), 990 (m) cm−1.' – nach Wellenzahl absteigend."""
    if not bs:
        return ""
    head = ", ".join(x for x in (f"λexc = {laser_nm:.0f} nm" if laser_nm else "", conditions.strip()) if x)
    body = ", ".join(f"{b.nu:.0f} ({b.label})" for b in sorted(bs, key=lambda b: -b.nu))
    return f"Raman{f' ({head})' if head else ''}: ν̃ = {body} cm−1."


# Rust-Port aus rust/raman-rs (alle aufgezeichneten Fälle gleich, ADR-006); ohne Build gelten die Fassungen oben.
try:  # APROGRAM_PYTHON_ONLY=1: nur Python, z. B. zum Aufzeichnen des Originals für rust-anything
    import raman_rs as _rs
except ImportError:
    _rs = None
if _rs is not None and not os.environ.get("APROGRAM_PYTHON_ONLY"):
    assign = _rs.assign  # noqa: F811
    ir_compare = _rs.ir_compare  # noqa: F811
    exp_line = _rs.exp_line  # noqa: F811

    def bands(x, y, lo: float = 100.0, rel: float = 0.05) -> list[Band]:  # noqa: F811
        x, y = np.asarray(x, dtype=float).tolist(), np.asarray(y, dtype=float).tolist()
        return [Band(**d["attrs"]) for d in _rs.bands(x, y, lo, rel)]

    def carbon(x, y) -> dict | None:  # noqa: F811
        return _rs.carbon(np.asarray(x, dtype=float).tolist(), np.asarray(y, dtype=float).tolist())
