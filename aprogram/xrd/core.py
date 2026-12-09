"""Pulverdiffraktometrie (PXRD) ohne GUI: Diffraktogramm lesen, Untergrund, Reflexe mit d-Wert (Bragg),
relativer Intensität, Halbwertsbreite und Kristallitgröße (Scherrer), Abgleich mit einem Referenzmuster."""

from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.ndimage import uniform_filter1d
from scipy.signal import find_peaks, peak_widths

from ..ms.core import read_spectrum

# Wellenlängen Kα1 in Å
ANODES = {"Cu Kα": 1.540598, "Co Kα": 1.788965, "Mo Kα": 0.709300, "Fe Kα": 1.936042, "Cr Kα": 2.289760,
          "Ag Kα": 0.559421}


def load(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """2θ (°) und Intensität aus zwei Spalten (.xy, .csv, .txt, .dat, .asc)."""
    return read_spectrum(path)


def background(tt: np.ndarray, y: np.ndarray, width_deg: float = 3.0) -> np.ndarray:
    """Untergrund nach SNIP (Ryan 1988): jeder Punkt höchstens der Mittelwert seiner Nachbarn im Abstand p,
    p = 1 … halbe Fensterbreite ``width_deg`` (breiter als jeder Reflex); folgt gekrümmtem Untergrund bis zum Rand."""
    step = float(np.median(np.diff(tt))) or 0.02
    m = min(max(2, int(width_deg / step / 2)), (len(y) - 1) // 2)
    b = uniform_filter1d(y.astype(float), 5, mode="nearest")  # Rauschen glätten, sonst liegt b am Rauschboden
    for p in range(1, m + 1):
        mid = np.empty_like(b)
        mid[p:-p] = (b[:-2 * p] + b[2 * p:]) / 2
        mid[:p], mid[-p:] = b[:p], b[-p:]
        b = np.minimum(b, mid)
    return b


def d_spacing(two_theta: float, wavelength: float) -> float:
    """Bragg: d = λ / (2 sin θ), in Å."""
    return wavelength / (2 * np.sin(np.radians(two_theta / 2)))


def scherrer(two_theta: float, fwhm_deg: float, wavelength: float, k: float = 0.9, instrument_deg: float = 0.0) -> float | None:
    """Kristallitgröße in nm: K·λ / (β·cos θ), β = √(FWHM² − Gerätebreite²) im Bogenmaß."""
    b2 = fwhm_deg ** 2 - instrument_deg ** 2
    if b2 <= 0:
        return None
    return k * wavelength / 10 / (np.radians(np.sqrt(b2)) * np.cos(np.radians(two_theta / 2)))


@dataclass
class Reflex:
    two_theta: float
    d: float  # Å
    height: float  # über dem Untergrund
    rel: float  # % des stärksten
    fwhm: float  # ° 2θ
    size_nm: float | None


def reflexes(tt: np.ndarray, y: np.ndarray, wavelength: float = ANODES["Cu Kα"], min_rel: float = 2.0,
             instrument_deg: float = 0.0, k: float = 0.9) -> list[Reflex]:
    """Reflexe über ``min_rel`` % des stärksten (nach Untergrundabzug), mit Schwerpunkt der oberen Hälfte als Lage."""
    tt, y = np.asarray(tt, dtype=float), np.asarray(y, dtype=float)
    net = y - background(tt, y)
    if len(net) < 5 or net.max() <= 0:
        return []
    noise = 1.4826 * float(np.median(np.abs(np.diff(net)))) / np.sqrt(2)
    idx, _ = find_peaks(net, height=max(min_rel / 100 * net.max(), 5 * noise), prominence=3 * noise)
    if not len(idx):
        return []
    w, _, left, right = peak_widths(net, idx, rel_height=0.5)
    step = np.interp(idx, np.arange(len(tt) - 1), np.diff(tt))
    top = float(net[idx].max())
    out = []
    for i, wi, a, b, st in zip(idx, w, left, right, step):
        lo, hi = int(np.floor(a)), int(np.ceil(b)) + 1
        x = float(np.average(tt[lo:hi], weights=np.clip(net[lo:hi] - net[i] / 2, 0, None) + 1e-12))
        fw = float(wi * st)
        out.append(Reflex(x, d_spacing(x, wavelength), float(net[i]), 100 * float(net[i]) / top, fw,
                          scherrer(x, fw, wavelength, k, instrument_deg)))
    return out


@dataclass
class Match:
    two_theta: float  # Referenz
    found: float | None  # gemessene Lage, None = fehlt
    rel_ref: float


def compare(found: list[Reflex], ref: list[Reflex], tol: float = 0.2, min_rel: float = 10.0) -> tuple[list[Match], list[Reflex]]:
    """Referenzreflexe ≥ ``min_rel`` % gegen die gemessenen (± ``tol`` ° 2θ). Gibt die Zuordnung und die
    gemessenen Reflexe ≥ ``min_rel`` % ohne Referenz zurück (Fremdphase, Edukt)."""
    used: set[int] = set()
    matches = []
    for r in (r for r in ref if r.rel >= min_rel):
        near = [(abs(f.two_theta - r.two_theta), k) for k, f in enumerate(found) if abs(f.two_theta - r.two_theta) <= tol]
        if near:
            k = min(near)[1]
            used.add(k)
            matches.append(Match(r.two_theta, found[k].two_theta, r.rel))
        else:
            matches.append(Match(r.two_theta, None, r.rel))
    extra = [f for k, f in enumerate(found) if k not in used and f.rel >= min_rel]
    return matches, extra


def exp_line(refl: list[Reflex], anode: str = "Cu Kα", n: int = 10) -> str:
    """'PXRD (Cu Kα): 2θ = 12.35 (100), 24.80 (45), … °' – die ``n`` stärksten Reflexe, aufsteigend."""
    top = sorted(sorted(refl, key=lambda r: -r.rel)[:n], key=lambda r: r.two_theta)
    if not top:
        return ""
    return f"PXRD ({anode}): 2θ = " + ", ".join(f"{r.two_theta:.2f} ({r.rel:.0f})" for r in top) + "°"


try:  # APROGRAM_PYTHON_ONLY=1: nur Python, z. B. zum Aufzeichnen des Originals für rust-anything
    import xrd_rs as _rs
except ImportError:
    _rs = None
if _rs is not None and not os.environ.get("APROGRAM_PYTHON_ONLY"):
    d_spacing = _rs.d_spacing  # noqa: F811
    scherrer = _rs.scherrer  # noqa: F811
    exp_line = _rs.exp_line  # noqa: F811

    def reflexes(tt, y, wavelength: float = ANODES["Cu Kα"], min_rel: float = 2.0,  # noqa: F811
                 instrument_deg: float = 0.0, k: float = 0.9) -> list[Reflex]:
        tt, y = np.asarray(tt, dtype=float).tolist(), np.asarray(y, dtype=float).tolist()
        return [Reflex(**d["attrs"]) for d in _rs.reflexes(tt, y, wavelength, min_rel, instrument_deg, k)]

    def compare(found: list[Reflex], ref: list[Reflex], tol: float = 0.2,  # noqa: F811
                min_rel: float = 10.0) -> tuple[list[Match], list[Reflex]]:
        m, extra = _rs.compare(found, ref, tol, min_rel)
        return [Match(**d["attrs"]) for d in m], [Reflex(**d["attrs"]) for d in extra]
