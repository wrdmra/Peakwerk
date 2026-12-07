"""Chromatographie (HPLC/GC) ohne GUI: Chromatogramm lesen, Peaks finden, integrieren (Fläche, Flächen-%),
Reinheit des Hauptpeaks, Zeile für den Experimentalteil."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks

from ..ms.core import read_spectrum


def load(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Zeit (min, aufsteigend) und Signal. Zeit in s (Ende > 200) wird in min umgerechnet."""
    t, y = read_spectrum(path)
    # shortcut: Sekunden an der Länge erkannt (> 200 „min“ ist für HPLC/GC unüblich); sonst Datei vorher umrechnen
    return (t / 60 if t.max() > 200 else t), y


def noise(y: np.ndarray) -> float:
    """Rauschen aus Punktdifferenzen (robust, Peaks stören kaum): 1,4826 · median|Δy| / √2."""
    return float(1.4826 * np.median(np.abs(np.diff(y))) / np.sqrt(2)) or 1e-12


@dataclass
class Peak:
    rt: float  # Retentionszeit (min) im Maximum
    start: float
    end: float
    height: float  # über der Basislinie
    area: float
    pct: float = 0.0  # Flächen-%


def find(t: np.ndarray, y: np.ndarray, t_from: float = 0.0, t_to: float | None = None, min_pct: float = 0.05,
         snr: float = 10.0) -> list[Peak]:
    """Peaks mit Höhe ≥ ``snr`` × Rauschen; Grenzen: vom Maximum abwärts bis auf Rauschniveau über der
    Grundlinie oder bis zum Tal zum Nachbarn (Lotfällung). Fläche über der Geraden zwischen den Grenzpunkten.
    Peaks unter ``min_pct`` Flächen-% werden verworfen (danach neu normiert). Zeitfenster ``t_from``–``t_to``
    (z. B. Totzeit/Lösungsmittelpeak auslassen)."""
    m = (t >= t_from) & (t <= (t_to if t_to is not None else t.max()))
    t, y = t[m], y[m]
    if len(t) < 5:
        return []
    n = noise(y)
    base = float(np.percentile(y, 10))
    idx, _ = find_peaks(y, prominence=snr * n)
    peaks: list[Peak] = []
    for i in idx:
        lo = i
        while lo > 0 and y[lo - 1] < y[lo] and y[lo] > base + 3 * n:
            lo -= 1
        hi = i
        while hi < len(y) - 1 and y[hi + 1] < y[hi] and y[hi] > base + 3 * n:
            hi += 1
        bl = np.interp(t[lo:hi + 1], [t[lo], t[hi]], [y[lo], y[hi]])
        area = float(np.trapezoid(y[lo:hi + 1] - bl, t[lo:hi + 1]) * 60)  # Signal·s, wie die meisten Geräte
        h = float(y[i] - np.interp(t[i], [t[lo], t[hi]], [y[lo], y[hi]]))
        if area > 0:
            peaks.append(Peak(float(t[i]), float(t[lo]), float(t[hi]), h, area))
    _normalise(peaks)
    peaks = [p for p in peaks if p.pct >= min_pct]
    _normalise(peaks)
    return peaks


def _normalise(peaks: list[Peak]) -> None:
    tot = sum(p.area for p in peaks) or 1.0
    for p in peaks:
        p.pct = 100 * p.area / tot


def main_peak(peaks: list[Peak]) -> Peak | None:
    return max(peaks, key=lambda p: p.area) if peaks else None


def exp_line(peaks: list[Peak], method: str = "HPLC", detector: str = "", conditions: str = "") -> str:
    """'HPLC (C18, MeCN/H2O 60:40, 1 mL/min, 254 nm): tR = 5.32 min, purity 98.5% (area)'. Englisch wie die NMR-Zeilen."""
    p = main_peak(peaks)
    if p is None:
        return ""
    cond = ", ".join(x for x in (conditions.strip(), detector.strip()) if x)
    return f"{method}{f' ({cond})' if cond else ''}: tR = {p.rt:.2f} min, purity {p.pct:.1f}% (area)"
