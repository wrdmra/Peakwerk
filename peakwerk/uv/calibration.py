"""Kalibriergerade (Beer-Lambert) mit Nachweis- und Bestimmungsgrenze."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class Calibration:
    slope: float
    intercept: float
    r2: float
    s_y: float  # Reststandardabweichung des Signals (n−2 Freiheitsgrade)
    lod: float  # Nachweisgrenze 3,3·s_y/slope (Einheit der Konzentration)
    loq: float  # Bestimmungsgrenze 10·s_y/slope
    n: int


def calibrate(conc, signal) -> Calibration:
    """Lineare Regression signal = slope·conc + intercept (nur numpy). Weniger als 3 Punkte, ungleich lange Eingaben,
    alle Konzentrationen gleich oder alle Signale gleich (Steigung 0): ``ValueError``. Perfekte Gerade: s_y = 0, lod = loq = 0."""
    conc = np.asarray(conc, dtype=float)
    signal = np.asarray(signal, dtype=float)
    if conc.ndim != 1 or signal.ndim != 1 or conc.shape != signal.shape:
        raise ValueError("Konzentration und Signal müssen gleich lange Felder sein")
    if len(conc) < 3:
        raise ValueError("Weniger als drei Kalibrierpunkte")
    if np.unique(conc).size < 2:
        raise ValueError("Konzentrationen streuen nicht")
    if np.unique(signal).size < 2:
        raise ValueError("Signale streuen nicht")

    slope, intercept = np.polyfit(conc, signal, 1)
    if slope == 0:
        raise ValueError("Steigung ist null")
    fitted = slope * conc + intercept
    residual = signal - fitted
    ss_res = float(np.sum(residual * residual))
    ss_tot = float(np.sum((signal - np.mean(signal)) ** 2))
    r2 = 1.0 if ss_tot == 0 else 1.0 - ss_res / ss_tot
    s_y = float(np.sqrt(ss_res / (len(conc) - 2)))
    lod = 3.3 * s_y / abs(slope)
    loq = 10 * s_y / abs(slope)
    return Calibration(float(slope), float(intercept), float(r2), s_y, float(lod), float(loq), len(conc))


def concentration(cal: Calibration, signal):
    """Konzentration aus dem Signal: (signal − intercept)/slope; Zahl oder Feld wie die Eingabe."""
    if cal.slope == 0:
        raise ValueError("Steigung ist null")
    value = np.asarray(signal, dtype=float)
    result = (value - cal.intercept) / cal.slope
    if result.ndim == 0:
        return float(result)
    return result
