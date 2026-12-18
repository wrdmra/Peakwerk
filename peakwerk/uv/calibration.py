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
    raise NotImplementedError


def concentration(cal: Calibration, signal):
    """Konzentration aus dem Signal: (signal − intercept)/slope; Zahl oder Feld wie die Eingabe."""
    raise NotImplementedError
