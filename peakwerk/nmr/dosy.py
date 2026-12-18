"""DOSY: Diffusionskoeffizient aus der Signalabnahme mit dem Gradienten (Stejskal–Tanner)."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

GAMMA_H = 2.675222e8  # gyromagnetisches Verhältnis ¹H, rad/(s·T)
K_B = 1.380649e-23  # J/K


@dataclass
class DosyFit:
    d: float  # Diffusionskoeffizient, m²/s
    i0: float  # Intensität ohne Gradient
    sd: float  # Standardfehler von d, m²/s
    r2: float  # Bestimmtheitsmaß des Fits ln I gegen b


def b_value(g, delta: float, big_delta: float, gamma: float = GAMMA_H) -> np.ndarray:
    """b = (γ·g·δ)²·(Δ − δ/3) in s/m². g in T/m (Feld an der Probe), δ Gradientenlänge und Δ Diffusionszeit in s."""
    raise NotImplementedError


def fit_diffusion(g, intensity, delta: float, big_delta: float, gamma: float = GAMMA_H) -> DosyFit:
    """I = I0·exp(−D·b): lineare Anpassung von ln I gegen b (nur numpy). Punkte mit Intensität ≤ 0 werden ausgelassen.
    Weniger als 3 verbleibende Punkte oder weniger als 3 verschiedene Gradienten, ungleich lange Eingaben:
    ``ValueError``. ``sd`` ist der Standardfehler der Steigung (n−2 Freiheitsgrade; 0, wenn n = 2 + 0 Rest)."""
    raise NotImplementedError


def stokes_einstein_radius(d: float, temperature: float = 298.15, viscosity: float = 0.89e-3) -> float:
    """Hydrodynamischer Radius r = k_B·T/(6π·η·D) in m (T in K, η in Pa·s). d, T, η ≤ 0: ``ValueError``."""
    raise NotImplementedError
