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
    g = np.asarray(g, dtype=float)
    if delta <= 0 or big_delta <= 0 or gamma <= 0:
        raise ValueError("Gradientenparameter müssen größer als 0 sein")
    if big_delta <= delta / 3:
        raise ValueError("Ungültige Diffusionszeit")
    return (gamma * g * delta) ** 2 * (big_delta - delta / 3)


def fit_diffusion(g, intensity, delta: float, big_delta: float, gamma: float = GAMMA_H) -> DosyFit:
    """I = I0·exp(−D·b): lineare Anpassung von ln I gegen b (nur numpy). Punkte mit Intensität ≤ 0 werden ausgelassen.
    Weniger als 3 verbleibende Punkte oder weniger als 3 verschiedene Gradienten, ungleich lange Eingaben:
    ``ValueError``. ``sd`` ist der Standardfehler der Steigung (n−2 Freiheitsgrade; 0, wenn n = 2 + 0 Rest)."""
    g = np.asarray(g, dtype=float)
    intensity = np.asarray(intensity, dtype=float)
    if g.ndim != 1 or intensity.ndim != 1 or g.shape != intensity.shape:
        raise ValueError("Gradient und Intensität müssen gleich lange Felder sein")
    if delta <= 0 or big_delta <= 0 or gamma <= 0:
        raise ValueError("Gradientenparameter müssen größer als 0 sein")

    positive = intensity > 0
    g = g[positive]
    intensity = intensity[positive]
    if len(g) < 3:
        raise ValueError("Weniger als drei positive Punkte")
    if np.unique(g).size < 3:
        raise ValueError("Weniger als drei verschiedene Gradienten")

    b = b_value(g, delta, big_delta, gamma)
    if np.unique(b).size < 3:
        raise ValueError("Keine ausreichende Streuung im b-Wert")
    y = np.log(intensity)
    slope, intercept = np.polyfit(b, y, 1)
    fitted = slope * b + intercept
    residual = y - fitted
    ss_res = float(np.sum(residual * residual))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    r2 = 1.0 if ss_tot == 0 else 1.0 - ss_res / ss_tot

    n = len(b)
    if ss_res == 0:
        sd = 0.0
    else:
        ss_x = float(np.sum((b - np.mean(b)) ** 2))
        sd = float(np.sqrt((ss_res / (n - 2)) / ss_x))
    d = float(-slope)
    i0 = float(np.exp(intercept))
    return DosyFit(d, i0, sd, float(r2))


def stokes_einstein_radius(d: float, temperature: float = 298.15, viscosity: float = 0.89e-3) -> float:
    """Hydrodynamischer Radius r = k_B·T/(6π·η·D) in m (T in K, η in Pa·s). d, T, η ≤ 0: ``ValueError``."""
    if d <= 0 or temperature <= 0 or viscosity <= 0:
        raise ValueError("Diffusionskoeffizient, Temperatur und Viskosität müssen größer als 0 sein")
    return float(K_B * temperature / (6 * np.pi * viscosity * d))
