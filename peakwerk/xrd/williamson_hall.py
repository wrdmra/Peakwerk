"""Williamson–Hall: Kristallitgröße und Mikroverspannung aus der Reflexverbreiterung (PXRD)."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class WilliamsonHall:
    size_nm: float | None  # Kristallitgröße; None, wenn der Achsenabschnitt ≤ 0 ist (keine Größenverbreiterung erkennbar)
    strain: float  # Mikroverspannung ε (dimensionslos; Steigung der Geraden)
    r2: float


def williamson_hall(two_theta, fwhm_deg, wavelength: float, k: float = 0.9, instrument_deg: float = 0.0) -> WilliamsonHall:
    """Gerade β·cosθ = k·λ/D + 4·ε·sinθ durch mindestens drei Reflexe (2θ und Halbwertsbreite in Grad, λ in Å).
    β = Halbwertsbreite in rad nach quadratischem Abzug der Gerätebreite: β² = FWHM² − instrument² (nicht unter 0).
    D = k·λ/Achsenabschnitt (in Å, Ergebnis in nm), ε = Steigung. Ungleiche Längen, weniger als 3 Reflexe,
    FWHM ≤ 0 oder λ ≤ 0: ``ValueError``."""
    two_theta = np.asarray(two_theta, dtype=float)
    fwhm_deg = np.asarray(fwhm_deg, dtype=float)
    if two_theta.ndim != 1 or fwhm_deg.ndim != 1 or two_theta.shape != fwhm_deg.shape:
        raise ValueError("2θ und Halbwertsbreite müssen gleich lange Felder sein")
    if len(two_theta) < 3:
        raise ValueError("Weniger als drei Reflexe")
    if wavelength <= 0:
        raise ValueError("Wellenlänge muss größer als 0 sein")
    if k <= 0:
        raise ValueError("Formfaktor muss größer als 0 sein")
    if instrument_deg < 0:
        raise ValueError("Gerätebreite darf nicht negativ sein")
    if np.any(fwhm_deg <= 0):
        raise ValueError("Halbwertsbreiten müssen größer als 0 sein")

    theta = np.radians(two_theta / 2)
    fwhm_rad = np.radians(fwhm_deg)
    instrument_rad = np.radians(instrument_deg)
    beta = np.sqrt(np.maximum(fwhm_rad ** 2 - instrument_rad ** 2, 0.0))
    x = 4 * np.sin(theta)
    y = beta * np.cos(theta)
    if np.unique(x).size < 2:
        raise ValueError("Keine Streuung im x-Wert")

    strain, intercept = np.polyfit(x, y, 1)
    fitted = strain * x + intercept
    residual = y - fitted
    ss_res = float(np.sum(residual * residual))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    r2 = 1.0 if ss_tot == 0 else 1.0 - ss_res / ss_tot
    size_nm = None
    if intercept > 0:
        size_nm = float(k * wavelength / intercept / 10)
    return WilliamsonHall(size_nm=size_nm, strain=float(strain), r2=float(r2))
