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
    raise NotImplementedError
