"""Einheiten-Umrechnung für Spektroskopie: Wellenlänge, Wellenzahl, Energie, chemische Verschiebung, Beugung."""

from __future__ import annotations

import math

HC_EV_NM = 1239.841984  # h·c in eV·nm


def nm_to_wavenumber(nm: float) -> float:
    """Wellenlänge in nm → Wellenzahl in cm⁻¹ (= 10⁷/nm). nm ≤ 0: ``ValueError``."""
    if nm <= 0:
        raise ValueError("Wellenlänge muss positiv sein")
    return 1e7 / nm


def wavenumber_to_nm(wavenumber: float) -> float:
    """Wellenzahl in cm⁻¹ → Wellenlänge in nm. Wellenzahl ≤ 0: ``ValueError``."""
    if wavenumber <= 0:
        raise ValueError("Wellenzahl muss positiv sein")
    return 1e7 / wavenumber


def nm_to_ev(nm: float) -> float:
    """Wellenlänge in nm → Photonenenergie in eV (= HC_EV_NM/nm). nm ≤ 0: ``ValueError``."""
    if nm <= 0:
        raise ValueError("Wellenlänge muss positiv sein")
    return HC_EV_NM / nm


def ev_to_nm(ev: float) -> float:
    """Photonenenergie in eV → Wellenlänge in nm. ev ≤ 0: ``ValueError``."""
    if ev <= 0:
        raise ValueError("Energie muss positiv sein")
    return HC_EV_NM / ev


def ppm_to_hz(ppm: float, spectrometer_mhz: float) -> float:
    """Verschiebung in ppm → Hz bei der Messfrequenz in MHz (Hz = ppm·MHz). Frequenz ≤ 0: ``ValueError``."""
    if spectrometer_mhz <= 0:
        raise ValueError("Messfrequenz muss positiv sein")
    return ppm * spectrometer_mhz


def hz_to_ppm(hz: float, spectrometer_mhz: float) -> float:
    """Hz → ppm bei der Messfrequenz in MHz. Frequenz ≤ 0: ``ValueError``."""
    if spectrometer_mhz <= 0:
        raise ValueError("Messfrequenz muss positiv sein")
    return hz / spectrometer_mhz


def two_theta_to_q(two_theta_deg: float, wavelength_angstrom: float) -> float:
    """Beugungswinkel 2θ in Grad → Streuvektor q in Å⁻¹ (q = 4π·sin(θ)/λ). Wellenlänge ≤ 0 oder 2θ nicht in [0, 180]:
    ``ValueError``."""
    if wavelength_angstrom <= 0:
        raise ValueError("Wellenlänge muss positiv sein")
    if not 0.0 <= two_theta_deg <= 180.0:
        raise ValueError("2θ muss zwischen 0 und 180 Grad liegen")
    return 4.0 * math.pi * math.sin(math.radians(two_theta_deg / 2.0)) / wavelength_angstrom


def q_to_two_theta(q: float, wavelength_angstrom: float) -> float:
    """Streuvektor q in Å⁻¹ → 2θ in Grad. Wellenlänge ≤ 0, q < 0 oder q > 4π/λ (sin θ > 1 + 1e-9): ``ValueError``; sin θ knapp über 1 (Rundung) wird auf 1 gesetzt."""
    if wavelength_angstrom <= 0:
        raise ValueError("Wellenlänge muss positiv sein")
    if q < 0:
        raise ValueError("Streuvektor darf nicht negativ sein")
    sin_theta = q * wavelength_angstrom / (4.0 * math.pi)
    if sin_theta > 1.0 + 1e-9:
        raise ValueError("Streuvektor zu groß für diese Wellenlänge")
    if sin_theta > 1.0:
        sin_theta = 1.0
    return 2.0 * math.degrees(math.asin(sin_theta))
