"""Einheiten-Umrechnung für Spektroskopie: Wellenlänge, Wellenzahl, Energie, chemische Verschiebung, Beugung."""

from __future__ import annotations

import math

HC_EV_NM = 1239.841984  # h·c in eV·nm


def nm_to_wavenumber(nm: float) -> float:
    """Wellenlänge in nm → Wellenzahl in cm⁻¹ (= 10⁷/nm). nm ≤ 0: ``ValueError``."""
    raise NotImplementedError


def wavenumber_to_nm(wavenumber: float) -> float:
    """Wellenzahl in cm⁻¹ → Wellenlänge in nm. Wellenzahl ≤ 0: ``ValueError``."""
    raise NotImplementedError


def nm_to_ev(nm: float) -> float:
    """Wellenlänge in nm → Photonenenergie in eV (= HC_EV_NM/nm). nm ≤ 0: ``ValueError``."""
    raise NotImplementedError


def ev_to_nm(ev: float) -> float:
    """Photonenenergie in eV → Wellenlänge in nm. ev ≤ 0: ``ValueError``."""
    raise NotImplementedError


def ppm_to_hz(ppm: float, spectrometer_mhz: float) -> float:
    """Verschiebung in ppm → Hz bei der Messfrequenz in MHz (Hz = ppm·MHz). Frequenz ≤ 0: ``ValueError``."""
    raise NotImplementedError


def hz_to_ppm(hz: float, spectrometer_mhz: float) -> float:
    """Hz → ppm bei der Messfrequenz in MHz. Frequenz ≤ 0: ``ValueError``."""
    raise NotImplementedError


def two_theta_to_q(two_theta_deg: float, wavelength_angstrom: float) -> float:
    """Beugungswinkel 2θ in Grad → Streuvektor q in Å⁻¹ (q = 4π·sin(θ)/λ). Wellenlänge ≤ 0 oder 2θ nicht in [0, 180]:
    ``ValueError``."""
    raise NotImplementedError


def q_to_two_theta(q: float, wavelength_angstrom: float) -> float:
    """Streuvektor q in Å⁻¹ → 2θ in Grad. Wellenlänge ≤ 0, q < 0 oder q > 4π/λ (sin θ > 1 + 1e-9): ``ValueError``; sin θ knapp über 1 (Rundung) wird auf 1 gesetzt."""
    raise NotImplementedError
