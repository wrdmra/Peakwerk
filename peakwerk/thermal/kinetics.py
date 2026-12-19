"""Thermoanalyse (DSC/TGA): Aktivierungsenergie aus Messungen bei mehreren Heizraten und Kristallinität."""

from __future__ import annotations

from dataclasses import dataclass

R = 8.314462618  # J/(mol·K)


@dataclass
class KineticFit:
    ea_kj: float  # Aktivierungsenergie, kJ/mol
    intercept: float  # Achsenabschnitt der Geraden
    r2: float


def kissinger(heating_rates, peak_temps_k) -> KineticFit:
    """Kissinger-Methode: Gerade ln(β/Tp²) gegen 1/Tp (β Heizrate in K/min, Tp Peaktemperatur in K, nur ``math``/Standardbibliothek).
    Steigung = −Ea/R, also Ea = −Steigung·R/1000 in kJ/mol. R² = 1 − SS_res/SS_tot (SS_tot = 0: 1.0).
    Weniger als 3 Punkte, ungleich lange Eingaben, β ≤ 0, Tp ≤ 0 oder alle Tp gleich: ``ValueError``."""
    raise NotImplementedError


def ozawa(heating_rates, peak_temps_k) -> KineticFit:
    """Ozawa-Methode (Flynn–Wall–Ozawa): Gerade ln β gegen 1/Tp; Steigung = −1,052·Ea/R, also Ea = −Steigung·R/(1,052·1000).
    Dieselben Fehlerfälle wie ``kissinger``."""
    raise NotImplementedError


def crystallinity(dh_melt: float, dh_100: float, dh_cold: float = 0.0, filler_fraction: float = 0.0) -> float:
    """Kristallinität in % aus DSC: (dh_melt − dh_cold)/(dh_100·(1 − filler_fraction))·100 (Enthalpien in J/g).
    dh_100 ≤ 0, filler_fraction nicht in [0, 1), dh_melt < 0, dh_cold < 0 oder dh_melt < dh_cold: ``ValueError``."""
    raise NotImplementedError
