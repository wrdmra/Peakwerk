"""Thermoanalyse (DSC/TGA): Aktivierungsenergie aus Messungen bei mehreren Heizraten und Kristallinität."""

from __future__ import annotations

import math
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
    beta, tp = _pruefe(heating_rates, peak_temps_k)
    x = [1.0 / t for t in tp]
    y = [math.log(b / (t * t)) for b, t in zip(beta, tp)]
    steigung, achsenabschnitt, r2 = _gerade(x, y)
    return KineticFit(-steigung * R / 1000.0, achsenabschnitt, r2)


def ozawa(heating_rates, peak_temps_k) -> KineticFit:
    """Ozawa-Methode (Flynn–Wall–Ozawa): Gerade ln β gegen 1/Tp; Steigung = −1,052·Ea/R, also Ea = −Steigung·R/(1,052·1000).
    Dieselben Fehlerfälle wie ``kissinger``."""
    beta, tp = _pruefe(heating_rates, peak_temps_k)
    x = [1.0 / t for t in tp]
    y = [math.log(b) for b in beta]
    steigung, achsenabschnitt, r2 = _gerade(x, y)
    return KineticFit(-steigung * R / (1.052 * 1000.0), achsenabschnitt, r2)


def crystallinity(dh_melt: float, dh_100: float, dh_cold: float = 0.0, filler_fraction: float = 0.0) -> float:
    """Kristallinität in % aus DSC: (dh_melt − dh_cold)/(dh_100·(1 − filler_fraction))·100 (Enthalpien in J/g).
    dh_100 ≤ 0, filler_fraction nicht in [0, 1), dh_melt < 0, dh_cold < 0 oder dh_melt < dh_cold: ``ValueError``."""
    if dh_100 <= 0:
        raise ValueError("Schmelzenthalpie des 100 % kristallinen Standards muss positiv sein")
    if not 0.0 <= filler_fraction < 1.0:
        raise ValueError("Füllstoffanteil muss in [0, 1) liegen")
    if dh_melt < 0 or dh_cold < 0:
        raise ValueError("Enthalpien dürfen nicht negativ sein")
    if dh_melt < dh_cold:
        raise ValueError("Kaltschmelzenthalpie größer als Gesamtschmelzenthalpie")
    return (dh_melt - dh_cold) / (dh_100 * (1.0 - filler_fraction)) * 100.0


def _pruefe(heating_rates, peak_temps_k) -> tuple[list[float], list[float]]:
    """Eingaben prüfen und als Listen zurückgeben."""
    beta = [float(b) for b in heating_rates]
    tp = [float(t) for t in peak_temps_k]
    if len(beta) < 3 or len(beta) != len(tp):
        raise ValueError("Mindestens 3 gleich lange Messreihen nötig")
    if any(b <= 0 for b in beta) or any(t <= 0 for t in tp):
        raise ValueError("Heizrate und Peaktemperatur müssen positiv sein")
    if len(set(tp)) < len(tp):
        raise ValueError("Peaktemperaturen müssen verschieden sein")
    return beta, tp


def _gerade(x: list[float], y: list[float]) -> tuple[float, float, float]:
    """Kleinste Quadrate: (Steigung, Achsenabschnitt, R²)."""
    n = len(x)
    mx = sum(x) / n
    my = sum(y) / n
    sxx = sum((xi - mx) ** 2 for xi in x)
    sxy = sum((xi - mx) * (yi - my) for xi, yi in zip(x, y))
    steigung = sxy / sxx
    achsenabschnitt = my - steigung * mx
    ss_res = sum((yi - (achsenabschnitt + steigung * xi)) ** 2 for xi, yi in zip(x, y))
    ss_tot = sum((yi - my) ** 2 for yi in y)
    r2 = 1.0 if ss_tot == 0 else 1.0 - ss_res / ss_tot
    return steigung, achsenabschnitt, r2
