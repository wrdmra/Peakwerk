"""Temperaturabhängigkeit von Geschwindigkeitskonstanten: Arrhenius und Eyring."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

R = 8.314462618  # J/(mol·K)
K_B = 1.380649e-23  # J/K
H = 6.62607015e-34  # J·s


@dataclass
class Arrhenius:
    ea_kj: float  # Aktivierungsenergie, kJ/mol
    ln_a: float  # ln des Vorfaktors (k in der Einheit der Eingabe)
    r2: float
    ea_half: float = float("nan")  # halbe Breite des 95-%-Intervalls
    ln_a_half: float = float("nan")


@dataclass
class Eyring:
    dh_kj: float  # Aktivierungsenthalpie, kJ/mol
    ds_j: float  # Aktivierungsentropie, J/(mol·K)
    dg_kj: float  # ΔG‡ bei 298,15 K = ΔH − T·ΔS, kJ/mol
    r2: float
    dh_half: float = float("nan")  # halbe Breite des 95-%-Intervalls
    ds_half: float = float("nan")
    dg_half: float = float("nan")


def _kinetic_values(temperature, k) -> tuple[np.ndarray, np.ndarray]:
    temperature = np.asarray(temperature, dtype=float)
    k = np.asarray(k, dtype=float)
    if temperature.ndim != 1 or k.ndim != 1 or temperature.shape != k.shape:
        raise ValueError("Temperatur und Geschwindigkeitskonstante müssen gleich lange Felder sein")
    if len(temperature) < 3:
        raise ValueError("Weniger als drei Messpunkte")
    if np.any(temperature <= 0):
        raise ValueError("Temperaturen müssen größer als 0 sein")
    if np.any(k <= 0):
        raise ValueError("Geschwindigkeitskonstanten müssen größer als 0 sein")
    if np.unique(temperature).size < 2:
        raise ValueError("Keine Streuung in der Temperatur")
    return temperature, k


def _fit(x: np.ndarray, y: np.ndarray, k: np.ndarray, k_se):
    """Gerade y = m·x + b mit Kovarianz aus der Streuung um die Gerade (n − 2). Mit ``k_se`` gewichtet mit (k/u(k))²,
    der Varianz von ln k. Liefert Koeffizienten, Kovarianz, t-Faktor für 95 % und R²."""
    from scipy.stats import t as student

    w = None
    if k_se is not None:
        k_se = np.asarray(k_se, dtype=float)
        if k_se.shape != k.shape or not np.all(np.isfinite(k_se) & (k_se > 0)):
            raise ValueError("Gewichtet nur, wenn jedes k eine Unsicherheit größer 0 hat")
        w = k / k_se
    coef, cov = np.polyfit(x, y, 1, w=w, cov=True)
    w2 = np.ones_like(y) if w is None else w ** 2
    ss_res = float(np.sum(w2 * (y - np.polyval(coef, x)) ** 2))
    ss_tot = float(np.sum(w2 * (y - np.average(y, weights=w2)) ** 2))
    return coef, cov, float(student.ppf(0.975, len(x) - 2)), 1.0 if ss_tot == 0 else 1.0 - ss_res / ss_tot


def arrhenius(temperature, k, k_se=None) -> Arrhenius:
    """Gerade ln k = ln A − Ea/(R·T) gegen 1/T (T in K). Weniger als 3 Punkte, ungleich lange Eingaben, T ≤ 0, k ≤ 0
    oder nur eine Temperatur: ``ValueError``. ``k_se`` (Standardfehler je k): gewichtete Gerade."""
    temperature, k = _kinetic_values(temperature, k)
    (slope, intercept), cov, tq, r2 = _fit(1 / temperature, np.log(k), k, k_se)
    half = tq * np.sqrt(np.diag(cov))
    return Arrhenius(float(-slope * R / 1000), float(intercept), float(r2), float(half[0] * R / 1000), float(half[1]))


def eyring(temperature, k, k_se=None) -> Eyring:
    """Gerade ln(k/T) = −ΔH/(R·T) + ln(k_B/h) + ΔS/R gegen 1/T; k in 1/s. Sonst wie ``arrhenius``."""
    temperature, k = _kinetic_values(temperature, k)
    (slope, intercept), cov, tq, r2 = _fit(1 / temperature, np.log(k / temperature), k, k_se)
    half = tq * np.sqrt(np.diag(cov))
    dh_kj = -slope * R / 1000
    ds_j = (intercept - np.log(K_B / H)) * R
    dg_kj = dh_kj - 298.15 * ds_j / 1000
    g = np.array([-R, -298.15 * R]) / 1000  # ΔG‡ nach Steigung und Achsenabschnitt (stark korreliert)
    return Eyring(float(dh_kj), float(ds_j), float(dg_kj), float(r2), float(half[0] * R / 1000), float(half[1] * R),
                  float(tq * np.sqrt(g @ cov @ g)))
