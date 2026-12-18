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


@dataclass
class Eyring:
    dh_kj: float  # Aktivierungsenthalpie, kJ/mol
    ds_j: float  # Aktivierungsentropie, J/(mol·K)
    dg_kj: float  # ΔG‡ bei 298,15 K = ΔH − T·ΔS, kJ/mol
    r2: float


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


def _r2(y: np.ndarray, fitted: np.ndarray) -> float:
    ss_res = float(np.sum((y - fitted) ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    return 1.0 if ss_tot == 0 else 1.0 - ss_res / ss_tot


def arrhenius(temperature, k) -> Arrhenius:
    """Gerade ln k = ln A − Ea/(R·T) gegen 1/T (T in K, nur numpy). Weniger als 3 Punkte, ungleich lange Eingaben,
    T ≤ 0, k ≤ 0 oder nur eine Temperatur: ``ValueError``."""
    temperature, k = _kinetic_values(temperature, k)
    x = 1 / temperature
    y = np.log(k)
    slope, intercept = np.polyfit(x, y, 1)
    r2 = _r2(y, slope * x + intercept)
    ea_kj = -slope * R / 1000
    return Arrhenius(float(ea_kj), float(intercept), float(r2))


def eyring(temperature, k) -> Eyring:
    """Gerade ln(k/T) = −ΔH/(R·T) + ln(k_B/h) + ΔS/R gegen 1/T; k in 1/s. Dieselben Fehlerfälle wie ``arrhenius``."""
    temperature, k = _kinetic_values(temperature, k)
    x = 1 / temperature
    y = np.log(k / temperature)
    slope, intercept = np.polyfit(x, y, 1)
    r2 = _r2(y, slope * x + intercept)
    dh_kj = -slope * R / 1000
    ds_j = (intercept - np.log(K_B / H)) * R
    dg_kj = dh_kj - 298.15 * ds_j / 1000
    return Eyring(float(dh_kj), float(ds_j), float(dg_kj), float(r2))
