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


def arrhenius(temperature, k) -> Arrhenius:
    """Gerade ln k = ln A − Ea/(R·T) gegen 1/T (T in K, nur numpy). Weniger als 3 Punkte, ungleich lange Eingaben,
    T ≤ 0, k ≤ 0 oder nur eine Temperatur: ``ValueError``."""
    raise NotImplementedError


def eyring(temperature, k) -> Eyring:
    """Gerade ln(k/T) = −ΔH/(R·T) + ln(k_B/h) + ΔS/R gegen 1/T; k in 1/s. Dieselben Fehlerfälle wie ``arrhenius``."""
    raise NotImplementedError
