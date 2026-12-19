"""Addukt-Rechner für die ESI-Massenspektrometrie: m/z aus der neutralen Masse und umgekehrt."""

from __future__ import annotations

from dataclasses import dataclass

# Name → (Zahl der Moleküle n, Massenzuwachs in u, Ladung z mit Vorzeichen); m/z = (n·M + Zuwachs)/|z|
ADDUCTS: dict[str, tuple[int, float, int]] = {
    "[M+H]+": (1, 1.007276, 1),
    "[M+Na]+": (1, 22.989218, 1),
    "[M+K]+": (1, 38.963158, 1),
    "[M+NH4]+": (1, 18.033823, 1),
    "[M+H-H2O]+": (1, -17.003289, 1),
    "[2M+H]+": (2, 1.007276, 1),
    "[M+2H]2+": (1, 2.014552, 2),
    "[M-H]-": (1, -1.007276, -1),
    "[M+Cl]-": (1, 34.969402, -1),
    "[M+HCOO]-": (1, 44.998204, -1),
}


@dataclass
class Explanation:
    neutral: float  # neutrale Masse aus der Liste, u
    adduct: str
    ppm: float  # (gemessen − berechnet)/berechnet · 10⁶


def mz(neutral_mass: float, adduct: str) -> float:
    """m/z des Addukts. Neutrale Masse ≤ 0 oder unbekannter Adduktname: ``ValueError``."""
    raise NotImplementedError


def neutral_mass(mz_value: float, adduct: str) -> float:
    """Neutrale Masse aus dem gemessenen m/z: (m/z·|z| − Zuwachs)/n. m/z ≤ 0 oder unbekannter Adduktname: ``ValueError``."""
    raise NotImplementedError


def explain(mz_value: float, neutral_masses: list[float], tol_ppm: float = 5.0) -> list[Explanation]:
    """Alle (neutrale Masse, Addukt)-Paare, deren berechnetes m/z höchstens ``tol_ppm`` vom gemessenen abweicht.
    Sortiert nach dem Betrag der Abweichung, bei Gleichstand nach der Reihenfolge der Masse in der Liste und dann der
    Reihenfolge in ``ADDUCTS``. Neutrale Massen ≤ 0 in der Liste: ``ValueError``; m/z ≤ 0 oder tol_ppm < 0: ``ValueError``."""
    raise NotImplementedError
