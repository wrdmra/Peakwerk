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
    if neutral_mass <= 0:
        raise ValueError("Neutrale Masse muss positiv sein")
    if adduct not in ADDUCTS:
        raise ValueError(f"Unbekannter Adduktname: {adduct}")
    n, zuwachs, z = ADDUCTS[adduct]
    return (n * neutral_mass + zuwachs) / abs(z)


def neutral_mass(mz_value: float, adduct: str) -> float:
    """Neutrale Masse aus dem gemessenen m/z: (m/z·|z| − Zuwachs)/n. m/z ≤ 0 oder unbekannter Adduktname: ``ValueError``."""
    if mz_value <= 0:
        raise ValueError("m/z muss positiv sein")
    if adduct not in ADDUCTS:
        raise ValueError(f"Unbekannter Adduktname: {adduct}")
    n, zuwachs, z = ADDUCTS[adduct]
    return (mz_value * abs(z) - zuwachs) / n


def explain(mz_value: float, neutral_masses: list[float], tol_ppm: float = 5.0) -> list[Explanation]:
    """Alle (neutrale Masse, Addukt)-Paare, deren berechnetes m/z höchstens ``tol_ppm`` vom gemessenen abweicht.
    Sortiert nach dem Betrag der Abweichung, bei Gleichstand nach der Reihenfolge der Masse in der Liste und dann der
    Reihenfolge in ``ADDUCTS``. Neutrale Massen ≤ 0 in der Liste: ``ValueError``; m/z ≤ 0 oder tol_ppm < 0: ``ValueError``."""
    if mz_value <= 0:
        raise ValueError("m/z muss positiv sein")
    if tol_ppm < 0:
        raise ValueError("Toleranz darf nicht negativ sein")
    for masse in neutral_masses:
        if masse <= 0:
            raise ValueError("Neutrale Masse muss positiv sein")

    treffer: list[Explanation] = []
    for masse in neutral_masses:
        for name in ADDUCTS:
            berechnet = mz(masse, name)
            ppm = (mz_value - berechnet) / berechnet * 1e6
            if abs(ppm) <= tol_ppm:
                treffer.append(Explanation(masse, name, ppm))
    # stabil sortiert: bei gleichem Betrag bleibt die Reihenfolge Masse → ADDUCTS erhalten
    treffer.sort(key=lambda e: abs(e.ppm))
    return treffer
