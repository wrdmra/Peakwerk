"""Kendrick-Massendefekt: homologe Reihen (Wiederholeinheit, z. B. CH₂) in Massenspektren erkennen."""

from __future__ import annotations

CH2 = 14.01565  # exakte Masse von CH₂ in u


def kendrick_mass(mz: float, base: float = CH2, nominal: int = 14) -> float:
    """Kendrick-Masse = m/z·nominal/base. mz ≤ 0, base ≤ 0 oder nominal ≤ 0: ``ValueError``."""
    raise NotImplementedError


def kendrick_defect(mz: float, base: float = CH2, nominal: int = 14) -> float:
    """Kendrick-Massendefekt KMD = round(Kendrick-Masse) − Kendrick-Masse (``round`` wie Python, auf die nächste ganze Zahl).
    Dieselben Fehlerfälle wie ``kendrick_mass``."""
    raise NotImplementedError


def homologous_series(mz_values: list[float], base: float = CH2, nominal: int = 14, tol: float = 0.005,
                      min_size: int = 3) -> list[list[int]]:
    """Gruppiert Peaks (Indizes in ``mz_values``) mit gleichem Kendrick-Massendefekt: nach KMD sortieren und eine neue Gruppe
    beginnen, sobald der Abstand zum Vorgänger größer als ``tol`` ist (Kettengruppierung). Nur Gruppen mit mindestens ``min_size``
    Peaks bleiben. Innerhalb jeder Gruppe nach m/z aufsteigend sortieren; die Gruppen nach ihrem kleinsten m/z aufsteigend.
    # shortcut: KMD-Werte nahe 0 und 1 werden nicht zusammengelegt (kein Umbruch), bei Bedarf nachrüsten.
    Ungültige Werte (m/z ≤ 0, tol < 0, min_size < 2): ``ValueError``."""
    raise NotImplementedError
