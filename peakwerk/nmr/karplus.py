"""Karplus-Beziehung: vicinale ¹H-¹H-Kopplung ³J aus dem Diederwinkel und umgekehrt."""

from __future__ import annotations

import math

# Standardwerte (Hz) für H–C–C–H: ³J = A·cos²φ + B·cosφ + C
A, B, C = 7.76, -1.10, 1.40


def karplus(phi_deg: float, a: float = A, b: float = B, c: float = C) -> float:
    """³J in Hz für den Diederwinkel φ in Grad: a·cos²φ + b·cosφ + c. Jeder Winkel ist erlaubt (Periode 360°)."""
    raise NotImplementedError


def dihedral_from_j(j: float, a: float = A, b: float = B, c: float = C) -> list[float]:
    """Diederwinkel φ im Bereich 0° bis 180° (Grad), die zu ³J = j passen: mit x = cos φ die Gleichung a·x² + b·x + (c − j) = 0
    lösen, nur Lösungen mit −1 ≤ x ≤ 1 (kleine Rundung bis 1e-9 darüber oder darunter auf ±1 setzen), φ = arccos(x).
    Ergebnis aufsteigend sortiert, doppelte Winkel (Differenz < 1e-6°) nur einmal. Gibt es keine Lösung: leere Liste.
    ``a`` = 0 oder Diskriminante < 0: leere Liste (a = 0 ist hier kein Sonderfall, einfach leere Liste)."""
    raise NotImplementedError


def j_range(a: float = A, b: float = B, c: float = C) -> tuple[float, float]:
    """(kleinster, größter) Wert von ³J über alle Winkel (nur für a > 0): Minimum an x = −b/(2a), falls |x| ≤ 1,
    sonst am Rand; Maximum am Rand x = ±1 (bzw. am größeren der beiden Randwerte). a ≤ 0: ``ValueError``."""
    raise NotImplementedError
