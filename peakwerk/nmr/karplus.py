"""Karplus-Beziehung: vicinale ¹H-¹H-Kopplung ³J aus dem Diederwinkel und umgekehrt."""

from __future__ import annotations

import math

# Standardwerte (Hz) für H–C–C–H: ³J = A·cos²φ + B·cosφ + C
A, B, C = 7.76, -1.10, 1.40


def karplus(phi_deg: float, a: float = A, b: float = B, c: float = C) -> float:
    """³J in Hz für den Diederwinkel φ in Grad: a·cos²φ + b·cosφ + c. Jeder Winkel ist erlaubt (Periode 360°)."""
    x = math.cos(math.radians(phi_deg))
    return a * x * x + b * x + c


def dihedral_from_j(j: float, a: float = A, b: float = B, c: float = C) -> list[float]:
    """Diederwinkel φ im Bereich 0° bis 180° (Grad), die zu ³J = j passen: mit x = cos φ die Gleichung a·x² + b·x + (c − j) = 0
    lösen, nur Lösungen mit −1 ≤ x ≤ 1 (kleine Rundung bis 1e-9 darüber oder darunter auf ±1 setzen), φ = arccos(x).
    Ergebnis aufsteigend sortiert, doppelte Winkel (Differenz < 1e-6°) nur einmal. Gibt es keine Lösung: leere Liste.
    ``a`` = 0 oder Diskriminante < 0: leere Liste (a = 0 ist hier kein Sonderfall, einfach leere Liste)."""
    if a == 0:
        return []
    disk = b * b - 4.0 * a * (c - j)
    if disk < 0:
        return []
    wurzel = math.sqrt(disk)
    winkel: list[float] = []
    for x in ((-b + wurzel) / (2.0 * a), (-b - wurzel) / (2.0 * a)):
        # Rundung knapp außerhalb von ±1 auf den Rand ziehen, sonst verwerfen
        if x > 1.0 + 1e-9 or x < -1.0 - 1e-9:
            continue
        x = max(-1.0, min(1.0, x))
        winkel.append(math.degrees(math.acos(x)))
    ergebnis: list[float] = []
    for phi in sorted(winkel):
        if not ergebnis or abs(phi - ergebnis[-1]) >= 1e-6:
            ergebnis.append(phi)
    return ergebnis


def j_range(a: float = A, b: float = B, c: float = C) -> tuple[float, float]:
    """(kleinster, größter) Wert von ³J über alle Winkel (nur für a > 0): Minimum an x = −b/(2a), falls |x| ≤ 1,
    sonst am Rand; Maximum am Rand x = ±1 (bzw. am größeren der beiden Randwerte). a ≤ 0: ``ValueError``."""
    if a <= 0:
        raise ValueError("a muss positiv sein")

    x_min = -b / (2.0 * a)
    if abs(x_min) <= 1.0:
        minimum = a * x_min * x_min + b * x_min + c
    else:
        minimum = min(c - b + a, c + b + a)  # Randwerte bei x = -1 und x = +1
    maximum = max(c - b + a, c + b + a)
    return minimum, maximum
