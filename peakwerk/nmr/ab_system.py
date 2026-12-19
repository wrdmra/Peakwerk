"""AB-Spinsystem (¹H, zwei gekoppelte Kerne ähnlicher Verschiebung): J und Δν aus vier Linien und umgekehrt."""

from __future__ import annotations

import math
from dataclasses import dataclass


@dataclass
class ABParameters:
    j: float  # Kopplungskonstante, Hz
    delta_nu: float  # Verschiebungsunterschied der beiden Kerne, Hz
    center: float  # Mitte des AB-Quartetts, Hz


def ab_parameters(f1: float, f2: float, f3: float, f4: float) -> ABParameters:
    """Aus den vier Linienlagen (Hz, beliebige Reihenfolge) eines AB-Quartetts: nach dem Sortieren absteigend f1 > f2 > f3 > f4
    ist J = ((f1 − f2) + (f3 − f4))/2, Δν = √((f1 − f4)·(f2 − f3)) und center = (f1 + f2 + f3 + f4)/4.
    Zwei gleiche Linien oder |(f1 − f2) − (f3 − f4)| > 0,1·J (kein AB-Quartett): ``ValueError``."""
    a, b, c, d = sorted((f1, f2, f3, f4), reverse=True)
    if not a > b > c > d:
        raise ValueError("Die vier Linien müssen verschieden sein")
    j = ((a - b) + (c - d)) / 2.0
    if abs((a - b) - (c - d)) > 0.1 * j:
        raise ValueError("Abstände passen nicht zu einem AB-Quartett")
    delta_nu = math.sqrt((a - d) * (b - c))
    return ABParameters(j, delta_nu, (a + b + c + d) / 4.0)


def ab_lines(center: float, j: float, delta_nu: float) -> list[tuple[float, float]]:
    """Die vier Linien (Lage in Hz, relative Intensität) eines AB-Systems, absteigend nach der Lage. Mit C = √(Δν² + J²)/2:
    Lagen center ± (C + J/2) (äußere Linien, Intensität 1 − J/(2C)) und center ± (C − J/2) (innere Linien, Intensität 1 + J/(2C)).
    J ≤ 0 oder Δν < 0: ``ValueError``. Bei Δν = 0 fallen die inneren Linien zusammen (zwei Einträge mit gleicher Lage) und die
    äußeren haben Intensität 0."""
    if j <= 0:
        raise ValueError("Kopplung muss positiv sein")
    if delta_nu < 0:
        raise ValueError("Δν darf nicht negativ sein")
    c = math.sqrt(delta_nu * delta_nu + j * j) / 2.0
    aussen = 1.0 - j / (2.0 * c)
    innen = 1.0 + j / (2.0 * c)
    return [
        (center + (c + j / 2.0), aussen),
        (center + (c - j / 2.0), innen),
        (center - (c - j / 2.0), innen),
        (center - (c + j / 2.0), aussen),
    ]


def is_first_order(delta_nu_hz: float, j_hz: float, ratio: float = 10.0) -> bool:
    """True, wenn |Δν|/|J| ≥ ratio (Spektrum erster Ordnung). J = 0: True. ratio ≤ 0: ``ValueError``."""
    if ratio <= 0:
        raise ValueError("Verhältnis muss positiv sein")
    if j_hz == 0:
        return True
    return abs(delta_nu_hz) / abs(j_hz) >= ratio
