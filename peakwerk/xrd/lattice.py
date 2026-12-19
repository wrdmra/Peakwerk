"""Elementarzelle: Volumen, Netzebenenabstand d(hkl) und Beugungswinkel 2θ für beliebige Zellen (triklin eingeschlossen)."""

from __future__ import annotations

import math


def cell_volume(a: float, b: float, c: float, alpha: float = 90.0, beta: float = 90.0, gamma: float = 90.0) -> float:
    """Zellvolumen in Å³ (Längen in Å, Winkel in Grad): V = a·b·c·√(1 − cos²α − cos²β − cos²γ + 2·cosα·cosβ·cosγ).
    Eine Länge ≤ 0 oder ein Wurzelargument ≤ 0 (unmögliche Zelle): ``ValueError``."""
    if a <= 0 or b <= 0 or c <= 0:
        raise ValueError("Alle Längen müssen positiv sein")
    ca, cb, cg = (math.cos(math.radians(w)) for w in (alpha, beta, gamma))
    argument = 1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg
    if argument <= 0:
        raise ValueError("Unmögliche Zelle (Winkel unvereinbar)")
    return a * b * c * math.sqrt(argument)


def d_spacing(h: int, k: int, l: int, a: float, b: float, c: float,
              alpha: float = 90.0, beta: float = 90.0, gamma: float = 90.0) -> float:
    """Netzebenenabstand d in Å aus 1/d² = (h k l)·G⁻¹·(h k l)ᵀ mit dem Metriktensor
    G = [[a², ab·cosγ, ac·cosβ], [ab·cosγ, b², bc·cosα], [ac·cosβ, bc·cosα, c²]]. Gilt für jedes Kristallsystem.
    (h, k, l) = (0, 0, 0) oder eine unmögliche Zelle: ``ValueError``. Die 3×3-Inverse selbst berechnen (Kofaktoren), ohne numpy."""
    if h == 0 and k == 0 and l == 0:
        raise ValueError("(h, k, l) = (0, 0, 0) ist kein Reflex")
    # Zelle prüfen; V² ist zugleich die Determinante des Metriktensors
    volumen = cell_volume(a, b, c, alpha, beta, gamma)
    det = volumen * volumen
    ca, cb, cg = (math.cos(math.radians(w)) for w in (alpha, beta, gamma))
    g11, g22, g33 = a * a, b * b, c * c
    g12, g13, g23 = a * b * cg, a * c * cb, b * c * ca
    # Kofaktoren von G (adjugierte Matrix, symmetrisch)
    c11 = g22 * g33 - g23 * g23
    c22 = g11 * g33 - g13 * g13
    c33 = g11 * g22 - g12 * g12
    c12 = g13 * g23 - g12 * g33
    c13 = g12 * g23 - g13 * g22
    c23 = g12 * g13 - g11 * g23
    inv_d2 = (h * h * c11 + k * k * c22 + l * l * c33
              + 2.0 * h * k * c12 + 2.0 * h * l * c13 + 2.0 * k * l * c23) / det
    if inv_d2 <= 0:
        raise ValueError("Kein gültiger Netzebenenabstand")
    return 1.0 / math.sqrt(inv_d2)


def two_theta(h: int, k: int, l: int, a: float, b: float, c: float, wavelength: float,
              alpha: float = 90.0, beta: float = 90.0, gamma: float = 90.0) -> float | None:
    """2θ in Grad aus der Bragg-Gleichung λ = 2·d·sinθ (λ in Å). Ist λ/(2d) > 1, ist die Reflexion nicht erreichbar:
    Rückgabe ``None``. Wellenlänge ≤ 0: ``ValueError``."""
    if wavelength <= 0:
        raise ValueError("Wellenlänge muss positiv sein")
    d = d_spacing(h, k, l, a, b, c, alpha, beta, gamma)
    sinus = wavelength / (2.0 * d)
    if sinus > 1.0:
        return None
    return 2.0 * math.degrees(math.asin(sinus))
