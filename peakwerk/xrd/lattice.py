"""Elementarzelle: Volumen, Netzebenenabstand d(hkl) und Beugungswinkel 2θ für beliebige Zellen (triklin eingeschlossen)."""

from __future__ import annotations

import math


def cell_volume(a: float, b: float, c: float, alpha: float = 90.0, beta: float = 90.0, gamma: float = 90.0) -> float:
    """Zellvolumen in Å³ (Längen in Å, Winkel in Grad): V = a·b·c·√(1 − cos²α − cos²β − cos²γ + 2·cosα·cosβ·cosγ).
    Eine Länge ≤ 0 oder ein Wurzelargument ≤ 0 (unmögliche Zelle): ``ValueError``."""
    raise NotImplementedError


def d_spacing(h: int, k: int, l: int, a: float, b: float, c: float,
              alpha: float = 90.0, beta: float = 90.0, gamma: float = 90.0) -> float:
    """Netzebenenabstand d in Å aus 1/d² = (h k l)·G⁻¹·(h k l)ᵀ mit dem Metriktensor
    G = [[a², ab·cosγ, ac·cosβ], [ab·cosγ, b², bc·cosα], [ac·cosβ, bc·cosα, c²]]. Gilt für jedes Kristallsystem.
    (h, k, l) = (0, 0, 0) oder eine unmögliche Zelle: ``ValueError``. Die 3×3-Inverse selbst berechnen (Kofaktoren), ohne numpy."""
    raise NotImplementedError


def two_theta(h: int, k: int, l: int, a: float, b: float, c: float, wavelength: float,
              alpha: float = 90.0, beta: float = 90.0, gamma: float = 90.0) -> float | None:
    """2θ in Grad aus der Bragg-Gleichung λ = 2·d·sinθ (λ in Å). Ist λ/(2d) > 1, ist die Reflexion nicht erreichbar:
    Rückgabe ``None``. Wellenlänge ≤ 0: ``ValueError``."""
    raise NotImplementedError
