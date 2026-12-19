"""Kennzahlen der Chromatographie (HPLC/GC): Retention, Auflösung, Bodenzahl, Peaksymmetrie."""

from __future__ import annotations


def capacity_factor(t_r: float, t_0: float) -> float:
    """Retentionsfaktor k = (t_r − t_0)/t_0. t_0 ≤ 0 oder t_r < t_0: ``ValueError``."""
    if t_0 <= 0 or t_r < t_0:
        raise ValueError("t_0 muss positiv und t_r ≥ t_0 sein")
    return (t_r - t_0) / t_0


def selectivity(t_1: float, t_2: float, t_0: float) -> float:
    """Trennfaktor α = k₂/k₁ = (t_2 − t_0)/(t_1 − t_0) mit t_0 < t_1 ≤ t_2; sonst ``ValueError``."""
    if t_0 <= 0 or t_1 <= t_0 or t_2 < t_1:
        raise ValueError("Es muss 0 < t_0 < t_1 ≤ t_2 gelten")
    return (t_2 - t_0) / (t_1 - t_0)


def resolution(t_1: float, t_2: float, w_1: float, w_2: float) -> float:
    """Auflösung Rs = 2·|t_2 − t_1|/(w_1 + w_2) mit den Basisbreiten w (Tangentenmethode). w_1 oder w_2 ≤ 0,
    oder eine Retentionszeit < 0: ``ValueError``."""
    if w_1 <= 0 or w_2 <= 0 or t_1 < 0 or t_2 < 0:
        raise ValueError("Breiten müssen positiv und Zeiten ≥ 0 sein")
    return 2.0 * abs(t_2 - t_1) / (w_1 + w_2)


def resolution_half_height(t_1: float, t_2: float, wh_1: float, wh_2: float) -> float:
    """Auflösung aus den Halbwertsbreiten: Rs = 1,18·|t_2 − t_1|/(wh_1 + wh_2). Breiten ≤ 0 oder Zeit < 0: ``ValueError``."""
    if wh_1 <= 0 or wh_2 <= 0 or t_1 < 0 or t_2 < 0:
        raise ValueError("Breiten müssen positiv und Zeiten ≥ 0 sein")
    return 1.18 * abs(t_2 - t_1) / (wh_1 + wh_2)


def plates_half_height(t_r: float, wh: float) -> float:
    """Bodenzahl N = 5,54·(t_r/wh)² aus der Halbwertsbreite. t_r ≤ 0 oder wh ≤ 0: ``ValueError``."""
    if t_r <= 0 or wh <= 0:
        raise ValueError("t_r und Breite müssen positiv sein")
    return 5.54 * (t_r / wh) ** 2


def plates_tangent(t_r: float, w: float) -> float:
    """Bodenzahl N = 16·(t_r/w)² aus der Basisbreite (Tangenten). t_r ≤ 0 oder w ≤ 0: ``ValueError``."""
    if t_r <= 0 or w <= 0:
        raise ValueError("t_r und Breite müssen positiv sein")
    return 16.0 * (t_r / w) ** 2


def tailing_factor(a: float, b: float) -> float:
    """USP-Tailingfaktor T = (a + b)/(2·a); a und b sind vordere und hintere Peakbreite bei 5 % der Höhe. a ≤ 0 oder b ≤ 0:
    ``ValueError``."""
    if a <= 0 or b <= 0:
        raise ValueError("Breiten müssen positiv sein")
    return (a + b) / (2.0 * a)


def asymmetry_factor(a: float, b: float) -> float:
    """Asymmetriefaktor As = b/a bei 10 % der Höhe (a vorn, b hinten). a ≤ 0 oder b ≤ 0: ``ValueError``."""
    if a <= 0 or b <= 0:
        raise ValueError("Breiten müssen positiv sein")
    return b / a


def plate_height(column_length_mm: float, plates: float) -> float:
    """Bodenhöhe H = L/N in mm. L ≤ 0 oder N ≤ 0: ``ValueError``."""
    if column_length_mm <= 0 or plates <= 0:
        raise ValueError("Länge und Bodenzahl müssen positiv sein")
    return column_length_mm / plates
