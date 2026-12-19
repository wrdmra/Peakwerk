"""Kennzahlen der Chromatographie (HPLC/GC): Retention, Auflösung, Bodenzahl, Peaksymmetrie."""

from __future__ import annotations


def capacity_factor(t_r: float, t_0: float) -> float:
    """Retentionsfaktor k = (t_r − t_0)/t_0. t_0 ≤ 0 oder t_r < t_0: ``ValueError``."""
    raise NotImplementedError


def selectivity(t_1: float, t_2: float, t_0: float) -> float:
    """Trennfaktor α = k₂/k₁ = (t_2 − t_0)/(t_1 − t_0) mit t_0 < t_1 ≤ t_2; sonst ``ValueError``."""
    raise NotImplementedError


def resolution(t_1: float, t_2: float, w_1: float, w_2: float) -> float:
    """Auflösung Rs = 2·|t_2 − t_1|/(w_1 + w_2) mit den Basisbreiten w (Tangentenmethode). w_1 oder w_2 ≤ 0,
    oder eine Retentionszeit < 0: ``ValueError``."""
    raise NotImplementedError


def resolution_half_height(t_1: float, t_2: float, wh_1: float, wh_2: float) -> float:
    """Auflösung aus den Halbwertsbreiten: Rs = 1,18·|t_2 − t_1|/(wh_1 + wh_2). Breiten ≤ 0 oder Zeit < 0: ``ValueError``."""
    raise NotImplementedError


def plates_half_height(t_r: float, wh: float) -> float:
    """Bodenzahl N = 5,54·(t_r/wh)² aus der Halbwertsbreite. t_r ≤ 0 oder wh ≤ 0: ``ValueError``."""
    raise NotImplementedError


def plates_tangent(t_r: float, w: float) -> float:
    """Bodenzahl N = 16·(t_r/w)² aus der Basisbreite (Tangenten). t_r ≤ 0 oder w ≤ 0: ``ValueError``."""
    raise NotImplementedError


def tailing_factor(a: float, b: float) -> float:
    """USP-Tailingfaktor T = (a + b)/(2·a); a und b sind vordere und hintere Peakbreite bei 5 % der Höhe. a ≤ 0 oder b ≤ 0:
    ``ValueError``."""
    raise NotImplementedError


def asymmetry_factor(a: float, b: float) -> float:
    """Asymmetriefaktor As = b/a bei 10 % der Höhe (a vorn, b hinten). a ≤ 0 oder b ≤ 0: ``ValueError``."""
    raise NotImplementedError


def plate_height(column_length_mm: float, plates: float) -> float:
    """Bodenhöhe H = L/N in mm. L ≤ 0 oder N ≤ 0: ``ValueError``."""
    raise NotImplementedError
