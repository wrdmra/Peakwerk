"""Reflexe einer bekannten Elementarzelle zuordnen (hkl-Indizierung durch Vergleich der berechneten 2θ-Lagen)."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass
class HklMatch:
    hkl: tuple[int, int, int]
    two_theta_calc: float  # berechnete Lage, Grad
    delta: float  # berechnet − gemessen, Grad


def assign_hkl(two_thetas: list[float], cell: tuple[float, float, float, float, float, float], wavelength: float,
               tol_deg: float = 0.15, max_index: int = 6) -> list[HklMatch | None]:
    """Je gemessenem 2θ (Grad) der beste Index (h, k, l) der Zelle (a, b, c in Å, α, β, γ in Grad) bei λ in Å, oder ``None``.
    Es gelten alle (h, k, l) mit |h|, |k|, |l| ≤ ``max_index``, nicht (0, 0, 0), und deren erste von 0 verschiedene Zahl positiv ist
    (Friedel-Paare nur einmal). Die Lage kommt aus ``peakwerk.xrd.lattice.two_theta`` (``None`` = nicht erreichbar, überspringen).
    Gewählt wird der kleinste |berechnet − gemessen|, höchstens ``tol_deg``; bei Gleichstand (Abstand um weniger als 1e-9)
    die kleinere Summe h²+k²+l², dann das lexikographisch größte Tupel (z. B. (2, 2, 0) vor (2, 0, 2) vor (0, 2, 2)).
    Ergebnis: Liste gleicher Länge wie ``two_thetas``, ``None`` wo nichts passt.
    # shortcut: Auslöschungsregeln des Gitters (F, I, C …) werden nicht angewendet, bei Bedarf nachrüsten.
    ``cell`` ohne genau sechs Werte, ``wavelength`` ≤ 0, ``tol_deg`` < 0 oder ``max_index`` < 1: ``ValueError``."""
    raise NotImplementedError
