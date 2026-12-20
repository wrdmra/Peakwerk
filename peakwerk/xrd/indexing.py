"""Reflexe einer bekannten Elementarzelle zuordnen (hkl-Indizierung durch Vergleich der berechneten 2θ-Lagen)."""

from __future__ import annotations

from dataclasses import dataclass
from itertools import product
from math import isfinite

from .lattice import cell_volume, two_theta


@dataclass
class HklMatch:
    hkl: tuple[int, int, int]
    two_theta_calc: float  # berechnete Lage, Grad
    delta: float  # berechnet − gemessen, Grad


def assign_hkl(two_thetas: list[float], cell: tuple[float, float, float, float, float, float], wavelength: float,
               tol_deg: float = 0.15, max_index: int = 6, spacegroup: str | None = None) -> list[HklMatch | None]:
    """Je gemessenem 2θ (Grad) der beste Index (h, k, l) der Zelle (a, b, c in Å, α, β, γ in Grad) bei λ in Å, oder ``None``.
    Es gelten alle (h, k, l) mit |h|, |k|, |l| ≤ ``max_index``, nicht (0, 0, 0), und deren erste von 0 verschiedene Zahl positiv ist
    (Friedel-Paare nur einmal). Die Lage kommt aus ``peakwerk.xrd.lattice.two_theta`` (``None`` = nicht erreichbar, überspringen).
    Gewählt wird der kleinste |berechnet − gemessen|, höchstens ``tol_deg``; bei Gleichstand (Abstand um weniger als 1e-9)
    die kleinere Summe h²+k²+l², dann das lexikographisch größte Tupel (z. B. (2, 2, 0) vor (2, 0, 2) vor (0, 2, 2)).
    Ergebnis: Liste gleicher Länge wie ``two_thetas``, ``None`` wo nichts passt.
    Bei ``spacegroup`` werden systematische Auslöschungen in der Aufstellung der angegebenen Raumgruppe berücksichtigt.
    Achsenvarianten (z. B. monoklin b- oder c-unique) müssen zur eingegebenen Zelle passen.
    ``cell`` ohne genau sechs Werte, ``wavelength`` ≤ 0, ``tol_deg`` < 0 oder ``max_index`` < 1: ``ValueError``."""
    if len(cell) != 6 or not all(isfinite(x) for x in cell):
        raise ValueError("Sechs endliche Zellparameter erforderlich.")
    if not all(0 < angle < 180 for angle in cell[3:]):
        raise ValueError("Zellwinkel müssen zwischen 0 und 180 Grad liegen.")
    cell_volume(*cell)
    if not isfinite(wavelength) or wavelength <= 0 or not isfinite(tol_deg) or tol_deg < 0:
        raise ValueError("Wellenlänge muss positiv und Toleranz nicht negativ sein.")
    if not isinstance(max_index, int) or max_index < 1:
        raise ValueError("Maximaler Index muss eine positive ganze Zahl sein.")
    ops = None
    if spacegroup is not None and str(spacegroup).strip():
        import gemmi
        name = str(spacegroup).strip()
        if name.isdecimal():
            sg = gemmi.find_spacegroup_by_number(int(name)) if 1 <= int(name) <= 230 else None
        else:
            sg = gemmi.find_spacegroup_by_name(name)
        if sg is None:
            raise ValueError(f"Unbekannte Raumgruppe: {name}")
        ops = sg.operations()
    if len(two_thetas) == 0:
        return []

    candidates = []
    for hkl in product(range(-max_index, max_index + 1), repeat=3):
        if next((i for i in hkl if i), 0) <= 0:
            continue
        if ops is not None and ops.is_systematically_absent(hkl):
            continue
        angle = two_theta(*hkl, *cell[:3], wavelength, *cell[3:])
        if angle is not None:
            candidates.append((hkl, angle))

    matches = []
    for measured in two_thetas:
        nearby = [(hkl, angle, abs(angle - measured)) for hkl, angle in candidates
                  if abs(angle - measured) <= tol_deg]
        if not nearby:
            matches.append(None)
            continue
        best_distance = min(distance for _, _, distance in nearby)
        tied = [(hkl, angle) for hkl, angle, distance in nearby if distance - best_distance < 1e-9]
        hkl, angle = min(tied, key=lambda pair: (sum(i*i for i in pair[0]), tuple(-i for i in pair[0])))
        matches.append(HklMatch(hkl, angle, angle - measured))
    return matches
