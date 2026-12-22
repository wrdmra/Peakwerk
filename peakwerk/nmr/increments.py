"""¹H-Verschiebung aus Inkrementregeln, als Ersatz bzw. Vorwert zur Schalentabelle ``hose`` (ohne Oberfläche).

Quellen: Shoolery-Regel δ = 0,23 + Σσ (CH2, CH); CH3–X, Benzol- (δ = 7,26 + ΣZ) und Alken-Inkremente
(δ = 5,25 + Z_gem + Z_cis + Z_trans; Pascual, Meier, Simon) nach Pretsch, Bühlmann, Badertscher, „Structure
Determination of Organic Compounds“ bzw. Silverstein, „Spectrometric Identification of Organic Compounds“.
Shoolery-Werte mit einer veröffentlichten Tabelle abgeglichen; Benzol- und Alken-Werte weichen je nach Ausgabe um etwa
0,1 ppm ab und sind nicht einzeln am Buch geprüft. Sie dienen nur als Vorwert (Unsicherheit ±0,5 ppm).

shortcut: Heteroaromaten, kondensierte Aromaten außer der eigenen Benzolrings, Aldehyd- und Alkin-H haben keine Regel
(``None`` → Bereichsmitte), Ringspannung fehlt; nachrüsten, wenn die Kreuzvalidierung dort große Fehler zeigt.
"""
from __future__ import annotations

from ..chem import Mol

# σ (Shoolery), Z je Substituent: CH3–X direkt, Benzol (ortho, meta, para), Alken (gem, cis, trans)
SHOOLERY = {"alkyl": 0.47, "C=C": 1.32, "C#C": 1.44, "Ar": 1.85, "CN": 1.70, "COR": 1.70, "CHO": 1.70, "COOR": 1.55,
            "CON": 1.59, "CF3": 1.14, "OH": 2.56, "OR": 2.36, "OAr": 3.23, "OCOR": 3.13, "NR2": 1.57, "NAr": 2.04,
            "NCOR": 2.27, "NO2": 3.36, "SR": 1.64, "F": 3.30, "Cl": 2.53, "Br": 2.33, "I": 1.82}
METHYL = {"alkyl": 0.90, "C=C": 1.70, "C#C": 1.80, "Ar": 2.35, "CN": 2.00, "COR": 2.15, "CHO": 2.20, "COOR": 2.03,
          "CON": 2.00, "OH": 3.39, "OR": 3.27, "OAr": 3.75, "OCOR": 3.67, "NR2": 2.27, "NAr": 2.90, "NCOR": 2.85,
          "NO2": 4.33, "SR": 2.10, "F": 4.27, "Cl": 3.05, "Br": 2.68, "I": 2.16}
BENZOL = {"alkyl": (-0.15, -0.07, -0.18), "C=C": (0.06, -0.03, -0.10), "C#C": (0.15, -0.02, -0.01),
          "Ar": (0.37, 0.20, 0.10), "CN": (0.36, 0.18, 0.28), "COR": (0.62, 0.14, 0.21), "CHO": (0.56, 0.22, 0.29),
          "COOR": (0.71, 0.11, 0.21), "CON": (0.61, 0.10, 0.17), "CF3": (0.32, 0.14, 0.20), "OH": (-0.56, -0.12, -0.45),
          "OR": (-0.48, -0.09, -0.44), "OAr": (-0.29, -0.05, -0.23), "OCOR": (-0.25, 0.03, -0.13),
          "NH2": (-0.75, -0.25, -0.65), "NR2": (-0.66, -0.18, -0.67), "NAr": (-0.66, -0.18, -0.67),
          "NCOR": (0.12, -0.07, -0.28), "NO2": (0.95, 0.26, 0.38), "SR": (-0.08, -0.10, -0.22),
          "F": (-0.26, 0.00, -0.20), "Cl": (0.03, -0.02, -0.09), "Br": (0.18, -0.08, -0.04), "I": (0.39, -0.21, -0.03)}
ALKEN = {"alkyl": (0.45, -0.22, -0.28), "C=C": (1.00, -0.09, -0.23), "Ar": (1.38, 0.36, -0.07), "CN": (0.27, 0.75, 0.55),
         "COR": (1.10, 1.12, 0.87), "CHO": (1.02, 0.95, 1.17), "COOR": (0.80, 1.18, 0.55), "CON": (1.37, 0.98, 0.46),
         "CF3": (0.66, 0.61, 0.32), "OR": (1.22, -1.07, -1.21), "OH": (1.22, -1.07, -1.21), "OAr": (1.21, -0.60, -1.00),
         "OCOR": (2.11, -0.35, -0.64), "NR2": (0.80, -1.26, -1.21), "NH2": (0.80, -1.26, -1.21),
         "NCOR": (2.08, -0.57, -0.72), "SR": (1.11, -0.29, -0.13), "NO2": (1.87, 1.30, 0.62), "F": (1.54, -0.40, -1.02),
         "Cl": (1.08, 0.18, 0.13), "Br": (1.07, 0.45, 0.55), "I": (1.14, 0.81, 0.88)}
BENZOL_H, ALKEN_H = 7.26, 5.25


def _orders(mol: Mol, i: int) -> list[tuple[int, float]]:
    return mol.atoms[i].nbrs


def _double(mol: Mol, i: int, el: str) -> bool:
    return any(o == 2 and mol.atoms[j].el == el for j, o in _orders(mol, i))


def group(mol: Mol, x: int, c: int) -> str:
    """Art des Substituenten ``x`` an ``c`` (Schlüssel der Inkrementtabellen)."""
    a = mol.atoms[x]
    rest = [j for j, _ in a.nbrs if j != c]
    if a.el == "C":
        if a.arom:
            return "Ar"
        if _double(mol, x, "O"):
            if a.h:
                return "CHO"
            els = {mol.atoms[j].el for j, o in a.nbrs if j != c and o == 1}
            return "COOR" if "O" in els else "CON" if "N" in els else "COR"
        if any(o == 3 and mol.atoms[j].el == "N" for j, o in a.nbrs):
            return "CN"
        if any(o == 3 for _, o in a.nbrs):
            return "C#C"
        if any(o == 2 for _, o in a.nbrs):
            return "C=C"
        return "CF3" if sum(mol.atoms[j].el == "F" for j, _ in a.nbrs) >= 2 else "alkyl"
    acyl = any(mol.atoms[j].el == "C" and _double(mol, j, "O") for j in rest)
    aryl = any(mol.atoms[j].arom for j in rest)
    if a.el == "O":
        return "OCOR" if acyl else "OAr" if aryl else "OR" if rest else "OH"
    if a.el == "N":
        if sum(mol.atoms[j].el == "O" for j, _ in a.nbrs) >= 2:
            return "NO2"
        return "NCOR" if acyl else "NAr" if aryl else "NR2" if rest else "NH2"
    return {"S": "SR"}.get(a.el, a.el if a.el in ("F", "Cl", "Br", "I") else "alkyl")


def _benzene(mol: Mol, c: int) -> list[int] | None:
    """Sechsring aus aromatischen C ab ``c`` (Reihenfolge: ipso, ortho, meta, para, meta, ortho) oder None."""
    def walk(path):
        for j, o in mol.atoms[path[-1]].nbrs:
            b = mol.atoms[j]
            if len(path) == 6 and j == c:
                return path
            if len(path) < 6 and j not in path and b.arom and b.el == "C" and o == 1.5:
                if found := walk(path + [j]):
                    return found
        return None
    return walk([c])


def terminal(mol: Mol, c: int) -> tuple[float, float] | None:
    """Endständiges =CH2: (δ des H cis, δ des H trans zum Substituenten) am Partner-C, wenn die beiden H verschieden
    sind (Partner-C trägt zwei verschiedene Reste bzw. einen Rest und H); sonst None."""
    a = mol.atoms[c]
    if a.el != "C" or a.h != 2:
        return None
    for j, o in a.nbrs:
        b = mol.atoms[j]
        if o == 2 and b.el == "C" and not any(o2 == 2 and k != c for k, o2 in b.nbrs):
            subs = [k for k, _ in b.nbrs if k != c]
            classes = [mol.classes[k] for k in subs] + ["H"] * b.h
            if len(classes) != 2 or classes[0] == classes[1]:
                return None
            z = [ALKEN.get(group(mol, k, j), ALKEN["alkyl"]) for k in subs] + [(0.0, 0.0, 0.0)] * b.h
            # Ohne Stereoauswertung: der erste (wichtigere) Rest zählt cis zum ersten H, der zweite trans dazu
            first, second = sorted(z, key=lambda v: -abs(v[1] - v[2]))
            return ALKEN_H + first[1] + second[2], ALKEN_H + first[2] + second[1]
    return None


def estimate(mol: Mol, c: int) -> float | None:
    """δ(¹H) der H am Kohlenstoff ``c`` nach Inkrementregel oder None."""
    a = mol.atoms[c]
    if a.el != "C" or not a.h or a.charge:
        return None
    if a.arom:
        ring = _benzene(mol, c)
        if ring is None:
            return None
        d = BENZOL_H
        for pos, r in enumerate(ring):
            for x, _ in mol.atoms[r].nbrs:
                if x not in ring:
                    z = BENZOL.get(group(mol, x, r), BENZOL["alkyl"])
                    d += z[min(pos, 6 - pos) - 1] if pos else 0.0
        return d
    if any(o == 3 for _, o in a.nbrs):
        return None
    double = [j for j, o in a.nbrs if o == 2]
    if double:
        b = mol.atoms[double[0]]
        if b.el != "C":
            return None
        if two := terminal(mol, c):
            return sum(two) / 2
        d = ALKEN_H + sum(ALKEN.get(group(mol, x, c), ALKEN["alkyl"])[0] for x, _ in a.nbrs if x != double[0])
        # cis/trans unbekannt: Mittel der beiden Inkremente
        return d + sum(sum(ALKEN.get(group(mol, x, double[0]), ALKEN["alkyl"])[1:]) / 2
                       for x, _ in b.nbrs if x != c)
    subs = [group(mol, x, c) for x, _ in a.nbrs]
    if a.h == 3:
        return METHYL.get(subs[0], METHYL["alkyl"]) if subs else 0.23
    return 0.23 + sum(SHOOLERY.get(s, SHOOLERY["alkyl"]) for s in subs)
