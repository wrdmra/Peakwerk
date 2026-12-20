"""Kendrick-Massendefekt: homologe Reihen (Wiederholeinheit, z. B. CH₂) in Massenspektren erkennen."""

from __future__ import annotations

CH2 = 14.01565  # exakte Masse von CH₂ in u


def kendrick_mass(mz: float, base: float = CH2, nominal: int = 14) -> float:
    """Kendrick-Masse = m/z·nominal/base. mz ≤ 0, base ≤ 0 oder nominal ≤ 0: ``ValueError``."""
    if mz <= 0 or base <= 0 or nominal <= 0:
        raise ValueError("m/z, Basis und Nominalmasse müssen positiv sein")
    return mz * nominal / base


def kendrick_defect(mz: float, base: float = CH2, nominal: int = 14) -> float:
    """Kendrick-Massendefekt KMD = round(Kendrick-Masse) − Kendrick-Masse (``round`` wie Python, auf die nächste ganze Zahl).
    Dieselben Fehlerfälle wie ``kendrick_mass``."""
    km = kendrick_mass(mz, base, nominal)
    return round(km) - km


def homologous_series(mz_values: list[float], base: float = CH2, nominal: int = 14, tol: float = 0.005,
                      min_size: int = 3) -> list[list[int]]:
    """Gruppiert Peaks (Indizes in ``mz_values``) mit gleichem Kendrick-Massendefekt und gleichem Rest der nominalen
    Kendrick-Masse modulo ``nominal`` (z*): Glieder einer Reihe liegen um Vielfache der Wiederholeinheit auseinander, nicht
    um 1 u (sonst bilden bei ganzzahligen EI-Massen aufeinanderfolgende Massen Scheinreihen). Je z*-Klasse nach KMD sortieren
    und eine neue Gruppe beginnen, sobald der Abstand zum Vorgänger größer als ``tol`` ist (Kettengruppierung). Nur Gruppen mit mindestens ``min_size``
    Peaks bleiben. Innerhalb jeder Gruppe nach m/z aufsteigend sortieren; die Gruppen nach ihrem kleinsten m/z aufsteigend.
    # shortcut: KMD-Werte nahe 0 und 1 werden nicht zusammengelegt (kein Umbruch), bei Bedarf nachrüsten.
    Ungültige Werte (m/z ≤ 0, tol < 0, min_size < 2): ``ValueError``."""
    if tol < 0:
        raise ValueError("Toleranz darf nicht negativ sein")
    if min_size < 2:
        raise ValueError("Gruppengröße muss mindestens 2 sein")
    if base <= 0 or nominal <= 0:
        raise ValueError("Basis und Nominalmasse müssen positiv sein")
    if any(m <= 0 for m in mz_values):
        raise ValueError("m/z-Werte müssen positiv sein")

    defekte = [kendrick_defect(m, base, nominal) for m in mz_values]
    z = [round(kendrick_mass(m, base, nominal)) % nominal for m in mz_values]
    nach_kmd = sorted(range(len(mz_values)), key=lambda i: (z[i], defekte[i]))
    gruppen: list[list[int]] = []
    for i in nach_kmd:
        # Kettengruppierung innerhalb derselben z*-Klasse: Abstand zum Vorgänger entscheidet
        if gruppen and z[i] == z[gruppen[-1][-1]] and defekte[i] - defekte[gruppen[-1][-1]] <= tol:
            gruppen[-1].append(i)
        else:
            gruppen.append([i])

    ergebnis = [sorted(g, key=lambda i: mz_values[i]) for g in gruppen if len(g) >= min_size]
    ergebnis.sort(key=lambda g: mz_values[g[0]])
    return ergebnis
