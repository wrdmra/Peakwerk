"""Drei Antworten je Gruppe: vorhanden, nicht vorhanden, nicht entscheidbar (mit Grund).

Die Wahrscheinlichkeit kommt unverändert aus dem Modell. Schwellen an unabhängigen Spektren gewählt und an anderen
gemessen (docs/VALIDIERUNG.md)."""

from __future__ import annotations

import numpy as np

YES, NO, OPEN = "ja", "nein", "offen"
UNSURE = 0.2  # darunter „nicht vorhanden“: im Wählteil waren von den Gruppen mit p < 0,2 nur 4 % vorhanden
CO_STRONG = 0.5  # relative Absorbanz, ab der eine Bande bei 1665–1850 cm⁻¹ ohne C=O-Gruppe auffällt

CO = ("Aldehyd/Keton/Ester/Säure (C=O)", "Ester/Lacton", "Keton", "Aldehyd", "Amid", "Carbonsäure", "Anhydrid",
      "Carbonat", "Säurehalogenid")
XH = ("O-H oder N-H", "Alkohol (O-H)", "Phenol (O-H)", "Amin primär (NH2)", "Amin sekundär (NH)")
# Gruppen, deren Fehlen das Modell aus dem Spektrum nicht belegen kann (Trefferquote im Wählteil unter 10 %)
BLIND = ("Amin tertiär", "C-Cl", "C-Br", "C-I")
# Gruppen, Fenster (cm⁻¹), Schwelle: liegt in keinem Fenster Absorbanz über der Schwelle, fehlt die nötige Bande
NEEDS = ((CO, ((1630, 1850),), 0.10), (XH, ((3150, 3650),), 0.05), (("Nitril",), ((2200, 2270),), 0.15),
         (("Alkin (C≡C)",), ((2090, 2270), (3250, 3340)), 0.25))

WHY_UNSURE = "p unsicher"
WHY_NOBAND = "nötige Bande fehlt"
WHY_CO = "C=O-Bande ohne passende Gruppe"
WHY_BLIND = "Fehlen aus dem IR allein nicht belegbar"


def state(g: dict) -> str:
    """Antwort zu einer Gruppe; Ergebnisse ohne ``status`` (ältere, Tests) gelten wie bisher ab p = 0,5."""
    return g.get("status") or (YES if g["p"] >= 0.5 else NO)


def apply(groups: list[dict], xs, ys) -> None:
    """Setzt ``status`` und ``why`` je Gruppe. ``xs``/``ys``: aufsteigende Wellenzahlen, normierte Absorbanz."""
    xs, ys = np.asarray(xs, float), np.asarray(ys, float)
    base = np.percentile(ys, 5)

    def height(lo, hi):
        """Höchste Absorbanz über dem Untergrund, ``None``: Fenster nicht gemessen."""
        if lo < xs[0] or hi > xs[-1]:
            return None
        s = (xs >= lo) & (xs <= hi)
        return float(ys[s].max() - base) if s.any() else None

    for g in groups:
        name, p = g["group"], g["p"]
        g["status"], g["why"] = (YES, "") if p >= 0.5 else (OPEN, WHY_UNSURE) if p >= UNSURE else (NO, "")
        if g.get("source") == "Summenformel":
            continue
        if g["status"] == YES:
            for names, windows, limit in NEEDS:
                if name in names and all((h := height(*w)) is not None and h < limit for w in windows):
                    g["status"], g["why"] = OPEN, WHY_NOBAND
        elif g["status"] == NO and name in BLIND:
            g["status"], g["why"] = OPEN, WHY_BLIND
    if (height(1665, 1850) or 0) >= CO_STRONG and not any(g["group"] in CO and g["status"] == YES for g in groups):
        for g in groups:
            if g["group"] in CO and g["status"] == NO:
                g["status"], g["why"] = OPEN, WHY_CO
