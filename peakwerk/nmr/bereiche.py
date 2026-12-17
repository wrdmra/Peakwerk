"""Statistische Verschiebungsbereiche aus nmrshiftdb2 (``data/bereiche.json``, Herleitung: tools/nmr_bereiche_ableiten.py).

Fehlt die Datei, liefern alle Funktionen nichts, und die Regeln in ``chem.py`` bzw. die Tabelle in ``literature.py``
gelten wie bisher.
"""
from __future__ import annotations

import json
from functools import lru_cache
from pathlib import Path

DATEI = Path(__file__).parent / "data" / "bereiche.json"


@lru_cache(maxsize=1)
def tabelle() -> dict:
    try:
        return json.loads(DATEI.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def umgebung(nucleus: str, label: str) -> tuple[float, float] | None:
    """5-95-%-Bereich (ppm) für eine Umgebung wie ``chem._label`` (nur mit genug Belegen), sonst None."""
    r = tabelle().get("umgebung", {}).get(nucleus, {}).get(label)
    return (r[0], r[1]) if r else None


def gruppen(nucleus: str, ppm: float) -> list[str]:
    """Gruppen für eine Verschiebung, wahrscheinlichste zuerst (höchstens 4, je mit mindestens 5 % Anteil)."""
    d = tabelle().get("dichte", {}).get(nucleus)
    if not d:
        return []
    b = int((ppm - d["von"]) / d["schritt"])
    if not 0 <= b < len(d["p"][0]):
        return []
    col = [row[b] for row in d["p"]]
    total = sum(col)
    if total <= 0:
        return []
    order = sorted(range(len(col)), key=lambda j: -col[j])[:4]
    return [d["klassen"][j] for j in order if col[j] / total >= tabelle()["min_anteil"]] or [d["klassen"][order[0]]]


def median(nucleus: str, label: str, fein: bool = False) -> float | None:
    """Median (ppm) einer Umgebung: ``fein`` mit dem feineren Schlüssel ``chem._fkey``, sonst wie ``umgebung``."""
    t = tabelle()
    return t.get("median_fein", {}).get(label) if fein else t.get("median", {}).get(nucleus, {}).get(label)
