"""Rechenkern des DC-Laufmittelrechners (Umsetzung von ``DC_Laufmitteloptimierung_v5.xlsx``), ohne Oberfläche.

Die Lösungsmitteldatenbank liegt als ``peakwerk/dc/data/solvents.json`` (aus Blatt „Lösungsmitteldatenbank“ der Tabelle),
die Modellparameter (Skalen, Gewichte, Schwellen) stehen als Konstanten in diesem Modul (Blatt „Vergleich und Berechnung“, B5:B20).
"""

from __future__ import annotations

from dataclasses import dataclass, field
import json
from decimal import Decimal, ROUND_HALF_UP
from functools import lru_cache
from itertools import combinations
from math import dist, exp, isfinite, log10
from pathlib import Path


PHASES = ("Kieselgel", "Aluminiumoxid", "RP-18")


@dataclass
class Query:
    a: str  # Laufmittel A (Name wie in der Datenbank)
    b: str  # Laufmittel B
    part_a: float  # Anteil A (Volumenteile oder Vol.-%, wird normiert)
    part_b: float
    phase: str = "Kieselgel"
    volume_ml: float | None = 10.0  # Gesamtvolumen, optional
    exclude: list[str] = field(default_factory=list)  # bei den Alternativen ausgeschlossene Lösungsmittel (bis 8)
    no_chlorinated: bool = False  # chlorierte Lösungsmittel bei den Alternativen ausschließen


@dataclass
class Mixture:
    status: str  # "OK" oder die Fehlermeldung (identische Laufmittel, fehlende Daten, ungültiges Verhältnis, nicht mischbar)
    ratio_text: str = ""  # normiert, z. B. "70 : 30"
    strength: float | None = None  # Elutionsstärke (ε° bzw. S der Mischung)
    polarity_index: float | None = None  # P' der Mischung
    etn: float | None = None  # E_T^N, volumengewichtet
    protic_fraction: float | None = None
    alpha: float | None = None  # Kamlet-Taft, volumengewichtet
    beta: float | None = None
    group: str = ""  # Selektivitätsgruppe der starken Komponente
    miscibility: str = ""  # "mischbar" usw. aus der Datenbank
    volume_a: float | None = None  # mL
    volume_b: float | None = None


@dataclass
class Alternative:
    rank: int
    a: str  # schwächere Komponente
    b: str  # stärkere Komponente
    ratio: str  # "70:30" (A:B, v/v), Schritte von 5 %
    score: float  # 0 bis 100
    d_strength: float
    d_selectivity: float
    d_hbond: float
    d_protic: float
    rating: str  # "gut", "eingeschränkt" oder "unsicher"
    reason: str
    volume_a: float | None
    volume_b: float | None
    chem21: str  # "A-Einstufung / B-Einstufung" wie in der Tabelle


@lru_cache(maxsize=1)
def _database():
    data = json.loads((Path(__file__).parent / "data" / "solvents.json").read_text(encoding="utf-8"))
    return {s["B"]: s for s in data["solvents"]}, {frozenset((a, b)): result for a, b, result in data["exceptions"]}


def _number(value):
    return isinstance(value, (int, float)) and isfinite(value)


def _round(value, digits=0):
    return float(Decimal(str(value)).quantize(Decimal(1).scaleb(-digits), rounding=ROUND_HALF_UP))


def _column(phase):
    try:
        return dict(zip(PHASES, "NOP"))[phase]
    except KeyError:
        raise ValueError(f"Unbekannte Phase: {phase}") from None


def solvents(phase: str = "Kieselgel") -> list[str]:
    """Lösungsmittel mit Elutionsstärke in Datenbankreihenfolge."""
    column = _column(phase)
    return [name for name, s in _database()[0].items() if _number(s[column])]


def solvent_strength(name: str, phase: str = "Kieselgel") -> float | None:
    column = _column(phase)
    if name not in _database()[0]:
        raise ValueError(f"Unbekanntes Lösungsmittel: {name}")
    value = _database()[0][name][column]
    return value if _number(value) else None


def _misc(a, b):
    exception = _database()[1].get(frozenset((a["B"], b["B"])))
    if exception:
        return exception
    if not (_number(a["R"]) and _number(b["R"])):
        return "unbekannt"
    delta = abs(a["R"] - b["R"])
    return "mischbar" if delta <= 15 else "eingeschränkt" if delta <= 16 else "nicht mischbar"


def _strength(a, b, phi, column):
    sa, sb = a[column], b[column]
    if column == "P":
        return sa + (sb - sa) * phi
    nb = phi * b["T"] / b["U"]
    na = (1 - phi) * a["T"] / a["U"]
    n = nb / (na + nb)
    area = b["Q"] if _number(b["Q"]) else 6
    factor = 0.6 * area
    return sa + log10(n * 10 ** (factor * (sb - sa)) + 1 - n) / factor


def _mix(a, b, phi, column):
    def linear(key):
        x, y = a[key], b[key]
        return (1 - phi) * (x if _number(x) else 0) + phi * (y if _number(y) else 0)

    def weight(s):
        return s["F"] if all(_number(s[k]) for k in "FGHI") else 0

    wa, wb = (1 - phi) * weight(a), phi * weight(b)
    triangle = tuple((wa * (a[k] if _number(a[k]) else 0) + wb * (b[k] if _number(b[k]) else 0)) /
                     (wa + wb) for k in "GHI") if wa + wb else None
    etn = linear("E") if _number(a["E"]) and _number(b["E"]) else None
    protic = (1 - phi) * (a["M"] == "ja") + phi * (b["M"] == "ja")
    return _strength(a, b, phi, column), triangle, linear("F"), etn, protic, linear("J"), linear("K")


def _target(q):
    db = _database()[0]
    if not q.a or not q.b:
        return Mixture("Bitte Laufmittel A und B auswählen."), None
    if q.a == q.b:
        return Mixture("Laufmittel A und B sind identisch – bitte zwei verschiedene Laufmittel wählen."), None
    if q.a not in db or q.b not in db:
        return Mixture("Laufmittel nicht in der Datenbank gefunden."), None
    if not all(_number(x) and x >= 0 for x in (q.part_a, q.part_b)) or not 0 < q.part_a + q.part_b < float("inf"):
        return Mixture("Ungültiges Mischungsverhältnis (bitte Zahlen ≥ 0 eingeben)."), None
    if q.phase not in PHASES:
        return Mixture(f"Unbekannte Phase: {q.phase}"), None
    column = _column(q.phase)
    a, b = db[q.a], db[q.b]
    missing = [s["B"] for s in (a, b) if not _number(s[column]) or
               not all(_number(s[k]) and s[k] > 0 for k in "TU")]
    if missing:
        return Mixture(f"Für „{q.phase}“ fehlen Daten für: " + " und ".join(missing)), None
    misc = _misc(a, b)
    fa = q.part_a / (q.part_a + q.part_b)
    fb = q.part_b / (q.part_a + q.part_b)
    weak, strong, phi = (a, b, fb) if a[column] <= b[column] else (b, a, fa)
    values = _mix(weak, strong, phi, column)
    strength, triangle, polarity, etn, protic, alpha, beta = values
    vol_a = q.volume_ml * fa if _number(q.volume_ml) else None
    vol_b = q.volume_ml * fb if _number(q.volume_ml) else None
    status = "OK" if misc == "mischbar" else f"Warnung: Ausgangsgemisch laut Datenbank „{misc}“ – Ergebnisse trotzdem berechnet."
    # Die Tabelle zeigt Kamlet-Taft-Werte gerundet an, der Score verwendet die ungerundeten Werte.
    m = Mixture(status, f"{_round(fa*100, 1):g} : {_round(fb*100, 1):g}", strength, polarity, etn,
                protic, _round(alpha, 2), _round(beta, 2), strong["D"], misc, vol_a, vol_b)
    return m, values


def analyse(q: Query) -> Mixture:
    return _target(q)[0]


def alternatives(q: Query, top: int = 20) -> list[Alternative]:
    m, target = _target(q)
    if target is None or top <= 0:
        return []
    db = _database()[0]
    column = _column(q.phase)
    scale = 0.3 if column == "P" else 0.05
    strength, triangle, _, etn, protic, alpha, beta = target
    names = [name for name in solvents(q.phase) if name not in q.exclude
             and not (q.no_chlorinated and db[name]["V"] == "ja")]
    result = []
    for first, second in combinations(names, 2):
        if {first, second} == {q.a, q.b}:
            continue
        a, b = db[first], db[second]
        if _misc(a, b) != "mischbar":
            continue
        if a[column] > b[column]:
            a, b = b, a
        step = min(range(1, 20), key=lambda k: abs(_strength(a, b, k * 0.05, column) - strength))
        phi = step * 0.05
        s, tri, _, e, p, al, be = _mix(a, b, phi, column)
        ds = s - strength
        same_group = b["D"] == m.group
        dsel = dist(tri, triangle) if tri is not None and triangle is not None else (0 if same_group else 0.1)
        dh = dist((al, be), (alpha, beta))
        dp = p - protic
        de = e - etn if e is not None and etn is not None else 0
        score = 100 * exp(-(.45 * abs(ds) / scale + .25 * dsel / .1 + .15 * dh / .3 +
                           .1 * abs(dp) / .5 + .05 * abs(de) / .1))
        rating = "gut" if score >= 65 and abs(ds) <= scale else "eingeschränkt" if score >= 40 else "unsicher"
        reason = (f"Gleiche Selektivitätsgruppe der starken Komponente ({b['D']})" if same_group else
                  f"Andere Selektivitätsgruppe ({b['D']} statt {m.group}) – Trennreihenfolge kann sich ändern")
        reason += "; " + ("Elutionsstärke nahezu gleich" if abs(ds) <= scale / 2 else
                         "Elutionsstärke ähnlich" if abs(ds) <= scale else
                         "Elutionsstärke höher (Rf tendenziell größer)" if ds > 0 else
                         "Elutionsstärke geringer (Rf tendenziell kleiner)")
        if abs(dp) >= .1:
            reason += "; protischer als Ausgangssystem" if dp > 0 else "; weniger protisch als Ausgangssystem"
        if dh > .3:
            reason += "; deutlich andere H-Brücken-Eigenschaften"
        if step in (1, 19) and abs(ds) > scale:
            reason += "; Zielstärke im Bereich 5–95 % nicht erreichbar"
        va = _round(q.volume_ml * (1 - phi), 1) if _number(q.volume_ml) else None
        vb = _round(q.volume_ml * phi, 1) if _number(q.volume_ml) else None
        result.append(Alternative(0, a["B"], b["B"], f"{100-step*5}:{step*5}", score, ds, dsel, dh, dp,
                                  rating, reason, va, vb, f"{a['W']} / {b['W']}"))
    result.sort(key=lambda item: item.score, reverse=True)
    for rank, item in enumerate(result[:top], 1):
        item.rank = rank
    return result[:top]
