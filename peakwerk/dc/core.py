"""Rechenkern des DC-Laufmittelrechners (Umsetzung von ``DC_Laufmitteloptimierung_v5.xlsx``), ohne Oberfläche.

Die Lösungsmitteldatenbank liegt als ``peakwerk/dc/data/solvents.json`` (aus Blatt „Lösungsmitteldatenbank“ der Tabelle),
die Modellparameter (Skalen, Gewichte, Schwellen) stehen als Konstanten in diesem Modul (Blatt „Vergleich und Berechnung“, B5:B20).
"""

from __future__ import annotations

from dataclasses import dataclass, field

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


def solvents(phase: str = "Kieselgel") -> list[str]:
    """Lösungsmittel mit Elutionsstärke für die Phase (die Auswahlliste für A und B), in Datenbankreihenfolge.
    Unbekannte Phase: ``ValueError``."""
    raise NotImplementedError


def solvent_strength(name: str, phase: str = "Kieselgel") -> float | None:
    """Elutionsstärke (ε° bzw. S) eines Lösungsmittels für die Phase, ``None`` wenn nicht hinterlegt. Unbekannter Name: ``ValueError``."""
    raise NotImplementedError


def analyse(q: Query) -> Mixture:
    """Kenngrößen des Ausgangsgemischs wie im Blatt „Laufmittelrechner“ (Spalte I:K). Ungültige Eingaben melden sich über
    ``Mixture.status`` (nicht ``OK``), ohne Ausnahme; die übrigen Felder sind dann ``None``/leer."""
    raise NotImplementedError


def alternatives(q: Query, top: int = 20) -> list[Alternative]:
    """Die ``top`` ähnlichsten Alternativen, absteigend nach Score (Blatt „Laufmittelrechner“, Ergebnistabelle). Bei ungültiger
    Eingabe (``analyse(q).status != "OK"``) leere Liste."""
    raise NotImplementedError
