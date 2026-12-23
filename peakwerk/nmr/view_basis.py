"""Gemeinsames der NMR-Oberfläche: Farben, Datensatz und Tabellenhelfer."""

from __future__ import annotations

from dataclasses import dataclass, field
from PySide6 import QtCore, QtWidgets

from ..i18n import tr, translated_items
from . import core
from . import literature as lit

BLUE, RED, GREEN, GREY = "#1f4e9c", "#c0392b", "#1e8449", "#787774"


# Beschriftung wie MestReNova/TopSpin: gedämpfte Farben, nur zur Unterscheidung
PEAK_C, MULT_C, INT_C, HL_C = "#9f2f2d", "#956400", "#346538", "#1f6c9f"


LEAD_C = "#d9a9a8"  # Führungslinien der Peak-Werte, blass, damit sie das Spektrum nicht überdecken


@dataclass(eq=False)  # Vergleich nach Identität: Feldvergleich scheitert an den numpy-Arrays gleicher Experimente
class Dataset:
    spec: core.Spectrum
    peaks: list[core.Peak] = field(default_factory=list)
    integrals: list[list[float]] = field(default_factory=list)  # [lo, hi, Rohwert]
    int_ref: float | None = None  # Rohwert, der 1 entspricht
    mults: list[core.Multiplet] = field(default_factory=list)
    match: lit.MatchResult | None = None
    assigned: list[tuple[float, list[str]]] = field(default_factory=list)
    h_user: bool = False  # Protonenzahl von Hand gesetzt
    calibrated: float | None = None  # von Hand kalibriert: Rohintegral pro H, bleibt beim Neuauswerten
    lit_text: str = ""
    decon: list[core.Line] = field(default_factory=list)  # Linienzerlegung
    frag_hl: list[int] = field(default_factory=list)  # Multiplett-Indizes des markierten Fragments
    diff: tuple | None = None  # Rezept einer Differenz: (Dataset a, Dataset b, k); die Sitzung speichert nur das

    @property
    def name(self) -> str:
        p = self.spec.path
        if self.spec.derived:
            return f"{self.spec.title}  –  {self.spec.nucleus}"
        return f"{p.parent.name} / {p.name}  –  {self.spec.nucleus}  {self.spec.pulprog}"


SI_K = [8, 16, 32, 64, 128, 256]  # wählbare SI in k-Punkten (Obergrenze wie in core.load: 256k)


def _table(headers: list[str]) -> QtWidgets.QTableWidget:
    t = QtWidgets.QTableWidget(0, len(headers))
    t.setHorizontalHeaderLabels(translated_items(headers))
    # Der Windows-11-Stil malt Zellen mit Innenrand, den die Breitenmessung nicht kennt → Zahlen wurden zu „0....“;
    # mit Rand im Stylesheet misst Qt ihn mit
    t.setStyleSheet("QTableView::item { padding: 0px 6px; }")
    t.horizontalHeader().setStretchLastSection(True)
    t.verticalHeader().hide()
    t.resizeColumnsToContents()  # Überschriften auch bei leerer Tabelle ganz lesbar
    t.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
    return t


def _fill(t: QtWidgets.QTableWidget, rows: list[list[str]], editable: set[int] = frozenset()) -> None:
    t.blockSignals(True)
    t.setRowCount(len(rows))
    for r, row in enumerate(rows):
        for c, v in enumerate(row):
            it = QtWidgets.QTableWidgetItem(v if c in editable else tr(v))
            if c not in editable:
                it.setFlags(it.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
            t.setItem(r, c, it)
    t.resizeColumnsToContents()
    h = t.horizontalHeader()  # nach dem Anpassen wieder bis zum Rand dehnen
    h.setStretchLastSection(False)
    h.setStretchLastSection(True)
    t.blockSignals(False)
