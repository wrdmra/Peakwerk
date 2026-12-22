"""Bekannte Referenzspektren zum Molekül: NMRShiftDB2 (lokal, sofort), NIST WebBook und MassBank (Netz nur auf Klick, im
Hintergrund). Tabelle mit Quelle und Lizenz, kleiner Vorschau-Plot; ``open_reference`` meldet eine gewählte Referenz an
den Aufrufer (Reiter öffnet sie neben der eigenen Messung). Rechnung und Abruf in ``references.py``; hier keine
RDKit-/scipy-Importe."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from .. import ui
from ..i18n import tr
from ..lookup import fetch_text
from ..plot import make_plot
from . import references

KINDS = {"ir": "IR", "ms": "MS (EI)", "msms": "MS/MS", "nmr1h": "¹H NMR", "nmr13c": "¹³C NMR"}
_COLOR = "#2e86ab"


def _num(v: float, nd: int = 1) -> str:
    return f"{v:.{nd}f}".replace(".", ",").replace("-", "−")


def phase_text(p: references.Phase) -> str:
    """„Siedepunkt 56,2 °C (329,3 ± 0,3 K) · Schmelzpunkt −94,5 °C (178,7 ± 0,9 K)“ (K laut NIST, °C umgerechnet)."""
    parts = []
    for name, k, u in ((tr("Siedepunkt"), p.tboil, p.tboil_unc), (tr("Schmelzpunkt"), p.tfus, p.tfus_unc)):
        if k is not None:
            parts.append(f"{name} {_num(k - 273.15)} °C ({_num(k)}{' ± ' + _num(u) if u else ''} K)")
    return " · ".join(parts)


class ReferencesPanel(QtWidgets.QWidget):
    """Referenzen zu einem ``core.Molecule``. ``fetch`` und ``cache`` (Ordner für den Zwischenspeicher) sind für Tests
    und die App austauschbar."""

    open_reference = QtCore.Signal(object)  # references.Reference

    def __init__(self, parent: QtWidgets.QWidget | None = None, fetch=fetch_text, cache: Path | None = None) -> None:
        super().__init__(parent)
        self.fetch, self.cache = fetch, cache
        self.molecule = None
        self.refs: list[references.Reference] = []
        self.phase: references.Phase | None = None
        self._token = 0  # verwirft Antworten zu einem früheren Molekül
        self._busy = 0
        self.nist_button = QtWidgets.QPushButton(tr("NIST laden"))
        self.mb_button = QtWidgets.QPushButton(tr("MassBank suchen"))
        self.open_button = QtWidgets.QPushButton(tr("Im Reiter öffnen"))
        self.nist_button.clicked.connect(self.load_nist)
        self.mb_button.clicked.connect(self.search_massbank)
        self.open_button.clicked.connect(self.open_selected)
        self.status = QtWidgets.QLabel("")
        self.status.setWordWrap(True)
        self.phase_label = QtWidgets.QLabel("")
        self.phase_label.setWordWrap(True)
        self.phase_label.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        self.table = QtWidgets.QTableWidget(0, 6)
        self.table.setHorizontalHeaderLabels([tr(c) for c in ("Art", "Titel", "Quelle", "Lizenz", "Einzelheiten", "Abruf")])
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.SingleSelection)
        self.table.verticalHeader().setVisible(False)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.itemSelectionChanged.connect(self._preview)
        self.table.cellDoubleClicked.connect(lambda *_: self.open_selected())
        self.plot, self.vb = make_plot("")
        self.plot.setMinimumHeight(150)
        self.plot.hint = tr("Keine Referenz gewählt")
        row = QtWidgets.QHBoxLayout()
        for b in (self.nist_button, self.mb_button, self.open_button):
            row.addWidget(b)
        row.addStretch(1)
        split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        split.setChildrenCollapsible(False)
        split.addWidget(self.table)
        split.addWidget(self.plot)
        split.setStretchFactor(0, 2)
        split.setStretchFactor(1, 3)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addLayout(row)
        lay.addWidget(self.status)
        lay.addWidget(self.phase_label)
        lay.addWidget(split, 1)
        self.set_molecule(None)

    # --- Molekül ----------------------------------------------------------------------------------------------------

    def set_molecule(self, m) -> None:
        """Zeigt sofort die lokalen NMRShiftDB2-Treffer; NIST und MassBank erst auf Klick. ``None`` leert alles."""
        self._token += 1
        self.molecule = m
        self.phase = None
        self.phase_label.setText("")
        self.refs = references.nmr_local(m.inchikey) if m is not None else []
        self._refill()
        self._buttons()
        if m is None:
            self.status.setText(tr("Kein Molekül"))
        elif self.refs:
            self.status.setText(tr("Gemessene NMR-Signale aus NMRShiftDB2 (lokal)."))
        else:
            self.status.setText(tr("Keine NMR-Referenz in NMRShiftDB2 (lokal)."))

    def _buttons(self) -> None:
        m = self.molecule
        idle = not self._busy
        self.nist_button.setEnabled(bool(m and m.cas) and idle)
        self.nist_button.setToolTip("" if m is None or m.cas else tr("Ohne CAS-Nummer nicht möglich (Molekül über CAS laden)."))
        self.mb_button.setEnabled(bool(m and m.inchikey) and idle)
        self.open_button.setEnabled(self._current() is not None)

    # --- Tabelle und Vorschau ---------------------------------------------------------------------------------------

    def _refill(self) -> None:
        self.table.blockSignals(True)
        self.table.setRowCount(len(self.refs))
        for r, ref in enumerate(self.refs):
            cells = [tr(KINDS[ref.kind]), ref.title, ref.source, tr(ref.license), ref.info, ref.fetched or "–"]
            for c, text in enumerate(cells):
                it = QtWidgets.QTableWidgetItem(text)
                it.setToolTip(text if c in (1, 3, 4) else ref.url if c == 2 else "")
                self.table.setItem(r, c, it)
        self.table.resizeColumnsToContents()
        self.table.setColumnWidth(3, min(self.table.columnWidth(3), 180))  # lange Lizenztexte: voll im Tooltip
        if self.refs:
            self.table.selectRow(0)
        self.table.blockSignals(False)
        self._preview()

    def _current(self) -> references.Reference | None:
        rows = self.table.selectionModel().selectedRows() if self.table.selectionModel() else []
        return self.refs[rows[0].row()] if rows and rows[0].row() < len(self.refs) else None

    def _preview(self) -> None:
        self.plot.clear()
        ref = self._current()
        self.open_button.setEnabled(ref is not None)
        if ref is None:
            return
        flip = ref.kind in ("ir", "nmr1h", "nmr13c")
        self.vb.invertX(flip)
        self.plot.setLabel("bottom", tr({"ir": "Wellenzahl (cm⁻¹)", "ms": "m/z", "msms": "m/z"}.get(ref.kind, "δ (ppm)")))
        x, y = np.asarray(ref.x, float), np.asarray(ref.y, float)
        if ref.kind == "ir":
            self.plot.addItem(pg.PlotDataItem(x, y, pen=pg.mkPen(_COLOR, width=1.2)))
        else:  # Strichspektrum
            xs = np.repeat(x, 2)
            ys = np.zeros(2 * len(y))
            ys[1::2] = y / (y.max() or 1.0)
            self.plot.addItem(pg.PlotDataItem(xs, ys, connect="pairs", pen=pg.mkPen(_COLOR, width=2)))
        self.vb.autoRange()

    def open_selected(self) -> None:
        ref = self._current()
        if ref is not None:
            self.open_reference.emit(ref)

    # --- Netz (auf Klick, im Hintergrund) ---------------------------------------------------------------------------

    def _start(self, text: str, work, done) -> None:
        token = self._token
        self._busy += 1
        self._buttons()
        self.status.setText(text)

        def finish(result) -> None:
            self._busy -= 1
            if token == self._token:  # Molekül inzwischen gewechselt: Antwort verwerfen
                done(result)
            self._buttons()

        ui.background(self, work, finish)

    def _error(self, e: Exception) -> str:
        if isinstance(e, ConnectionError):
            return tr("Kein Netz und kein gespeicherter Stand:") + f" {e}"
        return str(e)

    def load_nist(self) -> None:
        m = self.molecule
        if m is None or not m.cas or self._busy:
            return
        cas, fetch, cache = m.cas, self.fetch, self.cache
        self._start(tr("NIST WebBook wird abgefragt …"), lambda: references.nist_all(cas, fetch, cache), self._nist_done)

    def _nist_done(self, r) -> None:
        if isinstance(r, Exception):
            self.status.setText(self._error(r))
            return
        self.refs = [x for x in self.refs if not x.source.startswith("NIST")] + [x for x in (r.ir, r.ms) if x]
        self.phase = r.phase
        self.phase_label.setText(phase_text(r.phase) + f"  ({tr('Quelle: NIST WebBook')}, {r.phase.fetched})" if r.phase else "")
        self._refill()
        notes = list(r.notes.values())
        self.status.setText(" ".join(notes) if notes else tr("NIST WebBook geladen (Einzelabruf, nicht weitergeben)."))

    def search_massbank(self) -> None:
        m = self.molecule
        if m is None or not m.inchikey or self._busy:
            return
        key, fetch, cache = m.inchikey, self.fetch, self.cache
        self._start(tr("MassBank wird durchsucht …"), lambda: references.massbank_search(key, fetch, cache), self._mb_done)

    def _mb_done(self, r) -> None:
        if isinstance(r, Exception):
            self.status.setText(self._error(r))
            return
        self.refs = [x for x in self.refs if not x.source.startswith("MassBank")] + r.refs
        self._refill()
        if not r.total:
            self.status.setText(tr("Kein MassBank-Spektrum zu diesem InChIKey."))
        else:
            self.status.setText(f"{tr('MassBank:')} {r.total} {tr('Treffer')}, {len(r.refs)} {tr('geladen')}. "
                                + tr("Die Lizenz gilt je Spektrum."))
