"""Fenster „Fragmente aus NMR und IR“ der aktuellen Probe. Wird bei jedem Öffnen neu berechnet."""
from __future__ import annotations

from PySide6 import QtCore, QtGui, QtWidgets as W

from . import fragmente
from .i18n import tr, translated_items
from .marks import marked
from .nmr import gruppen


def collect(window) -> tuple[list, str]:
    """(Zeilen, Text zum Offenen) aus den Messungen, die zur Probe gehören."""
    from .ms import core as ms

    counts = window._formula()
    formula = ms.hill(counts) if counts else ""
    nmr, ir = window.views[0], window.views[1]
    res = gruppen.sample(window.nmr_sets(), nmr.ds, formula)
    ir_result = ir.res if ir.res and window.belongs(ir) else None
    rows = fragmente.build(res, ir_result, formula) + fragmente.hetero_rows(gruppen.hetero_signals(window.nmr_sets()))
    return rows, fragmente.open_text(res)


class FragmentDialog(W.QDialog):
    COLORS = {fragmente.AGREE: ("#1e7b34", "ok"), fragmente.CONTRA: ("#b03a2e", "bad"),
              fragmente.OPEN: ("#7a7a7a", "open")}

    def __init__(self, window):
        super().__init__(window, windowTitle=tr("Fragmente aus NMR und IR"))
        self.resize(1040, 560)
        self.window = window
        layout = W.QVBoxLayout(self)
        self.summary = W.QLabel(wordWrap=True, textFormat=QtCore.Qt.TextFormat.PlainText)
        layout.addWidget(self.summary)
        self.table = W.QTableWidget(0, len(fragmente.HEADERS))
        self.table.setHorizontalHeaderLabels(translated_items(fragmente.HEADERS))
        self.table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.verticalHeader().hide()
        self.table.setWordWrap(True)
        header = self.table.horizontalHeader()
        for col, width in ((0, 190), (3, 80), (4, 150)):
            self.table.setColumnWidth(col, width)
        for col in (1, 2):  # die Belege teilen sich den Rest, „Urteil“ bleibt auch schmal sichtbar
            header.setSectionResizeMode(col, W.QHeaderView.ResizeMode.Stretch)
        header.sectionResized.connect(lambda *_: self.table.resizeRowsToContents())
        self.table.cellClicked.connect(self.goto)
        layout.addWidget(self.table)
        footer = W.QDialogButtonBox()
        footer.addButton(tr("Neu prüfen"), W.QDialogButtonBox.ButtonRole.ActionRole).clicked.connect(self.run)
        footer.addButton(tr("Schließen"), W.QDialogButtonBox.ButtonRole.RejectRole).clicked.connect(self.reject)
        layout.addWidget(footer)
        self.run()

    def run(self):
        try:
            self.rows, rest = collect(self.window)
        except (ValueError, KeyError, OSError) as exc:
            self.rows, rest = [], str(exc)
        head = tr("Hinweise, keine Beweise. Klick springt zum NMR-Signal, in der Spalte „Beleg IR“ zur Bande.")
        if not self.rows:
            head = tr("Keine Bausteine: ¹H- oder ¹³C-Spektrum bzw. ausgewertetes IR der Probe öffnen.")
        self.summary.setText("\n".join(x for x in (head, rest) if x))
        self.table.setRowCount(len(self.rows))
        for i, r in enumerate(self.rows):
            for j, text in enumerate((r.name, r.nmr, r.ir, r.formula, tr(r.verdict))):
                item = W.QTableWidgetItem(text)
                item.setToolTip(text)
                if j == 4 and r.verdict in self.COLORS:
                    color, kind = self.COLORS[r.verdict]
                    item.setText(marked(text, kind))
                    item.setForeground(QtGui.QColor(color))
                self.table.setItem(i, j, item)
        self.table.resizeRowsToContents()

    def goto(self, row: int, col: int = 0):
        if not 0 <= row < len(self.rows):
            return
        r = self.rows[row]
        nmr, ir = self.window.views[0], self.window.views[1]
        if r.ir_target is not None and (col == 2 or r.nmr_target is None):
            ends = ir._x([r.ir_target - 60, r.ir_target + 60])
            ir.vb.setXRange(float(ends.min()), float(ends.max()), padding=0)
            ir._fit_y()
            self.window.tabs.setCurrentWidget(ir)
        elif r.nmr_target is not None and nmr.goto(r.nmr_target):
            self.window.tabs.setCurrentWidget(nmr)
