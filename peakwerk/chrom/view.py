"""Chromatographie-Modul (HPLC/GC): Chromatogramm (CSV/TXT) anzeigen, Peaks integrieren, Reinheit, Experimentalzeile."""

from __future__ import annotations

from ..i18n import tr, KeyComboBox

from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets

from .. import ui
from ..nmr.view import BLUE, PEAK_C, _fill, _table
from ..plot import make_plot
from . import core


class ChromView(QtWidgets.QWidget):
    title = "HPLC/GC"

    def __init__(self) -> None:
        super().__init__()
        self.path: Path | None = None
        self.t = self.y = np.zeros(0)
        self.peaks: list[core.Peak] = []
        self._items: list[pg.GraphicsObject] = []

        self.plot, self.vb = make_plot("t / min")
        self.vb.invertX(False)
        self.vb.fit_y = self._fit_y
        self.curve = self.plot.plot([], [], pen=pg.mkPen(BLUE, width=1.2))

        self.name = QtWidgets.QLabel("Kein Chromatogramm geladen.")
        self.name.setObjectName("infoCard")
        self.name.setWordWrap(True)
        self.method = KeyComboBox(editable=True)
        self.method.addItems(["HPLC", "UPLC", "GC", "SFC"])
        self.conditions = QtWidgets.QLineEdit(placeholderText="z. B. C18, MeCN/H2O 60:40, 1 mL/min")
        self.detector = QtWidgets.QLineEdit(placeholderText="z. B. 254 nm, FID")
        self.t_from = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0, maximum=1000, value=0, suffix=" min")
        self.t_from.setToolTip(tr("Peaks erst ab dieser Zeit (Totzeit, Lösungsmittelpeak auslassen)"))
        self.t_to = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0, maximum=1000, value=0, suffix=" min")
        self.t_to.setToolTip(tr("Peaks nur bis zu dieser Zeit (0 = bis zum Ende)"))
        self.min_pct = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0, maximum=10, value=0.05, suffix=" %")
        self.min_pct.setToolTip(tr("Kleinere Peaks (Flächen-%) werden verworfen"))
        self.snr = QtWidgets.QDoubleSpinBox(decimals=0, minimum=3, maximum=1000, value=10)
        self.snr.setToolTip(tr("Mindesthöhe eines Peaks in Vielfachen des Rauschens"))
        for w in (self.t_from, self.t_to, self.min_pct, self.snr):
            w.valueChanged.connect(lambda _: self.analyse())
        self.chiral = QtWidgets.QCheckBox("chiral: ee aus den zwei größten Peaks")
        self.chiral.setToolTip(tr("Enantiomerentrennung: ee, Haupt-/Nebenenantiomer und Auflösung Rs"))
        self.chiral.toggled.connect(lambda _: self._line())
        self.ee = ui.muted("")
        self.ee.setWordWrap(True)
        for w in (self.conditions, self.detector):
            w.editingFinished.connect(self._line)
        self.method.currentTextChanged.connect(lambda _: self._line())
        f = QtWidgets.QFormLayout()
        f.addRow("Methode", self.method)
        f.addRow("Bedingungen", self.conditions)
        f.addRow("Detektor", self.detector)
        f.addRow("Peaks ab", self.t_from)
        f.addRow("bis", self.t_to)
        f.addRow("min. Fläche", self.min_pct)
        f.addRow("S/N", self.snr)
        f.addRow(self.chiral)
        f.addRow(self.ee)
        f.addRow(ui.button("Sichtbaren Bereich als Fenster", self._window_from_view,
                           "Zeitfenster auf den gezoomten Bereich setzen"))
        side = ui.inspector(
            ui.column(ui.button("Chromatogramm öffnen …", self.open_dialog,
                                "CSV/TXT: Zeit (min oder s), Signal", primary=True), self.name),
            ui.Section("Methode & Integration", f))

        self.table = _table(["Nr.", "tR / min", "Beginn", "Ende", "Höhe", "Fläche", "Fläche %"])
        self.table.cellDoubleClicked.connect(self._zoom)
        self.line_edit = ui.exp_text()
        self.metrics = ui.Metrics()
        bottom = ui.column(self.metrics, self.table, ui.exp_card(self.line_edit, self.exp_line, ui.button(
            "Tabelle kopieren", lambda: QtWidgets.QApplication.clipboard().setText(self.table_text()))),
            margins=(0, 6, 0, 0))

        vsplit = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        vsplit.addWidget(self.plot)
        vsplit.addWidget(bottom)
        vsplit.setSizes([560, 300])
        split = QtWidgets.QSplitter()
        split.addWidget(vsplit)
        split.addWidget(side)
        split.setStretchFactor(0, 1)
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(8, 6, 0, 0)
        lay.addWidget(split)

    def open_dialog(self) -> None:
        start = ui.settings().value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Chromatogramm öffnen", start,
                                                     "Chromatogramme (*.csv *.txt *.dat *.asc *.cdf);;Alle (*)")
        if f:
            self.open_path(Path(f))

    def open_path(self, path: Path) -> None:
        try:
            self.t, self.y = core.load(path)
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, tr("HPLC/GC"), tr(str(e)))
            return
        self.path = path
        self.name.setText(tr(f"<b>{ui.breakable(path.name)}</b><br>{self.t.min():.2f}–{self.t.max():.2f} min, {len(self.t)} Punkte"))
        self.curve.setData(self.t, self.y)
        self.vb.autoRange()
        self.analyse()

    def _fit_y(self) -> None:
        (a, b), _ = self.vb.viewRange()
        m = (self.t >= a) & (self.t <= b)
        if m.any():
            lo, hi = float(self.y[m].min()), float(self.y[m].max())
            self.vb.setYRange(lo - 0.02 * (hi - lo), hi + 0.12 * (hi - lo) or 1.0, padding=0)

    def _window_from_view(self) -> None:
        (a, b), _ = self.vb.viewRange()
        self.t_from.setValue(max(0.0, a))
        self.t_to.setValue(b)

    def _zoom(self, row: int, _col: int = 0) -> None:
        p = self.peaks[row]
        w = max(p.end - p.start, 0.1)
        self.vb.setXRange(p.start - w, p.end + w, padding=0)
        self._fit_y()

    def analyse(self) -> None:
        if not len(self.t):
            return
        self.peaks = core.find(self.t, self.y, self.t_from.value(), self.t_to.value() or None,
                               self.min_pct.value(), self.snr.value())
        main = core.main_peak(self.peaks)
        _fill(self.table, [[str(i + 1), f"{p.rt:.3f}", f"{p.start:.3f}", f"{p.end:.3f}", f"{p.height:.4g}",
                            f"{p.area:.5g}", f"{p.pct:.2f}"] for i, p in enumerate(self.peaks)])
        bold = QtGui.QFont()
        bold.setBold(True)
        for r, p in enumerate(self.peaks):
            if p is main:
                for c in range(self.table.columnCount()):
                    self.table.item(r, c).setFont(bold)
        self.table.resizeColumnsToContents()  # fette Zeile ist breiter
        for it in self._items:
            self.plot.removeItem(it)
        self._items = []
        for i, p in enumerate(self.peaks):
            m = (self.t >= p.start) & (self.t <= p.end)
            ys = self.y[[np.argmin(np.abs(self.t - p.start)), np.argmin(np.abs(self.t - p.end))]]
            bl = pg.PlotDataItem([p.start, p.end], list(ys), pen=pg.mkPen(PEAK_C, width=1, style=QtCore.Qt.PenStyle.DashLine))
            fill = pg.FillBetweenItem(pg.PlotDataItem(self.t[m], self.y[m]),
                                      pg.PlotDataItem(self.t[m], np.interp(self.t[m], [p.start, p.end], ys)),
                                      brush=pg.mkBrush(31, 78, 156, 40))
            lab = pg.TextItem(f"{p.rt:.2f}", color=PEAK_C, anchor=(0.5, 1.2))
            lab.setPos(p.rt, float(self.y[np.argmin(np.abs(self.t - p.rt))]))
            for it in (fill, bl, lab):
                self.plot.addItem(it)
                self._items.append(it)
        self._line()

    def _line(self) -> None:
        e = core.enantiomers(self.peaks) if self.chiral.isChecked() else None
        main = core.main_peak(self.peaks)
        tiles = [("Peaks", str(len(self.peaks)))]
        if main:
            tiles += [("Hauptpeak tR", f"{main.rt:.2f} min"), ("Reinheit (Fläche)", f"{main.pct:.1f} %")]
        if e:
            tiles += [("ee", f"{e[0]:.1f} %"), ("Auflösung Rs", f"{e[3]:.2f}", "#346538" if e[3] >= 1.5 else "#956400")]
        self.metrics.set(tiles)
        self.ee.setText(f"ee = {e[0]:.1f} % (Haupt {e[1].rt:.2f} min, Neben {e[2].rt:.2f} min), Rs ≈ {e[3]:.2f}"
                        + (" – nicht basisliniengetrennt (Rs < 1,5)" if e[3] < 1.5 else "") if e else
                        "Weniger als zwei Peaks." if self.chiral.isChecked() else "")
        self.line_edit.setText(self.exp_line())

    def exp_line(self) -> str:
        return core.exp_line(self.peaks, self.method.currentText().strip() or "HPLC", self.detector.text(),
                             self.conditions.text(), self.chiral.isChecked())

    def table_text(self) -> str:
        """Tabelle tabulatorgetrennt (für Excel)."""
        head = [self.table.horizontalHeaderItem(c).text() for c in range(self.table.columnCount())]
        rows = [[self.table.item(r, c).text() for c in range(self.table.columnCount())]
                for r in range(self.table.rowCount())]
        return "\n".join("\t".join(r) for r in [head] + rows)

    def write_pdf(self, path: Path) -> None:
        """PDF-Bericht (A4): Chromatogramm, Experimentalzeile, Bedingungen, Peaktabelle."""
        import html

        ui.write_pdf(path, self.plot, "".join([
            f"<h3>Experimentalteil</h3><p>{html.escape(self.exp_line())}</p>" if self.peaks else "",
            f"<p>{html.escape(self.metrics.text())}</p>" if self.peaks else "",
            f"<p>{html.escape(self.ee.text())}</p>" if self.ee.text() else "",
            f"<p>Zeitfenster {self.t_from.value():g}–{self.t_to.value() or self.t.max():g} min, "
            f"min. Fläche {self.min_pct.value():g} %, S/N ≥ {self.snr.value():g}</p>",
            "<h3>Peaks</h3>" + ui.html_table(self.table) if self.table.rowCount() else "",
        ]), self.path.name if self.path else "Chromatogramm")

    def state(self) -> dict:
        return {"path": str(self.path) if self.path else None, "method": self.method.currentText(),
                "conditions": self.conditions.text(), "detector": self.detector.text(), "t_from": self.t_from.value(),
                "t_to": self.t_to.value(), "min_pct": self.min_pct.value(), "snr": self.snr.value(),
                "chiral": self.chiral.isChecked()}

    def restore(self, s: dict, path: Path | None) -> None:
        for w, k, default in ((self.t_from, "t_from", 0.0), (self.t_to, "t_to", 0.0), (self.min_pct, "min_pct", 0.05),
                              (self.snr, "snr", 10.0)):
            w.blockSignals(True)
            w.setValue(s.get(k, default))
            w.blockSignals(False)
        self.method.setCurrentText(s.get("method", "HPLC"))
        self.conditions.setText(s.get("conditions", ""))
        self.detector.setText(s.get("detector", ""))
        self.chiral.blockSignals(True)
        self.chiral.setChecked(s.get("chiral", False))
        self.chiral.blockSignals(False)
        if path:
            self.open_path(path)
        self._line()
