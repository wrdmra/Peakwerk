"""CD-Modul: Spektrum in Δε, Cotton-Effekte, Nulldurchgänge, g_abs mit dem UV/Vis-Reiter, Experimentalzeile, PDF."""

from __future__ import annotations

from ..i18n import tr, KeyComboBox

from pathlib import Path
from typing import Callable

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from .. import tabelle, ui
from ..nmr.view import BLUE, PEAK_C, _fill, _table
from ..plot import make_plot
from . import core


class CdView(QtWidgets.QWidget):
    title = "CD"

    def __init__(self) -> None:
        super().__init__()
        self.path: Path | None = None
        self.x = self.y = self.de = np.zeros(0)
        self.bs: list[core.Band] = []
        self.converted = False
        self._marks: list[pg.TextItem] = []
        self.absorption: Callable[[], tuple[np.ndarray, np.ndarray] | None] = lambda: None  # setzt das Hauptfenster

        self.axes_by_user = False  # True: Achse selbst gewählt, keine Vorauswahl mehr aus der Datei
        self._head_unit = ""
        self._unit = ""
        self.y_axis = ui.axis_combo(self, {"mdeg": "Elliptizität θ / mdeg", "delta_eps": "Δε",
                                           "theta": "molare Elliptizität [θ]"}, self.analyse,
                                    "Nur die Darstellung; Cotton-Effekte und Tabelle bleiben in Δε")

        self.plot, self.vb = make_plot("λ / nm")
        self.vb.invertX(False)
        self.plot.getPlotItem().showAxis("left")
        self.plot.addLine(y=0, pen=pg.mkPen("#9aa5b5"))
        self.curve = self.plot.plot([], [], pen=pg.mkPen(BLUE, width=1.4))

        self.name = QtWidgets.QLabel("Kein CD-Spektrum geladen.")
        self.name.setObjectName("infoCard")
        self.name.setWordWrap(True)
        self.unit = KeyComboBox()
        self.unit.addItems(core.UNITS)
        self.unit.setToolTip(tr("Einheit der Datei (Gerät liefert meist mdeg)"))
        self.solvent = KeyComboBox(editable=True)
        self.solvent.addItems(["MeCN", "MeOH", "EtOH", "CH2Cl2", "CHCl3", "H2O", "THF", "Hexan", "Phosphatpuffer"])
        self.conc = QtWidgets.QDoubleSpinBox(decimals=3, maximum=1e6, suffix=" µmol/L")
        self.d = QtWidgets.QDoubleSpinBox(decimals=3, minimum=0.001, maximum=10, value=1.0, suffix=" cm")
        self.lo = QtWidgets.QDoubleSpinBox(decimals=0, minimum=150, maximum=1000, value=190, suffix=" nm")
        self.lo.setToolTip(tr("Erst ab dieser Wellenlänge (HT-Spannung zu hoch darunter)"))
        self.rel = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0.01, maximum=0.9, singleStep=0.01, value=0.05)
        for w in (self.conc, self.d, self.lo, self.rel):
            w.valueChanged.connect(lambda _: self.analyse())
        self.unit.currentTextChanged.connect(lambda _: self.analyse())
        self.solvent.currentTextChanged.connect(lambda _: self.analyse())
        for w in (self.conc, self.d):  # Umrechnung ändert die Größenordnung: Ansicht neu anpassen
            w.valueChanged.connect(lambda _: self.vb.autoRange(padding=0.08))
        self.unit.currentTextChanged.connect(lambda _: self.vb.autoRange(padding=0.08))
        f = QtWidgets.QFormLayout()
        f.addRow("Einheit", self.unit)
        f.addRow("Lösungsmittel", self.solvent)
        f.addRow("Konzentration", self.conc)
        f.addRow("Schichtdicke", self.d)
        f.addRow("Auswerten ab", self.lo)
        f.addRow("Prominenz", self.rel)
        g = QtWidgets.QFormLayout()
        g.addRow("y-Achse", self.y_axis)
        g.addRow(ui.auto_button(self))
        side = ui.inspector(
            ui.column(ui.button("CD-Spektrum öffnen …", self.open_dialog,
                                "CSV/TXT: Wellenlänge (nm), CD (mdeg, ΔA oder Δε)", primary=True), self.name),
            ui.Section("Probe & Auswertung", f), ui.Section("Darstellung", g))

        self.table = _table(["λ / nm", "Δε / L mol⁻¹ cm⁻¹", "[θ] / deg cm² dmol⁻¹", "g_abs"])
        self.info = ui.Hint()
        self.line_edit = ui.exp_text()
        self.metrics = ui.Metrics()
        bottom = ui.column(self.metrics, self.table, self.info, ui.exp_card(self.line_edit, self.exp_line),
            margins=(0, 6, 0, 0))
        vsplit = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        vsplit.addWidget(self.plot)
        vsplit.addWidget(bottom)
        vsplit.setSizes([540, 280])
        split = QtWidgets.QSplitter()
        split.addWidget(vsplit)
        split.addWidget(side)
        split.setStretchFactor(0, 1)
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(8, 6, 0, 0)
        lay.addWidget(split)

    def set_axes(self, x: str | None = None, y: str | None = None) -> None:
        ui.select_axes(self, x, y)  # x bleibt die Wellenlänge

    def open_dialog(self) -> None:
        start = ui.settings().value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "CD-Spektrum öffnen", start,
                                                     "CD (*.csv *.txt *.dat *.asc);;Alle (*)")
        if f:
            self.open_path(Path(f))

    def open_path(self, path: Path) -> None:
        try:
            self.x, self.y = core.load(path)
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, tr("CD"), tr(str(e)))
            return
        self.path = path
        spalten = tabelle.kopf(path)
        unit = core.file_unit(path)
        if unit or self._head_unit:  # Einheit der vorigen Datei stammte aus ihrem Kopf: zurück zur Vorgabe
            self.unit.blockSignals(True)
            self.unit.setCurrentText(unit or "mdeg")
            self.unit.blockSignals(False)
        self._head_unit = unit
        self._unit = ""
        self.name.setText(tr(f"<b>{ui.breakable(path.name)}</b><br>{self.x.min():.0f}–{self.x.max():.0f} nm, {len(self.x)} Punkte") + ui.column_note(path) + ui.head_note(path, spalten))
        self.analyse()
        ui.file_axes(self, *tabelle.axes("cd", spalten))

    def analyse(self) -> None:
        for t in self._marks:
            self.plot.removeItem(t)
        self._marks = []
        if not len(self.x):
            return
        c, d = self.conc.value() * 1e-6, self.d.value()
        de = core.to_delta_eps(self.y, self.unit.currentText(), c, d)
        self.converted = de is not None
        self.de = de if de is not None else self.y
        file_unit = self.unit.currentText()
        ui.set_available(self.y_axis, {
            key: "" if core.shown(self.y[:1], file_unit, key, c, d) is not None else "Braucht Konzentration und Schichtdicke"
            for key in core.Y_UNITS})
        unit = self.y_axis.currentData()
        y = core.shown(self.y, file_unit, unit, c, d)
        self.plot.setLabel("left", tr(core.Y_UNITS[unit]))
        self.curve.setData(self.x, y)
        self.bs = core.cotton(self.x, self.de, self.lo.value(), self.rel.value())
        if self.converted:
            core.g_factor(self.bs, self.absorption(), c, d)
        _fill(self.table, [[f"{b.nm:.1f}", f"{b.value:+.2f}" if self.converted else "–",
                            f"{core.molar_ellipticity(np.array([b.value]))[0]:+.3g}" if self.converted else "–",
                            "–" if b.g is None else f"{b.g:+.2e}"] for b in self.bs])
        for b in self.bs:
            t = pg.TextItem(f"{b.nm:.0f}", color=PEAK_C, anchor=(0.5, 1.2) if b.value > 0 else (0.5, -0.2))
            t.setPos(b.nm, float(np.interp(b.nm, self.x, y)))
            self.plot.addItem(t, ignoreBounds=True)
            self._marks.append(t)
        zc = core.zero_crossings(self.x, self.de, self.lo.value(), self.rel.value())
        u = " L mol⁻¹ cm⁻¹" if self.converted else f" {self.unit.currentText()}"
        tiles = [(f"Cotton {'+' if b.value > 0 else '−'} ({b.nm:.0f} nm)", f"{b.value:+.3g}{u}") for b in self.bs[:3]]
        if zc:
            tiles.append(("Nulldurchgang", ", ".join(f"{z:.0f}" for z in zc) + " nm"))
        g = [b for b in self.bs if b.g is not None]
        if g:
            tiles.append(("g_abs", ", ".join(f"{b.g:+.1e}" for b in g[:2])))
        self.metrics.set(tiles)
        info = []
        if not self.converted:
            info.append("Für Δε Konzentration und Schichtdicke eintragen")
        elif not any(b.g is not None for b in self.bs):
            info.append("g_abs: UV/Vis-Spektrum derselben Lösung im UV/Vis-Reiter öffnen")
        self.info.setText("; ".join(tr(h) for h in info) + ("." if info else ""))
        self.line_edit.setText(self.exp_line())
        if unit != self._unit:
            self._unit = unit
            self.vb.autoRange(padding=0.08)

    def exp_line(self) -> str:
        return core.exp_line(self.bs, self.solvent.currentText(), self.conc.value() * 1e-6, self.converted,
                             self.unit.currentText())

    def write_pdf(self, path: Path) -> None:
        import html

        ui.write_pdf(path, self.plot, "".join([
            f"<h3>{tr('Experimentalteil')}</h3><p>{html.escape(self.exp_line())}</p>" if self.bs else "",
            f"<p>{html.escape(self.metrics.text())}</p>",
            f"<p>{html.escape(tr(self.info.text()))}</p>" if self.info.text() else "",
            f"<h3>{tr('Cotton-Effekte')}</h3>" + ui.html_table(self.table) if self.table.rowCount() else "",
        ]), self.path.name if self.path else "CD")

    def state(self) -> dict:
        return {"path": str(self.path) if self.path else None, "unit": self.unit.currentText(),
                "solvent": self.solvent.currentText(), "conc": self.conc.value(), "d": self.d.value(),
                "lo": self.lo.value(), "rel": self.rel.value(),
                "y_axis": self.y_axis.currentData(), "axes_by_user": self.axes_by_user}

    def restore(self, s: dict, path: Path | None) -> None:
        for w, k, dflt in ((self.conc, "conc", 0.0), (self.d, "d", 1.0), (self.lo, "lo", 190.0), (self.rel, "rel", 0.05)):
            w.blockSignals(True)
            w.setValue(s.get(k, dflt))
            w.blockSignals(False)
        for w, k, dflt in ((self.unit, "unit", "mdeg"), (self.solvent, "solvent", "MeCN")):
            w.blockSignals(True)
            w.setCurrentText(s.get(k, dflt))
            w.blockSignals(False)
        ui.pick(self.y_axis, s.get("y_axis", "mdeg"))
        self.axes_by_user = True  # die gespeicherten Achsen gelten, nicht die der Datei
        if path:
            self.open_path(path)
            self.unit.setCurrentText(s.get("unit", "mdeg"))  # gespeicherte Dateieinheit geht vor der Kopfzeile
        ui.set_by_user(self, s.get("axes_by_user", False))
        self.analyse()
