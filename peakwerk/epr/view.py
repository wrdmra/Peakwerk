"""EPR-Modul: Ableitungsspektrum, Linien mit g und ΔBpp, Hyperfeinaufspaltung, g unter dem Mauszeiger, PDF."""

from __future__ import annotations

from ..i18n import tr

from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from .. import tabelle, ui
from ..nmr.view import BLUE, PEAK_C, _fill, _table
from ..plot import make_plot
from . import core


class EprView(QtWidgets.QWidget):
    title = "EPR"

    def __init__(self) -> None:
        super().__init__()
        self.path: Path | None = None
        self.b = self.y = np.zeros(0)
        self.ls: list[core.Line] = []
        self.hf: core.Hyperfine | None = None
        self._items: list[pg.GraphicsObject] = []
        self.axes_by_user = False
        self._nu_assumed = False
        self._x_key = None

        self.plot, self.vb = make_plot("B / mT")
        self.vb.invertX(False)
        self.plot.getPlotItem().showAxis("left")
        self.plot.setLabel("left", tr("dχ''/dB"))
        self.curve = self.plot.plot([], [], pen=pg.mkPen(BLUE, width=1.4))
        self.cursor = pg.TextItem("", color="#5b6577", anchor=(0, 1))
        self.plot.addItem(self.cursor, ignoreBounds=True)
        self.plot.scene().sigMouseMoved.connect(self._hover)

        self.name = QtWidgets.QLabel("Kein EPR-Spektrum geladen.")
        self.name.setObjectName("infoCard")
        self.name.setWordWrap(True)
        self.nu = QtWidgets.QDoubleSpinBox(decimals=4, minimum=0.1, maximum=500, value=9.4, suffix=" GHz")
        self.nu.setToolTip(tr("Mikrowellenfrequenz aus dem Messprotokoll (g hängt direkt davon ab)"))
        self._nu_file = None  # zuletzt aus einem Dateikopf übernommene Frequenz
        self.conditions = QtWidgets.QLineEdit(placeholderText="z. B. CH2Cl2, 298 K")
        self.rel = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0.01, maximum=0.9, singleStep=0.01, value=0.1)
        self.rel.setToolTip(tr("Mindesthöhe einer Linie (Anteil des Signalbereichs)"))
        self.multiplet = QtWidgets.QCheckBox("Linien als Hyperfein-Multiplett")
        self.multiplet.setChecked(True)
        self.multiplet.setToolTip(tr("Mehrere äquidistante Linien: giso aus der Mitte, A aus dem Abstand, I = (n−1)/2"))
        for w in (self.nu, self.rel):
            w.valueChanged.connect(lambda _: self.analyse())
        self.multiplet.toggled.connect(lambda _: self.analyse())
        self.conditions.editingFinished.connect(self.analyse)
        f = QtWidgets.QFormLayout()
        f.addRow("Frequenz", self.nu)
        f.addRow("Bedingungen", self.conditions)
        f.addRow("Linienhöhe", self.rel)
        f.addRow(self.multiplet)
        self.x_axis = ui.axis_combo(self, {"mT": "B / mT", "G": "B / G", "g": "g-Wert"}, self.analyse,
                                    "g-Wert = hν/(μB·B) mit der eingestellten Mikrowellenfrequenz")
        self.y_axis = ui.axis_combo(self, {"int": "a. u.", "norm": "normiert"}, self.analyse)
        d = QtWidgets.QFormLayout()
        d.addRow("x-Achse", self.x_axis)
        d.addRow("y-Achse", self.y_axis)
        d.addRow(ui.auto_button(self))
        side = ui.inspector(
            ui.column(ui.button("EPR-Spektrum öffnen …", self.open_dialog,
                                "CSV/TXT: Feld (mT oder G), Signal (1. Ableitung); Bruker .DSC/.DTA oder .par/.spc", primary=True), self.name,
                      self._measurement_button()),
            ui.Section("Messung & Auswertung", f), ui.Section("Darstellung", d))

        self.table = _table(["B / mT", "g", "ΔBpp / mT", "Höhe"])
        self.info = ui.Hint()
        self.line_edit = ui.exp_text()
        self.metrics = ui.Metrics()
        bottom = ui.column(self.metrics, self.table, self.info, ui.exp_card(self.line_edit, self.exp_line),
            margins=(0, 6, 0, 0))
        vsplit = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        vsplit.addWidget(self.plot)
        vsplit.addWidget(bottom)
        vsplit.setSizes([560, 260])
        split = QtWidgets.QSplitter()
        split.addWidget(vsplit)
        split.addWidget(side)
        split.setStretchFactor(0, 1)
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(8, 6, 0, 0)
        lay.addWidget(split)

    def open_dialog(self) -> None:
        start = ui.settings().value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "EPR-Spektrum öffnen", start,
                                                     "EPR (*.csv *.txt *.dat *.asc *.dsc *.dta *.par *.spc);;Alle (*)")
        if f:
            self.open_path(Path(f))

    def _measurement_button(self) -> QtWidgets.QPushButton:
        self.spectrum = ""
        self.choose_button = ui.measurement_button(self, core)
        return self.choose_button

    def open_path(self, path: Path, name: str | None = None) -> None:
        entries = core.measurements(path)
        if name is None and entries:  # nur beim Öffnen von Hand; Sitzung und Rückgängig nennen den Namen
            name = ui.choose_measurement(self, path, entries)
            if name is None:
                return
        try:
            self.b, self.y, info = core.read(path, name)
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, tr("EPR"), tr(str(e)))
            return
        note = ""
        self._nu_assumed = not info.get("nu_ghz")
        if info.get("nu_ghz"):  # Mikrowellenfrequenz aus dem Dateikopf (Bruker)
            self.nu.setValue(info["nu_ghz"])
            self._nu_file = self.nu.value()
        elif self.nu.value() == self._nu_file:  # stammt aus der vorigen Datei: g wäre unbemerkt falsch
            note = "<br>" + tr("Keine Mikrowellenfrequenz in der Datei: Der Wert stammt aus der vorigen Messung, bitte prüfen.")
        elif self._nu_assumed:
            note = "<br>" + tr("Keine Mikrowellenfrequenz in der Datei: g-Werte beruhen auf angenommenen {a} GHz.").format(
                a=f"{self.nu.value():g}")
        self.path = path
        self.spectrum = info.get("trace", "")
        self.choose_button.setVisible(bool(entries))
        spalten = tabelle.kopf(path)
        ui.file_axes(self, *tabelle.axes("epr", spalten))
        self.name.setText(tr(f"<b>{ui.breakable(path.name)}</b><br>{self.b.min():.1f}–{self.b.max():.1f} mT, {len(self.b)} Punkte") + note + ui.column_note(path) + ui.head_note(path, spalten)
                          + ui.measurement_note(entries, self.spectrum))
        self.analyse()
        self.vb.autoRange(padding=0.08)

    def _hover(self, pos) -> None:
        if not len(self.b) or not self.plot.sceneBoundingRect().contains(pos):
            return
        p = self.vb.mapSceneToView(pos)
        if p.x() > 0:
            b = core.field_from(p.x(), self.x_axis.currentData(), self.nu.value())
            self.cursor.setText(tr(f"B = {b:.2f} mT, g = {core.g_value(b, self.nu.value()):.4f}"))
            self.cursor.setPos(p.x(), p.y())

    def set_axes(self, x: str | None = None, y: str | None = None) -> None:
        ui.select_axes(self, x, y)

    def _x(self, b):
        return core.x_values(b, self.x_axis.currentData(), self.nu.value())

    def _axes(self) -> None:
        """Nur Darstellung; g läuft wie das Feld nach rechts, also mit fallenden Werten."""
        unit, norm = self.x_axis.currentData(), self.y_axis.currentData() == "norm"
        self.vb.invertX(unit == "g")
        self.plot.setLabel("bottom", {"mT": "B / mT", "G": "B / G", "g": "g"}[unit])
        top = float(np.abs(self.y).max()) if len(self.y) else 0.0
        self.plot.getAxis("left").affine(1 / top if norm and top else 1.0)
        self.plot.setLabel("left", tr("dχ''/dB (normiert)" if norm else "dχ''/dB"))
        self.curve.setData(self._x(self.b), self.y)
        key = unit, self.nu.value() if unit == "g" else None
        if key != self._x_key:
            self._x_key = key
            self.vb.autoRange(padding=0.08)

    def analyse(self) -> None:
        for it in self._items:
            self.plot.removeItem(it)
        self._items = []
        self._axes()
        if not len(self.b):
            return
        nu = self.nu.value()
        self.ls = core.lines(self.b, self.y, nu, self.rel.value())
        self.hf = core.hyperfine(self.ls, nu) if self.multiplet.isChecked() else None
        _fill(self.table, [[f"{x.b:.3f}", f"{x.g:.4f}", f"{x.dbpp:.3f}", f"{x.amp:.3g}"] for x in self.ls])
        for x in self.ls:
            t = pg.TextItem(f"{x.g:.4f}", color=PEAK_C, anchor=(0.5, 1.4))
            t.setPos(float(self._x(x.b)), float(np.interp(x.b, self.b, self.y)) + 0.5 * x.amp)
            self.plot.addItem(t)
            self._items.append(t)
        tiles = [("g", ", ".join(f"{x.g:.4f}" for x in self.ls[:4]) if self.ls else "–")]
        if self.hf:
            tiles += [("giso", f"{self.hf.g_iso:.4f}"), ("Linien", str(self.hf.n)),
                      ("Kopplung a", f"{self.hf.a_mt:.3f} mT = {self.hf.a_mhz:.1f} MHz"),
                      ("Kernspin I (ein Kern)", f"{self.hf.spin:g}")]
        tiles.append(("Doppelintegral (rel.)", f"{core.double_integral(self.b, self.y):.4g}"))
        self.metrics.set(tiles)
        info = ["g unter dem Mauszeiger für anisotrope Spektren (g∥, g⊥)"]
        if self.hf and not self.hf.even:
            info.insert(0, "Linienabstände ungleich: mehrere Kerne oder anisotrop")
        self.info.setText(" · ".join(tr(h) for h in info))
        self.line_edit.setText(self.exp_line())

    def exp_line(self) -> str:
        return core.exp_line(self.ls, self.nu.value(), self.conditions.text(), self.hf)

    def write_pdf(self, path: Path) -> None:
        import html

        ui.write_pdf(path, self.plot, "".join([
            f"<h3>{tr('Experimentalteil')}</h3><p>{html.escape(self.exp_line())}</p>" if self.ls else "",
            f"<p>{html.escape(self.metrics.text())}</p>",
            f"<p>{html.escape(tr(self.info.text()))}</p>",
            f"<h3>{tr('Linien')}</h3>" + ui.html_table(self.table) if self.table.rowCount() else "",
        ]), self.path.name if self.path else "EPR")

    def state(self) -> dict:
        return {"path": str(self.path) if self.path else None, "spectrum": self.spectrum, "nu": self.nu.value(), "rel": self.rel.value(),
                "conditions": self.conditions.text(), "multiplet": self.multiplet.isChecked(),
                "x_axis": self.x_axis.currentData(), "y_axis": self.y_axis.currentData(),
                "axes_by_user": self.axes_by_user}

    def restore(self, s: dict, path: Path | None) -> None:
        for w, k, d in ((self.nu, "nu", 9.4), (self.rel, "rel", 0.1)):
            w.blockSignals(True)
            w.setValue(s.get(k, d))
            w.blockSignals(False)
        self.multiplet.blockSignals(True)
        self.multiplet.setChecked(s.get("multiplet", True))
        self.multiplet.blockSignals(False)
        self.conditions.setText(s.get("conditions", ""))
        if path:
            self.open_path(path, s.get("spectrum", ""))
        self.set_axes(s.get("x_axis", "mT"), s.get("y_axis", "int"))
        ui.set_by_user(self, s.get("axes_by_user", False))
        self.analyse()
