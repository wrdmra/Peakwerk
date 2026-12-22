"""Raman-Modul: Spektrum mit Basislinie, Banden mit Zuordnung, D/G-Verhältnis, Experimentalzeile, PDF."""

from __future__ import annotations

from ..verrechnen_view import CorrectionMixin
from ..i18n import tr, KeyComboBox

from collections.abc import Callable
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from .. import tabelle, ui
from ..nmr.view import BLUE, PEAK_C, _fill, _table
from ..plot import make_plot
from . import core


class RamanView(QtWidgets.QWidget, CorrectionMixin):
    title = "Raman"
    calc_kind = "raman"

    def __init__(self) -> None:
        super().__init__()
        self.init_baseline()
        self.path: Path | None = None
        self.x = self.y = self.yc = np.zeros(0)
        self.bs: list[core.Band] = []
        self.c: dict | None = None
        self.ir_note = ""
        self._marks: list[pg.TextItem] = []
        self.ir_bands: Callable[[], list[float]] = lambda: []  # setzt das Hauptfenster (Peaks aus dem IR-Reiter)

        self._from_nm = False
        self.axes_by_user = False  # True: Achsen selbst gewählt, keine Vorauswahl mehr aus der Datei
        self._scale = 1.0
        self._axes: tuple = ()
        self.y_axis = ui.axis_combo(self, {"int": "Intensität a. u.", "norm": "normiert"}, self.analyse)
        self.x_axis = ui.axis_combo(self, {"cm-1": "Verschiebung / cm⁻¹", "nm": "Wellenlänge / nm"}, self.analyse,
                                    "Wellenlänge des Streulichts aus der Laserwellenlänge; nur die Achse wird "
                                    "umgerechnet, die Intensitäten bleiben unverändert")

        self.plot, self.vb = make_plot("Raman-Verschiebung / cm⁻¹")
        self.vb.invertX(False)
        self.plot.getPlotItem().showAxis("left")
        self.plot.setLabel("left", tr("Intensität / a. u."))
        self.raw = self.plot.plot([], [], pen=pg.mkPen("#b8c4d6", width=1))
        self.base = self.plot.plot([], [], pen=pg.mkPen("#9aa5b5", width=1, style=QtCore.Qt.PenStyle.DashLine))
        self.curve = self.plot.plot([], [], pen=pg.mkPen(BLUE, width=1.4))
        self.init_calc()

        self.name = QtWidgets.QLabel("Kein Raman-Spektrum geladen.")
        self.name.setObjectName("infoCard")
        self.name.setWordWrap(True)
        self.laser = KeyComboBox(editable=True)
        self.laser.addItems(["532", "633", "785", "1064", "488", "514"])
        self.laser.setToolTip(tr("Anregungswellenlänge in nm"))
        self.conditions = QtWidgets.QLineEdit(placeholderText="z. B. solid, 10 mW, 10 × 10 s")
        self.use_base = QtWidgets.QCheckBox("Basislinie abziehen (Fluoreszenz)")
        self.use_base.setChecked(True)
        self.width = QtWidgets.QDoubleSpinBox(decimals=0, minimum=20, maximum=2000, value=150, suffix=" cm⁻¹")
        self.width.setToolTip(tr("Breiter als jede Bande; kleiner = Basislinie folgt stärker"))
        self.lo = QtWidgets.QDoubleSpinBox(decimals=0, minimum=0, maximum=4000, value=100, suffix=" cm⁻¹")
        self.rel = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0.01, maximum=0.9, singleStep=0.01, value=0.05)
        self.rel.setToolTip(tr("Mindest-Prominenz einer Bande (Anteil der stärksten)"))
        for w in (self.width, self.lo, self.rel):
            w.valueChanged.connect(lambda _: self.analyse())
        self.use_base.toggled.connect(lambda _: self.analyse())
        self.laser.currentTextChanged.connect(lambda _: self._laser_changed())
        self.conditions.editingFinished.connect(self.analyse)
        f = QtWidgets.QFormLayout()
        f.addRow("Laser (nm)", self.laser)
        f.addRow("Bedingungen", self.conditions)
        f.addRow(self.use_base)
        f.addRow("Fensterbreite", self.width)
        f.addRow("Banden ab", self.lo)
        f.addRow("Prominenz", self.rel)
        f.addRow(ui.button("Peakanpassung …", self.open_peakfit, "Banden mit Voigt/Gauß/Lorentz anpassen"))
        f.addRow(self.baseline_buttons())
        f.addRow(ui.button("Verrechnen …", self.open_calc,
                           "Lösungsmittel oder Leerprobe abziehen; die Datei bleibt unverändert"))
        f.addRow(ui.button(tr('Entfalten …'), self.open_deconvolution))
        g = QtWidgets.QFormLayout()
        g.addRow("y-Achse", self.y_axis)
        g.addRow("x-Achse", self.x_axis)
        g.addRow(ui.auto_button(self))
        side = ui.inspector(
            ui.column(ui.button("Raman-Spektrum öffnen …", self.open_dialog,
                                "CSV/TXT: Raman-Verschiebung (cm⁻¹), Intensität", primary=True), self.name),
            ui.Section("Messung & Auswertung", f), ui.Section("Darstellung", g))

        self.table = _table(["ν̃ / cm⁻¹", "I rel.", "", "FWHM / cm⁻¹", "IR / cm⁻¹", "typische Zuordnung"])
        self.table.cellDoubleClicked.connect(self._zoom)
        self.info = ui.Hint()
        self.line_edit = ui.exp_text()
        self.metrics = ui.Metrics()
        bottom = ui.column(self.metrics, self.table, self.info, self.calc_hint, ui.exp_card(self.line_edit, self.exp_line),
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

    def open_dialog(self) -> None:
        start = ui.settings().value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Raman-Spektrum öffnen", start,
                                                     "Raman (*.csv *.txt *.dat *.asc *.spc *.jdx *.dx *.jcamp);;Alle (*)")
        if f:
            self.open_path(Path(f))

    def open_path(self, path: Path) -> None:
        try:
            self.x, self.y = core.load(path, self._laser())
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, tr("Raman"), tr(str(e)))
            return
        self.reset_baseline()
        self.path = path
        spalten = tabelle.kopf(path)
        note = ""
        self._from_nm = bool(spalten) and spalten[0].q == "wavelength" and not core.file_laser(path)
        if self._from_nm:
            note = "<br>" + tr("Verschiebung aus λ mit dem eingestellten Laser ({a} nm) berechnet.").format(a=f"{self._laser():g}")
        ui.file_axes(self, *tabelle.axes("raman", spalten))
        self._axes = ()
        self.name.setText(tr(f"<b>{ui.breakable(path.name)}</b><br>{self.x.min():.0f}–{self.x.max():.0f} cm⁻¹, {len(self.x)} Punkte"
                          + (f"<br>{h}" if (h := core.hint(path)) else "")) + ui.column_note(path) + ui.head_note(path, spalten) + note)
        self.analyse()

    def _zoom(self, row: int, _col: int = 0) -> None:
        nu = self.bs[row].nu
        ends = self._x([nu - 80, nu + 80])
        self.vb.setXRange(float(ends.min()), float(ends.max()), padding=0)

    def set_axes(self, x: str | None = None, y: str | None = None) -> None:
        ui.select_axes(self, x, y)

    def _x_unit(self) -> str:
        """„nm“ nur mit Laserwellenlänge, deren Wellenzahl über der größten Verschiebung liegt."""
        laser = self._laser()
        ok = laser > 0 and 1e7 / laser > (float(self.x.max()) if len(self.x) else 0.0)
        ui.set_available(self.x_axis, {"nm": "" if ok else "Braucht die Laserwellenlänge"})
        return self.x_axis.currentData()

    def _x(self, shift):
        return core.scattered_nm(shift, self._laser()) if self._x_unit() == "nm" else np.asarray(shift, float)

    def plot_xy(self, x, y):
        """(Verschiebung cm⁻¹, Intensität) → Koordinaten der gewählten Achsen, auch für Peakanpassung."""
        return self._x(x), np.asarray(y, float) / self._scale

    def load_reference(self, path: Path, name: str):
        return core.load(path, self._laser())

    def open_peakfit(self) -> None:
        from ..peakfit_view import open_peakfit

        open_peakfit(self, self.x, self.yc, [{"x0": b.nu, "height": float(np.interp(b.nu, self.x, self.yc)),
                                              "width": b.fwhm or 15.0} for b in self.bs])

    def _laser_changed(self) -> None:
        if self._from_nm and self.path and self._laser() > 0:  # Verschiebung hängt am eingestellten Laser
            calc, blank = self.calc, self.blank  # das Rezept gehört weiter zu dieser Messung
            self.open_path(self.path)
            self.calc, self.blank = calc, blank
            self.recompute()
        else:
            self.analyse()

    def _laser(self) -> float:
        try:
            return float(self.laser.currentText().replace(",", "."))
        except ValueError:
            return 0.0

    def baseline_changed(self):
        self.analyse()

    def analyse(self) -> None:
        for t in self._marks:
            self.plot.removeItem(t)
        self._marks = []
        if not len(self.x):
            return
        if self.baseline_config:
            from .. import baseline
            self.yc, b = baseline.subtract(self.x,self.y,**self.baseline_config)
            back = (self.y, b)
        elif self.use_base.isChecked():
            b = core.baseline(self.x, self.y, self.width.value())
            self.yc = self.y - b
            back = (self.y, b)
        else:
            self.yc = self.y
            back = None
        unit, yunit = self._x_unit(), self.y_axis.currentData()
        inside = self.yc[self.x >= self.lo.value()]
        self._scale = (float(inside.max(initial=0.0)) or 1.0) if yunit == "norm" else 1.0
        for item, values in zip((self.raw, self.base), back or (None, None)):
            item.setData(*(([], []) if values is None else self.plot_xy(self.x, values)))
        self.curve.setData(*self.plot_xy(self.x, self.yc))
        self.plot.setLabel("left", tr("Intensität (normiert)" if yunit == "norm" else "Intensität / a. u."))
        self.plot.setLabel("bottom", tr(core.X_UNITS[unit]))
        self.bs = core.bands(self.x, self.yc, self.lo.value(), self.rel.value())
        ir, self.ir_note = core.ir_compare(self.bs, self.ir_bands())
        _fill(self.table, [[f"{b.nu:.0f}", f"{100 * b.rel:.0f}", b.label, "–" if b.fwhm is None else f"{b.fwhm:.0f}",
                            "–" if i is None else f"{i:.0f}", ", ".join(map(tr, core.assign(b.nu).split(", ")))] for b, i in zip(self.bs, ir)])
        for b in self.bs:
            t = pg.TextItem(f"{b.nu:.0f}" + ("" if unit == "cm-1" else " cm⁻¹"), color=PEAK_C, anchor=(0.5, 1.2))
            t.setPos(*map(float, self.plot_xy(b.nu, np.interp(b.nu, self.x, self.yc))))
            self.plot.addItem(t, ignoreBounds=True)
            self._marks.append(t)
        self.c = core.carbon(self.x, self.yc)
        tiles = [("Stärkste Banden", ", ".join(f"{b.nu:.0f}" for b in sorted(self.bs, key=lambda b: -b.rel)[:4])
                  + " cm⁻¹" if self.bs else "–")]
        if self.c:
            tiles += [("D / G", f"{self.c['D']:.0f} / {self.c['G']:.0f} cm⁻¹"), ("ID/IG (Höhen)", f"{self.c['ID/IG']:.2f}")]
            if "I2D/IG" in self.c:
                tiles += [("2D", f"{self.c['2D']:.0f} cm⁻¹"), ("I2D/IG (Höhen)", f"{self.c['I2D/IG']:.2f}")]
        self.metrics.set(tiles)
        self.info.setText(tr(self.ir_note) + ("." if self.ir_note else ""))
        self.line_edit.setText(self.exp_line())
        self.draw_calc()
        axes = (unit, yunit, self._laser() if unit == "nm" else 0)
        if axes != self._axes:
            self._axes = axes
            for dlg in (getattr(self, "_peakfit", None), getattr(self, "_deconvolution", None)):
                if dlg is not None:
                    dlg._clear_items()  # Fitkurven lägen noch in den alten Achsen
            self.vb.autoRange(padding=0.08)

    def showEvent(self, e) -> None:  # IR kann inzwischen ausgewertet sein
        super().showEvent(e)
        self.analyse()

    def exp_line(self) -> str:
        s = core.exp_line(self.bs, self._laser(), self.conditions.text())
        if s and self.c:
            s = s.rstrip(".") + f"; ID/IG = {self.c['ID/IG']:.2f}."
        return s

    def write_pdf(self, path: Path) -> None:
        import html

        ui.write_pdf(path, self.plot, "".join([
            f"<h3>{tr('Experimentalteil')}</h3><p>{html.escape(self.exp_line())}</p>" if self.bs else "",
            f"<p>{html.escape(self.metrics.text())}</p>",
            f"<p>{html.escape(tr(self.info.text()))}</p>" if self.info.text() else "",
            "".join(f"<p>{html.escape(line)}</p>" for line in self.calc_lines()),
            f"<h3>{tr('Banden')}</h3>" + ui.html_table(self.table) if self.table.rowCount() else "",
        ]), self.path.name if self.path else "Raman")

    def state(self) -> dict:
        return {"baseline_config": self.baseline_config, "deconvolution": self.deconvolution_config, "path": str(self.path) if self.path else None, "laser": self.laser.currentText(),
                "conditions": self.conditions.text(), "base": self.use_base.isChecked(), "width": self.width.value(),
                "lo": self.lo.value(), "rel": self.rel.value(),
                "x_axis": self.x_axis.currentData(), "y_axis": self.y_axis.currentData(),
                "axes_by_user": self.axes_by_user, **self.calc_state()}

    def restore(self, s: dict, path: Path | None, blank: Path | None = None) -> None:
        for w, k, d in ((self.width, "width", 150.0), (self.lo, "lo", 100.0), (self.rel, "rel", 0.05)):
            w.blockSignals(True)
            w.setValue(s.get(k, d))
            w.blockSignals(False)
        for w in (self.use_base, self.laser):
            w.blockSignals(True)
        self.use_base.setChecked(s.get("base", True))
        self.laser.setCurrentText(s.get("laser", "532"))
        for w in (self.use_base, self.laser):
            w.blockSignals(False)
        self.conditions.setText(s.get("conditions", ""))
        ui.pick(self.x_axis, s.get("x_axis", "cm-1"))
        ui.pick(self.y_axis, s.get("y_axis", "int"))
        self.axes_by_user = True  # die gespeicherten Achsen gelten, nicht die der Datei
        if path:
            self.open_path(path)
        ui.set_by_user(self, s.get("axes_by_user", False))
        self.restore_calc(s, blank)
        self.restore_baseline(s)
        self.analyse()
