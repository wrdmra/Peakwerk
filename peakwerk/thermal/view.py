"""Thermoanalyse-Modul: TGA- bzw. DSC-Kurve (CSV/TXT) anzeigen, Stufen bzw. Peaks auswerten, Experimentalzeile, PDF."""

from __future__ import annotations

from ..i18n import tr, KeyComboBox, translated_items

from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from .. import tabelle, ui
from ..nmr.view import BLUE, PEAK_C, _fill, _table
from ..plot import make_plot
from . import core


class ThermalView(QtWidgets.QWidget):
    title = "TGA/DSC"

    def __init__(self) -> None:
        super().__init__()
        self.path: Path | None = None
        self.t = self.y = np.zeros(0)
        self.result: core.Tga | list[core.Event] | None = None
        self._items: list[pg.GraphicsObject] = []
        self.time = None  # Zeit (min) je Punkt, nur mit Zeitspalte
        self.xv = self.shown = self.t  # Plotkoordinaten
        self.axes_by_user = False
        self._unit_w = ""
        self._kinetics_state = {}
        self._kinetics_dialog = None

        self.plot, self.vb = make_plot("T / °C")
        self.vb.invertX(False)
        self.vb.fit_y = self._fit_y
        self.plot.getPlotItem().showAxis("left")
        self.curve = self.plot.plot([], [], pen=pg.mkPen(BLUE, width=1.4))

        self.name = QtWidgets.QLabel("Keine Messung geladen.")
        self.name.setObjectName("infoCard")
        self.name.setWordWrap(True)
        self.kind = KeyComboBox()
        self.kind.addItems(["TGA", "DSC"])
        self.atmosphere = KeyComboBox(editable=True)
        self.atmosphere.addItems(["N2", "Ar", "Luft", "O2"])
        self.rate = QtWidgets.QDoubleSpinBox(decimals=1, minimum=0.1, maximum=200, value=10, suffix=" K/min")
        self.mass = QtWidgets.QDoubleSpinBox(decimals=3, minimum=0, maximum=1000, value=0, suffix=" mg")
        self.mass.setToolTip(tr("Einwaage: DSC, wenn das Signal in mW vorliegt (0 = schon W/g); TGA für die Anzeige in mg"))
        self.endo_up = QtWidgets.QCheckBox("endotherm nach oben")
        self.min_loss = QtWidgets.QDoubleSpinBox(decimals=1, minimum=0.1, maximum=50, value=0.5, suffix=" %")
        self.min_loss.setToolTip(tr("TGA: kleinere Stufen werden nicht gezählt"))
        self.rel = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0.01, maximum=0.9, singleStep=0.01, value=0.1)
        self.rel.setToolTip(tr("DSC: Mindesthöhe eines Peaks (Anteil des größten)"))
        for w in (self.rate, self.mass, self.min_loss, self.rel):
            w.valueChanged.connect(lambda _: self.analyse())
        self.kind.currentTextChanged.connect(lambda _: self.analyse())
        self.endo_up.toggled.connect(lambda _: self.analyse())
        self.atmosphere.currentTextChanged.connect(lambda _: self._line())
        f = QtWidgets.QFormLayout()
        self.segment = KeyComboBox()
        self.segment.setToolTip(tr("Temperaturprogramm mit mehreren Segmenten: welches Segment ausgewertet wird "
                                "(DSC heat/cool/heat: meist das zweite Aufheizen)"))
        self.segment.currentIndexChanged.connect(self._pick)
        self.segs: list[core.Segment] = []
        self._raw = np.zeros((0, 2))
        f.addRow("Art", self.kind)
        f.addRow("Segment", self.segment)
        f.addRow("Atmosphäre", self.atmosphere)
        f.addRow("Heizrate", self.rate)
        f.addRow("min. Stufe", self.min_loss)
        f.addRow("Einwaage", self.mass)
        f.addRow(self.endo_up)
        f.addRow("Peakhöhe", self.rel)
        f.addRow(ui.button("Kinetik …", self.kinetics_dialog))
        self.form = f
        f.setRowVisible(self.segment, False)  # nur bei Mehrsegment-Programmen
        self.x_axis = ui.axis_combo(self, {"C": "T / °C", "K": "T / K", "time": "Zeit / min"}, self._axes_changed)
        self.y_axis = ui.axis_combo(self, {"percent": "Masse / %", "mg": "Masse / mg", "W/g": "Wärmestrom / W/g",
                                           "mW": "Wärmestrom / mW"}, self._axes_changed)
        self.exo = ui.axis_combo(self, {"file": "wie gemessen", "flip": "umgekehrt"}, self._axes_changed,
                                 "Nur die Darstellung; die Exo-Richtung steht an der Achse")
        self.view_form = d = QtWidgets.QFormLayout()
        d.addRow("x-Achse", self.x_axis)
        d.addRow("y-Achse", self.y_axis)
        d.addRow(ui.auto_button(self))
        d.addRow("Richtung", self.exo)
        side = ui.inspector(
            ui.column(ui.button("TGA/DSC-Messung öffnen …", self.open_dialog,
                                "CSV/TXT: Temperatur und Masse bzw. Wärmestrom (Spalten über die Kopfzeile)",
                                primary=True), self.name),
            ui.Section("Messung & Auswertung", f), ui.Section("Darstellung", d))

        self.table = _table([""])
        self.table.cellDoubleClicked.connect(self._zoom)
        self.line_edit = ui.exp_text()
        self.metrics = ui.Metrics()
        bottom = ui.column(self.metrics, self.table, ui.exp_card(self.line_edit, self.exp_line),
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
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "TGA/DSC-Messung öffnen", start,
                                                     "Thermoanalyse (*.csv *.txt *.dat *.asc);;Alle (*)")
        if f:
            self.open_path(Path(f))

    def open_path(self, path: Path, segment: int | None = None) -> None:
        try:
            raw, kind, segs = core.read(path)
            i = core.default_segment(segs) if segment is None or not 0 <= segment < len(segs) else segment
            self.t, self.y = core.cut(raw, segs[i])
            self.time = core.cut_time(raw, segs[i])
            if len(self.t) < 10:
                raise ValueError(f"Segment zu kurz in {path}")
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, tr("TGA/DSC"), tr(str(e)))
            return
        self.path, self._raw, self.segs = path, raw, segs
        self.segment.blockSignals(True)
        self.segment.clear()
        self.segment.addItems([f"{k + 1}: {s.label().replace(s.kind, tr(s.kind), 1)}" for k, s in enumerate(segs)])
        self.segment.setCurrentIndex(i)
        self.segment.blockSignals(False)
        self.form.setRowVisible(self.segment, len(segs) > 1)
        self._unit_w = core.signal_unit(path)
        self._name()
        self.kind.blockSignals(True)
        self.kind.setCurrentText(kind or core.guess_kind(self.y))
        self.kind.blockSignals(False)
        self.analyse()
        spalten = tabelle.kopf(path)
        temp = next((s for s in spalten if s.q == "temperature"), None)
        ui.file_axes(self, "K" if temp and temp.unit == "K" else None,
                     self._unit_w or None if self.kind.currentText() == "DSC" else None)
        self.vb.autoRange()

    def _name(self) -> None:
        seg = f", Segment {self.segment.currentIndex() + 1}/{len(self.segs)}" if len(self.segs) > 1 else ""
        self.name.setText(tr(f"<b>{ui.breakable(self.path.name)}</b><br>{self.t.min():.0f}–{self.t.max():.0f} °C, "
                          f"{len(self.t)} Punkte{seg}") + ui.head_note(self.path))

    def _pick(self, i: int) -> None:
        if i < 0 or i >= len(self.segs):
            return
        t, y = core.cut(self._raw, self.segs[i])
        if len(t) < 10:
            return
        self.t, self.y = t, y
        self.time = core.cut_time(self._raw, self.segs[i])
        self._name()
        self.analyse()
        self.vb.autoRange()

    def _fit_y(self) -> None:
        (a, b), _ = self.vb.viewRange()
        m = (self.xv >= a) & (self.xv <= b)
        if m.any():
            lo, hi = float(self.shown[m].min()), float(self.shown[m].max())
            pad = 0.08 * (hi - lo or 1.0)
            self.vb.setYRange(lo - pad, hi + pad, padding=0)

    def _zoom(self, row: int, _col: int = 0) -> None:
        r = self.result
        a, b = (r.steps[row].start, r.steps[row].end) if isinstance(r, core.Tga) else (r[row].onset, r[row].end)
        a, b = sorted(self._x([a, b]))
        w = b - a
        self.vb.setXRange(a - w, b + w, padding=0)
        self._fit_y()

    # ------------------------------------------------------------ Achsen (nur Darstellung)

    def set_axes(self, x: str | None = None, y: str | None = None) -> None:
        ui.select_axes(self, x, y)

    def _mass(self) -> float:
        """Einwaage, mit der das Signal normiert wird; 0, wenn die Datei es schon in W/g liefert."""
        return 0.0 if self._unit_w == "W/g" else self.mass.value()

    def _axes_changed(self) -> None:
        self.analyse()
        self.vb.autoRange()

    def _x(self, temps):
        """°C → Plotkoordinate (bei Zeitachse Minuten; Kelvin macht nur die Beschriftung)."""
        return np.interp(temps, self.t, self.time) if self.x_axis.currentData() == "time" else np.asarray(temps, float)

    def _temp(self, t: float) -> str:
        return f"{t + core.KELVIN:.1f} K" if self.x_axis.currentData() == "K" else f"{t:.1f} °C"

    def _axes(self, tga: bool) -> None:
        mass = self.mass.value()
        ui.set_available(self.x_axis, {"time": None if self.time is not None else "Die Datei hat keine Zeitspalte."})
        in_mw = self._unit_w == "mW"  # Datei in mW: ohne Einwaage nur mW, keine normierte Größe
        off = ({"W/g": "Nur für DSC", "mW": "Nur für DSC", "mg": None if mass > 0 else "Nur mit Einwaage"} if tga else
               {"percent": "Nur für TGA", "mg": "Nur für TGA", "mW": None if mass > 0 or in_mw else "Nur mit Einwaage",
                "W/g": "Nur mit Einwaage" if in_mw and mass <= 0 else None})
        ui.set_available(self.y_axis, off)
        self.view_form.setRowVisible(self.exo, not tga)
        x, unit = self.x_axis.currentData(), self.y_axis.currentData()
        self.plot.getAxis("bottom").affine(1.0, core.KELVIN if x == "K" else 0.0)
        self.plot.setLabel("bottom", {"C": "T / °C", "K": "T / K", "time": "t / min"}[x])
        if tga:
            scale = core.mass_mg(1.0, mass) if unit == "mg" else 1.0
            label, flip = tr("Masse / " + ("mg" if unit == "mg" else "%")), False
        else:
            scale = core.heat_flow(1.0, self._mass(), unit)
            flip = self.exo.currentData() == "flip"
            exo_up = self.endo_up.isChecked() == flip
            label = tr("Wärmestrom / " + unit + (" (exo ↑)" if exo_up else " (exo ↓)"))
        self.plot.getAxis("left").affine(scale)
        self.plot.setLabel("left", label)
        self.vb.invertY(flip)
        self.xv = self.time if x == "time" else self.t

    # ------------------------------------------------------------ Auswertung

    def analyse(self) -> None:
        for it in self._items:
            self.plot.removeItem(it)
        self._items = []
        if not len(self.t):
            return
        tga = self.kind.currentText() == "TGA"
        for w in (self.min_loss,):
            self.form.setRowVisible(w, tga)
        for w in (self.endo_up, self.rel):
            self.form.setRowVisible(w, not tga)
        self._axes(tga)
        if tga:
            self.shown = 100 * self.y / self.y[: max(1, len(self.y) // 200)].mean()
            self.result = r = core.tga(self.t, self.y, self.min_loss.value())
            self.table.setColumnCount(5)
            self.table.setHorizontalHeaderLabels(translated_items(["Stufe °C", "Onset °C", "DTG-Max °C", "Verlust %", "Rest danach %"]))
            rest, rows = 100.0, []
            for s in r.steps:
                rest -= s.loss
                rows.append([f"{s.start:.0f}–{s.end:.0f}", f"{s.onset:.1f}", f"{s.dtg_peak:.1f}", f"{s.loss:.2f}",
                             f"{rest:.1f}"])
                self._mark(s.dtg_peak, float(np.interp(s.dtg_peak, self.t, self.shown)), f"−{s.loss:.1f} %")
            _fill(self.table, rows)
            self.metrics.set([("Td5 %", "–" if r.td5 is None else f"{r.td5:.0f} °C"), ("Stufen", str(len(r.steps))),
                              ("Massenverlust", f"{sum(s.loss for s in r.steps):.1f} %"),
                              (f"Rest bei {r.t_end:.0f} °C", f"{r.residue:.1f} %")])
        else:
            self.shown = self.y
            self.result = ev = core.dsc(self.t, self.y, self.rate.value(), self._mass(), self.endo_up.isChecked(),
                                        self.rel.value(), self._unit_w)
            self.table.setColumnCount(5)
            self.table.setHorizontalHeaderLabels(translated_items(["Art", "Onset °C", "Peak °C", "Ende °C", "ΔH J/g"]))
            _fill(self.table, [["endotherm" if e.kind == "endo" else "exotherm", f"{e.onset:.1f}", f"{e.peak:.1f}",
                                f"{e.end:.1f}", "–" if e.enthalpy is None else f"{e.enthalpy:.1f}"] for e in ev])
            self.metrics.set([("Endotherm", ", ".join(f"{e.peak:.0f}" for e in ev if e.kind == "endo") + " °C"
                               if any(e.kind == "endo" for e in ev) else "–"),
                              ("Exotherm", ", ".join(f"{e.peak:.0f}" for e in ev if e.kind == "exo") + " °C"
                               if any(e.kind == "exo" for e in ev) else "–")]
                             + [(f"ΔH ({e.peak:.0f} °C)", f"{e.enthalpy:.1f} J/g") for e in ev if e.enthalpy is not None][:3]
                             + ([("ΔH", tr("– (Einwaage fehlt: Signal in mW)"))]
                                if self._unit_w == "mW" and self.mass.value() <= 0 else []))
            for e in ev:
                self._mark(e.peak, float(np.interp(e.peak, self.t, self.y)), self._temp(e.peak))
                for x in self._x([e.onset, e.end]):
                    ln = pg.InfiniteLine(x, pen=pg.mkPen(PEAK_C, width=1, style=QtCore.Qt.PenStyle.DashLine))
                    self.plot.addItem(ln)
                    self._items.append(ln)
        order = np.argsort(self.xv, kind="stable")
        self.curve.setData(self.xv[order], self.shown[order])
        self._line()

    def _mark(self, x: float, y: float, text: str) -> None:
        t = pg.TextItem(text, color=PEAK_C, anchor=(-0.1, 0.5))
        t.setPos(float(self._x(x)), y)
        self.plot.addItem(t)
        self._items.append(t)

    def _kinetics_rows(self):
        from .. import series
        row = max(0,self.table.currentRow())
        target = None
        kind = self.kind.currentText()
        event_kind = None
        if isinstance(self.result,core.Tga) and row < len(self.result.steps):
            target = self.result.steps[row].dtg_peak
        elif isinstance(self.result,list) and row < len(self.result):
            target = self.result[row].peak
            event_kind = self.result[row].kind
        data = getattr(self.window(),"series",{})
        rows = []
        for sample in data.get("samples",[]):
            r = sample.get("results",{}).get("thermal",{})
            if sample.get("excluded") or r.get("kind")!=kind:
                continue
            candidates = [s[3] for s in r.get("steps",[])] if kind=="TGA" else [e[2] for e in r.get("events",[]) if event_kind is None or e[0]==event_kind]
            if candidates:
                temp = min(candidates,key=lambda t:abs(t-target)) if target is not None else candidates[0]
                rate = series.template_for(data,sample).get("thermal",{}).get("rate")
                if rate:
                    rows.append((rate,temp+273.15))
        if not rows and target is not None:
            rows.append((self.rate.value(),target+273.15))
        if not rows:
            raise ValueError("Keine Peaktemperaturen vorhanden.")
        # shortcut: nächste Peaktemperatur gleicher Art; Zuordnung bei überlappenden Reaktionen manuell in der Tabelle prüfen.
        return rows,{},None

    def kinetics_dialog(self):
        from ..tabledialog import TableFitDialog, _spin
        from . import kinetics
        if self._kinetics_dialog is not None:
            self._kinetics_dialog.show()
            return self._kinetics_dialog
        def compute(rows,p):
            dialog.fits = None
            dialog.plot.clear()
            dialog.ozawa_plot.clear()
            if not np.isfinite(rows).all():
                raise ValueError("Heizraten und Temperaturen müssen endlich sein.")
            beta,temp = rows.T
            kiss,oz = kinetics.kissinger(beta,temp),kinetics.ozawa(beta,temp)
            x = 1/temp
            y1,y2 = np.log(beta/temp**2),np.log(beta)
            xx = np.array([x.min(),x.max()])
            errors = []
            dialog.ozawa_plot.clear()
            for fit,y,factor in ((kiss,y1,1.),(oz,y2,1.052)):
                slope = -fit.ea_kj*1000*factor/kinetics.R
                residual = y-(slope*x+fit.intercept)
                sd = np.sqrt(np.dot(residual,residual)/(len(x)-2)/np.sum((x-x.mean())**2))
                errors.append(sd*kinetics.R/(1000*factor))
            slope2 = -oz.ea_kj*1000*1.052/kinetics.R
            dialog.ozawa_plot.plot(x,y2,pen=None,symbol="o")
            dialog.ozawa_plot.plot(xx,slope2*xx+oz.intercept,pen=pg.mkPen("#e67e22",width=2))
            dialog.fits = (kiss,oz)
            text = f"Kissinger: Eₐ = {kiss.ea_kj:.3f} ± {errors[0]:.3f} kJ/mol (R² = {kiss.r2:.4f})<br>Ozawa: Eₐ = {oz.ea_kj:.3f} ± {errors[1]:.3f} kJ/mol (R² = {oz.r2:.4f})"
            return text,dict(x=x,y=y1,fx=xx,fy=-kiss.ea_kj*1000/kinetics.R*xx+kiss.intercept,xlabel="1/T (K⁻¹)",ylabel="ln(β/T²)")
        params = [("melt",tr("ΔH Schmelzen (J/g)"),_spin(0,0,10000,2)),
                  ("standard",tr("ΔH 100 % kristallin (J/g)"),_spin(100,0,10000,2)),
                  ("cold",tr("ΔH Kaltkristallisation (J/g)"),_spin(0,0,10000,2)),
                  ("filler",tr("Füllstoffanteil"),_spin(0,0,1,3))]
        class KineticsDialog(TableFitDialog):
            def calculate_crystallinity(self):
                try:
                    self.crystallinity = kinetics.crystallinity(*(self.params[k].value() for k in ("melt","standard","cold","filler")))
                    self.crystal_result.setText(f"{tr('Kristallinität')} = {self.crystallinity:.2f} %")
                except ValueError as exc:
                    self.crystallinity = None
                    self.crystal_result.setText(tr(str(exc)))
        dialog = KineticsDialog("Kinetik …",["β (K/min)","Tp (K)"],params,compute,
                                tr("Peaktemperaturen in Kelvin eingeben."),self)
        dialog.fits = None
        dialog.crystallinity = None
        dialog.plot.setTitle("Kissinger")
        dialog.ozawa_plot = pg.PlotWidget(background="w")
        dialog.ozawa_plot.setTitle("Ozawa")
        dialog.ozawa_plot.setLabel("bottom","1/T (K⁻¹)")
        dialog.ozawa_plot.setLabel("left","ln β")
        right = dialog.layout().itemAt(1).layout()
        right.insertWidget(1,dialog.ozawa_plot,1)
        left = dialog.layout().itemAt(0).layout()
        dialog.crystal_result = QtWidgets.QLabel()
        dialog.crystal_result.setWordWrap(True)
        left.addWidget(ui.button("Kristallinität berechnen",dialog.calculate_crystallinity))
        left.addWidget(dialog.crystal_result)
        dialog.set_source(self._kinetics_rows)
        if self._kinetics_state:
            dialog.restore(self._kinetics_state)
        else:
            if isinstance(self.result,list):
                row=max(0,self.table.currentRow())
                if row<len(self.result) and self.result[row].kind=="endo" and self.result[row].enthalpy is not None:
                    dialog.params["melt"].setValue(self.result[row].enthalpy)
            if self.result is not None:
                dialog.import_measurements()
        self._kinetics_dialog = dialog
        from ..i18n import translate_tree
        translate_tree(dialog)
        dialog.resize(940,680)
        dialog.show()
        return dialog

    def _line(self) -> None:
        self.line_edit.setText(self.exp_line())

    def exp_line(self) -> str:
        r = self.result
        if isinstance(r, core.Tga):
            return core.tga_line(r, self.atmosphere.currentText().strip(), self.rate.value())
        return core.dsc_line(r or [], self.rate.value())

    def write_pdf(self, path: Path) -> None:
        import html

        ui.write_pdf(path, self.plot, "".join([
            f"<h3>{tr('Experimentalteil')}</h3><p>{html.escape(self.exp_line())}</p>" if self.exp_line() else "",
            f"<p>{tr(self.kind.currentText())}, {tr('Atmosphäre')} {html.escape(tr(self.atmosphere.currentText()))}, "
            f"{tr('Heizrate')} {self.rate.value():g} K/min</p>",
            f"<p>{html.escape(self.metrics.text())}</p>",
            f"<h3>{tr('Ergebnis')}</h3>" + ui.html_table(self.table) if self.table.rowCount() else "",
        ]), self.path.name if self.path else "TGA/DSC")

    # ------------------------------------------------------------ Sitzung

    def state(self) -> dict:
        return {"path": str(self.path) if self.path else None, "kind": self.kind.currentText(),
                "segment": self.segment.currentIndex(),
                "atmosphere": self.atmosphere.currentText(), "rate": self.rate.value(), "mass": self.mass.value(),
                "x_axis": self.x_axis.currentData(), "y_axis": self.y_axis.currentData(), "exo": self.exo.currentData(),
                "axes_by_user": self.axes_by_user,
                "endo_up": self.endo_up.isChecked(), "min_loss": self.min_loss.value(), "rel": self.rel.value(),
                "kinetics": self._kinetics_dialog.state() if self._kinetics_dialog else self._kinetics_state}

    def restore(self, s: dict, path: Path | None) -> None:
        self._kinetics_state = s.get("kinetics", {})
        if self._kinetics_dialog:
            self._kinetics_dialog.close()
            self._kinetics_dialog.deleteLater()
            self._kinetics_dialog = None
        for w, k, default in ((self.rate, "rate", 10.0), (self.mass, "mass", 0.0), (self.min_loss, "min_loss", 0.5),
                              (self.rel, "rel", 0.1)):
            w.blockSignals(True)
            w.setValue(s.get(k, default))
            w.blockSignals(False)
        self.endo_up.blockSignals(True)
        self.endo_up.setChecked(s.get("endo_up", False))
        self.endo_up.blockSignals(False)
        self.atmosphere.setCurrentText(s.get("atmosphere", "N2"))
        if path:
            self.open_path(path, s.get("segment"))
            self.kind.setCurrentText(s.get("kind", self.kind.currentText()))
        for combo in (self.x_axis, self.y_axis, self.exo):
            combo.setCurrentIndex(0)  # alte Sitzung: Vorgabe
        self.analyse()
        self.set_axes(s.get("x_axis"), s.get("y_axis"))
        self.exo.setCurrentIndex(max(0, self.exo.findData(s.get("exo"))))
        ui.set_by_user(self, s.get("axes_by_user", False))
