"""CV-Modul: Cyclovoltammogramm anzeigen, Redoxpaare (E1/2, ΔEp, ipc/ipa), Fc/Fc⁺-Bezug, HOMO/LUMO, PDF."""

from __future__ import annotations

from ..i18n import tr, KeyComboBox

from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from .. import tabelle, ui
from ..nmr.view import BLUE, PEAK_C, _fill, _table
from ..plot import make_plot
from . import core


class CvView(QtWidgets.QWidget):
    title = "CV"

    def __init__(self) -> None:
        super().__init__()
        self.path: Path | None = None
        self.e = self.i = np.zeros(0)
        self.pk: list[core.Peak] = []
        self.cs: list[core.Couple] = []
        self._items: list[pg.GraphicsObject] = []
        self._diffusion_state = {}
        self._diffusion_dialog = None
        self.i_factor: float | None = None  # Stromwerte der Datei → A; None: Datei nennt keine Einheit
        self.axes_by_user = False

        self.plot, self.vb = make_plot("E / V")
        self.vb.invertX(False)
        self.plot.getPlotItem().showAxis("left")
        self.plot.setLabel("left", tr("I"))
        self.curve = self.plot.plot([], [], pen=pg.mkPen("#b8c4d6", width=1))  # alle Zyklen blass
        self.cycle_curve = self.plot.plot([], [], pen=pg.mkPen(BLUE, width=1.5))

        self.name = QtWidgets.QLabel("Kein Voltammogramm geladen.")
        self.name.setObjectName("infoCard")
        self.name.setWordWrap(True)
        self.conditions = QtWidgets.QLineEdit(placeholderText="z. B. 0.1 M nBu4NPF6, CH2Cl2")
        self.rate = QtWidgets.QDoubleSpinBox(decimals=0, minimum=1, maximum=100000, value=100, suffix=" mV/s")
        self.cycle = QtWidgets.QSpinBox(minimum=1, maximum=100, value=1)
        self.cycle.setToolTip(tr("Ausgewerteter Zyklus (Hin- und Rücklauf)"))
        self.rel = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0.01, maximum=0.9, singleStep=0.01, value=0.1)
        self.rel.setToolTip(tr("Mindesthöhe eines Peaks (Anteil des gesamten Strombereichs)"))
        self.ref = QtWidgets.QDoubleSpinBox(decimals=3, minimum=-5, maximum=5, singleStep=0.01, value=0.0, suffix=" V")
        self.ref.setToolTip(tr("E1/2 von Ferrocen im selben Aufbau; 0 = Potentiale wie gemessen"))
        self.ref_name = KeyComboBox(editable=True)
        self.ref_name.addItems(["Fc/Fc⁺", "Ag/AgCl", "SCE", "Ag/Ag⁺", "NHE"])
        self.offset = QtWidgets.QDoubleSpinBox(decimals=2, minimum=4.0, maximum=5.5, singleStep=0.1, value=4.8,
                                               suffix=" eV")
        self.offset.setToolTip(tr("Energieniveau von Fc/Fc⁺ gegen Vakuum (4,8 eV üblich, auch 5,1 eV)"))
        for w in (self.rate, self.rel, self.ref, self.offset):
            w.valueChanged.connect(lambda _: self.analyse())
        self.cycle.valueChanged.connect(lambda _: self.analyse())
        self.conditions.editingFinished.connect(self.analyse)
        self.ref_name.currentTextChanged.connect(lambda _: self.analyse())
        f = QtWidgets.QFormLayout()
        f.addRow("Bedingungen", self.conditions)
        f.addRow("Vorschub", self.rate)
        f.addRow("Zyklus", self.cycle)
        f.addRow("Peakhöhe", self.rel)
        f.addRow(ui.button("Diffusionskoeffizient …", self.diffusion_dialog))
        g = QtWidgets.QFormLayout()
        g.addRow("E1/2 (Fc)", self.ref)
        g.addRow("Bezug", self.ref_name)
        g.addRow(ui.button("Gewähltes Paar ist Ferrocen", self._pair_as_ref,
                           "Internes Ferrocen: E1/2 des markierten Paars als Bezug (0 V vs Fc/Fc⁺)"))
        g.addRow("Fc-Niveau", self.offset)
        self.x_axis = ui.axis_combo(self, {"V": "E / V", "mV": "E / mV"}, self.analyse)
        self.y_axis = ui.axis_combo(self, {"auto": "I (automatisch)", "A": "I / A", "mA": "I / mA", "uA": "I / µA",
                                           "nA": "I / nA", "mA/cm2": "Stromdichte / mA cm⁻²"}, self.analyse)
        self.convention = ui.axis_combo(self, {"iupac": "IUPAC (anodisch positiv)", "us": "US (kathodisch positiv)"},
                                        self.analyse, "US: positive Potentiale links, kathodischer Strom nach oben")
        self.area = QtWidgets.QDoubleSpinBox(decimals=4, minimum=0, maximum=1000, value=0, suffix=" cm²")
        self.area.setToolTip(tr("Elektrodenfläche für die Stromdichte (0 = unbekannt)"))
        self.area.valueChanged.connect(lambda _: self.analyse())
        d = QtWidgets.QFormLayout()
        d.addRow("x-Achse", self.x_axis)
        d.addRow("y-Achse", self.y_axis)
        d.addRow(ui.auto_button(self))
        d.addRow("Konvention", self.convention)
        d.addRow("Elektrodenfläche", self.area)
        side = ui.inspector(
            ui.column(ui.button("Voltammogramm öffnen …", self.open_dialog,
                                "CSV/TXT: Potential, Strom (Spalten über die Kopfzeile; mV wird erkannt)",
                                primary=True), self.name),
            ui.Section("Messung", f), ui.Section("Bezugselektrode & Niveaus", g),
            ui.Section("Darstellung", d))

        self.table = _table(["Epa / V", "Epc / V", "E1/2 / V", "ΔEp / mV", "ipc/ipa", "Art"])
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
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Voltammogramm öffnen", start,
                                                     "Voltammogramm (*.csv *.txt *.dat *.asc *.xlsx *.dta *.mpt);;Alle (*)")
        if f:
            self.open_path(Path(f))

    def open_path(self, path: Path) -> None:
        try:
            self.e, self.i = core.load(path)
            self.i_factor = core.current_factor(path)
            pairs = core.column_pairs(path)
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, tr("CV"), tr(str(e)))
            return
        self.path = path
        n = max(1, len(core.sweeps(self.e)) // 2)
        self.name.setText(tr(f"<b>{ui.breakable(path.name)}</b><br>{self.e.min():.2f} bis {self.e.max():.2f} V, {n} Zyklus/Zyklen") + ui.head_note(path)
                          + ("<br>" + tr("{n} Potential/Strom-Paare in der Datei; gelesen wird nur das erste.").format(n=pairs)
                             if pairs > 1 else ""))
        ui.file_axes(self, *tabelle.axes("cv", tabelle.kopf(path)))
        self.cycle.setMaximum(n)
        self.curve.setData(self.e, self.i)
        self.analyse()
        self.vb.autoRange(padding=0.1)  # Platz für die Peakbeschriftungen

    def _pair_as_ref(self) -> None:
        r = self.table.currentRow()
        if 0 <= r < len(self.cs) and self.cs[r].e_half is not None:
            self.ref_name.setCurrentText("Fc/Fc⁺")
            self.ref.setValue(self.cs[r].e_half)
        else:
            QtWidgets.QMessageBox.information(self, tr("CV"), tr("Zuerst ein reversibles Paar in der Tabelle markieren."))

    def set_axes(self, x: str | None = None, y: str | None = None) -> None:
        ui.select_axes(self, x, y)

    def _axes(self) -> float:
        """Achsen beschriften und spiegeln (Daten bleiben in V und Dateieinheit); Rückgabe: Faktor V → Anzeige."""
        factor, area = self.i_factor, self.area.value()
        why = None if factor is not None else "Die Datei nennt keine Stromeinheit."
        ui.set_available(self.y_axis, {"A": why, "mA": why, "uA": why, "nA": why,
                                       "mA/cm2": why or (None if area > 0 else "Nur mit Elektrodenfläche")})
        a = 1000.0 if self.x_axis.currentData() == "mV" else 1.0
        ref, name = self.ref.value(), self.ref_name.currentText().strip()
        self.plot.getAxis("bottom").affine(a, -a * ref)
        self.plot.setLabel("bottom", "E / " + self.x_axis.currentData()
                           + (f" vs. {name}" if name and (ref or name != "Fc/Fc⁺") else ""))
        unit, scale, label = self.y_axis.currentData(), 1.0, "I"
        if factor is not None:
            if unit == "auto":
                unit = core.auto_unit(float(np.abs(self.i).max(initial=0)) * factor)
            unit = {"uA": "µA", "mA/cm2": "mA cm⁻²"}.get(unit, unit)
            scale = core.current_scale(unit, factor, area)
            label = f"j / {unit}" if unit == "mA cm⁻²" else f"I / {unit}"
        us = self.convention.currentData() == "us"
        self.plot.getAxis("left").affine(-scale if us else scale)
        self.plot.setLabel("left", tr(label + (" (kathodisch positiv)" if us else "")))
        self.vb.invertX(us)
        self.vb.invertY(us)
        return a

    def analyse(self) -> None:
        for it in self._items:
            self.plot.removeItem(it)
        self._items = []
        a = self._axes()
        if not len(self.e):
            return
        sw = core.sweeps(self.e)
        k = 2 * (self.cycle.value() - 1)
        sel = sw[k:k + 2] or sw[:2]
        idx = np.r_[sel[0].start:sel[-1].stop]
        self.cycle_curve.setData(self.e[idx], self.i[idx])
        self.pk = core.peaks(self.e, self.i, self.rel.value(), self.cycle.value())
        self.cs = core.couples(self.pk)
        ref = self.ref.value()
        v = lambda x: "–" if x is None else f"{round(x - ref, 3) + 0.0:.3f}"  # noqa: E731 – kein „-0.000“
        _fill(self.table, [[v(c.epa), v(c.epc), v(c.e_half), "–" if c.dep_mv is None else f"{c.dep_mv:.0f}",
                            "–" if c.ratio is None else f"{c.ratio:.2f}", c.kind] for c in self.cs])
        up = self.convention.currentData() == "iupac"  # anodische Peaks oben
        for p in self.pk:
            t = pg.TextItem(f"{a * (p.e - ref):.{0 if a > 1 else 2}f}", color=PEAK_C,
                            anchor=(0.5, 1.3) if p.anodic == up else (0.5, -0.3))
            seg = [s for s in sel if (self.e[s][-1] > self.e[s][0]) == p.anodic]
            if seg:
                es, cur = self.e[seg[0]], self.i[seg[0]]
                t.setPos(p.e, float(cur[int(np.argmin(np.abs(es - p.e)))]))
            self.plot.addItem(t)
            self._items.append(t)
        homo, lumo = core.frontier(self.pk, self.offset.value(), ref)
        tiles = [("E1/2", ", ".join(f"{c.e_half - ref:.2f}" for c in self.cs if c.e_half is not None) + " V"
                  if any(c.e_half is not None for c in self.cs) else "–")]
        rev = [c for c in self.cs if c.dep_mv is not None]
        if rev:
            tiles.append(("ΔEp", ", ".join(f"{c.dep_mv:.0f}" for c in rev) + " mV"))
        fc = self.ref_name.currentText().startswith("Fc")
        if fc:
            if homo is not None:
                tiles.append(("E_HOMO (Ox.-Onset)", f"{homo:.2f} eV"))
            if lumo is not None:
                tiles.append(("E_LUMO (Red.-Onset)", f"{lumo:.2f} eV"))
            if homo is not None and lumo is not None:
                tiles.append(("Elektrochem. Bandlücke", f"{lumo - homo:.2f} eV"))
        self.metrics.set(tiles)
        self.info.setText("" if fc else tr("HOMO/LUMO erst mit Bezug Fc/Fc⁺."))
        self.line_edit.setText(self.exp_line())

    def _diffusion_rows(self):
        if not len(self.e):
            raise ValueError("Kein Voltammogramm geladen.")
        # shortcut: pro Zyklus nur explizite CSV-Vorschübe übernehmen; Gerätemetadaten bei Bedarf nachrüsten.
        # Fehlen sie, wird der eingestellte Vorschub zur manuellen Kontrolle vorgeschlagen.
        rates = None
        factor = self.i_factor or 1.0
        if self.path and self.path.suffix.lower() in (".csv", ".txt", ".asc", ".dat"):
            import re
            raw = self.path.read_bytes()
            try:
                lines = raw.decode("utf-8-sig").splitlines()
            except UnicodeDecodeError:  # Geräte-CSVs unter Windows oft cp1252 (µ = 0xB5)
                lines = raw.decode("cp1252", errors="replace").splitlines()
            for k, line in enumerate(lines):
                sep = ";" if ";" in line else "\t" if "\t" in line else ","
                cols = [c.strip().lower() for c in line.split(sep)]
                current = next((c for c in cols if re.search(core.CURRENT_COLUMN,c)), "")
                if current:
                    j = next((j for j,c in enumerate(cols) if re.search(r"scan.?rate|vorschub|^v\s*[/ (]",c)), None)
                    if j is not None:
                        try:
                            rate_values = [float(row.split(sep)[j].replace(",",".")) for row in lines[k+1:] if row.strip()]
                            if len(rate_values) == len(self.e):
                                rates = np.asarray(rate_values) / (1000 if "mv" in cols[j] else 1)
                        except (ValueError, IndexError):
                            pass
                    break
        pair = self._selected_pair()
        anodic = bool(pair is None or pair.ipa is not None)
        target = pair.epa if pair and anodic else pair.epc if pair else None
        sw = core.sweeps(self.e)
        rows = []
        for k in range(max(1, len(sw)//2)):
            peaks = [p for p in core.peaks(self.e,self.i,self.rel.value(),k+1) if p.anodic == anodic]
            if not peaks:
                continue
            peak = min(peaks,key=lambda p:abs(p.e-target)) if target is not None else max(peaks,key=lambda p:abs(p.i))
            rate = self.rate.value()/1000
            if rates is not None:
                section = next((section for section in sw[2*k:2*k+2] if (self.e[section][-1]>self.e[section][0]) == anodic),None)
                if section is not None:
                    rate = float(np.median(rates[section]))
            rows.append((rate,abs(peak.i)*factor))
        if not rows:
            raise ValueError("Keine Peakströme vorhanden.")
        return rows, {}, None

    def _selected_pair(self):
        row = self.table.currentRow()
        return self.cs[row] if 0 <= row < len(self.cs) else self.cs[0] if self.cs else None

    def diffusion_dialog(self):
        from ..tabledialog import TableFitDialog, _spin
        from . import randles
        if self._diffusion_dialog is not None:
            self._diffusion_dialog.show()
            return self._diffusion_dialog
        def compute(rows,p):
            dialog.diffusion = None
            dialog.plot.clear()
            if len(rows)<2 or len(np.unique(rows[:,0]))<2:
                raise ValueError("Mindestens zwei verschiedene Vorschubgeschwindigkeiten erforderlich.")
            if not np.isfinite(rows).all() or np.any(rows[:,0]<=0) or np.any(rows[:,1]==0):
                raise ValueError("Vorschub und Peakstrom müssen gültig und von null verschieden sein.")
            x,y = np.sqrt(rows[:,0]),abs(rows[:,1])
            slope,intercept = np.polyfit(x,y,1)
            dialog.diffusion = randles.diffusion_from_slope(slope,int(p["n"]),p["area"],p["conc"]/1000,p["temp"])
            expected = randles.nernst_delta_ep(int(p["n"]),p["temp"])
            text = f"D = {dialog.diffusion:.5g} cm²/s; ΔEp (Nernst) = {expected*1000:.2f} mV"
            pair = self._selected_pair()
            if pair and pair.dep_mv is not None:
                label = tr("reversibel") if randles.reversible(pair.dep_mv/1000,int(p["n"]),p["temp"]) else tr("quasi-reversibel")
                text += f"; ΔEp = {pair.dep_mv:.2f} mV ({label})"
            xx = np.array([x.min(),x.max()])
            return text,dict(x=x,y=y,fx=xx,fy=slope*xx+intercept,xlabel="√v / (V/s)⁰·⁵",ylabel="|ip| / A")
        params = [("n","n",QtWidgets.QSpinBox(minimum=1,maximum=20,value=1)),
                  ("area",tr("Elektrodenfläche (cm²)"),_spin(.1,0,100,5)),
                  ("conc",tr("Konzentration (mol/L)"),_spin(.001,0,100,6)),
                  ("temp",tr("Temperatur (K)"),_spin(298.15,1,1000,2))]
        dialog = TableFitDialog("Diffusionskoeffizient …",["v (V/s)","ip (A)"],params,compute,
                                tr("Vorschub je Zyklus prüfen und bei Bedarf eintragen."),self)
        dialog.diffusion = None
        dialog.set_source(self._diffusion_rows)
        if self._diffusion_state:
            dialog.restore(self._diffusion_state)
        elif len(self.e):
            dialog.import_measurements()
        self._diffusion_dialog = dialog
        from ..i18n import translate_tree
        translate_tree(dialog)
        dialog.show()
        return dialog

    def exp_line(self) -> str:
        return core.exp_line(self.cs, self.ref.value(), self.ref_name.currentText().strip(), self.conditions.text(),
                             self.rate.value())

    def write_pdf(self, path: Path) -> None:
        import html

        ui.write_pdf(path, self.plot, "".join([
            f"<h3>{tr('Experimentalteil')}</h3><p>{html.escape(self.exp_line())}</p>" if self.cs else "",
            f"<p>{html.escape(self.metrics.text())}</p>",
            f"<p>{html.escape(tr(self.info.text()))}</p>",
            f"<h3>{tr('Redoxpaare')}</h3>" + ui.html_table(self.table) if self.table.rowCount() else "",
        ]), self.path.name if self.path else "CV")

    def state(self) -> dict:
        return {"path": str(self.path) if self.path else None, "conditions": self.conditions.text(),
                "rate": self.rate.value(), "cycle": self.cycle.value(), "rel": self.rel.value(),
                "ref": self.ref.value(), "ref_name": self.ref_name.currentText(), "offset": self.offset.value(),
                "x_axis": self.x_axis.currentData(), "y_axis": self.y_axis.currentData(),
                "convention": self.convention.currentData(), "area": self.area.value(),
                "axes_by_user": self.axes_by_user,
                "diffusion": self._diffusion_dialog.state() if self._diffusion_dialog else self._diffusion_state}

    def restore(self, s: dict, path: Path | None) -> None:
        self._diffusion_state = s.get("diffusion", {})
        if self._diffusion_dialog:
            self._diffusion_dialog.close()
            self._diffusion_dialog.deleteLater()
            self._diffusion_dialog = None
        for w, k, d in ((self.rate, "rate", 100.0), (self.rel, "rel", 0.1), (self.ref, "ref", 0.0),
                        (self.offset, "offset", 4.8), (self.area, "area", 0.0)):
            w.blockSignals(True)
            w.setValue(s.get(k, d))
            w.blockSignals(False)
        self.conditions.setText(s.get("conditions", ""))
        self.ref_name.blockSignals(True)
        self.ref_name.setCurrentText(s.get("ref_name", "Fc/Fc⁺"))
        self.ref_name.blockSignals(False)
        if path:
            self.open_path(path)
            self.cycle.setValue(s.get("cycle", 1))
        for combo, key in ((self.x_axis, "x_axis"), (self.y_axis, "y_axis"), (self.convention, "convention")):
            combo.setCurrentIndex(max(0, combo.findData(s.get(key))))  # alte Sitzung: Vorgabe
        ui.set_by_user(self, s.get("axes_by_user", False))
        self.analyse()
