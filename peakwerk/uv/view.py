"""UV/Vis-Modul: Spektrum (CSV/TXT) anzeigen, λmax, ε nach Lambert-Beer, Bandlücke, Experimentalzeile."""

from __future__ import annotations

from ..verrechnen_view import CorrectionMixin
from ..i18n import tr, KeyComboBox

from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from .. import chem, tabelle, ui
from ..ms import core as ms
from ..nmr.view import BLUE, PEAK_C, _fill, _table
from ..plot import make_plot
from . import core


EPS_NEEDS = "ε braucht Konzentration und Schichtdicke (bei diffuser Reflexion nicht bestimmbar)"


class UvView(QtWidgets.QWidget, CorrectionMixin):
    title = "UV/Vis"

    def __init__(self) -> None:
        super().__init__()
        self.init_baseline()
        self.path: Path | None = None
        self.x = self.y = np.zeros(0)
        self.bands: list[core.Band] = []
        self.calibration_points = []
        self.calibration_unit = 'µmol/L'
        self.calibration_nm = None
        self._marks: list[pg.TextItem] = []
        self._X = self._Y = np.zeros(0)  # Messkurve in Achsengrößen der Darstellung
        self._axes: tuple = ()
        self.axes_by_user = False  # True: Achsen selbst gewählt, keine Vorauswahl mehr aus der Datei
        self.y_axis = ui.axis_combo(self, {"A": "Absorption A", "T": "Transmission %T", "eps": "ε / L mol⁻¹ cm⁻¹",
                                           "norm": "normiert"}, self.analyse,
                                    "Absorption, Absorbanz und Extinktion meinen hier dieselbe Größe A = lg(I₀/I)")
        self.x_axis = ui.axis_combo(self, {"nm": "Wellenlänge / nm", "eV": "Energie / eV", "cm-1": "Wellenzahl / cm⁻¹"},
                                    self.analyse, "Nur die Darstellung; Banden und Tabellen bleiben in nm")
        ui.set_available(self.y_axis, {"eps": EPS_NEEDS})

        self.plot, self.vb = make_plot("λ / nm")
        self.vb.invertX(False)
        self.vb.fit_y = self._fit_y
        self.plot.getPlotItem().showAxis("left")
        self.plot.setLabel("left", tr("Absorption A"))
        self.curve = self.plot.plot([], [], pen=pg.mkPen(BLUE, width=1.4))
        self.init_calc()

        self.name = QtWidgets.QLabel("Kein Spektrum geladen.")
        self.name.setObjectName("infoCard")
        self.name.setWordWrap(True)
        self.spectrum = QtWidgets.QComboBox()
        self.spectrum.setToolTip(tr("Spektrum der Datei, das ausgewertet wird"))
        self.spectrum.currentIndexChanged.connect(lambda _: self._spectrum_changed())
        self.overlay_list = QtWidgets.QListWidget()
        self.overlay_list.setMaximumHeight(110)
        self.overlay_list.setToolTip(tr("Weitere Spektren derselben Datei zum Vergleich einblenden"))
        self.overlay_list.itemChanged.connect(lambda _: self._draw_overlays())
        self._spectra: list[tuple[str, np.ndarray, np.ndarray]] = []
        self._overlay_curves: list[pg.PlotDataItem] = []
        self.sat = ui.Hint()
        self.solvent = KeyComboBox(editable=True)
        self.solvent.addItems(["MeCN", "MeOH", "EtOH", "CH2Cl2", "CHCl3", "H2O", "THF", "DMSO", "Hexan", "Toluol"])
        self.formula = QtWidgets.QLineEdit(placeholderText="Summenformel oder SMILES (für die Molmasse)")
        self.conc = QtWidgets.QDoubleSpinBox(decimals=4, minimum=0, maximum=1000, value=0, suffix=" mg/mL")
        self.conc_m = QtWidgets.QDoubleSpinBox(decimals=3, minimum=0, maximum=1e6, value=0, suffix=" µmol/L")
        self.conc_m.setToolTip(tr("Statt mg/mL direkt die Stoffmengenkonzentration (hat Vorrang)"))
        self.d = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0.01, maximum=10, value=1.0, suffix=" cm")
        self.lo = QtWidgets.QDoubleSpinBox(decimals=0, minimum=150, maximum=1000, value=200, suffix=" nm")
        self.lo.setToolTip(tr("Maxima erst ab dieser Wellenlänge (darunter absorbieren Lösungsmittel und Küvette)"))
        self.rel = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0.01, maximum=0.5, singleStep=0.01, value=0.05)
        self.rel.setToolTip(tr("Mindest-Prominenz eines Maximums (Anteil der stärksten Absorption)"))
        self.mw = ui.muted("")
        self.gap_mode = KeyComboBox()
        self.gap_mode.addItems(["Wendetangente", "Tauc direkt", "Tauc indirekt"])
        self.gap_mode.setToolTip(tr("Optische Bandlücke: Tangente an die Absorptionskante oder Tauc-Auftragung "
                                 "(F·hν)² bzw. (F·hν)^½ gegen hν"))
        self.km = QtWidgets.QCheckBox("Diffuse Reflexion (%R, Kubelka-Munk)")
        self.km.setToolTip(tr("Festkörper: Datei enthält Reflexion in %; F(R) = (1−R)²/2R statt Absorption"))
        self.gap_mode.currentIndexChanged.connect(lambda _: self._tauc_reset())
        self.km.toggled.connect(lambda _: self._tauc_reset())
        self.km.toggled.connect(lambda _: self.recompute())
        self._tauc_range: tuple[float, float] | None = None  # None = automatisch
        self.tauc_res: core.Tauc | None = None
        self.tauc_plot = pg.PlotWidget()
        self.tauc_plot.setBackground(None)
        self.tauc_plot.setLabel("bottom", tr("hν / eV"))
        self.tauc_curve = self.tauc_plot.plot([], [], pen=pg.mkPen(BLUE, width=1.4))
        self.tauc_fit = self.tauc_plot.plot([], [], pen=pg.mkPen(PEAK_C, width=1.5))
        self.tauc_region = pg.LinearRegionItem((1, 2), brush=pg.mkBrush(255, 160, 0, 40))
        self.tauc_region.sigRegionChangeFinished.connect(self._tauc_from_region)
        self.tauc_plot.addItem(self.tauc_region)
        self.tauc_plot.hide()
        for w in (self.conc, self.conc_m, self.d, self.lo, self.rel):
            w.valueChanged.connect(lambda _: self.analyse())
        self.formula.editingFinished.connect(self.analyse)
        self.solvent.currentTextChanged.connect(lambda _: self.analyse())
        f = QtWidgets.QFormLayout()
        f.addRow("Spektrum", self.spectrum)
        f.addRow("Überlagern", self.overlay_list)
        self._form = f
        self._show_multi(False)
        f.addRow("Lösungsmittel", self.solvent)
        f.addRow("Formel", self.formula)
        f.addRow(self.mw)
        f.addRow("Konzentration", self.conc)
        f.addRow("oder", self.conc_m)
        f.addRow("Schichtdicke", self.d)
        f.addRow("Maxima ab", self.lo)
        f.addRow("Prominenz", self.rel)
        f.addRow(ui.button(tr("Zur Kalibriergeraden hinzufügen"), self.calibration_prompt))
        f.addRow(ui.button("Peakanpassung …", self.open_peakfit, "Banden mit Voigt/Gauß/Lorentz anpassen"))
        f.addRow(self.baseline_buttons())
        f.addRow(ui.button("Verrechnen …", self.open_calc,
                           "Leerprobe/Lösungsmittel und Streuuntergrund abziehen; die Datei bleibt unverändert"))
        f.addRow("Bandlücke", self.gap_mode)
        f.addRow(self.km)
        f.addRow(ui.button("Tauc-Bereich automatisch", self._tauc_reset, "Gezogenen Fitbereich verwerfen"))
        g = QtWidgets.QFormLayout()
        g.addRow("y-Achse", self.y_axis)
        g.addRow("x-Achse", self.x_axis)
        g.addRow(ui.auto_button(self))
        side = ui.inspector(
            ui.column(ui.button("UV/Vis-Spektrum öffnen …", self.open_dialog,
                                "CSV/TXT: Wellenlänge (nm), Absorption oder %T", primary=True), self.name),
            ui.Section("Darstellung", g), ui.Section("Probe & Auswertung", f))

        self.table = _table(["λmax / nm", "A", "ε / L mol⁻¹ cm⁻¹", "lg ε"])
        self.table.cellDoubleClicked.connect(self._zoom)
        self.line_edit = ui.exp_text()
        self.gap = ui.Hint()
        self.axis_note = ui.Hint()
        self.metrics = ui.Metrics()
        bottom = ui.column(self.metrics, self.table, self.axis_note, self.sat, self.calc_hint, self.gap, ui.exp_card(self.line_edit, self.exp_line),
            margins=(0, 6, 0, 0))

        self.vsplit = vsplit = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        vsplit.addWidget(self.plot)
        vsplit.addWidget(self.tauc_plot)
        vsplit.addWidget(bottom)
        vsplit.setSizes([420, 260, 300])
        split = QtWidgets.QSplitter()
        split.addWidget(vsplit)
        split.addWidget(side)
        split.setStretchFactor(0, 1)
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(8, 6, 0, 0)
        lay.addWidget(split)

    def open_dialog(self) -> None:
        start = ui.settings().value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "UV/Vis-Spektrum öffnen", start,
                                                     "UV/Vis (*.csv *.txt *.dat *.spc *.jdx *.dx *.jcamp);;Alle (*)")
        if f:
            self.open_path(Path(f))

    def _show_multi(self, on: bool) -> None:
        for w in (self.spectrum, self.overlay_list):
            self._form.setRowVisible(w, on)

    def _spectrum(self) -> str:
        """Name des gewählten Spektrums; '' bei Dateien mit nur einem."""
        return self.spectrum.currentText() if len(self._spectra) > 1 else ""

    def _checked(self) -> list[str]:
        return [it.text() for i in range(self.overlay_list.count())
                if (it := self.overlay_list.item(i)).checkState() == QtCore.Qt.CheckState.Checked]

    def _spectrum_changed(self) -> None:
        if self.path and self.spectrum.currentIndex() >= 0:
            self.open_path(self.path, self.spectrum.currentText())

    def _draw_overlays(self) -> None:
        for c in self._overlay_curves:
            self.plot.removeItem(c)
        self._overlay_curves = []
        by = {n: (x, y) for n, x, y in self._spectra}
        for i in range(self.overlay_list.count()):
            it = self.overlay_list.item(i)
            if it.checkState() == QtCore.Qt.CheckState.Checked and it.text() in by and it.text() != self._spectrum():
                if self._y_unit() == "eps":  # ε gälte mit der Konzentration der ausgewählten Probe: nicht zeigen
                    continue
                x, a = by[it.text()]
                self._overlay_curves.append(self.plot.plot(*self.plot_xy(x, a, a[x >= self.lo.value()]),
                                                           pen=pg.mkPen(it.foreground().color(), width=1)))

    def set_axes(self, x: str | None = None, y: str | None = None) -> None:
        ui.select_axes(self, x, y)

    def _conc(self) -> float:
        """Konzentration in mol/L; 0, wenn ε nicht bestimmbar ist."""
        if self.km.isChecked():
            return 0.0
        return core.molar(self.conc.value(), self.molar_mass(), self.conc_m.value() * 1e-6) or 0.0

    def _y_unit(self) -> str:
        ui.set_available(self.y_axis, {"eps": "" if self._conc() else EPS_NEEDS})  # gesperrt → Vorgabe A
        return self.y_axis.currentData()

    def plot_xy(self, x, a, ref=None):
        """(Wellenlänge nm, A) → Koordinaten der gewählten Achsen; auch für Peakanpassung und Entfaltung.
        ``ref``: Werte, auf deren Maximum „normiert“ sich bezieht (sonst die Messkurve)."""
        if ref is None:
            ref = self.y[self.x >= self.lo.value()]
        unit = self._y_unit()
        return (core.x_from_nm(x, self.x_axis.currentData()),
                core.y_from_a(a, unit, self._conc() if unit == "eps" else 0.0, self.d.value(),
                              float(np.max(ref, initial=0.0))))

    def _draw(self) -> None:
        """Kurven und Achsenbeschriftung in der gewählten Darstellung; bei neuer Achsenwahl ganzes Spektrum."""
        km, unit, xunit = self.km.isChecked(), self._y_unit(), self.x_axis.currentData()
        label = ({"A": "−lg R", "T": "Reflexion %R", "norm": "−lg R (normiert)"} if km else core.Y_UNITS)[unit]
        self.plot.setLabel("left", tr(label))
        self.plot.setLabel("bottom", tr(core.X_UNITS[xunit]))
        note = ""
        if unit == "eps" and self._checked():
            note = "Überlagerte Spektren sind bei ε ausgeblendet: ihre Konzentration ist nicht bekannt."
        self.axis_note.setText(tr(note))
        self._X, self._Y = self.plot_xy(self.x, self.y)
        self.curve.setData(self._X, self._Y)
        self._draw_overlays()

    def _fill_multi(self, path: Path, name: str | None) -> str | None:
        """Auswahl- und Überlagerungsliste für ``path`` füllen; liefert den Namen des gewählten Spektrums."""
        checked = self._checked() if path == self.path else []
        self._spectra = core.spectra(path)
        names = [n for n, _, _ in self._spectra]
        if names and name not in names:
            name = core.default_name(names)
        for w in (self.spectrum, self.overlay_list):
            w.blockSignals(True)
            w.clear()
        self.spectrum.addItems(names)
        if names:
            self.spectrum.setCurrentIndex(names.index(name))
        for i, n in enumerate(names):
            it = QtWidgets.QListWidgetItem(n)
            it.setForeground(pg.mkColor(pg.intColor(i, hues=9, values=1, maxValue=190)))
            it.setFlags(it.flags() | QtCore.Qt.ItemFlag.ItemIsUserCheckable)
            it.setCheckState(QtCore.Qt.CheckState.Checked if n in checked else QtCore.Qt.CheckState.Unchecked)
            self.overlay_list.addItem(it)
        for w in (self.spectrum, self.overlay_list):
            w.blockSignals(False)
        self._show_multi(len(names) > 1)
        return name if names else None

    def open_path(self, path: Path, name: str | None = None) -> None:
        try:
            name = self._fill_multi(path, name)
            self.x, self.y = core.load(path, name)
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, tr("UV/Vis"), tr(str(e)))
            return
        self.reset_baseline()
        self.path = path
        spalten = tabelle.kopf(path)
        ui.file_axes(self, *tabelle.axes("uv", spalten))
        self._tauc_range = None  # Fitbereich gehört zum vorigen Spektrum
        self.name.setText(tr(f"<b>{ui.breakable(path.name)}</b><br>{self.x.min():.0f}–{self.x.max():.0f} nm, {len(self.x)} Punkte"
                          + (f"<br>{h}" if not self._spectra and (h := core.hint(path)) else "")) + ("" if self._spectra else ui.column_note(path)))
        self.name.setText(self.name.text() + ui.head_note(path, spalten[:2]))
        if self._spectrum():
            self.name.setText(self.name.text() + "<br>" + tr("Spektrum {a} ({b} in der Datei)")
                              .format(a=ui.breakable(name), b=len(self._spectra)))
        self._axes = ()
        self.analyse()

    def _fit_y(self) -> None:
        (a, b), _ = self.vb.viewRange()
        m = (self._X >= a) & (self._X <= b)
        if m.any():
            lo, hi = float(self._Y[m].min()), float(self._Y[m].max())
            self.vb.setYRange(min(0.0, lo), hi * 1.12 or 1.0, padding=0)

    def _zoom(self, row: int, _col: int = 0) -> None:
        nm = self.bands[row].nm
        ends = core.x_from_nm([nm - 40, nm + 40], self.x_axis.currentData())
        self.vb.setXRange(float(ends.min()), float(ends.max()), padding=0)
        self._fit_y()

    def load_reference(self, path: Path, name: str):
        return core.load(path, name or None)

    def reference_names(self, path: Path) -> list[str]:
        return [n for n, _, _ in core.spectra(path)]

    def calc_blocked(self) -> str:
        return "Verrechnen nur in Absorption, nicht bei diffuser Reflexion." if self.km.isChecked() else ""

    def open_peakfit(self) -> None:
        from ..peakfit_view import open_peakfit

        # shortcut: Startbreite fest 30 nm, nachrüsten aus der Halbwertsbreite der Bande
        open_peakfit(self, self.x, self.y, [{"x0": b.nm, "height": b.a, "width": 30.0} for b in self.bands])

    def molar_mass(self) -> float | None:
        t = self.formula.text().strip()
        if not t:
            return None
        try:
            f = ms.parse_formula(t)
        except ValueError:
            try:
                f = ms.parse_formula(chem.formula(chem.parse_smiles(t)))
            except ValueError:
                return None
        return ms.average_mass(f)

    def analyse(self) -> None:
        mw = self.molar_mass()
        self.mw.setText(f"M = {mw:.2f} g/mol" if mw else "")
        if not len(self.x):
            return
        self._draw()
        self.bands = core.bands(self.x, self.y, self.lo.value(), self.rel.value())
        c = core.molar(self.conc.value(), mw, self.conc_m.value() * 1e-6)
        for b in self.bands:
            b.eps = core.epsilon(b.a, c, self.d.value()) if c and b.a <= core.SATURATION else None
        top = float(self.y[self.x >= self.lo.value()].max(initial=0.0))
        self.sat.setText(tr("Absorption über {a}: Detektor gesättigt, Werte dort und ε nicht verlässlich (verdünnen "
                            "oder kürzere Küvette).").format(a=f"{core.SATURATION:g}")
                         if top > core.SATURATION and not self.km.isChecked() else "")
        _fill(self.table, [[f"{b.nm:.1f}", f"{b.a:.3f}" + (" (!)" if b.a > core.SATURATION else ""), f"{b.eps:,.0f}".replace(",", " ") if b.eps else "–",
                            f"{b.lg_eps:.2f}" if b.lg_eps else "–"] for b in self.bands])
        self.tauc_res = None
        if self.gap_mode.currentIndex():
            self._tauc()
        else:
            if not self.tauc_plot.isHidden():
                self.tauc_plot.hide()
                ui.share_plot(self.vsplit)  # Spektrum so hoch wie in den anderen Reitern
            g = core.band_gap(self.x, self.y, self.bands[-1].nm) if self.bands else None  # langwelligste Bande
            self.gap.setText("")
            self._tiles(g and ("Kante (Wendetangente)", f"{1239.84 / g:.0f} nm", g))
        self.line_edit.setText(self.exp_line())
        for t in self._marks:
            self.plot.removeItem(t)
        self._marks = []
        for b in self.bands:
            t = pg.TextItem(f"{b.nm:.0f}" + ("" if self.x_axis.currentData() == "nm" else " nm"), color=PEAK_C,
                            anchor=(0.5, 1.2))
            t.setPos(*map(float, self.plot_xy(b.nm, b.a)))
            self.plot.addItem(t, ignoreBounds=True)
            self._marks.append(t)
        self.draw_calc()
        self._fit_axes()

    def _fit_axes(self) -> None:
        """Nach neuer Achsenwahl (oder neuem Spektrum): alte Fitkurven entfernen, ganzes Spektrum zeigen."""
        unit = self._y_unit()
        axes = (unit, self.x_axis.currentData(), self._conc() * self.d.value() if unit == "eps" else 0)
        if axes != self._axes:
            self._axes = axes
            for dlg in (getattr(self, "_peakfit", None), getattr(self, "_deconvolution", None)):
                if dlg is not None:
                    dlg._clear_items()
            self.vb.autoRange()

    def _tauc(self) -> None:
        direct = self.gap_mode.currentIndex() == 1
        lo, hi = self._tauc_range or (None, None)
        self.tauc_res = t = core.tauc(self.x, self.y, direct, self.km.isChecked(), lo, hi)
        f = "F(R)" if self.km.isChecked() else "A"
        self.tauc_plot.setLabel("left", tr(f"({f}·hν)" + ("²" if direct else "^½")))
        if self.tauc_plot.isHidden():
            self.tauc_plot.show()
            ui.share_plot(self.vsplit)
        if t is None:
            self.tauc_curve.setData([], [])
            self.tauc_fit.setData([], [])
            self.gap.setText(tr("Tauc: keine ansteigende Kante gefunden – Bereich im Tauc-Plot ziehen."))
            self._tiles(None)
            return
        self.tauc_curve.setData(t.e, t.t)
        xs = np.array([t.eg, t.hi])
        self.tauc_fit.setData(xs, t.slope * xs + t.icpt)
        self.tauc_region.blockSignals(True)
        self.tauc_region.setRegion((t.lo, t.hi))
        self.tauc_region.blockSignals(False)
        self.gap.setText(f"Tauc ({'direkt' if direct else 'indirekt'}{', Kubelka-Munk' if self.km.isChecked() else ''}): "
                         f"Gerade {t.lo:.2f}–{t.hi:.2f} eV" + ("" if self._tauc_range else " (automatisch)")
                         + " – Bereich im Tauc-Plot verschieben.")
        self._tiles(("Kante (Tauc)", f"{1239.84 / t.eg:.0f} nm", t.eg))
        top = float(t.t[(t.e <= t.hi * 1.3)].max()) if (t.e <= t.hi * 1.3).any() else float(t.t.max())
        self.tauc_plot.setRange(xRange=(t.eg - 0.5, t.hi + 0.5), yRange=(0, top * 1.1), padding=0)

    def _tiles(self, gap: tuple[str, str, float] | None) -> None:
        """Kacheln: λmax (mit ε, wenn bekannt) und – falls bestimmt – Kante und optische Bandlücke."""
        b = max(self.bands, key=lambda b: b.a) if self.bands else None
        tiles = [("λmax", ", ".join(f"{b.nm:.0f}" for b in self.bands[:4]) + " nm" if self.bands else "–")]
        if b and b.eps:
            tiles.append((f"ε ({b.nm:.0f} nm)", f"{b.eps:,.0f}".replace(",", " ") + " L mol⁻¹ cm⁻¹"))
        if gap:
            tiles += [gap[:2], ("Optische Bandlücke Eg", f"{gap[2]:.2f} eV")]
        self.metrics.set(tiles)

    def _tauc_from_region(self) -> None:
        self._tauc_range = self.tauc_region.getRegion()
        self.analyse()

    def _tauc_reset(self) -> None:
        self._tauc_range = None
        self.analyse()

    def exp_line(self) -> str:
        medium = "diffuse reflectance" if self.km.isChecked() else self.solvent.currentText().strip()
        s = core.exp_line(self.bands, medium, self._spectrum())
        if self.tauc_res:
            kind = "direct" if self.gap_mode.currentIndex() == 1 else "indirect"
            s = (s.rstrip(".") + "; " if s else f"UV/Vis ({medium}): ") + f"Eg(opt) = {self.tauc_res.eg:.2f} eV (Tauc, {kind})."
        return s

    def write_pdf(self, path: Path) -> None:
        """PDF-Bericht (A4): Spektrum, Experimentalzeile, Banden mit ε, Bandlücke, Probenangaben."""
        import html

        c = (f"{self.conc_m.value():g} µmol/L" if self.conc_m.value() else
             f"{self.conc.value():g} mg/mL" if self.conc.value() else "–")
        ui.write_pdf(path, self.plot, "".join([
            f"<h3>{tr('Experimentalteil')}</h3><p>{html.escape(self.exp_line())}</p>" if self.bands else "",
            f"<p>{tr('Lösungsmittel')} {html.escape(tr(self.solvent.currentText()))}, {tr('Konzentration')} {c}, "
            f"{tr('Schichtdicke')} {self.d.value():g} cm{html.escape(', ' + self.mw.text()) if self.mw.text() else ''}</p>",
            f"<h3>{tr('Banden')}</h3>" + ui.html_table(self.table) if self.table.rowCount() else "",
            f"<p>{html.escape(self.metrics.text())}</p>" if self.bands else "",
            f"<p>{html.escape(tr(self.gap.text()))}</p>" if self.gap.text() else "",
            f"<p>{html.escape(tr(self.sat.text()))}</p>" if self.sat.text() else "",
            "".join(f"<p>{html.escape(line)}</p>" for line in self.calc_lines()),
        ]), self.path.name if self.path else "UV/Vis")

    def add_calibration_point(self, concentration, wavelength, unit):
        if not len(self.x) or wavelength is None or not self.x.min() <= wavelength <= self.x.max():
            raise ValueError("Keine gültige Messwellenlänge gewählt.")
        if not np.isfinite(concentration) or concentration < 0:
            raise ValueError("Konzentration muss nicht negativ sein.")
        if self.km.isChecked():
            raise ValueError("Kalibrierung erfordert Absorption.")
        if self.calibration_points and (unit != self.calibration_unit or abs(wavelength - self.calibration_nm) > 1e-6):
            raise ValueError("Alle Punkte müssen dieselbe Einheit und Wellenlänge verwenden.")
        self.calibration_unit, self.calibration_nm = unit, wavelength
        self.calibration_points.append([float(concentration), float(np.interp(wavelength, self.x, self.y))])

    def calibration_prompt(self):
        if not len(self.x):
            QtWidgets.QMessageBox.warning(self, tr("Kalibriergerade"), tr("Keine gültige Messwellenlänge gewählt."))
            return
        d = QtWidgets.QDialog(self, windowTitle=tr("Zur Kalibriergeraden hinzufügen"))
        form = QtWidgets.QFormLayout(d)
        c = QtWidgets.QDoubleSpinBox(decimals=8, maximum=1e9)
        nm = QtWidgets.QDoubleSpinBox(decimals=2, minimum=float(self.x.min()), maximum=float(self.x.max()),
                                     value=self.calibration_nm or (max(self.bands, key=lambda b: b.a).nm if self.bands else float(self.x[np.argmax(self.y)])))
        unit = QtWidgets.QComboBox()
        unit.addItems(["mol/L", "mmol/L", "µmol/L", "mg/mL"])
        unit.setCurrentText(self.calibration_unit)
        form.addRow(tr("Konzentration"), c)
        form.addRow(tr("Wellenlänge (nm)"), nm)
        form.addRow(tr("Einheit"), unit)
        buttons = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok | QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        form.addRow(buttons)
        buttons.accepted.connect(d.accept)
        buttons.rejected.connect(d.reject)
        if d.exec():
            try:
                self.add_calibration_point(c.value(), nm.value(), unit.currentText())
            except ValueError as exc:
                QtWidgets.QMessageBox.warning(self, tr("Kalibriergerade"), tr(str(exc)))
                return
            window = self.window()
            if hasattr(window, "_tool"):
                window._tool("calibration_dialog")
                window._tool_dialog.import_measurements()

    def state(self) -> dict:
        return {"baseline_config": self.baseline_config, "deconvolution": self.deconvolution_config, "path": str(self.path) if self.path else None, "spectrum": self._spectrum(), "overlay": self._checked(), "solvent": self.solvent.currentText(),
                "formula": self.formula.text(), "conc": self.conc.value(), "conc_m": self.conc_m.value(),
                "d": self.d.value(), "lo": self.lo.value(), "rel": self.rel.value(),
                "gap_mode": self.gap_mode.currentIndex(), "km": self.km.isChecked(),
                "tauc_range": list(self._tauc_range) if self._tauc_range else None,
                "calibration_points": self.calibration_points, "calibration_unit": self.calibration_unit,
                "calibration_nm": self.calibration_nm,
                "x_axis": self.x_axis.currentData(), "y_axis": self.y_axis.currentData(),
                "axes_by_user": self.axes_by_user, **self.calc_state()}

    def restore(self, s: dict, path: Path | None, blank: Path | None = None) -> None:
        self.calibration_points = s.get('calibration_points', [])
        self.calibration_unit = s.get('calibration_unit', 'µmol/L')
        self.calibration_nm = s.get('calibration_nm')
        for w, k, default in ((self.conc, "conc", 0.0), (self.conc_m, "conc_m", 0.0), (self.d, "d", 1.0),
                              (self.lo, "lo", 200.0), (self.rel, "rel", 0.05)):
            w.blockSignals(True)
            w.setValue(s.get(k, default))
            w.blockSignals(False)
        ui.pick(self.x_axis, s.get("x_axis", "nm"))
        ui.pick(self.y_axis, s.get("y_axis", "A"))
        for w in (self.gap_mode, self.km):
            w.blockSignals(True)
        self.gap_mode.setCurrentIndex(s.get("gap_mode", 0))
        self.km.setChecked(s.get("km", False))
        for w in (self.gap_mode, self.km):
            w.blockSignals(False)
        self.solvent.setCurrentText(s.get("solvent", "MeCN"))
        self.formula.setText(s.get("formula", ""))
        self.axes_by_user = True  # die gespeicherten Achsen gelten, nicht die der Datei
        if path:
            self.open_path(path, s.get("spectrum"))
            for i in range(self.overlay_list.count()):
                it = self.overlay_list.item(i)
                it.setCheckState(QtCore.Qt.CheckState.Checked if it.text() in s.get("overlay", [])
                                 else QtCore.Qt.CheckState.Unchecked)
        ui.set_by_user(self, s.get("axes_by_user", False))  # nach open_path: die Sitzung hat das letzte Wort
        self._tauc_range = tuple(s["tauc_range"]) if s.get("tauc_range") else None
        self.restore_calc(s, blank)
        self.restore_baseline(s)
        self.analyse()
