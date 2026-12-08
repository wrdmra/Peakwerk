"""UV/Vis-Modul: Spektrum (CSV/TXT) anzeigen, λmax, ε nach Lambert-Beer, Bandlücke, Experimentalzeile."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from .. import chem, ui
from ..ms import core as ms
from ..nmr.view import BLUE, PEAK_C, _fill, _table
from ..plot import make_plot
from . import core


class UvView(QtWidgets.QWidget):
    title = "UV/Vis"

    def __init__(self) -> None:
        super().__init__()
        self.path: Path | None = None
        self.x = self.y = np.zeros(0)
        self.bands: list[core.Band] = []
        self._marks: list[pg.TextItem] = []

        self.plot, self.vb = make_plot("λ / nm")
        self.vb.invertX(False)
        self.vb.fit_y = self._fit_y
        self.plot.getPlotItem().showAxis("left")
        self.plot.setLabel("left", "Extinktion")
        self.curve = self.plot.plot([], [], pen=pg.mkPen(BLUE, width=1.4))

        self.name = QtWidgets.QLabel("Kein Spektrum geladen.")
        self.name.setObjectName("infoCard")
        self.name.setWordWrap(True)
        self.solvent = QtWidgets.QComboBox(editable=True)
        self.solvent.addItems(["MeCN", "MeOH", "EtOH", "CH2Cl2", "CHCl3", "H2O", "THF", "DMSO", "Hexan", "Toluol"])
        self.formula = QtWidgets.QLineEdit(placeholderText="Summenformel oder SMILES (für die Molmasse)")
        self.conc = QtWidgets.QDoubleSpinBox(decimals=4, minimum=0, maximum=1000, value=0, suffix=" mg/mL")
        self.conc_m = QtWidgets.QDoubleSpinBox(decimals=3, minimum=0, maximum=1e6, value=0, suffix=" µmol/L")
        self.conc_m.setToolTip("Statt mg/mL direkt die Stoffmengenkonzentration (hat Vorrang)")
        self.d = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0.01, maximum=10, value=1.0, suffix=" cm")
        self.lo = QtWidgets.QDoubleSpinBox(decimals=0, minimum=150, maximum=1000, value=200, suffix=" nm")
        self.lo.setToolTip("Maxima erst ab dieser Wellenlänge (darunter absorbieren Lösungsmittel und Küvette)")
        self.rel = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0.01, maximum=0.5, singleStep=0.01, value=0.05)
        self.rel.setToolTip("Mindest-Prominenz eines Maximums (Anteil der stärksten Extinktion)")
        self.mw = ui.muted("")
        self.gap_mode = QtWidgets.QComboBox()
        self.gap_mode.addItems(["Wendetangente", "Tauc direkt", "Tauc indirekt"])
        self.gap_mode.setToolTip("Optische Bandlücke: Tangente an die Absorptionskante oder Tauc-Auftragung "
                                 "(F·hν)² bzw. (F·hν)^½ gegen hν")
        self.km = QtWidgets.QCheckBox("Diffuse Reflexion (%R, Kubelka-Munk)")
        self.km.setToolTip("Festkörper: Datei enthält Reflexion in %; F(R) = (1−R)²/2R statt Extinktion")
        self.gap_mode.currentIndexChanged.connect(lambda _: self._tauc_reset())
        self.km.toggled.connect(lambda _: self._tauc_reset())
        self._tauc_range: tuple[float, float] | None = None  # None = automatisch
        self.titr: dict = {"h0": 0.0, "g": [], "y": []}  # Titration: Wirt fest (mmol/L), Gast und Signal je Punkt
        self.tauc_res: core.Tauc | None = None
        self.tauc_plot = pg.PlotWidget()
        self.tauc_plot.setBackground(None)
        self.tauc_plot.setLabel("bottom", "hν / eV")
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
        f.addRow("Lösungsmittel", self.solvent)
        f.addRow("Formel", self.formula)
        f.addRow(self.mw)
        f.addRow("Konzentration", self.conc)
        f.addRow("oder", self.conc_m)
        f.addRow("Schichtdicke", self.d)
        f.addRow("Maxima ab", self.lo)
        f.addRow("Prominenz", self.rel)
        f.addRow("Bandlücke", self.gap_mode)
        f.addRow(self.km)
        f.addRow(ui.button("Tauc-Bereich automatisch", self._tauc_reset, "Gezogenen Fitbereich verwerfen"))
        f.addRow(ui.button("Titration (Bindungskonstante) …", self.titration_dialog,
                           "1:1-Bindungskonstante aus A oder I gegen die Gastkonzentration (UV/Vis- oder Fluoreszenz)"))
        side = ui.inspector(
            ui.column(ui.button("UV/Vis-Spektrum öffnen …", self.open_dialog,
                                "CSV/TXT: Wellenlänge (nm), Extinktion oder %T", primary=True), self.name),
            ui.Section("Probe & Auswertung", f))

        self.table = _table(["λmax / nm", "A", "ε / L mol⁻¹ cm⁻¹", "lg ε"])
        self.table.cellDoubleClicked.connect(self._zoom)
        self.line_edit = QtWidgets.QLineEdit(readOnly=True)
        self.gap = ui.muted("")
        bottom = ui.column(self.table, self.gap, ui.row(self.line_edit, ui.button(
            "Kopieren", lambda: QtWidgets.QApplication.clipboard().setText(self.exp_line())), stretch_last=False),
            margins=(0, 6, 0, 0))
        self.line_edit.setMinimumWidth(500)

        vsplit = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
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
        start = QtCore.QSettings("aprogram", "aprogram").value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "UV/Vis-Spektrum öffnen", start,
                                                     "UV/Vis (*.csv *.txt *.dat);;Alle (*)")
        if f:
            self.open_path(Path(f))

    def open_path(self, path: Path) -> None:
        try:
            self.x, self.y = core.load(path)
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, "UV/Vis", str(e))
            return
        self.path = path
        self.name.setText(f"<b>{path.name}</b><br>{self.x.min():.0f}–{self.x.max():.0f} nm, {len(self.x)} Punkte")
        self.curve.setData(self.x, self.y)
        self.vb.autoRange()
        self.analyse()

    def _fit_y(self) -> None:
        (a, b), _ = self.vb.viewRange()
        m = (self.x >= a) & (self.x <= b)
        if m.any():
            lo, hi = float(self.y[m].min()), float(self.y[m].max())
            self.vb.setYRange(min(0.0, lo), hi * 1.12 or 1.0, padding=0)

    def _zoom(self, row: int, _col: int = 0) -> None:
        nm = self.bands[row].nm
        self.vb.setXRange(nm - 40, nm + 40, padding=0)
        self._fit_y()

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
        self.bands = core.bands(self.x, self.y, self.lo.value(), self.rel.value())
        c = core.molar(self.conc.value(), mw, self.conc_m.value() * 1e-6)
        for b in self.bands:
            b.eps = core.epsilon(b.a, c, self.d.value()) if c else None
        _fill(self.table, [[f"{b.nm:.1f}", f"{b.a:.3f}", f"{b.eps:,.0f}".replace(",", " ") if b.eps else "–",
                            f"{b.lg_eps:.2f}" if b.lg_eps else "–"] for b in self.bands])
        self.plot.setLabel("left", "−lg R" if self.km.isChecked() else "Extinktion")
        self.tauc_res = None
        if self.gap_mode.currentIndex():
            self._tauc()
        else:
            self.tauc_plot.hide()
            g = core.band_gap(self.x, self.y, self.bands[-1].nm) if self.bands else None  # langwelligste Bande
            self.gap.setText(f"Absorptionskante (Wendetangente): {1239.84 / g:.0f} nm ≙ optische Bandlücke {g:.2f} eV"
                             if g else "")
        self.line_edit.setText(self.exp_line())
        for t in self._marks:
            self.plot.removeItem(t)
        self._marks = []
        for b in self.bands:
            t = pg.TextItem(f"{b.nm:.0f}", color=PEAK_C, anchor=(0.5, 1.2))
            t.setPos(b.nm, b.a)
            self.plot.addItem(t)
            self._marks.append(t)

    def _tauc(self) -> None:
        direct = self.gap_mode.currentIndex() == 1
        lo, hi = self._tauc_range or (None, None)
        self.tauc_res = t = core.tauc(self.x, self.y, direct, self.km.isChecked(), lo, hi)
        f = "F(R)" if self.km.isChecked() else "A"
        self.tauc_plot.setLabel("left", f"({f}·hν)" + ("²" if direct else "^½"))
        self.tauc_plot.show()
        if t is None:
            self.tauc_curve.setData([], [])
            self.tauc_fit.setData([], [])
            self.gap.setText("Tauc: keine ansteigende Kante gefunden – Bereich im Tauc-Plot ziehen.")
            return
        self.tauc_curve.setData(t.e, t.t)
        xs = np.array([t.eg, t.hi])
        self.tauc_fit.setData(xs, t.slope * xs + t.icpt)
        self.tauc_region.blockSignals(True)
        self.tauc_region.setRegion((t.lo, t.hi))
        self.tauc_region.blockSignals(False)
        self.gap.setText(f"Tauc ({'direkt' if direct else 'indirekt'}{', Kubelka-Munk' if self.km.isChecked() else ''}): "
                         f"Eg = {t.eg:.2f} eV ≙ {1239.84 / t.eg:.0f} nm, Gerade {t.lo:.2f}–{t.hi:.2f} eV"
                         + ("" if self._tauc_range else " (automatisch)"))
        top = float(t.t[(t.e <= t.hi * 1.3)].max()) if (t.e <= t.hi * 1.3).any() else float(t.t.max())
        self.tauc_plot.setRange(xRange=(t.eg - 0.5, t.hi + 0.5), yRange=(0, top * 1.1), padding=0)

    def _tauc_from_region(self) -> None:
        self._tauc_range = self.tauc_region.getRegion()
        self.analyse()

    def _tauc_reset(self) -> None:
        self._tauc_range = None
        self.analyse()

    def exp_line(self) -> str:
        medium = "diffuse reflectance" if self.km.isChecked() else self.solvent.currentText().strip()
        s = core.exp_line(self.bands, medium)
        if self.tauc_res:
            kind = "direct" if self.gap_mode.currentIndex() == 1 else "indirect"
            s = (s.rstrip(".") + "; " if s else f"UV/Vis ({medium}): ") + f"Eg(opt) = {self.tauc_res.eg:.2f} eV (Tauc, {kind})."
        if b := core.binding_line(self._binding()):
            s = (s.rstrip(".") + "; " if s else f"UV/Vis ({medium}): ") + b + "."
        return s

    def _binding(self) -> core.Binding | None:
        return core.binding_1to1(self.titr["h0"], self.titr["g"], self.titr["y"])

    def titration_dialog(self) -> None:
        d = QtWidgets.QDialog(self, windowTitle="Titration – 1:1-Bindungskonstante")
        d.resize(820, 480)
        h0 = QtWidgets.QDoubleSpinBox(decimals=4, minimum=0, maximum=1000, value=self.titr["h0"], suffix=" mmol/L")
        h0.setToolTip("Konzentration des Wirts (bleibt während der Titration konstant)")
        t = QtWidgets.QTableWidget(20, 2)
        t.setHorizontalHeaderLabels(["[Gast] / mmol/L", "Signal (A oder I)"])
        for r, (g, y) in enumerate(zip(self.titr["g"], self.titr["y"])):
            t.setItem(r, 0, QtWidgets.QTableWidgetItem(f"{g:g}"))
            t.setItem(r, 1, QtWidgets.QTableWidgetItem(f"{y:g}"))
        plot = pg.PlotWidget()
        plot.setBackground(None)
        plot.setLabel("bottom", "[Gast] / mmol L⁻¹")
        plot.setLabel("left", "Signal")
        plot.getAxis("left").enableAutoSIPrefix(False)
        pts = plot.plot([], [], pen=None, symbol="o", symbolSize=7, symbolBrush=BLUE, symbolPen=None)
        fit = plot.plot([], [], pen=pg.mkPen(PEAK_C, width=1.5))
        res = ui.muted("")
        res.setWordWrap(True)

        def read() -> None:
            rows = []
            for r in range(t.rowCount()):
                try:
                    rows.append(tuple(float(t.item(r, c).text().replace(",", ".")) for c in (0, 1)))
                except (AttributeError, ValueError):
                    continue
            self.titr = {"h0": h0.value(), "g": [a for a, _ in rows], "y": [b for _, b in rows]}
            b = self._binding()
            if b is None:
                pts.setData([], [])
                fit.setData([], [])
                res.setText("[Wirt] und mindestens vier Punkte ([Gast], Signal) eintragen. Dezimalkomma geht.")
            else:
                pts.setData(1000 * b.g, b.y)
                gs = np.linspace(0, b.g.max(), 200)
                fit.setData(1000 * gs, b.y0 + b.dmax * core.bound_fraction(h0.value() / 1000, gs, b.ka))
                sat = float(core.bound_fraction(h0.value() / 1000, b.g, b.ka).max())
                warn = []
                if b.ka * h0.value() / 1000 > 100:
                    warn.append("Ka·[H]0 > 100: Bindung zu stark für diese Konzentration, Ka nur Untergrenze – verdünnen")
                if sat < 0.5:
                    warn.append(f"nur {100 * sat:.0f} % gebunden – mehr Gast zugeben")
                res.setText(f"Ka = {b.ka:.3g} M⁻¹ (lg Ka = {np.log10(b.ka):.2f}), ΔYmax = {b.dmax:.4g}, "
                            f"Y0 = {b.y0:.4g}, R² = {b.r2:.4f}" + "".join(f". {w}" for w in warn) + ".")
            self.line_edit.setText(self.exp_line())

        t.itemChanged.connect(lambda _: read())
        h0.valueChanged.connect(lambda _: read())
        lay = QtWidgets.QVBoxLayout(d)
        lay.addLayout(ui.row("[Wirt]0", h0))
        split = QtWidgets.QSplitter()
        split.addWidget(t)
        split.addWidget(plot)
        split.setSizes([300, 520])
        lay.addWidget(split, 1)
        lay.addWidget(res)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Close)
        bb.rejected.connect(d.close)
        lay.addWidget(bb)
        read()
        self._titr_dialog = d
        d.show()

    def write_pdf(self, path: Path) -> None:
        """PDF-Bericht (A4): Spektrum, Experimentalzeile, Banden mit ε, Bandlücke, Probenangaben."""
        import html

        c = (f"{self.conc_m.value():g} µmol/L" if self.conc_m.value() else
             f"{self.conc.value():g} mg/mL" if self.conc.value() else "–")
        ui.write_pdf(path, self.plot, "".join([
            f"<h3>Experimentalteil</h3><p>{html.escape(self.exp_line())}</p>" if self.bands else "",
            f"<p>Lösungsmittel {html.escape(self.solvent.currentText())}, Konzentration {c}, "
            f"Schichtdicke {self.d.value():g} cm{html.escape(', ' + self.mw.text()) if self.mw.text() else ''}</p>",
            "<h3>Banden</h3>" + ui.html_table(self.table) if self.table.rowCount() else "",
            f"<p>{html.escape(self.gap.text())}</p>" if self.gap.text() else "",
        ]), self.path.name if self.path else "UV/Vis")

    def state(self) -> dict:
        return {"path": str(self.path) if self.path else None, "solvent": self.solvent.currentText(),
                "formula": self.formula.text(), "conc": self.conc.value(), "conc_m": self.conc_m.value(),
                "d": self.d.value(), "lo": self.lo.value(), "rel": self.rel.value(),
                "gap_mode": self.gap_mode.currentIndex(), "km": self.km.isChecked(),
                "tauc_range": list(self._tauc_range) if self._tauc_range else None, "titr": self.titr}

    def restore(self, s: dict, path: Path | None) -> None:
        for w, k, default in ((self.conc, "conc", 0.0), (self.conc_m, "conc_m", 0.0), (self.d, "d", 1.0),
                              (self.lo, "lo", 200.0), (self.rel, "rel", 0.05)):
            w.blockSignals(True)
            w.setValue(s.get(k, default))
            w.blockSignals(False)
        for w in (self.gap_mode, self.km):
            w.blockSignals(True)
        self.gap_mode.setCurrentIndex(s.get("gap_mode", 0))
        self.km.setChecked(s.get("km", False))
        for w in (self.gap_mode, self.km):
            w.blockSignals(False)
        self._tauc_range = tuple(s["tauc_range"]) if s.get("tauc_range") else None
        self.titr = s.get("titr") or {"h0": 0.0, "g": [], "y": []}
        self.solvent.setCurrentText(s.get("solvent", "MeCN"))
        self.formula.setText(s.get("formula", ""))
        if path:
            self.open_path(path)
        self.analyse()
