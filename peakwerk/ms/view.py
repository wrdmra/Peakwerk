"""MS-Modul: exakte Masse und HRMS-Zeile, Isotopenmuster, Summenformelsuche, Massenspektrum (CSV) anzeigen."""

from __future__ import annotations

from ..i18n import tr, KeyComboBox

import html
import warnings
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from .. import chem, ui
from ..nmr.view import BLUE, _fill, _table
from ..plot import make_plot
from . import core, lcms, kendrick, adducts, fragments
from .msms_view import MsmsPanel
from ..marks import marked

ORANGE = "#e67e22"


class KendrickDialog(QtWidgets.QDialog):
    def __init__(self, owner, state):
        super().__init__(owner)
        self.owner = owner
        self.setWindowTitle(tr("Kendrick-Diagramm"))
        self.resize(800,520)
        self.base = QtWidgets.QDoubleSpinBox(decimals=6,minimum=.000001,maximum=10000,value=state.get("base",kendrick.CH2))
        self.nominal = QtWidgets.QSpinBox(minimum=1,maximum=10000,value=state.get("nominal",14))
        self.plot = pg.PlotWidget(background="w")
        self.plot.setLabel("bottom",tr("Nominale Kendrick-Masse"))
        self.plot.setLabel("left","KMD")
        self.scatter = pg.ScatterPlotItem(size=10,pen=pg.mkPen("#313131"))
        self.plot.addItem(self.scatter)
        self.scatter.sigClicked.connect(lambda _,points,*args: self.select_peak(points[0].data()) if points else None)
        self.hint = QtWidgets.QLabel()
        row = QtWidgets.QHBoxLayout()
        for label,widget in (("Basis (u)",self.base),("Nominalmasse",self.nominal)):
            row.addWidget(QtWidgets.QLabel(tr(label))); row.addWidget(widget)
        row.addWidget(ui.button("CH₂",self.reset_base))
        layout = QtWidgets.QVBoxLayout(self)
        layout.addLayout(row); layout.addWidget(self.plot,1); layout.addWidget(self.hint)
        self.base.valueChanged.connect(self.refresh)
        self.nominal.valueChanged.connect(self.refresh)
        self.refresh()

    def reset_base(self):
        self.base.setValue(kendrick.CH2); self.nominal.setValue(14)

    def refresh(self,*_):
        entries = [(i,m) for i,(m,_) in enumerate(sorted(self.owner.peaks,key=lambda p:-p[1])) if np.isfinite(m) and m>0]
        self.peak_rows = [i for i,_ in entries]
        self.masses = [m for _,m in entries]
        base,nominal = self.base.value(),self.nominal.value()
        self.groups = kendrick.homologous_series(self.masses,base,nominal)
        self.defects = [kendrick.kendrick_defect(m,base,nominal) for m in self.masses]
        colors = [pg.mkBrush("#8b929b") for _ in self.masses]
        for n,group in enumerate(self.groups):
            for i in group:
                colors[i] = pg.mkBrush(pg.intColor(n,hues=max(6,len(self.groups)),values=1))
        positions = [(round(kendrick.kendrick_mass(m,base,nominal)),d) for m,d in zip(self.masses,self.defects)]
        self.scatter.setData(pos=np.asarray(positions).reshape(-1,2),data=list(range(len(self.masses))),brush=colors)
        self.hint.setText(tr("Homologe Reihen: {0}").format(len(self.groups)) if self.masses else tr("Keine Peaks vorhanden."))

    def select_peak(self,index):
        if 0 <= index < len(self.masses):
            self.owner.results.setCurrentIndex(2)
            row = self.peak_rows[index]
            self.owner.peak_t.selectRow(row)
            self.owner._take_peak(row)
            self.hint.setText(f"m/z {self.masses[index]:.4f}, KMD {self.defects[index]:.5f}")

    def state(self):
        return {"base":self.base.value(),"nominal":self.nominal.value()}


class MsView(QtWidgets.QWidget):
    title = "MS"

    def __init__(self) -> None:
        super().__init__()
        self.path: Path | None = None
        self.x = self.y = np.zeros(0)
        self.peaks: list[tuple[float, float]] = []
        self.cands: list[core.Candidate] = []
        self.run: lcms.Run | None = None
        self._kendrick_state = {}
        self._kendrick_dialog = None
        self._auto_found = ""  # zuletzt aus dem Spektrum übernommenes m/z (nicht von Hand eingetippt)
        self._busy = False  # Bereichsänderung durch das Programm selbst löst keine neue Anzeige aus
        self.axes_by_user = False

        self.plot, self.vb = make_plot("m/z")
        self.vb.invertX(False)
        self.vb.fit_y = self._fit_y
        self.plot.getPlotItem().showAxis("left")
        self.curve = self.plot.plot([], [], pen=pg.mkPen(BLUE, width=1.2))
        self.sticks = pg.BarGraphItem(x=[], height=[], width=0.02, brush=ORANGE, pen=pg.mkPen(ORANGE))
        self.plot.addItem(self.sticks)

        self.name = QtWidgets.QLabel("Kein Spektrum geladen – Berechnung geht auch ohne.")
        self.name.setObjectName("infoCard")
        self.name.setWordWrap(True)
        self.formula = QtWidgets.QLineEdit(placeholderText="Summenformel oder SMILES, z. B. C13H18O2")
        self.adduct = KeyComboBox()
        self.adduct.addItems([a[0] for a in core.ADDUCTS])
        self.adduct.setCurrentText("[M+Na]+")
        self.method = KeyComboBox(editable=True)
        self.method.addItems(["ESI", "APCI", "EI", "MALDI", "FD", "CI"])
        self.found = QtWidgets.QLineEdit(placeholderText="gemessen, z. B. 229.1201")
        self.result = ui.muted("")
        self.result.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        for w in (self.formula, self.found):
            w.editingFinished.connect(self.calculate)
        self.adduct.currentIndexChanged.connect(lambda _: self.calculate())
        self.method.currentTextChanged.connect(lambda _: self.calculate())
        self.method.activated.connect(lambda _: self._method_chosen())  # nur Wahl von Hand, nicht beim Laden
        self.show_iso = QtWidgets.QCheckBox("Isotopenmuster im Spektrum", checked=True)
        self.show_iso.setToolTip(tr("Berechnetes Isotopenmuster der Formel (orange) über dem gemessenen Spektrum"))
        self.show_iso.toggled.connect(lambda _: self.calculate())
        calc = QtWidgets.QFormLayout()
        calc.addRow("Formel", self.formula)
        calc.addRow("Ion", self.adduct)
        calc.addRow(self.show_iso)
        calc.addRow("Methode", self.method)
        calc.addRow("m/z gef.", self.found)
        self.explanation = ui.muted("")
        self.explanation.setWordWrap(True)
        calc.addRow(self.result)
        calc.addRow(self.explanation)
        calc.addRow(ui.button("HRMS-Zeile kopieren", lambda: QtWidgets.QApplication.clipboard().setText(
            self.line())))

        self.elements = QtWidgets.QLineEdit("CHNO")
        self.elements.setToolTip(tr("Erlaubte Elemente, z. B. CHNOS, CHNOClBr, CHNOPSF"))
        self.tol = QtWidgets.QDoubleSpinBox(decimals=1, minimum=0.1, maximum=50, value=5.0, suffix=" ppm")
        srch = QtWidgets.QFormLayout()
        srch.addRow("Elemente", self.elements)
        srch.addRow("Toleranz", self.tol)
        srch.addRow(ui.button("Summenformel suchen", self.search, "Formeln des neutralen M für das gemessene m/z "
                              "und das gewählte Ion; mit Spektrum auch nach Isotopenmuster sortiert", primary=True))

        # Elementaranalyse (nutzt dieselbe Formel)
        self.solvate = QtWidgets.QLineEdit(placeholderText="Solvat, z. B. 0.5 H2O (optional)")
        self.ea = {e: QtWidgets.QLineEdit(placeholderText="gef. %") for e in core.EA_ELEMENTS}
        self.ea_result = ui.muted("")
        ea = QtWidgets.QFormLayout()
        ea.addRow("Solvat", self.solvate)
        for e, w in self.ea.items():
            ea.addRow(e, w)
            w.editingFinished.connect(self.calc_ea)
        self.solvate.editingFinished.connect(self.calc_ea)
        self.formula.editingFinished.connect(self.calc_ea)
        ea.addRow(self.ea_result)
        ea.addRow(ui.button("EA-Zeile kopieren", lambda: QtWidgets.QApplication.clipboard().setText(self.ea_line())))

        # Chromatogramm (nur bei LC-MS-Läufen sichtbar)
        self.chrom, self.chrom_vb = make_plot("Zeit (s)")
        self.chrom_vb.invertX(False)
        self.chrom.getPlotItem().showAxis("left")
        self.tic_curve = self.chrom.plot([], [], pen=pg.mkPen("#999999", width=1))
        self.eic_curves: list[pg.PlotDataItem] = []
        self.region = pg.LinearRegionItem(brush=pg.mkBrush(41, 128, 185, 50))
        self.bg_region = pg.LinearRegionItem(brush=pg.mkBrush(150, 150, 150, 70))
        self.bg_region.setVisible(False)
        self.chrom.addItem(self.region)
        self.chrom.addItem(self.bg_region)
        self.region.sigRegionChangeFinished.connect(self._range_changed)
        self.bg_region.sigRegionChangeFinished.connect(self._range_changed)
        self.chrom.scene().sigMouseClicked.connect(self._chrom_click)
        self.chrom.setVisible(False)
        self.chrom.setMinimumHeight(110)
        self.eic_text = QtWidgets.QLineEdit(placeholderText="m/z-Liste, z. B. 229.12, 207.14")
        self.eic_ppm = QtWidgets.QDoubleSpinBox(decimals=1, minimum=0.1, maximum=500, value=10.0, suffix=" ppm")
        self.use_bg = QtWidgets.QCheckBox("Untergrund (grau) abziehen")
        self.eic_text.editingFinished.connect(self._draw_eic)
        self.eic_ppm.valueChanged.connect(self._draw_eic)
        self.use_bg.toggled.connect(self._bg_toggled)
        lc = QtWidgets.QFormLayout()
        lc.addRow("EIC m/z", self.eic_text)
        lc.addRow("Fenster", self.eic_ppm)
        lc.addRow(ui.button("EIC aus Formel", self.eic_from_formula,
                            "[M+H]⁺ und [M+Na]⁺ der Formel (negativer Lauf: [M−H]⁻) als Spuren"))
        lc.addRow(self.use_bg)
        lc.addRow(ui.muted("Klick = Spektrum an der Stelle, Ziehen = Zeitbereich (gemittelt)."))
        self.lc_section = ui.Section("Chromatogramm (LC-MS)", lc)
        self.lc_section.setVisible(False)

        self.x_axis = ui.axis_combo(self, {"min": "Zeit / min", "s": "Zeit / s"}, self._axes,
                                    "Zeitachse des Chromatogramms (LC-MS)")
        self.y_axis = ui.axis_combo(self, {"rel": "relative Intensität / %", "abs": "Intensität (absolut)"},
                                    self._axes)
        self.view_form = d = QtWidgets.QFormLayout()
        d.addRow("Chromatogramm x", self.x_axis)
        d.addRow("y-Achse", self.y_axis)
        d.setRowVisible(self.x_axis, False)  # erst mit einem LC-MS-Lauf
        self._axes()

        side = ui.inspector(
            ui.column(ui.button("Massenspektrum öffnen …", self.open_dialog, "CSV/TXT, mzML, mzXML, MGF, JCAMP, CDF", primary=True),
                      self.name, self._measurement_button()),
            self.lc_section,
            ui.Section("Exakte Masse & HRMS", calc),
            ui.Section("Summenformel aus m/z", srch),
            ui.Section("Elementaranalyse (CHNS)", ea, open_=False),
            ui.Section("Darstellung", d))

        self.cand_t = _table(["Summenformel (M)", "Ion m/z", "Δ ppm", "DBE", "Isotopenmuster", "Erklärt durch"])
        self.cand_t.cellDoubleClicked.connect(self._take_candidate)
        self.tol.valueChanged.connect(self.calculate)
        for signal in (self.tol.valueChanged, self.adduct.currentIndexChanged,
                       self.found.textChanged, self.elements.textChanged):
            signal.connect(self._clear_candidates)
        self.peak_t = _table(["m/z", "Int. %"])
        self.peak_t.cellDoubleClicked.connect(self._take_peak)
        self.iso_t = _table(["m/z", "rel. %"])
        self.results = QtWidgets.QTabWidget()
        self.results.setDocumentMode(True)
        self.results.setObjectName("bottomTabs")
        self.results.addTab(ui.column(ui.muted("Doppelklick übernimmt die Formel."), self.cand_t,
                                      margins=(0, 6, 0, 0)), "Kandidaten")
        self.results.addTab(ui.column(self.iso_t, margins=(0, 6, 0, 0)), "Isotopenmuster")
        self.results.addTab(ui.column(ui.muted("Doppelklick übernimmt m/z als gemessenen Wert."), self.peak_t,
                                      ui.button("Kendrick-Diagramm",self.kendrick_dialog), margins=(0, 6, 0, 0)), "Peaks")

        self.ms2_t = _table(["Zeit (s)", "Vorläufer m/z"])
        self.ms2_t.cellDoubleClicked.connect(self._show_ms2)
        self.results.addTab(ui.column(ui.muted("Doppelklick zeigt das MS2-Spektrum; Klick ins Chromatogramm zurück zu MS1."),
                                      self.ms2_t, margins=(0, 6, 0, 0)), "MS2")
        self.results.setTabVisible(3, False)
        self.msms = MsmsPanel(self)
        self.results.addTab(self.msms, "MS/MS")

        vsplit = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        top = QtWidgets.QWidget()  # Chromatogramm über dem Spektrum; bleibt ein Splitter-Teil wie in den anderen Reitern
        tl = QtWidgets.QVBoxLayout(top)
        tl.setContentsMargins(0, 0, 0, 0)
        tl.addWidget(self.chrom, 1)
        tl.addWidget(self.plot, 4)
        vsplit.addWidget(top)
        self.metrics = ui.Metrics()
        vsplit.addWidget(ui.column(self.metrics, self.results, margins=(0, 6, 0, 0)))
        vsplit.setSizes([566, 304])  # wie in den anderen Reitern (test_gui prüft gleiche Spektrumhöhe)
        split = QtWidgets.QSplitter()
        split.addWidget(vsplit)
        split.addWidget(side)
        split.setStretchFactor(0, 1)
        split.setSizes([1000, 310])  # sonst bleibt rechts neben der festen Seitenleiste ein leerer Streifen
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(8, 6, 0, 0)
        lay.addWidget(split)

    # ------------------------------------------------------------ Achsen (nur Darstellung)

    def set_axes(self, x: str | None = None, y: str | None = None) -> None:
        ui.select_axes(self, x, y)

    def _axes(self) -> None:
        """Daten bleiben absolut und in Sekunden; nur die Beschriftung wechselt."""
        rel = self.y_axis.currentData() == "rel"
        top = float(self.y.max(initial=0)) or 1.0
        self.plot.getAxis("left").affine(100 / top if rel else 1.0)
        self.plot.setLabel("left", tr("rel. Intensität / %" if rel else "Intensität"))
        unit = self.x_axis.currentData()
        self.chrom.getAxis("bottom").affine(1 / 60 if unit == "min" else 1.0)
        self.chrom.setLabel("bottom", tr("Zeit (min)" if unit == "min" else "Zeit (s)"))

    # ------------------------------------------------------------ Daten

    def open_dialog(self) -> None:
        start = ui.settings().value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Massenspektrum öffnen", start,
                                                     "Massenspektren (*.csv *.txt *.xy *.mzXML *.mzML *.gz *.mgf *.jdx *.dx *.cdf);;Alle (*)")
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
        run = None
        try:
            with warnings.catch_warnings(record=True) as notes:  # z. B. MGF mit mehreren Spektren
                warnings.simplefilter("always")
                try:
                    run = lcms.read_run(path)  # mzXML/mzML/AIA mit Zeitachse
                except ValueError:
                    run = None  # kein Lauf (CSV, MGF, …) oder defekt: der bisherige Weg meldet Fehler selbst
                self.x, self.y = run.spectrum() if run else core.read_spectrum(path, name)
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, tr("MS"), tr(str(e)))
            return
        self._clear_candidates()
        if self.found.text() == self._auto_found:
            self.found.clear()  # m/z des vorigen Spektrums nicht in die neue HRMS-Zeile übernehmen
        self.path = path
        self.run = run
        self.spectrum = (name if name in [e[0] for e in entries] else entries[0][0]) if entries else ""
        self.choose_button.setVisible(bool(entries))
        self.notes = ("".join(f"<br>{html.escape(str(n.message))}" for n in notes)
                      + ui.measurement_note(entries, self.spectrum))
        self._setup_run()
        self._show_spectrum(self.x, self.y)
        self.vb.autoRange()
        if path.suffix.lower() == ".mgf" and (pre := fragments.mgf_precursor(path)):
            self.msms.precursor.setText(f"{pre:.4f}")

    def _show_spectrum(self, x, y, label: str = "") -> None:
        self.x, self.y = x, y
        self._axes()
        top = float(self.y.max(initial=0)) or 1.0
        self.peaks = core.pick(self.x, self.y)
        self.msms.reset()
        self.name.setText(tr(f"<b>{ui.breakable(self.path.name)}</b><br>{len(self.x)} Punkte, "
                          f"{'Strichspektrum' if core.is_centroid(self.x) else 'Profil'}, {len(self.peaks)} Peaks"
                          + (f"<br>{label}" if label else "") + getattr(self, "notes", "")))
        _fill(self.peak_t, [[f"{m:.4f}", f"{100 * i / top:.1f}"] for m, i in sorted(self.peaks, key=lambda p: -p[1])])
        if self._kendrick_dialog is not None:
            self._kendrick_dialog.refresh()
        if core.is_centroid(self.x):
            self.curve.setData([], [])
            self._stick(self.x, self.y, BLUE, own=True)
        else:
            self.curve.setData(self.x, self.y)
            if hasattr(self, "own_sticks"):
                self.own_sticks.setOpts(x=[], height=[])
        if not self.found.text() and self.peaks:
            self.found.setText(tr(f"{max(self.peaks, key=lambda p: p[1])[0]:.4f}"))
            self._auto_found = self.found.text()
        self.calculate()

    # ------------------------------------------------------------ LC-MS

    def _setup_run(self) -> None:
        """Chromatogramm nur bei Läufen mit mehr als einem Scan und Zeitspanne; sonst bleibt alles wie bei Direkteinspritzung."""
        r = self.run
        lc = r is not None and r.is_lc
        self.chrom.setVisible(lc)
        self.lc_section.setVisible(lc)
        self.view_form.setRowVisible(self.x_axis, lc)
        self.results.setTabVisible(3, r is not None and len(r.ms2_list()) > 0)
        _fill(self.ms2_t, [[f"{t:.1f}", f"{p:.4f}"] for _, t, p in (r.ms2_list() if r else [])])
        self._busy = True
        self.use_bg.setChecked(False)
        self._busy = False
        if not lc:
            return
        t, y = r.tic()
        self.tic_curve.setData(t, y)
        self._busy = True
        self.region.setRegion((float(t.min()), float(t.max())))  # Vorgabe: ganzer Lauf = gemitteltes Spektrum wie bisher
        self.bg_region.setRegion((float(t.min()), float(t.min() + (t.max() - t.min()) * 0.1)))
        self._busy = False
        self._draw_eic()
        self.chrom_vb.autoRange()

    def _bg(self) -> tuple[float, float] | None:
        return tuple(self.bg_region.getRegion()) if self.use_bg.isChecked() else None

    def _range_changed(self) -> None:
        if self._busy or self.run is None:
            return
        t0, t1 = self.region.getRegion()
        x, y = self.run.spectrum(t0, t1, bg=self._bg())
        if not len(x):
            return
        self._show_spectrum(x, y, f"Zeit {t0:.1f}–{t1:.1f} s" + (" (Untergrund abgezogen)" if self._bg() else ""))
        self.vb.autoRange()

    def _chrom_click(self, ev) -> None:
        if self.run is None or not self.run.is_lc or ev.button() != QtCore.Qt.MouseButton.LeftButton:
            return
        pos = self.chrom_vb.mapSceneToView(ev.scenePos())
        if not self.chrom_vb.sceneBoundingRect().contains(ev.scenePos()):
            return
        t = self.run.rt[self.run.ms1()]
        k = int(np.argmin(np.abs(t - pos.x())))
        half = float(np.median(np.diff(t))) / 2 if len(t) > 1 else 0.5
        self.region.setRegion((float(t[k] - half), float(t[k] + half)))
        self._range_changed()

    def _bg_toggled(self, on: bool) -> None:
        self.bg_region.setVisible(on)
        self._range_changed()

    def _eic_masses(self) -> list[float]:
        out = []
        for part in self.eic_text.text().replace(";", ",").split(","):
            try:
                v = float(part.strip().replace(" ", ""))
            except ValueError:
                continue
            if v > 0:
                out.append(v)
        return out

    def _draw_eic(self) -> None:
        for c in self.eic_curves:
            self.chrom.removeItem(c)
        self.eic_curves = []
        if self.run is None or not self.run.is_lc:
            return
        for i, m in enumerate(self._eic_masses()):
            t, y = self.run.eic(m, self.eic_ppm.value())
            curve = self.chrom.plot(t, y, pen=pg.mkPen(["#e67e22", "#1e8449", "#8e44ad", "#c0392b"][i % 4], width=1.3),
                                    name=f"{m:.4f}")
            self.eic_curves.append(curve)

    def eic_from_formula(self) -> None:
        try:
            f = self._formula()
            if f is None or self.run is None:
                return
            pos = self.run.majority_polarity() >= 0
            self.eic_text.setText(", ".join(f"{m:.4f}" for m in lcms.eic_masses(f, pos)))
        except (ValueError, KeyError) as e:
            self.result.setText(tr(f"<span style='color:#c0392b'>{e}</span>"))
            return
        self._draw_eic()

    def _show_ms2(self, row: int, _col: int = 0) -> None:
        k, t, p = self.run.ms2_list()[row]
        x, y = self.run.scan(k)
        self._show_spectrum(x, y, f"MS2 bei {t:.1f} s, Vorläufer {p:.4f}")
        self.msms.scan = row
        self.msms.precursor.setText(f"{p:.4f}" if np.isfinite(p) and p > 0 else "")
        self.msms.ion.setCurrentText("[M-H]-" if self.run.polarity[k] < 0 else "[M+H]+")
        self.vb.autoRange()

    def _stick(self, x, h, color: str, own: bool = False) -> None:
        if own:  # Strichspektrum selbst als Balken, das berechnete Muster kommt dann als zweites Element dazu
            if not hasattr(self, "own_sticks"):
                self.own_sticks = pg.BarGraphItem(x=[], height=[], width=0.02, brush=color, pen=pg.mkPen(color))
                self.plot.addItem(self.own_sticks)
            self.own_sticks.setOpts(x=x, height=h)
        else:
            self.sticks.setOpts(x=x, height=h)

    def _fit_y(self) -> None:
        (a, b), _ = self.vb.viewRange()
        tops = [float(self.y[(self.x >= a) & (self.x <= b)].max(initial=0))] if len(self.x) else []
        tops.append(max(self.sticks.opts.get("height", []) or [0]))
        low = min(self.msms.mirror.opts.get("height", []) or [0])  # gespiegelte Referenz unter der Achse
        self.vb.setYRange(low * 1.1, (max(tops) or 1.0) * 1.15, padding=0)

    # ------------------------------------------------------------ Rechnen

    def _formula(self) -> dict[str, int] | None:
        t = self.formula.text().strip()
        if not t:
            return None
        try:
            return core.parse_formula(t)
        except ValueError:
            return core.parse_formula(chem.formula(chem.parse_smiles(t)))  # kein Formeltext → als SMILES lesen

    def _found(self) -> float | None:
        try:
            value = float(self.found.text().replace(",", "."))
            return value if np.isfinite(value) and value > 0 else None
        except ValueError:
            return None

    def kendrick_dialog(self):
        if self._kendrick_dialog is None:
            self._kendrick_dialog = KendrickDialog(self,self._kendrick_state)
        self._kendrick_dialog.show()
        self._kendrick_dialog.raise_()
        return self._kendrick_dialog

    def _explain(self, found, formula):
        if not found or not formula:
            return "–"
        try:
            matches = adducts.explain(found,[core.mass(formula)],self.tol.value())
        except (ValueError, ZeroDivisionError):
            return "–"
        return ", ".join(f"{e.adduct} ({e.ppm:+.2f} ppm)" for e in matches) or "–"

    def calculate(self) -> None:
        self.explanation.clear()
        try:
            f = self._formula()
            if f is None:
                self.result.setText("")
                self.metrics.set([])
                self.sticks.setOpts(x=[], height=[])
                self.iso_t.setRowCount(0)
                return
            name = self.adduct.currentText()
            calc = core.mz(f, name)
        except (ValueError, KeyError) as e:
            self.result.setText(tr(f"<span style='color:#c0392b'>{e}</span>"))
            self.metrics.set([])
            self.iso_t.setRowCount(0)
            return
        found = self._found()
        txt = f"M = {core.hill(f)}, {core.mass(f):.4f} (DBE {core.dbe(f):g})<br>{name}: <b>{calc:.4f}</b>"
        tiles = [("Summenformel", core.hill(f)), ("M (monoisotop)", f"{core.mass(f):.4f}"), ("DBE", f"{core.dbe(f):g}"),
                 (f"{name} ber.", f"{calc:.4f}")]
        if found:
            d = core.ppm(found, calc)
            fits, delta = abs(d) <= self.tol.value(), f"{d:+.1f} ppm"
            if self._nominal(found):
                fits, delta = found == round(calc), tr("{0} u (Nennmasse)").format(f"{found - round(calc):+.0f}")
            ok = "#1e8449" if fits else "#c0392b"
            txt += f"<br>gefunden {found:.4f}: <b style='color:{ok}'>{marked(delta, 'ok' if fits else 'bad')}</b>"
            tiles += [("gefunden", f"{found:.4f}"), ("Abweichung", delta, ok)]
        elif self.found.text().strip():
            txt += "<br>Ungültiges m/z. Bitte eine positive, endliche Zahl eingeben."
        self.result.setText(txt)
        self.explanation.setText(tr("Erklärt durch") + ": " + self._explain(found,f))
        self.metrics.set(tiles)
        pat = core.isotope_pattern(f, name, min_rel=1e-3)
        _fill(self.iso_t, [[f"{m:.4f}", f"{100 * p:.1f}"] for m, p in pat])
        scale = max((i for m, i in self.peaks if abs(m - calc) < 0.05), default=float(self.y.max()) if len(self.y) else 1.0)
        if self.show_iso.isChecked():
            self.sticks.setOpts(x=[m for m, _ in pat], height=[p * scale for _, p in pat])
        else:
            self.sticks.setOpts(x=[], height=[])
        if not len(self.x):
            self.vb.setXRange(calc - 2, calc + 4, padding=0)
            self._fit_y()

    def _method_chosen(self) -> None:
        """EI erzeugt Radikalkationen, keine Addukte."""
        if self.method.currentText() == "EI":
            self.adduct.setCurrentText("[M]+")

    def _nominal(self, found: float | None) -> bool:
        """Spektrum nur mit ganzzahligen m/z (Nennmassen): ppm-Abweichung und HRMS-Angabe wären sinnlos."""
        return bool(found and len(self.x) and found == round(found) and np.all(self.x == np.round(self.x)))

    def line(self) -> str:
        try:
            f = self._formula()
            found = None if self._nominal(self._found()) else self._found()
            return core.hrms_line(f, self.adduct.currentText(), found, self.method.currentText()) if f else ""
        except (ValueError, KeyError):
            return ""  # Formel/SMILES nicht lesbar: Meldung steht schon im Ergebnisfeld

    def _ea_found(self) -> dict[str, float]:
        out = {}
        for e, w in self.ea.items():
            try:
                out[e] = float(w.text().replace(",", "."))
            except ValueError:
                pass  # leer = nicht gemessen
        return out

    def calc_ea(self) -> None:
        try:
            f = self._formula()
            if f is None:
                self.ea_result.setText("")
                return
            calc = core.composition(core.with_solvate(f, self.solvate.text()))
            chk = core.ea_check(f, self._ea_found(), self.solvate.text())
        except (ValueError, KeyError) as e:
            self.ea_result.setText(tr(f"<span style='color:#c0392b'>{e}</span>"))
            return
        rows = []
        for e in core.EA_ELEMENTS:
            if e in chk:
                c, d, ok = chk[e]
                rows.append(f"{e} {c:.2f} → <b style='color:{'#1e8449' if ok else '#c0392b'}'>{marked(f'{d:+.2f}', 'ok' if ok else 'bad')}</b>")
            elif calc.get(e):
                rows.append(f"{e} {calc[e]:.2f}")
        self.ea_result.setText("berechnet → Abweichung (± 0,4):<br>" + ", ".join(rows))

    def ea_line(self) -> str:
        try:
            f = self._formula()
            return core.ea_line(f, self._ea_found(), self.solvate.text()) if f else ""
        except (ValueError, KeyError):
            return ""

    def write_pdf(self, path: Path) -> None:
        """PDF-Bericht (A4): Spektrum, HRMS-Zeile, Elementaranalyse, Isotopenmuster, Kandidaten, stärkste Peaks."""
        import html

        line = self.line()
        ea = self.ea_line() if self._ea_found() else ""
        ui.write_pdf(path, self.plot, "".join([
            f"<h3>{tr('Experimentalteil')}</h3><p>{html.escape(line)}</p>" if line else "",
            f"<h3>{tr('Elementaranalyse')}</h3><p>{html.escape(ea)}</p>" if ea else "",
            f"<h3>{tr('Isotopenmuster (berechnet)')}</h3>" + ui.html_table(self.iso_t) if self.iso_t.rowCount() else "",
            f"<h3>Summenformel-Kandidaten ({html.escape(self.elements.text())}, ± {self.tol.value():g} ppm)</h3>"
            + ui.html_table(self.cand_t, 15) if self.cand_t.rowCount() else "",
            f"<h3>{tr('Mögliche Fragmente (MS/MS)')}</h3>" + ui.html_table(self.msms.table) if self.msms.table.rowCount() else "",
            f"<h3>{tr('Stärkste Peaks')}</h3>" + ui.html_table(self.peak_t, 20) if self.peak_t.rowCount() else "",
        ]), self.path.name if self.path else tr("Massenspektrometrie"))

    def search(self) -> list[core.Candidate]:
        found = self._found()
        if not found:
            QtWidgets.QMessageBox.information(self, tr("Summenformel"), tr("Zuerst das gemessene m/z eintragen."))
            return []
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        try:
            self.cands = core.search(found, self.adduct.currentText(), self.tol.value(), self.elements.text() or "CHNO",
                                     observed=self.peaks or None)
        except (ValueError, KeyError) as e:
            QtWidgets.QMessageBox.warning(self, tr("Summenformel"), tr(str(e)))
            return []
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        _fill(self.cand_t, [[c.text, f"{c.mz:.4f}", f"{c.ppm:+.1f}", f"{c.dbe:g}",
                             "" if c.iso is None else f"{100 * c.iso:.1f} % Abw.", self._explain(found,c.formula)] for c in self.cands])
        self.results.setCurrentIndex(0)
        return self.cands

    def _clear_candidates(self) -> None:
        self.cands = []
        self.cand_t.setRowCount(0)

    def _take_candidate(self, row: int, _col: int = 0) -> None:
        self.formula.setText(self.cands[row].text)
        self.calculate()

    def _take_peak(self, row: int, _col: int = 0) -> None:
        self.found.setText(self.peak_t.item(row, 0).text())
        self._auto_found = self.found.text()
        self.calculate()

    # ------------------------------------------------------------ Auswertung speichern

    def state(self) -> dict:
        return {"path": str(self.path) if self.path else None, "spectrum": self.spectrum, "formula": self.formula.text(),
                "iso": self.show_iso.isChecked(),
                "adduct": self.adduct.currentText(), "method": self.method.currentText(), "found": self.found.text(),
                "elements": self.elements.text(), "tol": self.tol.value(), "solvate": self.solvate.text(),
                "ea": {e: w.text() for e, w in self.ea.items()},
                "kendrick": self._kendrick_dialog.state() if self._kendrick_dialog else self._kendrick_state,
                "lc": {"range": list(self.region.getRegion()), "eic": self.eic_text.text(), "ppm": self.eic_ppm.value(),
                       "bg": list(self.bg_region.getRegion()) if self.use_bg.isChecked() else None}
                if self.run is not None and self.run.is_lc else None,
                "msms": self.msms.state(), "x_axis": self.x_axis.currentData(), "y_axis": self.y_axis.currentData(),
                "axes_by_user": self.axes_by_user}

    def restore(self, s: dict, path: Path | None) -> None:
        self._kendrick_state = s.get("kendrick", {})
        if self._kendrick_dialog:
            self._kendrick_dialog.close()
            self._kendrick_dialog.deleteLater()
            self._kendrick_dialog = None
        self.formula.setText(s.get("formula", ""))
        self.show_iso.setChecked(s.get("iso", True))  # ältere Sitzungen: an
        self.adduct.setCurrentText(s.get("adduct", "[M+Na]+"))
        self.method.setCurrentText(s.get("method", "ESI"))
        self.found.setText(s.get("found", ""))
        self._auto_found = ""  # gespeicherter Wert gilt als gewollt
        self.elements.setText(s.get("elements", "CHNO"))
        self.tol.setValue(s.get("tol", 5.0))
        self.solvate.setText(s.get("solvate", ""))
        for e, w in self.ea.items():
            w.setText(s.get("ea", {}).get(e, ""))
        self.calc_ea()
        if path:
            self.open_path(path, s.get("spectrum", ""))
        lc = s.get("lc")  # älteren Sitzungen fehlt der Schlüssel
        if lc and self.run is not None and self.run.is_lc:
            self.eic_text.setText(lc.get("eic", ""))
            self.eic_ppm.setValue(lc.get("ppm", 10.0))
            self._busy = True
            self.region.setRegion(lc["range"])
            if lc.get("bg"):
                self.bg_region.setRegion(lc["bg"])
            self.use_bg.setChecked(bool(lc.get("bg")))
            self._busy = False
            self._draw_eic()
            self._range_changed()
        self.msms.restore(s.get("msms") or {})  # älteren Sitzungen fehlt der Schlüssel
        for combo, key in ((self.x_axis, "x_axis"), (self.y_axis, "y_axis")):
            combo.setCurrentIndex(max(0, combo.findData(s.get(key))))
        self.axes_by_user = s.get("axes_by_user", False)
        self.calculate()
