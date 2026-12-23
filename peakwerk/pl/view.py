"""Fluoreszenz-Modul: Emissionsspektrum (CSV/TXT), Maxima, Stokes-Verschiebung, relative Quantenausbeute, PDF."""

from __future__ import annotations

from ..verrechnen_view import CorrectionMixin
from ..i18n import tr, KeyComboBox

from collections.abc import Callable
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from .. import tabelle, ui, verrechnen
from ..nmr.view import BLUE, PEAK_C, _fill, _table
from ..plot import make_plot
from ..uv import core as uvc
from . import core
from .series import SeriesDialog

REF_C = "#d9822b"


class PlView(QtWidgets.QWidget, CorrectionMixin):
    title = "Fluoreszenz"
    calc_kind = "pl"

    def __init__(self) -> None:
        super().__init__()
        self.init_baseline()
        self.path: Path | None = None
        self.ref_path: Path | None = None
        self.x = self.y = np.zeros(0)
        self.ref_xy: tuple[np.ndarray, np.ndarray] | None = None
        self.ex_path: Path | None = None
        self.ex_xy: tuple[np.ndarray, np.ndarray] | None = None
        self.ex: list[uvc.Band] = []
        self.em: list[uvc.Band] = []
        self.phi: float | None = None
        self.result: core.Yield | None = None  # gesetzt, wenn Φ aus der Verdünnungsreihe stammt
        self.correction: dict | None = None  # Korrekturkurve des Detektors
        self.series: dict[str, list[dict]] = {"probe": [], "standard": []}  # {"a", "f", "path"}
        self.series_fits: dict[str, core.Fit] = {}
        self.series_problems: list[str] = []
        self._series_dialog: SeriesDialog | None = None
        self.absorption: Callable[[], tuple[np.ndarray, np.ndarray] | None] = lambda: None  # setzt das Hauptfenster
        self._marks: list[pg.GraphicsObject] = []
        self.absorption_info: Callable[[], tuple[str, float, bool]] = lambda: ("", 1.0, False)  # Name, d, Reflexion
        self.axes_by_user = False  # True: Achsen selbst gewählt, keine Vorauswahl mehr aus der Datei
        self._scale = 1.0  # Teiler der angezeigten Intensität (1 oder Maximum)
        self._unit = "int"  # angezeigte y-Größe (Überlagerungen erzwingen „normiert“)
        self._axes: tuple = ()
        self.y_axis = ui.axis_combo(self, {"int": "Intensität a. u.", "norm": "normiert"}, self.analyse)
        self.x_axis = ui.axis_combo(
            self, {"nm": "Wellenlänge / nm", "eV": "Energie / eV", "cm-1": "Wellenzahl / cm⁻¹"}, self.analyse,
            "Bei eV und cm⁻¹ wird die Emission mit dem Jacobi-Faktor λ²/(h·c) bzw. λ²/10⁷ umgerechnet "
            "(Intensität je Energie- bzw. Wellenzahlintervall). Maximum, Halbwertsbreite und Quantenausbeute "
            "werden weiter in nm bestimmt.")

        self.plot, self.vb = make_plot("λ / nm")
        self.vb.invertX(False)
        self.plot.getPlotItem().showAxis("left")
        self.plot.setLabel("left", tr("Intensität / a. u."))
        self.curve = self.plot.plot([], [], pen=pg.mkPen(BLUE, width=1.4))
        self.ref_curve = self.plot.plot([], [], pen=pg.mkPen(REF_C, width=1, style=QtCore.Qt.PenStyle.DashLine))
        self.abs_curve = self.plot.plot([], [], pen=pg.mkPen("#888888", width=1))
        self.ex_curve = self.plot.plot([], [], pen=pg.mkPen("#2a9d5c", width=1.2, style=QtCore.Qt.PenStyle.DotLine))
        self.init_calc()
        self._raman: list = []

        self.name = QtWidgets.QLabel("Kein Emissionsspektrum geladen.")
        self.name.setObjectName("infoCard")
        self.name.setWordWrap(True)
        self.solvent = KeyComboBox(editable=True)
        self.solvent.addItems(list(core.REFRACTIVE))
        self.solvent.setCurrentText("MeCN")
        self.n = QtWidgets.QDoubleSpinBox(decimals=3, minimum=1.0, maximum=2.0, singleStep=0.001, value=1.344)
        self.lam_ex = QtWidgets.QDoubleSpinBox(decimals=0, minimum=0, maximum=1500, value=0, suffix=" nm")
        self.lam_ex.setToolTip(tr("Anregungswellenlänge (0 = nicht angeben)"))
        self.lo = QtWidgets.QDoubleSpinBox(decimals=0, minimum=0, maximum=1500, value=0, suffix=" nm")
        self.lo.setToolTip(tr("Maxima und Integral erst ab hier (Streulicht der Anregung ausschließen; 0 = λex + 10 nm)"))
        self.rel = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0.01, maximum=0.9, singleStep=0.01, value=0.1)
        self.lam_abs = QtWidgets.QDoubleSpinBox(decimals=0, minimum=0, maximum=1500, value=0, suffix=" nm")
        self.lam_abs.setToolTip(tr("Absorptionsmaximum für die Stokes-Verschiebung (0 = keine)"))
        self.a = QtWidgets.QDoubleSpinBox(decimals=4, minimum=0, maximum=3, singleStep=0.01, value=0)
        self.a.setToolTip(tr("Absorption der Probe bei λex (für die Quantenausbeute; ideal ≤ 0,1)"))
        f = QtWidgets.QFormLayout()
        f.addRow("Lösungsmittel", self.solvent)
        f.addRow("n", self.n)
        f.addRow("λex", self.lam_ex)
        f.addRow("Auswerten ab", self.lo)
        f.addRow("Prominenz", self.rel)
        f.addRow(ui.button("Peakanpassung …", self.open_peakfit, "Emissionsbanden mit Voigt/Gauß/Lorentz anpassen"))
        f.addRow(self.baseline_buttons())
        f.addRow(ui.button("Verrechnen …", self.open_calc,
                           "Leerprobe abziehen und inneren Filter korrigieren; die Datei bleibt unverändert"))
        self.raman = QtWidgets.QCheckBox("Raman-Lage des Lösungsmittels")
        self.raman.setChecked(True)
        self.raman.setToolTip(tr("Zeigt, wo Raman-Streuung des Lösungsmittels bei λex liegt (nichts wird abgezogen)"))
        self.raman.toggled.connect(lambda _: self.analyse())
        f.addRow(self.raman)
        f.addRow("λabs", self.lam_abs)
        f.addRow("A(λex)", self.a)
        f.addRow(ui.button("λabs und A(λex) aus UV/Vis-Reiter", self.take_uv,
                           "Längstwellige Bande und Absorption bei λex aus dem geöffneten UV/Vis-Spektrum"))

        self.standard = KeyComboBox()
        self.standard.addItems(["– keine –"] + [f"{s.name} ({s.solvent}), Φ = {s.phi}" for s in core.STANDARDS])
        self.std_warn = ui.muted("")
        self.std_warn.setWordWrap(True)
        self.phi_ref = QtWidgets.QDoubleSpinBox(decimals=5, minimum=0, maximum=1, singleStep=0.01, value=0)
        self.n_ref = QtWidgets.QDoubleSpinBox(decimals=3, minimum=1.0, maximum=2.0, singleStep=0.001, value=1.333)
        self.a_ref = QtWidgets.QDoubleSpinBox(decimals=4, minimum=0, maximum=3, singleStep=0.01, value=0)
        self.f_ref = QtWidgets.QDoubleSpinBox(decimals=1, minimum=0, maximum=1e15, value=0)
        self.f_ref.setToolTip(tr("Integrierte Emission des Standards (gleiche Geräteeinstellungen) – oder Spektrum laden"))
        self.ref_name = ui.muted("")
        self.ex_name = ui.muted("")
        self.ex_name.setWordWrap(True)
        self.u_phi_ref = QtWidgets.QDoubleSpinBox(decimals=5, minimum=0, maximum=1, singleStep=0.005, value=0)
        self.u_phi_ref.setToolTip(tr("Standardunsicherheit von Φ des Standards (0 = keine bekannt)"))
        self.u_n = QtWidgets.QDoubleSpinBox(decimals=4, minimum=0, maximum=0.1, singleStep=0.001, value=0.002)
        self.u_n.setToolTip(tr("Standardunsicherheit je Brechungsindex. 0,002 ist eine Annahme (n bei der D-Linie "
                               "statt bei der Emission, Temperatur); bei gleichem n für Probe und Standard entfällt sie."))
        self.corr_name = ui.muted("")
        self.corr_name.setWordWrap(True)
        self.corr_mode = KeyComboBox()
        self.corr_mode.addItem(tr("Faktor (Signal × Wert)"), False)
        self.corr_mode.addItem(tr("Empfindlichkeit (Signal ÷ Wert)"), True)
        f.addRow(ui.button("Korrekturkurve laden …", self.open_correction_dialog,
                           "Spektrale Korrektur des Detektors: CSV/TXT mit Wellenlänge und Wert. Sie gilt für Probe, "
                           "Standard, Reihe und Leerprobe; laut Kopf schon korrigierte Dateien bleiben unverändert."))
        f.addRow("Kurve ist", self.corr_mode)
        f.addRow(ui.button("Korrekturkurve entfernen", lambda: self.set_correction(None)))
        f.addRow(self.corr_name)
        g = QtWidgets.QFormLayout()
        g.addRow("Standard", self.standard)
        g.addRow(self.std_warn)
        g.addRow("Φ Standard", self.phi_ref)
        g.addRow("u(Φ Standard)", self.u_phi_ref)
        g.addRow("u(n)", self.u_n)
        g.addRow("n Standard", self.n_ref)
        g.addRow("A Standard", self.a_ref)
        g.addRow("F Standard", self.f_ref)
        g.addRow(ui.button("Emission des Standards laden …", self.open_ref_dialog))
        g.addRow(self.ref_name)
        g.addRow(ui.button("Verdünnungsreihe …", self.open_series,
                           "Φ aus den Steigungen Fläche gegen Absorptanz für Probe und Standard, mit Unsicherheit"))
        h = QtWidgets.QFormLayout()
        h.addRow("y-Achse", self.y_axis)
        h.addRow("x-Achse", self.x_axis)
        h.addRow(ui.auto_button(self))
        side = ui.inspector(
            ui.column(ui.button("Emissionsspektrum öffnen …", self.open_dialog, "CSV/TXT: Wellenlänge (nm), Intensität",
                                primary=True), self.name),
            ui.Section("Probe & Auswertung", f), ui.Section("Darstellung", h), ui.Section("Anregungsspektrum", ui.column(
                ui.button("Anregungsspektrum öffnen …", self.open_ex_dialog,
                          "Bei fester λem gemessenes Anregungsspektrum (CSV/TXT: Wellenlänge, Intensität)"),
                ui.button("λex = stärkstes Anregungsmaximum", self.take_ex), self.ex_name)),
            ui.Section("Quantenausbeute (relativ)", g))

        self.solvent.currentTextChanged.connect(lambda _: self._solvent(self.solvent.currentText()))
        self.standard.currentIndexChanged.connect(self._standard)
        for w in (self.n, self.lam_ex, self.lo, self.rel, self.lam_abs, self.a, self.phi_ref, self.n_ref, self.a_ref,
                  self.f_ref, self.u_phi_ref, self.u_n):
            w.valueChanged.connect(lambda _: self.analyse())
        self.lam_ex.valueChanged.connect(lambda _: self.calc and self.calc.get("ife") and self.recompute())
        self.solvent.currentTextChanged.connect(lambda _: self.analyse())
        self.corr_mode.currentIndexChanged.connect(
            lambda _: self.correction and self.set_correction({**self.correction, "divide": self.corr_mode.currentData()}))

        self.table = _table(["λem / nm", "I rel. %", "FWHM / nm"])
        self.info = ui.Hint()
        self.axis_note = ui.Hint()
        self.metrics = ui.Metrics()
        self.cie_xy: tuple[float, float] | None = None
        self.line_edit = ui.exp_text()
        bottom = ui.column(self.metrics, self.table, self.axis_note, self.info, self.calc_hint, ui.exp_card(self.line_edit, self.exp_line),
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

    # ------------------------------------------------------------ Eingaben

    def _ask(self, title: str) -> Path | None:
        start = ui.settings().value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, title, start, "Spektrum (*.csv *.txt *.dat *.asc);;Alle (*)")
        return Path(f) if f else None

    def open_dialog(self) -> None:
        if p := self._ask("Emissionsspektrum öffnen"):
            self.open_path(p)

    def open_ref_dialog(self) -> None:
        if p := self._ask("Emission des Standards laden"):
            self.set_reference(p)

    def open_ex_dialog(self) -> None:
        if p := self._ask("Anregungsspektrum öffnen"):
            self.set_excitation(p)

    def set_excitation(self, path: Path | None) -> None:
        self.ex_path, self.ex_xy = path, None
        if path:
            try:
                self.ex_xy = core.load(path)  # Anregung: die Emissionskorrektur gilt hier nicht
            except (OSError, ValueError) as e:
                QtWidgets.QMessageBox.warning(self, tr("Anregungsspektrum"), tr(str(e)))
                self.ex_path = None
        self.analyse()

    def take_ex(self) -> None:
        if self.ex:
            self.lam_ex.setValue(max(self.ex, key=lambda b: b.a).nm)

    def open_path(self, path: Path) -> None:
        try:
            self.x, self.y = core.load(path, self.correction)
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, tr("Fluoreszenz"), tr(str(e)))
            return
        self.reset_baseline()
        if self.path not in (None, path):  # Absorption und Reihe der vorigen Probe gelten nicht für diese
            self.series["probe"] = []
            for w in (self.a, self.lam_abs):
                w.blockSignals(True)
                w.setValue(0)
                w.blockSignals(False)
        self.path = path
        spalten = tabelle.kopf(path)
        ui.file_axes(self, *tabelle.axes("pl", spalten))
        self._axes = ()
        self.name.setText(tr(f"<b>{ui.breakable(path.name)}</b><br>{self.x.min():.0f}–{self.x.max():.0f} nm, {len(self.x)} Punkte") + ui.column_note(path) + ui.head_note(path, spalten))
        self.analyse()

    def set_reference(self, path: Path | None) -> None:
        from_file = self.ref_xy is not None
        self.ref_path, self.ref_xy = path, None
        if path:
            try:
                self.ref_xy = core.load(path, self.correction)
            except (OSError, ValueError) as e:
                QtWidgets.QMessageBox.warning(self, tr("Fluoreszenz-Standard"), tr(str(e)))
                self.ref_path = None
        if from_file and self.ref_xy is None:  # F aus der vorigen Standard-Datei gilt nicht mehr
            self.f_ref.blockSignals(True)
            self.f_ref.setValue(0)
            self.f_ref.blockSignals(False)
        self.ref_name.setText(self.ref_path.name if self.ref_path else "")
        self.analyse()

    def _solvent(self, name: str) -> None:
        if name in core.REFRACTIVE:
            self.n.setValue(core.REFRACTIVE[name])

    def _standard(self, i: int) -> None:
        self.standard.setToolTip(tr(core.STANDARDS[i - 1].note) if i > 0 else "")
        self.std_warn.setText(tr(core.STANDARDS[i - 1].warn) if i > 0 and core.STANDARDS[i - 1].warn else "")
        if i > 0:
            s = core.STANDARDS[i - 1]
            self.phi_ref.setValue(s.phi)
            self.n_ref.setValue(s.n)
            self.u_phi_ref.setValue(s.u)

    # ------------------------------------------------------------ Detektorkorrektur und Verdünnungsreihe

    def open_correction_dialog(self) -> None:
        if p := self._ask("Korrekturkurve laden"):
            try:
                self.set_correction(core.load_correction(p, self.corr_mode.currentData()))
            except (OSError, ValueError) as e:
                QtWidgets.QMessageBox.warning(self, tr("Korrekturkurve"), tr(str(e)))

    def set_correction(self, correction: dict | None) -> None:
        """Kurve setzen oder entfernen; alle Spektren werden neu aus den Dateien gelesen, nie zweimal korrigiert."""
        old = self.correction
        try:
            main = core.load(self.path, correction) if self.path else None
            ref = core.load(self.ref_path, correction) if self.ref_path else None
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, tr("Korrekturkurve"), tr(str(e)))
            return
        self.correction = correction
        self.ref_xy = ref
        if main is not None and correction != old:
            self.x, self.y = main
            self._raw, self._baseline_raw = None, None
            self.baseline_undo.invalidate()  # Schritte davor gehören zu den unkorrigierten Werten
            if self.calc:
                self.recompute()
            elif self.baseline_config:
                self.baseline_changed()
        self.analyse()

    def head_state(self, path: Path) -> bool | None:
        try:
            return core.head_corrected(path)
        except OSError:
            return None

    def series_files(self) -> list[Path]:
        return [Path(r["path"]) for rows in self.series.values() for r in rows if r.get("path")]

    def add_series(self, group: str, paths) -> None:
        self.series[group] += [{"a": 0.0, "f": 0.0, "path": str(p)} for p in paths]
        self.analyse()

    def open_series(self) -> None:
        if self._series_dialog is None:
            self._series_dialog = SeriesDialog(self)
        self.analyse()
        self._series_dialog.show()
        self._series_dialog.raise_()

    def _evaluate_series(self) -> None:
        """F je Zeile aus der Datei (gleicher Bereich und gleiche Kurve wie beim Spektrum), dann die Geraden."""
        self.series_fits, self.series_problems, self.result = {}, [], None
        lo = self._start()
        for group, rows in self.series.items():
            for r in rows:
                if r.get("path"):
                    try:
                        r["f"] = core.integral(*core.load(r["path"], self.correction), lo)
                    except (OSError, ValueError):
                        self.series_problems.append(tr("{f}: nicht lesbar, gespeicherte Fläche verwendet")
                                                    .format(f=Path(r["path"]).name))
            points = [r for r in rows if r["a"] > 0 and r["f"] > 0]
            if points:
                try:
                    self.series_fits[group] = core.fit_series([r["a"] for r in points], [r["f"] for r in points])
                except ValueError as e:
                    self.series_problems.append(f"{tr(group.capitalize())}: {tr(str(e))}")
        if len(self.series_fits) == 2 and self.phi_ref.value() > 0:
            self.result = core.quantum_yield_series(
                self.series_fits["probe"], self.series_fits["standard"], self.n.value(), self.n_ref.value(),
                self.phi_ref.value(), self.u_phi_ref.value(), self.u_n.value())

    def series_hints(self) -> list[str]:
        """Warnungen und Unsicherheitsbudget der Reihe als Sätze."""
        out = list(self.series_problems)
        for group, fit in self.series_fits.items():
            name = tr(group.capitalize())
            if fit.high:
                out.append(tr("Achtung: {g}: Punkte mit A > 0,1 (innerer Filter): {n}").format(g=name, n=fit.high))
            if fit.curved:
                out.append(tr("Achtung: {g}: die Reihe ist gekrümmt – verdünnter messen").format(g=name))
            if fit.offset:
                out.append(tr("{g}: Achsenabschnitt ≠ 0 – Leerprobe oder Lösungsmitteluntergrund prüfen").format(g=name))
        if r := self.result:
            top = max(r.budget, key=r.budget.get)
            out.append(tr("ΦF = {v} (U, 95 %, k = {k}); Standardunsicherheit {u}; größter Beitrag: {t} ({p} %)").format(
                v=core.pm(r.phi, r.expanded), k=f"{r.k:.2f}", u=f"{r.u:.2g}", t=tr(top),
                p=f"{100 * (r.budget[top] / r.u) ** 2:.0f}" if r.u else "0"))
            if not self.u_phi_ref.value():
                out.append(tr("Ohne Unsicherheit von Φ Standard: U ist zu klein"))
        return out

    def correction_hints(self) -> list[str]:
        """Stand der Detektorkorrektur für alle Dateien, die in Φ eingehen."""
        files = [p for p in (self.path, self.ref_path, *self.series_files()) if p]
        states = [self.head_state(p) for p in files]
        done = sum(s is True for s in states)
        if self.correction:
            out = [tr("Detektorkorrektur angewendet: {f} ({a}–{b} nm, außerhalb abgeschnitten)").format(
                f=self.correction["name"], a=f"{self.correction['x'][0]:.0f}", b=f"{self.correction['x'][-1]:.0f}")]
            if done:
                out.append(tr("{n} Datei(en) laut Kopf schon korrigiert: Kurve dort nicht noch einmal angewendet")
                           .format(n=done))
            if None in states:
                out.append(tr("Kopf sagt nichts zur Korrektur: sicherstellen, dass das Gerät nicht schon korrigiert hat"))
        elif files and done == len(files):
            out = [tr("Laut Dateikopf im Gerät korrigiert")]
        else:
            out = [tr("Ohne Detektorkorrektur (keine Kurve geladen; im NIR entscheidend)")]
            if done:
                out.append(tr("Achtung: nur ein Teil der Dateien ist laut Kopf korrigiert"))
        if self.correction and any(not r.get("path") and r["f"] > 0 for rows in self.series.values() for r in rows):
            out.append(tr("Von Hand eingetragene Flächen F werden nicht korrigiert"))
        return out

    def take_uv(self) -> None:
        xy = self.absorption()
        if xy is None:
            QtWidgets.QMessageBox.information(self, tr("Fluoreszenz"), tr("Im UV/Vis-Reiter ist kein Spektrum geöffnet."))
            return
        x, y = xy
        b = uvc.bands(x, y)
        if b:
            self.lam_abs.setValue(b[-1].nm)  # längstwellige Bande: S0→S1
        if self.lam_ex.value() and x.min() <= self.lam_ex.value() <= x.max():
            self.a.setValue(float(np.interp(self.lam_ex.value(), x, y)))

    # ------------------------------------------------------------ Auswertung

    def load_reference(self, path: Path, name: str):
        return core.load(path, self.correction)

    def calc_params(self, calc: dict) -> None:
        if calc.get("ife"):
            calc["ife"]["lam_ex"] = self.lam_ex.value()

    def ife_recipe(self, stored: dict | None = None) -> dict:
        """Absorption für den inneren Filter: aus dem UV/Vis-Reiter, sonst die im Rezept gespeicherte."""
        xy = self.absorption()
        name, d, reflectance = self.absorption_info()
        if xy is not None and not reflectance:
            return {"x": [float(v) for v in xy[0]], "y": [float(v) for v in xy[1]], "d": d, "uv": name,
                    "lam_ex": self.lam_ex.value()}
        if stored:
            return {**stored, "lam_ex": self.lam_ex.value()}
        raise ValueError("Im UV/Vis-Reiter ist kein Absorptionsspektrum geöffnet.")

    def open_peakfit(self) -> None:
        from ..peakfit_view import open_peakfit

        if not len(self.x):
            return open_peakfit(self, self.x, self.y, [])
        lo = self._start()
        top = (float(self.y[self.x >= lo].max()) if (self.x >= lo).any() else float(self.y.max())) or 1.0
        # Anpassung wie die Darstellung auf das Maximum normiert
        open_peakfit(self, self.x, self.y / top, [
            {"x0": b.nm, "height": b.a / top, "width": core.fwhm(self.x, self.y, b.nm) or 20.0} for b in self.em],
            lambda a: a * top)

    def set_axes(self, x: str | None = None, y: str | None = None) -> None:
        ui.select_axes(self, x, y)

    def plot_xy(self, x, y):
        """(Wellenlänge nm, Intensität je nm) → Koordinaten der gewählten Achsen, auch für Peakanpassung."""
        unit = self.x_axis.currentData()
        return uvc.x_from_nm(x, unit), np.asarray(y, float) * uvc.jacobian(x, unit) / self._scale

    def _top(self, x, y) -> float:
        lo = self._start()
        return (float(y[x >= lo].max()) if (x >= lo).any() else float(y.max())) or 1.0

    def _start(self) -> float:
        return self.lo.value() or (self.lam_ex.value() + 10 if self.lam_ex.value() else 0.0)

    def analyse(self) -> None:
        for it in self._marks:
            self.plot.removeItem(it)
        self._marks = []
        if not len(self.x):
            return
        lo = self._start()
        top = self._top(self.x, self.y)
        xunit = self.x_axis.currentData()
        xy = self.absorption()
        overlay = self.ref_xy is not None or self.ex_xy is not None or (
            xy is not None and ((xy[0] >= self.x.min()) & (xy[0] <= self.x.max())).any())
        self._unit = "norm" if overlay else self.y_axis.currentData()
        self._scale = 1.0
        self._scale = self._top(self.x, self.plot_xy(self.x, self.y)[1]) if self._unit == "norm" else 1.0
        shown = self.plot_xy(self.x, self.y)
        self.curve.setData(*shown)
        self.plot.setLabel("left", tr("Intensität / a. u." if self._unit == "int" else "Intensität (normiert)"))
        self.plot.setLabel("bottom", tr(uvc.X_UNITS[xunit]))
        self.axis_note.setText(tr("Referenz, Anregung oder Absorption überlagert: Darstellung normiert.")
                               if overlay and self.y_axis.currentData() == "int" else "")
        self.em = core.maxima(self.x, self.y, lo, self.rel.value())
        _fill(self.table, [[f"{b.nm:.1f}", f"{100 * b.a / top:.0f}",
                            "–" if (w := core.fwhm(self.x, self.y, b.nm)) is None else f"{w:.0f}"] for b in self.em])
        for b in self.em:
            t = pg.TextItem(f"{b.nm:.0f}" + ("" if xunit == "nm" else " nm"), color=PEAK_C, anchor=(0.5, 1.2))
            t.setPos(float(uvc.x_from_nm(b.nm, xunit)), float(np.interp(b.nm, self.x, shown[1])))
            self.plot.addItem(t, ignoreBounds=True)
            self._marks.append(t)
        f = core.integral(self.x, self.y, lo)
        if self.ref_xy is not None:
            rx, ry = self.ref_xy
            self.f_ref.blockSignals(True)
            self.f_ref.setValue(core.integral(rx, ry, lo))
            self.f_ref.blockSignals(False)
            dense = ry * uvc.jacobian(rx, xunit)
            self.ref_curve.setData(uvc.x_from_nm(rx, xunit), dense / self._top(rx, dense))  # nur die Form
        else:
            self.ref_curve.setData([], [])
        if xy is not None:
            m = (xy[0] >= self.x.min()) & (xy[0] <= self.x.max())
            ax, ay = xy[0][m], xy[1][m]
            self.abs_curve.setData(uvc.x_from_nm(ax, xunit), ay / (ay.max() or 1) if len(ay) else ay)
        else:
            self.abs_curve.setData([], [])
        self._excitation(xy)
        self._draw_raman(xunit)
        self.draw_calc()
        ok = all(v > 0 for v in (self.a.value(), self.a_ref.value(), self.f_ref.value(), self.phi_ref.value(), f))
        corrected = "ife" in self.calc_info
        self.phi = core.quantum_yield(f, self.a.value(), self.n.value(), self.f_ref.value(), self.a_ref.value(),
                                      self.n_ref.value(), self.phi_ref.value(), corrected) if ok else None
        self._evaluate_series()  # eine vollständige Reihe geht dem Einzelpunkt vor
        if self.result:
            self.phi = self.result.phi
            corrected = False  # die Reihe rechnet mit den unverrechneten Dateien
        self.cie_xy = core.cie(self.x, self.y) if self.em else None
        w = core.fwhm(self.x, self.y, self.em[0].nm) if self.em else None
        tiles = [("λem", ", ".join(f"{b.nm:.0f}" for b in self.em[:3]) + " nm" if self.em else "–"),
                 ("FWHM", f"{w:.0f} nm" if w else "–"),
                 ("Stokes-Verschiebung", f"{self._stokes():.0f} cm⁻¹" if self._stokes() is not None else "–"),
                 ("ΦF", "–" if self.phi is None else core.pm(self.phi, self.result.expanded) if self.result
                  else f"{self.phi:.3f}")]
        if self.cie_xy:
            tiles.append(("CIE 1931 (x, y)", "{:.3f}, {:.3f}".format(*self.cie_xy), core.srgb(*self.cie_xy)))
        tiles.append((f"Integral ab {lo:.0f} nm", f"{f:.4g}"))
        self.metrics.set(tiles)
        hints = [] if self.phi is not None else ["ΦF: A(λex), Standard, A und F des Standards eintragen"]
        if self._stokes() is None:
            hints.append("Stokes-Verschiebung: λabs eintragen oder aus dem UV/Vis-Reiter übernehmen")
        if not self.result and max(self.a.value(), self.a_ref.value()) > 0.1:
            hints.insert(0, "Achtung: A > 0,1 – Innerer-Filter-Effekt, verdünnen")
        if corrected and self.phi is not None:
            hints.append("ΦF aus innerfilterkorrigiertem F: Probe mit A statt 1−10⁻ᴬ (keine Doppelkorrektur); "
                         "Standard unkorrigiert, verdünnt halten")
        extra = self.series_hints()
        if self.phi is not None or self.correction:
            extra += self.correction_hints()
        self.info.setText(" · ".join([tr(h) for h in hints] + extra
                                     + ([line] if (line := self._raman_line()) else [])))
        self.corr_name.setText(self.correction["name"] if self.correction else "")
        if self._series_dialog:
            self._series_dialog.refresh()
        self.line_edit.setText(self.exp_line())
        axes = (xunit, self._unit)
        if axes != self._axes:
            self._axes = axes
            for dlg in (getattr(self, "_peakfit", None), getattr(self, "_deconvolution", None)):
                if dlg is not None:
                    dlg._clear_items()  # Fitkurven lägen noch in den alten Achsen
            self.vb.autoRange(padding=0.08)

    def _raman_line(self) -> str:
        """Raman-Lage des Lösungsmittels als Text (auch im Bericht)."""
        if not self.raman.isChecked():
            return ""
        found = verrechnen.solvent_raman(self.lam_ex.value(), self.solvent.currentText())
        where = "; ".join(f"{text} → {lo:.0f}" + ("" if lo == hi else f"–{hi:.0f}") + " nm" for lo, hi, text in found)
        return tr("Raman-Streuung des Lösungsmittels (nur Anzeige): {w}").format(w=where) if found else ""

    def _draw_raman(self, xunit: str) -> None:
        for item in self._raman:
            self.plot.removeItem(item)
        self._raman = []
        if not self.raman.isChecked():
            return
        for lo, hi, text in verrechnen.solvent_raman(self.lam_ex.value(), self.solvent.currentText()):
            ends = sorted(uvc.x_from_nm([lo, hi], xunit))
            pen = pg.mkPen("#a05ab4", style=QtCore.Qt.PenStyle.DotLine)
            label = "Raman " + text.split()[0]
            if ends[0] == ends[1]:
                item = pg.InfiniteLine(ends[0], angle=90, pen=pen, label=label,
                                       labelOpts={"position": 0.55, "color": "#a05ab4", "rotateAxis": (1, 0)})
            else:
                item = pg.LinearRegionItem(ends, movable=False, brush=pg.mkBrush(160, 90, 180, 25), pen=pen)
                pg.InfLineLabel(item.lines[0], label, position=0.55, color="#a05ab4", rotateAxis=(1, 0))
            self.plot.addItem(item, ignoreBounds=True)
            self._raman.append(item)

    def _excitation(self, absorption: tuple[np.ndarray, np.ndarray] | None) -> None:
        self.ex = []
        if self.ex_xy is None:
            self.ex_curve.setData([], [])
            self.ex_name.setText("")
            self.ex_name.setVisible(False)
            return
        ex_x, ex_y = self.ex_xy
        # Anregungsspektrum ist keine Dichte über die Emission: kein Jacobi-Faktor
        self.ex_curve.setData(uvc.x_from_nm(ex_x, self.x_axis.currentData()), ex_y / (ex_y.max() or 1))
        self.ex = core.maxima(ex_x, ex_y, float(ex_x.min()), self.rel.value())
        text = f"<b>{self.ex_path.name}</b><br>Maxima: " + (", ".join(f"{b.nm:.0f}" for b in self.ex) or "–") + " nm"
        if absorption is not None and self.ex:
            match = core.excitation_match(self.ex, uvc.bands(*absorption))
            miss = [f"{e:.0f}" for e, a in match if a is None]
            text += ("<br>Deckt sich mit der Absorption (±10 nm)." if not miss else
                     f"<br>Ohne passende Absorptionsbande: {', '.join(miss)} nm – emittierende Verunreinigung "
                     "oder Aggregate prüfen.")
        self.ex_name.setText(text)
        self.ex_name.setVisible(True)

    def _stokes(self) -> float | None:
        return core.stokes(self.lam_abs.value(), self.em[0].nm) if self.em and self.lam_abs.value() else None

    def exp_line(self) -> str:
        i = self.standard.currentIndex()
        std = core.STANDARDS[i - 1].name if i > 0 else ""
        line = core.exp_line(self.em, self.solvent.currentText().strip(), self.lam_ex.value(), self._stokes(),
                             self.phi, std, self.cie_xy, self.ex, self.result.expanded if self.result else None)
        return line + " (inner-filter corrected)" if line and "ife" in self.calc_info else line

    def write_pdf(self, path: Path) -> None:
        import html

        ui.write_pdf(path, self.plot, "".join([
            f"<h3>{tr('Experimentalteil')}</h3><p>{html.escape(self.exp_line())}</p>" if self.em else "",
            "<p>" + html.escape(self.metrics.text()) + "</p>",
            f"<p>{html.escape(tr(self.info.text()))}</p>" if self.info.text() else "",
            "".join(f"<p>{html.escape(line)}</p>" for line in self.calc_lines()),
            f"<p>Standard: {html.escape(tr(self.standard.currentText()))}"
            + (f", {tr('Spektrum')} {html.escape(self.ref_path.name)}" if self.ref_path else "")
            + (f". {html.escape(self.std_warn.text())}" if self.std_warn.text() else "") + "</p>"
            if self.standard.currentIndex() > 0 else "",
            f"<h3>{tr('Emissionsmaxima')}</h3>" + ui.html_table(self.table) if self.table.rowCount() else "",
        ]), self.path.name if self.path else tr("Fluoreszenz"))

    # ------------------------------------------------------------ Sitzung

    _NUM = ("n", "lam_ex", "lo", "rel", "lam_abs", "a", "phi_ref", "n_ref", "a_ref", "f_ref", "u_phi_ref", "u_n")

    def state(self) -> dict:
        return {"baseline_config": self.baseline_config, "deconvolution": self.deconvolution_config, "path": str(self.path) if self.path else None, "ref": str(self.ref_path) if self.ref_path else None,
                "ex": str(self.ex_path) if self.ex_path else None,
                "x_axis": self.x_axis.currentData(), "y_axis": self.y_axis.currentData(),
                "axes_by_user": self.axes_by_user,
                "solvent": self.solvent.currentText(), "standard": self.standard.currentIndex(),
                **{k: getattr(self, k).value() for k in self._NUM},
                "raman": self.raman.isChecked(), "correction": self.correction,
                "series": {k: [dict(r) for r in v] for k, v in self.series.items()}, **self.calc_state()}

    def restore(self, s: dict, path: Path | None, ref: Path | None = None, ex: Path | None = None,
                blank: Path | None = None) -> None:
        self.raman.setChecked(s.get("raman", False))  # alte Sitzungen sehen aus wie gespeichert
        ui.pick(self.x_axis, s.get("x_axis", "nm"))
        ui.pick(self.y_axis, s.get("y_axis", "int"))
        widgets = [self.solvent, self.standard] + [getattr(self, k) for k in self._NUM]
        for w in widgets:
            w.blockSignals(True)
        self.solvent.setCurrentText(s.get("solvent", "MeCN"))
        self.standard.setCurrentIndex(s.get("standard", 0))
        for k in self._NUM:
            if k in s:
                getattr(self, k).setValue(s[k])
        for w in widgets:
            w.blockSignals(False)
        # Standard und Anregung der bisherigen Ansicht gehören nicht zur geladenen Sitzung
        self.ref_path = self.ref_xy = self.ex_path = self.ex_xy = None
        self.ref_name.setText("")
        self.correction = s.get("correction")
        if self.correction:
            self.corr_mode.setCurrentIndex(int(bool(self.correction.get("divide"))))
        self.series = {"probe": [], "standard": []}
        if "u_phi_ref" not in s:  # alte Sitzung: Vorgabe des gewählten Standards
            i = self.standard.currentIndex()
            self.u_phi_ref.setValue(core.STANDARDS[i - 1].u if i > 0 else 0)
        self.axes_by_user = True  # die gespeicherten Achsen gelten, nicht die der Datei
        if path:
            self.path = None  # die gespeicherten λabs und A(λex) behalten
            self.open_path(path)
        ui.set_by_user(self, s.get("axes_by_user", False))
        self.restore_calc(s, blank)
        self.restore_baseline(s)
        if ref:
            self.set_reference(ref)
        if ex:
            self.set_excitation(ex)
        self.series = {k: [dict(r) for r in s.get("series", {}).get(k, [])] for k in ("probe", "standard")}
        self.analyse()
