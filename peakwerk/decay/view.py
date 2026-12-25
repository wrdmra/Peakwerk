"""Lebensdauer-Modul: Abklingkurve (logarithmisch) mit IRF, Fit mit 1–3 Termen oder gestreckt, Residuen, kr/knr, PDF."""

from __future__ import annotations

from ..i18n import tr, KeyComboBox, translated_items

from pathlib import Path
from typing import Callable

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from .. import ui
from ..plot import ClippedAxis, SpectrumPlot
from ..nmr.view import BLUE, PEAK_C, _fill, _table
from . import core


class DecayView(QtWidgets.QWidget):
    title = "Lebensdauer"

    def __init__(self) -> None:
        super().__init__()
        self.path: Path | None = None
        self.irf_path: Path | None = None
        self.t = self.y = self.irf = np.zeros(0)
        self.res: core.Fit | None = None
        self.sv_data: dict = {"q": [], "v": [], "dynamic": True}  # Stern-Volmer-Messreihe
        # setzt das Hauptfenster: (Φ, λem, λex, Lösungsmittel) aus dem Fluoreszenz-Reiter
        self.from_pl: Callable[[], tuple[float | None, float, float, str]] = lambda: (None, 0.0, 0.0, "")

        self.axes_by_user = False
        self._head_unit = None
        # leer: Hinweis wie in den anderen Reitern
        self.plot = SpectrumPlot(axisItems={"left": ClippedAxis("left"), "bottom": ClippedAxis("bottom")})
        self.plot.setBackground(None)
        self.plot.setLogMode(y=True)
        self.plot.setLabel("left", tr("Counts"))
        self.curve = self.plot.plot([], [], pen=None, symbol="o", symbolSize=3, symbolBrush=BLUE, symbolPen=None)
        self.irf_curve = self.plot.plot([], [], pen=pg.mkPen("#9aa5b5", width=1))
        self.fit_curve = self.plot.plot([], [], pen=pg.mkPen(PEAK_C, width=2))
        self.region = pg.LinearRegionItem((0, 1), brush=pg.mkBrush(255, 160, 0, 30))
        self.region.sigRegionChangeFinished.connect(self._from_region)
        self.region.hide()  # erst mit Daten sinnvoll
        self.plot.addItem(self.region)
        self.res_plot = pg.PlotWidget(axisItems={"bottom": ClippedAxis("bottom")})
        self.res_plot.setBackground(None)
        self.res_plot.setLabel("left", tr("Residuen"))
        self.res_plot.setXLink(self.plot)
        self.res_plot.addLine(y=0, pen=pg.mkPen("#9aa5b5"))
        self.res_curve = self.res_plot.plot([], [], pen=pg.mkPen(BLUE, width=1))

        for p in (self.plot, self.res_plot):  # gleiche feste Breite: Residuen stehen unter ihren Punkten, und ein
            p.getAxis("left").setWidth(80)  # Zoomschritt zeichnet nicht zweimal (Beschriftung änderte die Breite)

        self.name = QtWidgets.QLabel("Keine Abklingkurve geladen.")
        self.name.setObjectName("infoCard")
        self.name.setWordWrap(True)
        self.unit = KeyComboBox()
        self.unit.addItems(list(core.UNITS))
        self.unit.setCurrentText("ns")
        self.unit.setToolTip(tr("Zeiteinheit der Datei (Sekunden werden beim Laden in ns umgerechnet)"))
        self.n = QtWidgets.QSpinBox(minimum=1, maximum=3, value=1)
        self.n.setToolTip(tr("Zahl der Exponentialterme"))
        self.model = KeyComboBox()
        self.model.addItems(["Exponentialterme", "Gestreckt (β)"])
        self.model.setToolTip(tr("Gestreckt: I = I0·exp(−(t/τ)^β) für breit verteilte Lebensdauern"))
        self.lo = QtWidgets.QDoubleSpinBox(decimals=3, minimum=-1e6, maximum=1e9)
        self.hi = QtWidgets.QDoubleSpinBox(decimals=3, minimum=-1e6, maximum=1e9)
        for w in (self.lo, self.hi):
            w.setToolTip(tr("Fitbereich; auch durch Ziehen des orangen Bereichs"))
        self.solvent = QtWidgets.QLineEdit(placeholderText="z. B. CH2Cl2, entgast")
        self.lam_ex = QtWidgets.QDoubleSpinBox(decimals=0, maximum=1500, suffix=" nm")
        self.lam_em = QtWidgets.QDoubleSpinBox(decimals=0, maximum=2500, suffix=" nm")
        self.phi = QtWidgets.QDoubleSpinBox(decimals=3, maximum=1, singleStep=0.01)
        self.phi.setToolTip(tr("Quantenausbeute Φ für kr = Φ/τ und knr = (1−Φ)/τ (0 = ohne Raten)"))
        for w in (self.n, self.lo, self.hi, self.lam_ex, self.lam_em, self.phi):
            w.valueChanged.connect(lambda _: self.analyse())
        self.unit.currentTextChanged.connect(lambda _: self.analyse())
        self.solvent.editingFinished.connect(self.analyse)
        self.model.currentIndexChanged.connect(lambda _: self.analyse())
        f = QtWidgets.QFormLayout()
        f.addRow("Zeiteinheit", self.unit)
        f.addRow("Modell", self.model)
        f.addRow("Terme", self.n)
        f.addRow("Fit von", self.lo)
        f.addRow("bis", self.hi)
        f.addRow(ui.button("Modelle vergleichen", self.compare_models,
                           "1–3 Terme und gestreckt auf denselben Punkten: χ², AICc, BIC"))
        g = QtWidgets.QFormLayout()
        g.addRow("λex", self.lam_ex)
        g.addRow("λem", self.lam_em)
        g.addRow("Lösungsmittel", self.solvent)
        g.addRow("Φ", self.phi)
        g.addRow(ui.button("Aus Fluoreszenz übernehmen", self.take_pl,
                           "Φ, Emissionsmaximum, λex und Lösungsmittel aus dem Fluoreszenz-Reiter"))
        g.addRow(ui.button("Stern-Volmer …", self.stern_volmer_dialog,
                           "Löschreihe: [Q] gegen I oder τ → KSV; mit τ0 aus diesem Fit auch kq"))
        self.irf_label = ui.muted("Ohne IRF: Tail-Fit ab dem Maximum.")
        self.irf_label.setWordWrap(True)
        self.x_axis = ui.axis_combo(self, {"auto": "automatisch", "ns": "t / ns", "us": "t / µs", "ms": "t / ms"},
                                    self._axes)
        self.y_axis = ui.axis_combo(self, {"log": "Counts (logarithmisch)", "lin": "Counts (linear)",
                                           "norm": "normiert (logarithmisch)"}, self._axes)
        d = QtWidgets.QFormLayout()
        d.addRow("x-Achse", self.x_axis)
        d.addRow("y-Achse", self.y_axis)
        d.addRow(ui.auto_button(self))
        side = ui.inspector(
            ui.column(ui.button("Abklingkurve öffnen …", self.open_dialog,
                                "CSV/TXT: Zeit, Counts (TCSPC, auch µs/ms für Phosphoreszenz)", primary=True),
                      self.name),
            ui.Section("Gerätefunktion (IRF)", ui.column(
                ui.row(ui.button("IRF öffnen …", self.open_irf_dialog, "Streulicht-Messung (Ludox) im selben Zeitraster"),
                       ui.button("Entfernen", lambda: self.set_irf(None))), self.irf_label)),
            ui.Section("Fit", f), ui.Section("Probe & Raten", g), ui.Section("Darstellung", d))

        self.table = _table(["Term", "τ", "Amplitude", "Anteil (Intensität)"])
        self.info = ui.Hint()
        self.cmp_table = _table(["Modell", "χ² (red.)", "ΔAICc", "ΔBIC", "⟨τ⟩ / τ"])
        self.cmp_note = ui.muted("Kleinere Werte sprechen für das sparsamere Modell; das macht es nicht richtig.")
        self.cmp_note.setWordWrap(True)
        self.cmp_table.setMinimumHeight(150)
        self.cmp_table.hide()
        self.cmp_note.hide()
        self.line_edit = ui.exp_text()
        self.metrics = ui.Metrics()
        bottom = ui.column(self.metrics, self.table, self.cmp_table, self.cmp_note, self.info, ui.exp_card(self.line_edit, self.exp_line),
            margins=(0, 6, 0, 0))
        vsplit = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        for w in (self.plot, self.res_plot, bottom):
            vsplit.addWidget(w)
        vsplit.setSizes([480, 130, 220])
        split = QtWidgets.QSplitter()
        split.addWidget(vsplit)
        split.addWidget(side)
        split.setStretchFactor(0, 1)
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(8, 6, 0, 0)
        lay.addWidget(split)

    def set_axes(self, x: str | None = None, y: str | None = None) -> None:
        ui.select_axes(self, x, y)

    def _axes(self) -> None:
        """Nur Darstellung: Daten, Fitbereich und Spinboxen bleiben in der Zeiteinheit der Datei."""
        shown = {"auto": "automatisch", "us": "µs"}.get(self.x_axis.currentData(), self.x_axis.currentData())
        scale, unit = core.time_scale(self.unit.currentText(), shown, float(self.t.max()) if len(self.t) else 0.0)
        for p in (self.plot, self.res_plot):
            p.getAxis("bottom").affine(scale)
        self.plot.setLabel("bottom", f"t / {unit}")
        mode = self.y_axis.currentData()
        if self.plot.getPlotItem().getAxis("left").logMode != (mode != "lin"):
            self.plot.setLogMode(y=mode != "lin")
            self.plot.autoRange()
        top = float(self.y.max()) if len(self.y) else 0.0
        # Achse ist im log-Modus log10(Counts): Normieren auf 1 ist dort eine Verschiebung
        self.plot.getAxis("left").affine(1.0, -float(np.log10(top)) if mode == "norm" and top > 0 else 0.0)
        self.plot.setLabel("left", tr("Counts (normiert)" if mode == "norm" else "Counts"))

    def _ask(self, title: str) -> Path | None:
        start = ui.settings().value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, title, start, "Abklingkurve (*.csv *.txt *.dat *.asc);;Alle (*)")
        return Path(f) if f else None

    def open_dialog(self) -> None:
        if p := self._ask("Abklingkurve öffnen"):
            self.open_path(p)

    def open_irf_dialog(self) -> None:
        if p := self._ask("IRF öffnen"):
            self.set_irf(p)

    def open_path(self, path: Path) -> None:
        try:
            self.t, self.y = core.load(path)
            unit = core.file_unit(path)
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, tr("Lebensdauer"), tr(str(e)))
            return
        self.path = path
        if unit or self._head_unit:  # Einheit laut Datei; eine zuvor gewählte bzw. gelesene gilt nicht mehr
            self.unit.blockSignals(True)
            self.unit.setCurrentText(unit or "ns")
            self.unit.blockSignals(False)
        self._head_unit = unit
        self.name.setText(tr(f"<b>{ui.breakable(path.name)}</b><br>{len(self.t)} Kanäle, {self.t[0]:g}–{self.t[-1]:g}, "
                          f"max. {self.y.max():.0f} Counts") + ui.column_note(path) + ui.head_note(path))
        ui.file_axes(self)
        self.curve.setData(self.t, np.maximum(self.y, 1))
        self.region.show()
        k = int(np.argmax(self.y))
        for w, x in ((self.lo, self.t[k]), (self.hi, self.t[-1])):
            w.blockSignals(True)
            w.setValue(float(x))
            w.blockSignals(False)
        if self.irf_path:
            self.set_irf(self.irf_path)
        self.analyse()
        self.plot.autoRange()

    def set_irf(self, path: Path | None) -> None:
        self.irf_path, self.irf = None, np.zeros(0)
        self.irf_curve.setData([], [])
        if path is not None:
            try:
                ti, yi = core.load(path)
            except (OSError, ValueError) as e:
                QtWidgets.QMessageBox.warning(self, tr("IRF"), tr(str(e)))
            else:
                self.irf_path = path
                if len(self.t):
                    self.irf = np.interp(self.t, ti, yi, left=0.0, right=0.0)
                    if not self.irf.any():
                        self.irf_path, self.irf = None, np.zeros(0)
                        QtWidgets.QMessageBox.warning(self, tr("IRF"), tr("Die IRF passt nicht zum Zeitbereich der Abklingkurve."))
                    else:
                        self.irf_curve.setData(self.t, np.maximum(self.irf / max(self.irf.max(), 1) * self.y.max(), 1))
                        lo = self.t[max(0, int(np.argmax(self.irf)) - 20)]  # Reconvolution: Bereich vor dem Anstieg beginnen
                        self.lo.blockSignals(True)
                        self.lo.setValue(float(lo))
                        self.lo.blockSignals(False)
        self.irf_label.setText(f"IRF: {self.irf_path.name} – Reconvolution-Fit." if self.irf_path
                               else "Ohne IRF: Tail-Fit ab dem Maximum.")
        self.analyse()

    def take_pl(self) -> None:
        phi, em, ex, sol = self.from_pl()
        for w, v in ((self.phi, phi), (self.lam_em, em), (self.lam_ex, ex)):
            if v:
                w.setValue(v)
        if sol:
            self.solvent.setText(sol)
        self.analyse()

    def _from_region(self) -> None:
        lo, hi = self.region.getRegion()
        for w, x in ((self.lo, lo), (self.hi, hi)):
            w.blockSignals(True)
            w.setValue(x)
            w.blockSignals(False)
        self.analyse()

    def compare_models(self) -> None:
        if not len(self.t):
            return
        irf = self.irf if len(self.irf) else None
        fits = core.compare(self.t, self.y, irf, self.lo.value(), self.hi.value())
        if not fits:
            return
        u = self.unit.currentText()
        best_a, best_b = np.nanmin([f.aicc for _, f in fits]), min(f.bic for _, f in fits)
        names = {"stretched": tr("Gestreckt (β)")}
        _fill(self.cmp_table, [[names.get(k, k), f"{f.chi2:.3f}", f"{f.aicc - best_a:.1f}", f"{f.bic - best_b:.1f}",
                                f"{f.tau_amp:.4g} {u}"] for k, f in fits])
        self.cmp_table.show()
        self.cmp_note.show()

    def analyse(self) -> None:
        self.region.blockSignals(True)
        self.region.setRegion((self.lo.value(), self.hi.value()))
        self.region.blockSignals(False)
        self.n.setEnabled(self.model.currentIndex() == 0)
        self.cmp_table.hide()  # gilt nur für die Daten und den Bereich des Vergleichs
        self.cmp_note.hide()
        self._axes()
        if not len(self.t):
            return
        irf = self.irf if len(self.irf) else None
        self.res = r = core.fit(self.t, self.y, self.n.value(), irf, self.lo.value(), self.hi.value(),
                                     stretched=self.model.currentIndex() == 1)
        u = self.unit.currentText()
        if r is None:
            self.fit_curve.setData([], [])
            self.res_curve.setData([], [])
            _fill(self.table, [])
            self.info.setText(tr("Zu wenige Punkte im Fitbereich."))
            self.metrics.set([])
            self.line_edit.setText("")
            return
        self.fit_curve.setData(r.t, np.maximum(r.model, 1))
        self.res_curve.setData(r.t, r.resid)
        _fill(self.table, [[str(i + 1), f"{t:.4g} {u}", f"{a:.4g}", f"{100 * fr:.1f} %"]
                           for i, (t, a, fr) in enumerate(zip(r.taus, r.amps, r.fractions))])
        tiles = [("τ", ", ".join(f"{t:.4g}" for t in r.taus) + f" {u}")]
        if len(r.taus) > 1:
            tiles += [("τ Amplitudenmittel", f"{r.tau_amp:.4g} {u}"), ("τ Intensitätsmittel", f"{r.tau_int:.4g} {u}")]
        if r.beta is not None:
            tiles += [("β", f"{r.beta:.3f}"), ("⟨τ⟩", f"{r.tau_amp:.4g} ± {r.mean_err:.2g} {u}")]
        tiles.append(("χ² (red.)", f"{r.chi2:.3f}", "#346538" if 0.8 <= r.chi2 <= 1.3 else "#956400"))
        tiles += [("AICc", f"{r.aicc:.1f}"), ("BIC", f"{r.bic:.1f}")]
        if self.phi.value():
            kr, knr = core.rates(r.tau_amp, self.phi.value(), u)
            tiles += [("kr", f"{core._sci(kr)} s⁻¹"), ("knr", f"{core._sci(knr)} s⁻¹")]
            if r.beta is not None:
                r.warnings.append("kr und knr aus ⟨τ⟩ sind bei verteilten Lebensdauern nur eine Näherung")
        self.metrics.set(tiles)
        info = [f"Untergrund {r.bg:.1f}"] + ([] if r.tail else [f"IRF-Verschiebung {r.shift:.3g} {u}"])
        self.info.setText(" · ".join(map(tr, info + r.warnings)))
        self.line_edit.setText(self.exp_line())

    def _sv(self) -> core.SternVolmer | None:
        return core.stern_volmer(self.sv_data["q"], self.sv_data["v"])

    def _tau0(self) -> float | None:
        """τ0 ohne Löscher: bei einer τ-Reihe der Wert mit dem kleinsten [Q], sonst der aktuelle Fit."""
        q, v = self.sv_data["q"], self.sv_data["v"]
        if self.sv_data["dynamic"] and q:
            return v[q.index(min(q))]
        return self.res.tau_amp if self.res else None

    def exp_line(self) -> str:
        s = core.exp_line(self.res, self.unit.currentText(), self.lam_ex.value(), self.lam_em.value(),
                          self.solvent.text(), self.phi.value() or None)
        sv = core.sv_line(self._sv(), self._tau0(), self.unit.currentText(),
                          self.sv_data["dynamic"])
        return "; ".join(x for x in (s, sv) if x)

    def stern_volmer_dialog(self) -> None:
        d = QtWidgets.QDialog(self, windowTitle="Stern-Volmer-Auftragung")
        d.resize(760, 460)
        kind = KeyComboBox()
        kind.addItems(["Lebensdauer τ (dynamisch, τ0/τ)", "Intensität I (I0/I)"])
        kind.setCurrentIndex(0 if self.sv_data["dynamic"] else 1)
        t = QtWidgets.QTableWidget(10, 2)
        t.setHorizontalHeaderLabels(translated_items(["[Q] / mmol/L", "τ oder I"]))
        for r, (q, v) in enumerate(zip(self.sv_data["q"], self.sv_data["v"])):
            t.setItem(r, 0, QtWidgets.QTableWidgetItem(f"{q:g}"))
            t.setItem(r, 1, QtWidgets.QTableWidgetItem(f"{v:g}"))
        plot = pg.PlotWidget()
        plot.setBackground(None)
        plot.setLabel("bottom", tr("[Q] / mol L⁻¹"))
        pts = plot.plot([], [], pen=None, symbol="o", symbolSize=7, symbolBrush=BLUE, symbolPen=None)
        fit = plot.plot([], [], pen=pg.mkPen(PEAK_C, width=1.5))
        res = ui.muted("Erste Zeile: Probe ohne Löscher ([Q] = 0). Dezimalkomma geht.")
        res.setWordWrap(True)

        def read() -> None:
            rows = []
            for r in range(t.rowCount()):
                try:
                    rows.append(tuple(float(t.item(r, c).text().replace(",", ".")) for c in (0, 1)))
                except (AttributeError, ValueError):
                    continue
            self.sv_data = {"q": [a for a, _ in rows], "v": [b for _, b in rows], "dynamic": kind.currentIndex() == 0}
            sv = self._sv()
            plot.setLabel("left", tr("τ0/τ" if self.sv_data["dynamic"] else "I0/I"))
            if sv is None:
                pts.setData([], [])
                fit.setData([], [])
                res.setText(tr("Mindestens drei Messungen mit [Q] und Wert eintragen."))
            else:
                pts.setData(sv.q, sv.ratio)
                xs = np.array([0, sv.q.max()])
                fit.setData(xs, sv.ksv * xs + sv.icpt)
                warn = "" if abs(sv.icpt - 1) < 0.1 else " – Achsenabschnitt weicht von 1 ab (statische Löschung?)"
                res.setText(f"KSV = {sv.ksv:.4g} M⁻¹, Achsenabschnitt {sv.icpt:.3f}, R² = {sv.r2:.4f}{warn}. "
                            + core.sv_line(sv, self._tau0(), self.unit.currentText(),
                                           self.sv_data["dynamic"]))
            self.line_edit.setText(self.exp_line())

        t.itemChanged.connect(lambda _: read())
        kind.currentIndexChanged.connect(lambda _: read())
        lay = QtWidgets.QVBoxLayout(d)
        lay.addWidget(kind)
        split = QtWidgets.QSplitter()
        split.addWidget(t)
        split.addWidget(plot)
        lay.addWidget(split, 1)
        lay.addWidget(res)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Close)
        bb.rejected.connect(d.close)
        lay.addWidget(bb)
        read()
        self._sv_dialog = d
        d.show()

    def write_pdf(self, path: Path) -> None:
        import html

        ui.write_pdf(path, self.plot, "".join([
            f"<h3>{tr('Experimentalteil')}</h3><p>{html.escape(self.exp_line())}</p>" if self.res else "",
            f"<p>{html.escape(self.metrics.text())}</p>",
            f"<p>{html.escape(tr(self.info.text()))}</p>",
            f"<h3>{tr('Komponenten')}</h3>" + ui.html_table(self.table) if self.table.rowCount() else "",
            f"<h3>{tr('Modellvergleich')}</h3>" + ui.html_table(self.cmp_table)
            + f"<p>{html.escape(tr(self.cmp_note.text()))}</p>" if not self.cmp_table.isHidden() else "",
        ]), self.path.name if self.path else tr("Lebensdauer"))

    def state(self) -> dict:
        return {"path": str(self.path) if self.path else None, "irf": str(self.irf_path) if self.irf_path else None,
                "unit": self.unit.currentText(), "n": self.n.value(),
                "model": "kww" if self.model.currentIndex() else "exp", "lo": self.lo.value(), "hi": self.hi.value(),
                "solvent": self.solvent.text(), "lam_ex": self.lam_ex.value(), "lam_em": self.lam_em.value(),
                "phi": self.phi.value(), "sv": self.sv_data, "x_axis": self.x_axis.currentData(),
                "y_axis": self.y_axis.currentData(), "axes_by_user": self.axes_by_user}

    def restore(self, s: dict, path: Path | None, irf: Path | None = None) -> None:
        widgets = (self.model, self.n, self.lam_ex, self.lam_em, self.phi, self.lo, self.hi)
        for w in (*widgets, self.unit):
            w.blockSignals(True)
        self.unit.setCurrentText(s.get("unit", "ns"))
        self.n.setValue(s.get("n", 1))
        self.model.setCurrentIndex(int(s.get("model") == "kww"))
        for w, k in ((self.lam_ex, "lam_ex"), (self.lam_em, "lam_em"), (self.phi, "phi")):
            w.setValue(s.get(k, 0.0))
        self.solvent.setText(s.get("solvent", ""))
        self.sv_data = s.get("sv") or {"q": [], "v": [], "dynamic": True}
        self.irf_path = irf
        if path:
            self.open_path(path)  # setzt Bereich auf Vorgabe und lädt die IRF
            if "unit" in s:  # gespeicherte Einheit geht vor der Kopfzeile
                self.unit.blockSignals(True)
                self.unit.setCurrentText(s["unit"])
        for w, k in ((self.lo, "lo"), (self.hi, "hi")):
            if k in s:
                w.setValue(s[k])
        for w in (*widgets, self.unit):
            w.blockSignals(False)
        for combo, key in ((self.x_axis, "x_axis"), (self.y_axis, "y_axis")):
            combo.setCurrentIndex(max(0, combo.findData(s.get(key))))
        ui.set_by_user(self, s.get("axes_by_user", False))
        self.analyse()
