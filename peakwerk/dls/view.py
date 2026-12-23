"""DLS-Modul: Größenverteilung als Histogramm (log. Durchmesserachse), Kennzahlen, Kumulantenanalyse von g2(τ), PDF."""

from __future__ import annotations

from .. import i18n
from ..i18n import tr, KeyComboBox

from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from .. import ui
from ..nmr.view import BLUE, PEAK_C, _fill, _table
from ..plot import make_plot
from . import core, solvents

BAR_C = "#bdbdbd"
BAR_EDGE = "#6b6b6b"
FIT_C = "#d62728"
LINE_C = "#8a8a8a"  # Perzentillinien: nicht rot wie die angepasste Kurve
FITS = (("gauss", "Gauß"), ("lognormal", "Lognormal"), ("none", "keine"))
MEAN_TIP = "Mittelwert der gewählten Gewichtung (Σ d·p / Σ p), nicht der Scheitel der angepassten Kurve"
MODES = (("hist", "Histogramm"), ("curve", "Kurve"), ("both", "beides"))


class DlsView(QtWidgets.QWidget):
    title = "DLS"

    def __init__(self) -> None:
        super().__init__()
        self.path: Path | None = None
        self.data = core.Data()
        self.st: core.Stats | None = None
        self.cu: core.Cumulants | None = None
        self._marks: list[pg.GraphicsObject] = []

        self.plot, self.vb = make_plot("Partikeldurchmesser / nm")
        self.vb.invertX(False)
        self.plot.getPlotItem().showAxis("left")
        self.plot.setLabel("left", tr("Anteil / %"))
        # BarGraphItem kennt keinen Log-Modus: Balken liegen bei log10(d), die Achse beschriftet 10^x
        self.plot.getPlotItem().getAxis("bottom").setLogMode(True)
        self.bars = pg.BarGraphItem(x0=[], x1=[], height=[], brush=BAR_C, pen=pg.mkPen(BAR_EDGE, width=0.8))
        self.plot.addItem(self.bars)
        self.curve = self.plot.plot([], [], pen=pg.mkPen(BLUE, width=1.4), symbol="o", symbolSize=4,
                                    symbolBrush=BLUE, symbolPen=None)
        self.cum_curve = self.plot.plot([], [], pen=pg.mkPen("#2e8b57", width=1.4))
        self.fit_line = self.plot.plot([], [], pen=pg.mkPen(FIT_C, width=2))
        self.fitted: core.Fit | None = None
        self.axes_by_user = False  # DLS hat keine Achsenwahl, nur die Darstellung
        self.errors = pg.ErrorBarItem(x=np.zeros(0), y=np.zeros(0), pen=pg.mkPen("#333333", width=1))
        self.plot.addItem(self.errors)

        self.g2_plot, self.g2_vb = make_plot("τ / µs")
        self.g2_vb.invertX(False)
        self.g2_plot.getPlotItem().showAxis("left")
        self.g2_plot.setLabel("left", tr("g2 − 1"))
        self.g2_plot.setLogMode(x=True)
        self.g2_plot.setMinimumHeight(160)
        self.g2_curve = self.g2_plot.plot([], [], pen=None, symbol="o", symbolSize=3, symbolBrush=BLUE,
                                          symbolPen=None)
        self.g2_fit = self.g2_plot.plot([], [], pen=pg.mkPen(PEAK_C, width=1.4))
        self.g2_plot.hide()

        self.name = QtWidgets.QLabel("Keine DLS-Messung geladen.")
        self.name.setObjectName("infoCard")
        self.name.setWordWrap(True)
        self.basis = KeyComboBox()
        self.basis.setToolTip(tr("Gewichtung der Verteilung (nur die in der Datei vorhandenen)"))
        self.t = QtWidgets.QDoubleSpinBox(decimals=1, minimum=-20, maximum=150, value=25.0, suffix=" °C")
        self.eta = QtWidgets.QDoubleSpinBox(decimals=4, minimum=0.01, maximum=1000, singleStep=0.01, value=0.8872,
                                            suffix=" mPa·s")
        self.eta.setToolTip(tr("Viskosität des Dispersionsmittels (Wasser 25 °C: 0,8872 mPa·s)"))
        self.n = QtWidgets.QDoubleSpinBox(decimals=3, minimum=1.0, maximum=2.0, singleStep=0.001, value=1.330)
        self.n.setToolTip(tr("Brechungsindex des Dispersionsmittels (Wasser: 1,330)"))
        self.lam = QtWidgets.QDoubleSpinBox(decimals=1, minimum=200, maximum=2000, value=633.0, suffix=" nm")
        self.theta = QtWidgets.QDoubleSpinBox(decimals=1, minimum=1, maximum=179, value=173.0, suffix=" °")
        self.theta.setToolTip(tr("Streuwinkel (Zetasizer Rückstreuung 173°, klassisch 90°)"))
        self.n.setDecimals(4)
        self.solvent = KeyComboBox()
        self.solvent.addItem("Von Hand", "")
        for key, entry in solvents.SOLVENTS.items():
            self.solvent.addItem(entry[0], key)
        self.solvent.setToolTip(tr("η und n aus Stoffdaten bei der Temperatur (10–60 °C, n bei 633 nm). Gilt nur für die "
                                   "Kumulanten; eine Größenverteilung aus der Datei wird nicht umgerechnet."))
        self.solvent.currentIndexChanged.connect(lambda _: self._solvent_changed())
        f = QtWidgets.QFormLayout()
        f.addRow("Dispersionsmittel", self.solvent)
        f.addRow("Temperatur", self.t)
        f.addRow("Viskosität η", self.eta)
        f.addRow("Brechungsindex n", self.n)
        f.addRow("Wellenlänge λ", self.lam)
        f.addRow("Streuwinkel θ", self.theta)
        self.mode = ui.choice(MODES, "Verteilung als Balken je Größenklasse, als Linie durch die Klassenmitten "
                                     "oder beides")
        self.cum = QtWidgets.QCheckBox("Summenkurve")
        self.cum.setToolTip(tr("Anteil unterhalb eines Durchmessers (0–100 %), gleiche y-Achse"))
        self.mode.currentIndexChanged.connect(lambda _: self._redraw())
        self.cum.toggled.connect(lambda _: self._redraw())
        self.fit = ui.choice(FITS, "Angepasste Kurve: Gauß ist symmetrisch in d (auf der logarithmischen Achse links "
                                   "flacher), Lognormal symmetrisch in ln d")
        self.err = QtWidgets.QCheckBox("Fehlerbalken (Std Dev)")
        self.err.setChecked(True)
        self.label = QtWidgets.QCheckBox("Mittelwert im Bild")
        self.label.setChecked(True)
        self.label.setToolTip(tr(MEAN_TIP))
        self.fit.currentIndexChanged.connect(lambda _: self._redraw())
        self.err.toggled.connect(lambda _: self._redraw())
        self.label.toggled.connect(lambda _: self._redraw())
        g = QtWidgets.QFormLayout()
        g.addRow("Verteilung", self.mode)
        g.addRow("Anpassung", self.fit)
        g.addRow(self.err)
        g.addRow(self.label)
        g.addRow(self.cum)
        side = ui.inspector(
            ui.column(ui.button("DLS-Messung öffnen …", self.open_dialog,
                                "CSV/TXT: Größenklassen (d.nm) mit Intensität/Volumen/Anzahl in %, "
                                "und/oder Korrelationsfunktion (Delay Times, Correlation Data)", primary=True),
                      self.name),
            ui.Section("Verteilung", ui.column(self.basis)),
            ui.Section("Darstellung", g),
            ui.Section("Messbedingungen (Kumulanten)", f))
        self.basis.currentIndexChanged.connect(lambda _: self.analyse())
        self.t.valueChanged.connect(lambda _: self._solvent_changed())
        for w in (self.eta, self.n):
            w.valueChanged.connect(lambda _: self._by_hand())
        for w in (self.lam, self.theta):
            w.valueChanged.connect(lambda _: self.analyse())

        self.table = _table(["Gewichtung", "Mittelwert / nm", "Modus / nm", "D10 / nm", "D50 / nm", "D90 / nm",
                             "Span"])
        self.info = ui.Hint()
        self.metrics = ui.Metrics()
        self.line_edit = ui.exp_text()
        bottom = ui.column(self.metrics, self.g2_plot, self.table, self.info,
                           ui.exp_card(self.line_edit, self.exp_line), margins=(0, 6, 0, 0))
        vsplit = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        vsplit.addWidget(self.plot)
        vsplit.addWidget(bottom)
        vsplit.setSizes([560, 320])
        split = QtWidgets.QSplitter()
        split.addWidget(vsplit)
        split.addWidget(side)
        split.setStretchFactor(0, 1)
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(8, 6, 0, 0)
        lay.addWidget(split)

    def _solvent_changed(self) -> None:
        key = self.solvent.currentData()
        if key and (value := solvents.properties(key, self.t.value())):
            for w, v in zip((self.eta, self.n), value):
                w.blockSignals(True)
                w.setValue(v)
                w.blockSignals(False)
        self.analyse()

    def _by_hand(self) -> None:
        self.solvent.blockSignals(True)
        self.solvent.setCurrentIndex(0)
        self.solvent.blockSignals(False)
        self.analyse()

    def set_axes(self, x: str | None = None, y: str | None = None) -> None:
        ui.select_axes(self, x, y)  # ohne Wirkung: Durchmesser und Anteil sind die einzigen Größen

    def _redraw(self) -> None:
        self.analyse()
        self.vb.autoRange()

    # ------------------------------------------------------------ Eingaben

    def open_dialog(self) -> None:
        start = ui.settings().value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "DLS-Messung öffnen", start,
                                                     "DLS-Export (*.csv *.txt *.dat *.asc *.xlsx);;Alle (*)")
        if f:
            self.open_path(Path(f))

    def open_path(self, path: Path) -> None:
        try:
            self.data = core.load(path)
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, tr("DLS"), tr(str(e)))
            return
        self.path = path
        d = self.data
        parts = [f"{len(d.d)} Größenklassen, {d.d.min():.3g}–{d.d.max():.4g} nm"] if len(d.d) else []
        if d.tau is not None:
            parts.append(f"g2(τ) mit {len(d.tau)} Punkten")
        self.name.setText(f"<b>{ui.breakable(path.name)}</b><br>" + ", ".join(tr(h) for h in parts)
                          + ui.head_note(path))
        self.basis.blockSignals(True)
        keep = self.basis.currentData()
        self.basis.clear()
        for k in d.dist:
            self.basis.addItem(core.BASES[k], k)
        self.basis.setCurrentIndex(max(0, self.basis.findData(keep)))
        self.basis.blockSignals(False)
        self.analyse()
        self.vb.autoRange()

    # ------------------------------------------------------------ Auswertung

    def _cu(self) -> core.Cumulants | None:
        d = self.data
        if d.tau is None:
            return None
        return core.cumulants(d.tau, d.g2, self.t.value(), self.eta.value(), self.n.value(), self.lam.value(),
                              self.theta.value())

    def analyse(self) -> None:
        for it in self._marks:
            self.plot.removeItem(it)
        self._marks = []
        d = self.data
        key = self.basis.currentData()
        self.st = core.stats(d.d, d.dist[key]) if key in d.dist else None
        self.cu = self._cu()
        mode, cum = self.mode.currentData(), self.cum.isChecked()
        lx = x0 = x1 = y = np.zeros(0)
        cx = cy = np.zeros(0)
        err = None
        if key in d.dist:
            lo, hi = core.bins(d.d)
            gap = 0.05 * (hi - lo)
            m = d.dist[key] > 0  # leere Klassen nicht als Strich auf der Grundlinie
            x0, x1 = (lo + gap)[m], (hi - gap)[m]
            lx, y = np.log10(d.d), d.dist[key]
            if key in d.std and self.err.isChecked():  # unteres Ende nicht unter 0
                s = d.std[key][m]
                err = (lx[m], y[m], s, np.minimum(s, y[m]), 0.3 * float(np.median((hi - lo)[m])))
            if cum:
                cx, cy = core.cumulative(d.d, y)
        self.bars.setOpts(x0=x0, x1=x1, height=y[y > 0])
        self.bars.setVisible(mode != "curve")
        o = core.occupied(d.d, y) if len(y) else np.zeros(0, int)
        self.curve.setData(*((lx[o], y[o]) if mode != "hist" else ([], [])))
        # shortcut: Summenkurve teilt sich die y-Achse (Balken werden niedriger); bei Bedarf zweite Achse rechts
        self.cum_curve.setData(cx, cy)
        share = tr(core.SHARE.get(key, "Anteil / %"))
        self.plot.setLabel("left", share + (" · " + tr("Summe / %") if cum else ""))
        self.err.setEnabled(key in d.std)
        if err:
            self.errors.setData(x=err[0], y=err[1], top=err[2], bottom=err[3], beam=err[4])
        else:  # sonst bleiben die alten Balken stehen
            self.errors.setData(x=np.zeros(0), y=np.zeros(0), top=np.zeros(0), bottom=np.zeros(0))
        kind = self.fit.currentData()
        self.fitted, why = (core.fit_distribution(d.d, d.dist[key], kind) if key in d.dist and kind != "none"
                            else (None, ""))
        self.fit_line.setData(*(core.fit_curve(self.fitted, d.d) if self.fitted else ([], [])))
        top = 0.0
        if self.st:
            top = float(np.max(y + (d.std[key] if err else 0), initial=max(self.fitted.height if self.fitted else 0.0, 100.0 if cum else 0.0)))
        if self.st and self.label.isChecked():
            t = pg.TextItem(core.mean_text(self.st.mean, i18n.LANG == "en"), color="#222222", anchor=(1, 0))
            t.setToolTip(tr(MEAN_TIP))
            t.setPos(float(core.bins(d.d)[1][d.dist[key] > 0].max()), top)
            self.plot.addItem(t, ignoreBounds=True)
            self._marks.append(t)
        if self.st:
            # Beschriftung am oberen Rand, nie über eine Nachbarlinie: D10 endet an seiner Linie, D90 beginnt an
            # seiner, D50 sitzt eine Zeile tiefer mittig darauf. Anker zählen in Texthöhen, gilt so auch im Export.
            for v, lab, anker in ((self.st.d10, "D10", (1, 0)), (self.st.d50, "D50", (0.5, -1)),
                                  (self.st.d90, "D90", (0, 0))):
                ln = pg.InfiniteLine(np.log10(v), pen=pg.mkPen(LINE_C, width=1, style=QtCore.Qt.PenStyle.DashLine),
                                     label=lab, labelOpts={"position": 0.99, "color": LINE_C, "anchors": [anker, anker],
                                                           "fill": (255, 255, 255, 255 if lab == "D50" else 215)})
                if lab == "D50":  # bei schmaler Verteilung liefen D10/D90 sonst durch die Beschriftung
                    ln.setZValue(ln.zValue() + 1)
                self.plot.addItem(ln)
                self._marks.append(ln)
            # unsichtbar, nur für die Achsengrenze: Platz für die Beschriftungen über Balken und Kurve
            room = pg.PlotCurveItem([np.log10(self.st.d50)] * 2, [0.0, 1.3 * top], pen=None)
            self.plot.addItem(room)
            self._marks.append(room)
        self._fill_table()
        if d.tau is not None:
            self.g2_plot.show()
            self.g2_curve.setData(d.tau * 1e6, d.g2 - 1)
            if self.cu:
                t = d.tau[d.tau <= self.cu.tau_max]
                self.g2_fit.setData(t * 1e6, self.cu.g2_fit(t) - 1)
            else:
                self.g2_fit.setData([], [])
        else:
            self.g2_plot.hide()
        st, cu = self.st, self.cu
        tiles = []
        if d.tau is not None:
            tiles += [("Z-Average", f"{cu.z:.1f} nm" if cu else "–"), ("PDI", f"{cu.pdi:.3f}" if cu else "–")]
        if st:
            tiles += [(f"Mittelwert ({self.basis.currentText()})", f"{st.mean:.1f} nm"), ("Modus", f"{st.mode:.1f} nm"),
                      ("D10 / D50 / D90", f"{core.nm(st.d10)} / {core.nm(st.d50)} / {core.nm(st.d90)} nm"),
                      ("Span (D90−D10)/D50", f"{st.span:.2f}")]
        if f := self.fitted:
            tiles += ([("Gauß: Lage / σ", f"{f.center:.2f} / {f.sigma:.2f} nm")] if f.kind == "gauss" else
                      [("Lognormal: Median", f"{f.center:.2f} nm"),
                       ("σ(ln d) / σ_g", f"{f.sigma:.3f} / {np.exp(f.sigma):.3f}")]) + [("R² der Anpassung", f"{f.r2:.3f}")]
        self.metrics.set(tiles)
        hints = [why] if why else []
        if d.tau is not None and cu is None:
            hints.append("Kumulantenanalyse nicht möglich: g2(τ) fällt nicht ab oder hat zu wenige Punkte")
        if cu and cu.pdi > 0.7:
            hints.append("PDI > 0,7: Probe zu polydispers für die Kumulantenanalyse (ISO 22412)")
        if cu and cu.beta < 0.1:
            hints.append(f"Achsenabschnitt β = {cu.beta:.2f} klein: schwache Streuung oder Staub prüfen")
        if self.path and not d.dist:
            hints.append("Keine Größenverteilung in der Datei – nur Kumulanten")
        if d.dist and "intensity" not in d.dist and d.tau is None:
            hints.append(tr("Nur umgerechnete Verteilung ({x}) in der Datei: keine Intensitätsverteilung, kein "
                            "Z-Average, kein PDI. Messbedingungen sind Vorgabewerte, bitte prüfen.")
                         .format(x=", ".join(tr(core.BASES[k]) for k in d.dist)))
        if solvent := self.solvent.currentData():
            if solvents.properties(solvent, self.t.value()) is None:
                hints.append(tr("Temperatur außerhalb 10–60 °C: η und n nicht angepasst, bitte von Hand eintragen"))
            elif d.dist:
                hints.append(tr("Dispersionsmittel wirkt nur auf die Kumulanten; die Verteilung aus der Datei ist nicht "
                                "umgerechnet"))
        if key in d.std:
            hints.append(tr("Fehlerbalken: Standardabweichung aus der Datei"))
        self.info.setText(" · ".join(map(tr, hints)))
        self.line_edit.setText(self.exp_line())

    def _fill_table(self) -> None:
        rows = []
        for k, p in self.data.dist.items():
            if s := core.stats(self.data.d, p):
                rows.append([core.BASES[k], f"{s.mean:.1f}", f"{s.mode:.1f}", f"{s.d10:.1f}", f"{s.d50:.1f}",
                             f"{s.d90:.1f}", f"{s.span:.2f}"])
        _fill(self.table, rows)

    def exp_line(self) -> str:
        return core.exp_line(self.st, self.cu, self.basis.currentData() or "intensity", self.t.value(),
                             self.theta.value(), self.lam.value())

    def write_pdf(self, path: Path) -> None:
        import html

        ui.write_pdf(path, self.plot, "".join([
            f"<h3>{tr('Experimentalteil')}</h3><p>{html.escape(self.exp_line())}</p>" if self.exp_line() else "",
            "<p>" + html.escape(self.metrics.text()) + "</p>",
            f"<p>{html.escape(tr(self.info.text()))}</p>" if self.info.text() else "",
            f"<p>{tr('Dispersionsmittel')}: {html.escape(self.solvent.currentText())}, T = {self.t.value():.1f} °C, η = {self.eta.value():.4f} mPa·s, n = {self.n.value():.3f}, "
            f"λ = {self.lam.value():.0f} nm, θ = {self.theta.value():.0f}°</p>",
            f"<h3>{tr('Verteilungen')}</h3>" + ui.html_table(self.table) if self.table.rowCount() else "",
        ]), self.path.name if self.path else "DLS")

    # ------------------------------------------------------------ Sitzung

    _NUM = ("t", "eta", "n", "lam", "theta")

    def state(self) -> dict:
        return {"path": str(self.path) if self.path else None, "basis": self.basis.currentData(),
                "view": self.mode.currentData(), "cum": self.cum.isChecked(),
                "fit": self.fit.currentData(), "err": self.err.isChecked(), "label": self.label.isChecked(),
                "solvent": self.solvent.currentData(),
                **{k: getattr(self, k).value() for k in self._NUM}}

    def restore(self, s: dict, path: Path | None) -> None:
        for k in self._NUM:
            w = getattr(self, k)
            w.blockSignals(True)
            if k in s:
                w.setValue(s[k])
            w.blockSignals(False)
        self.solvent.blockSignals(True)  # gespeicherte η und n gelten, nicht neu rechnen
        self.solvent.setCurrentIndex(max(0, self.solvent.findData(s.get("solvent", ""))))
        self.solvent.blockSignals(False)
        ui.pick(self.mode, s.get("view", "hist"))
        self.cum.setChecked(s.get("cum", False))
        ui.pick(self.fit, s.get("fit", "gauss"))
        self.err.setChecked(s.get("err", True))
        self.label.setChecked(s.get("label", True))
        if path:
            self.open_path(path)
            i = self.basis.findData(s.get("basis"))
            if i >= 0:
                self.basis.setCurrentIndex(i)
        self.analyse()
