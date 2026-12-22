"""DLS-Modul: Größenverteilung als Histogramm (log. Durchmesserachse), Kennzahlen, Kumulantenanalyse von g2(τ), PDF."""

from __future__ import annotations

from ..i18n import tr, KeyComboBox

from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from .. import ui
from ..nmr.view import BLUE, PEAK_C, _fill, _table
from ..plot import make_plot
from . import core

BAR_C = "#9fb8dd"


class DlsView(QtWidgets.QWidget):
    title = "DLS"

    def __init__(self) -> None:
        super().__init__()
        self.path: Path | None = None
        self.data = core.Data()
        self.st: core.Stats | None = None
        self.cu: core.Cumulants | None = None
        self._marks: list[pg.GraphicsObject] = []

        self.plot, self.vb = make_plot("d / nm")
        self.vb.invertX(False)
        self.plot.getPlotItem().showAxis("left")
        self.plot.setLabel("left", tr("Anteil / %"))
        # BarGraphItem kennt keinen Log-Modus: Balken liegen bei log10(d), die Achse beschriftet 10^x
        self.plot.getPlotItem().getAxis("bottom").setLogMode(True)
        self.bars = pg.BarGraphItem(x=[], height=[], width=1, brush=BAR_C, pen=pg.mkPen(BLUE, width=0.8))
        self.plot.addItem(self.bars)
        self.errors = pg.ErrorBarItem(x=np.zeros(0), y=np.zeros(0), pen=pg.mkPen(BLUE, width=1))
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
        f = QtWidgets.QFormLayout()
        f.addRow("Temperatur", self.t)
        f.addRow("Viskosität η", self.eta)
        f.addRow("Brechungsindex n", self.n)
        f.addRow("Wellenlänge λ", self.lam)
        f.addRow("Streuwinkel θ", self.theta)
        side = ui.inspector(
            ui.column(ui.button("DLS-Messung öffnen …", self.open_dialog,
                                "CSV/TXT: Größenklassen (d.nm) mit Intensität/Volumen/Anzahl in %, "
                                "und/oder Korrelationsfunktion (Delay Times, Correlation Data)", primary=True),
                      self.name),
            ui.Section("Verteilung", ui.column(self.basis)),
            ui.Section("Messbedingungen (Kumulanten)", f))
        self.basis.currentIndexChanged.connect(lambda _: self.analyse())
        for w in (self.t, self.eta, self.n, self.lam, self.theta):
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

    # ------------------------------------------------------------ Eingaben

    def open_dialog(self) -> None:
        start = ui.settings().value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "DLS-Messung öffnen", start,
                                                     "DLS-Export (*.csv *.txt *.dat *.asc);;Alle (*)")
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
        self.name.setText(f"<b>{ui.breakable(path.name)}</b><br>" + ", ".join(tr(h) for h in parts))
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
        if key in d.dist:
            lx = np.log10(d.d)
            w = 0.9 * np.abs(np.gradient(lx)) if len(lx) > 1 else np.full(1, 0.05)
            m = d.dist[key] > 0  # leere Klassen nicht als Strich auf der Grundlinie
            self.bars.setOpts(x=lx[m], height=d.dist[key][m], width=w[m])
        else:
            self.bars.setOpts(x=[], height=[], width=1)
        if key in d.std:
            self.errors.setData(x=lx[m], y=d.dist[key][m], height=2 * d.std[key][m], beam=0.3 * float(np.median(w)))
        else:
            self.errors.setData(x=np.zeros(0), y=np.zeros(0), height=np.zeros(0))  # sonst bleibt die alte Höhe stehen
        if self.st:
            for v, lab in ((self.st.d10, "D10"), (self.st.d50, "D50"), (self.st.d90, "D90")):
                ln = pg.InfiniteLine(np.log10(v), pen=pg.mkPen(PEAK_C, width=1, style=QtCore.Qt.PenStyle.DashLine),
                                     label=lab, labelOpts={"position": 0.95, "color": PEAK_C})
                self.plot.addItem(ln)
                self._marks.append(ln)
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
        self.metrics.set(tiles)
        hints = []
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
            f"<p>T = {self.t.value():.1f} °C, η = {self.eta.value():.4f} mPa·s, n = {self.n.value():.3f}, "
            f"λ = {self.lam.value():.0f} nm, θ = {self.theta.value():.0f}°</p>",
            f"<h3>{tr('Verteilungen')}</h3>" + ui.html_table(self.table) if self.table.rowCount() else "",
        ]), self.path.name if self.path else "DLS")

    # ------------------------------------------------------------ Sitzung

    _NUM = ("t", "eta", "n", "lam", "theta")

    def state(self) -> dict:
        return {"path": str(self.path) if self.path else None, "basis": self.basis.currentData(),
                **{k: getattr(self, k).value() for k in self._NUM}}

    def restore(self, s: dict, path: Path | None) -> None:
        for k in self._NUM:
            w = getattr(self, k)
            w.blockSignals(True)
            if k in s:
                w.setValue(s[k])
            w.blockSignals(False)
        if path:
            self.open_path(path)
            i = self.basis.findData(s.get("basis"))
            if i >= 0:
                self.basis.setCurrentIndex(i)
        self.analyse()
