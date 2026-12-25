"""Fenster „NMR bei mehreren Temperaturen“: Temperaturreihe, Austauschrate, Eyring, ppb/K (Kern: ``vt``)."""

from __future__ import annotations

import html
import threading
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets

from .. import ui
from ..i18n import KeyComboBox, tr, translated_items
from ..plot import make_plot
from . import vt

MODES = [("Δν und Population festhalten", "fest"), ("linear mit T fortschreiben", "linear")]
COLORS = ["#2b6cb0", "#c05621", "#2f855a", "#805ad5", "#b83280", "#718096"]


def _box(lo, hi, value, decimals, suffix="", tip=""):
    b = QtWidgets.QDoubleSpinBox(minimum=lo, maximum=hi, decimals=decimals, value=value, suffix=suffix)
    b.setToolTip(tr(tip) if tip else "")
    return b


def _k_text(fit: vt.Fit, factor: float = 1.0) -> str:
    if fit.limit == "?":
        return tr("keine Aussage")
    if fit.limit:
        return f"{fit.limit} {fit.k * factor:.3g}"
    return f"{fit.k * factor:.3g} ± {fit.k * factor * fit.u_lnk:.2g}"


def _plain(parts: list[str]) -> list[str]:
    """Absätze des Ergebnisses als Klartext (für die CSV-Datei)."""
    return [QtGui.QTextDocumentFragment.fromHtml(p).toPlainText() for p in parts if p.startswith("<p>")]


class VtDialog(QtWidgets.QDialog):
    def __init__(self, app=None):
        super().__init__(app)
        self.app = app
        self.setWindowTitle(tr("NMR bei mehreren Temperaturen"))
        self.resize(1220, 740)
        self.spectra: list = []  # core.Spectrum
        self.result: vt.Result | None = None
        self.shift: vt.Coefficient | None = None
        self.saved: dict = {}  # Pfad → (T, Referenz): bleibt über erneutes Übernehmen und in der Sitzung
        self.settings: dict = {}
        self._stop = threading.Event()
        self._job = 0
        self._progress = ""

        self.table = QtWidgets.QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels(translated_items(["Spektrum", "T (K)", "Referenz"]))
        head = self.table.horizontalHeader()
        head.setSectionResizeMode(0, QtWidgets.QHeaderView.ResizeMode.Stretch)
        self.table.setColumnWidth(1, 70)
        self.table.setColumnWidth(2, 80)
        self.table.verticalHeader().setVisible(False)
        self.table.itemChanged.connect(lambda _: self._edited())
        hint = QtWidgets.QLabel(tr("Temperatur aus der Datei: Sollwert des Geräts, nicht kalibriert. Referenz = tiefe "
                                   "Temperatur mit getrennten Signalen."))
        hint.setWordWrap(True)

        self.lo = _box(-500, 2000, 0, 3, " ppm")
        self.hi = _box(-500, 2000, 0, 3, " ppm")
        self.mode = KeyComboBox()
        for text, key in MODES:
            self.mode.addItem(text, key)
        self.width = _box(0, 1000, 0, 2, " Hz", "Halbwertsbreite ohne Austausch, z. B. von einem unbeteiligten "
                                             "Signal. 0 = aus den Referenzspektren.")
        self.width.setSpecialValueText(tr("aus Referenz"))
        self.u_width = _box(0.01, 100, 0.3, 2, " Hz")
        self.u_t = _box(0, 20, 1.0, 1, " K", "Unsicherheit jeder Temperatur (zufällig und als gemeinsamer Versatz)")
        self.j = _box(0, 100, 0, 1, " Hz", "Nur für die Koaleszenzschätzung eines gekoppelten AB-Systems")
        form = QtWidgets.QFormLayout()
        row = QtWidgets.QHBoxLayout()
        row.addWidget(self.lo)
        row.addWidget(self.hi)
        form.addRow(tr("Bereich"), row)
        form.addRow(tr("Δν, Population"), self.mode)
        form.addRow(tr("Basisbreite"), self.width)
        form.addRow(tr("Unsicherheit Basisbreite"), self.u_width)
        form.addRow(tr("Temperaturunsicherheit ±"), self.u_t)
        form.addRow(tr("Kopplung J"), self.j)

        self.run_button = ui.button("Austausch anpassen", self.calculate, primary=True)
        self.shift_button = ui.button("ppb/K für das Signal", self.coefficient,
                                      "Das höchste Signal im Bereich über alle Temperaturen verfolgen")
        self.cancel_button = ui.button("Abbrechen", self.cancel)
        self.cancel_button.setEnabled(False)
        left = QtWidgets.QVBoxLayout()
        left.addWidget(ui.button("Spektren übernehmen", self.import_spectra,
                                 "Markierte 1D-Spektren, sonst alle des aktuellen Kerns"))
        left.addWidget(self.table, 1)
        left.addWidget(hint)
        left.addLayout(form)
        row = QtWidgets.QHBoxLayout()
        for w in (self.run_button, self.shift_button, self.cancel_button):
            row.addWidget(w)
        left.addLayout(row)

        self.plot, _ = make_plot("δ (ppm)")
        self.plot.hint = tr("Spektren in der NMR-Ansicht öffnen und übernehmen")
        self.region = pg.LinearRegionItem(brush=(43, 108, 176, 18))
        self.region.sigRegionChangeFinished.connect(self._region_dragged)
        self.eyring_plot = pg.PlotWidget()
        self.eyring_plot.setBackground("w")
        self.eyring_plot.showGrid(x=True, y=True, alpha=0.2)
        self.eyring_plot.setLabel("bottom", "1000 / T (K⁻¹)")
        self.eyring_plot.setLabel("left", "ln(k / T)")
        for axis in ("left", "bottom"):
            self.eyring_plot.getAxis(axis).enableAutoSIPrefix(False)
        self.tabs = QtWidgets.QTabWidget()
        self.tabs.addTab(self.plot, tr("Spektren"))
        self.tabs.addTab(self.eyring_plot, "Eyring")
        self.text = QtWidgets.QTextBrowser()
        self.status = QtWidgets.QLabel()
        self.status.setWordWrap(True)
        right = QtWidgets.QVBoxLayout()
        right.addWidget(self.tabs, 3)
        right.addWidget(self.text, 2)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(self.status, 1)
        row.addWidget(ui.button("Ergebnis kopieren", self.copy_result))
        row.addWidget(ui.button("CSV speichern …", self.export_csv))
        right.addLayout(row)
        lay = QtWidgets.QHBoxLayout(self)
        lay.addLayout(left, 2)
        lay.addLayout(right, 3)
        self.lo.valueChanged.connect(lambda _: self._region_typed())
        self.hi.valueChanged.connect(lambda _: self._region_typed())
        self.timer = QtCore.QTimer(self, interval=200)
        self.timer.timeout.connect(lambda: self.status.setText(self._progress))
        self.finished.connect(lambda _: self.cancel())

    # ------------------------------------------------------------- Eingabe
    def import_spectra(self) -> None:
        nmr = self.app.views[0] if getattr(self.app, "views", None) else None
        ds = getattr(nmr, "ds", None)
        if ds is None:
            self.status.setText(tr("Zuerst Spektren in der NMR-Ansicht öffnen."))
            return
        chosen = [nmr.sets[i.row()] for i in nmr.list.selectedIndexes()]
        if len(chosen) < 2:
            chosen = nmr.sets
        specs = [d.spec for d in chosen if type(d) is type(ds) and d.spec.nucleus == ds.spec.nucleus
                 and d.spec.series is None and not d.spec.derived]
        if not specs:
            self.status.setText(tr("Keine passenden 1D-Spektren gefunden."))
            return
        self.set_spectra(specs)

    def set_spectra(self, specs: list) -> None:
        from ..series import temperature

        rows = []
        for spec in specs:
            t, ref = self.saved.get(str(spec.path), (temperature(spec.path), None))
            rows.append((spec, t or 0.0, ref))
        rows.sort(key=lambda r: r[1])
        if not any(r[2] for r in rows) and all(r[2] is None for r in rows):
            first = next((i for i, r in enumerate(rows) if r[1] > 0), 0)
            rows[first] = (*rows[first][:2], True)
        self.spectra = [r[0] for r in rows]
        self.result = self.shift = None
        self.table.blockSignals(True)
        self.table.setRowCount(len(rows))
        for r, (spec, t, ref) in enumerate(rows):
            name = QtWidgets.QTableWidgetItem(f"{spec.path.parent.name}/{spec.path.name}")
            name.setFlags(QtCore.Qt.ItemFlag.ItemIsEnabled | QtCore.Qt.ItemFlag.ItemIsSelectable)
            name.setToolTip(spec.title or str(spec.path))
            check = QtWidgets.QTableWidgetItem()
            check.setFlags(QtCore.Qt.ItemFlag.ItemIsEnabled | QtCore.Qt.ItemFlag.ItemIsUserCheckable)
            check.setCheckState(QtCore.Qt.CheckState.Checked if ref else QtCore.Qt.CheckState.Unchecked)
            self.table.setItem(r, 0, name)
            self.table.setItem(r, 1, QtWidgets.QTableWidgetItem(f"{t:.1f}" if t else ""))
            self.table.setItem(r, 2, check)
        self.table.blockSignals(False)
        lo, hi = self.lo.value(), self.hi.value()
        full = self._limits_of_data()
        if not (lo < hi and lo < full[1] and hi > full[0]):
            self.set_region(*full)
        self._edited()
        self.status.setText(tr("{n} Spektren übernommen.").format(n=len(rows)))

    def _limits_of_data(self) -> tuple[float, float]:
        nmr = self.app.views[0] if getattr(self.app, "views", None) else None
        full = (float(min(s.ppm.min() for s in self.spectra)), float(max(s.ppm.max() for s in self.spectra)))
        if nmr is not None and getattr(nmr, "plot", None) is not None:
            lo, hi = sorted(nmr.plot.getPlotItem().vb.viewRange()[0])
            if full[0] <= lo < hi <= full[1] and hi - lo < 0.5 * (full[1] - full[0]):
                return lo, hi  # der gerade gezoomte Ausschnitt
        return full

    def rows(self) -> list[tuple[float, bool]]:
        out = []
        for r in range(self.table.rowCount()):
            try:
                t = float(self.table.item(r, 1).text().replace(",", "."))
            except ValueError:
                t = 0.0
            out.append((t, self.table.item(r, 2).checkState() == QtCore.Qt.CheckState.Checked))
        return out

    def _edited(self) -> None:
        for spec, row in zip(self.spectra, self.rows()):
            self.saved[str(spec.path)] = row
        self.result = self.shift = None
        self.text.clear()
        self._draw()

    def set_region(self, lo: float, hi: float) -> None:
        for box, v in ((self.lo, lo), (self.hi, hi)):
            box.blockSignals(True)
            box.setValue(v)
            box.blockSignals(False)
        self._draw()

    def _region_typed(self) -> None:
        self.result = self.shift = None
        self.text.clear()
        self._draw()

    def _region_dragged(self) -> None:
        lo, hi = self.region.getRegion()
        if abs(lo - self.lo.value()) > 5e-4 or abs(hi - self.hi.value()) > 5e-4:
            self.result = self.shift = None
            self.text.clear()
            self.set_region(lo, hi)

    # ------------------------------------------------------------- Rechnung
    def _cut(self) -> list[tuple[np.ndarray, np.ndarray, float, bool, str, float]]:
        """(ppm, y, T, Referenz, Name, MHz) je Spektrum, Kopien für den Rechenfaden."""
        lo, hi = sorted((self.lo.value(), self.hi.value()))
        out = []
        for r, (spec, (t, ref)) in enumerate(zip(self.spectra, self.rows())):
            if t <= 0:
                raise ValueError(tr("Temperatur fehlt: {name}").format(name=self.table.item(r, 0).text()))
            sel = (spec.ppm >= lo) & (spec.ppm <= hi)
            out.append((np.array(spec.ppm[sel], float), np.array(spec.real[sel], float), t, ref,
                        self.table.item(r, 0).text(), spec.mhz))
        if len(out) < 2:
            raise ValueError(tr("Zuerst Spektren übernehmen."))
        return out

    def _start(self, work, done) -> None:
        self._job += 1
        job = self._job
        self._stop = threading.Event()
        for b in (self.run_button, self.shift_button):
            b.setEnabled(False)
        self.cancel_button.setEnabled(True)
        self._progress = tr("Rechne …")
        self.status.setText(self._progress)
        self.timer.start()

        def finished(value):
            if job != self._job:
                return
            self._idle()
            if isinstance(value, InterruptedError):
                self.status.setText(tr("Abgebrochen."))
            elif isinstance(value, Exception):
                self.status.setText(tr(str(value)))
            else:
                self.status.setText("")
                done(value)

        ui.background(self, work, finished)

    def _idle(self) -> None:
        self.timer.stop()
        for b in (self.run_button, self.shift_button):
            b.setEnabled(True)
        self.cancel_button.setEnabled(False)

    def cancel(self) -> None:
        if self.cancel_button.isEnabled():
            self._stop.set()
            self.status.setText(tr("Breche ab …"))

    def calculate(self) -> None:
        try:
            data = self._cut()
        except ValueError as e:
            self.status.setText(str(e))
            return
        signals = [vt.Signal(ppm * mhz, y, t, ref, name) for ppm, y, t, ref, name, mhz in data]
        mode, u_t, j = self.mode.currentData(), self.u_t.value(), self.j.value()
        width = (self.width.value(), self.u_width.value()) if self.width.value() > 0 else None

        def work():
            def progress(i, n):
                self._progress = tr("Spektrum {i} von {n} …").format(i=i + 1, n=n)

            return vt.analyse(signals, mode, width, u_t, j, self._stop.is_set, progress)

        self._start(work, self._show)

    def coefficient(self) -> None:
        try:
            data = self._cut()
        except ValueError as e:
            self.status.setText(str(e))
            return
        lo, hi = sorted((self.lo.value(), self.hi.value()))
        u_t = self.u_t.value()
        full = [(d[2], np.array(s.ppm), np.array(s.real)) for d, s in zip(data, self.spectra)]
        self._start(lambda: vt.temperature_coefficient(full, lo, hi, u_t), self._show_shift)

    # ------------------------------------------------------------- Ausgabe
    def _draw(self) -> None:
        self.plot.clear()
        if not self.spectra:
            return
        lo, hi = sorted((self.lo.value(), self.hi.value()))
        pad = 0.15 * (hi - lo)
        fits = {}
        if self.result is not None:
            fits = {label: f for label, f in zip(self.result.labels, self.result.fits)}
        order = sorted(range(len(self.spectra)), key=lambda i: self.rows()[i][0])
        for level, i in enumerate(order):
            spec, name = self.spectra[i], self.table.item(i, 0).text()
            sel = (spec.ppm >= lo - pad) & (spec.ppm <= hi + pad)
            inner = (spec.ppm >= lo) & (spec.ppm <= hi)
            if not inner.any():
                continue
            top = float(np.abs(spec.real[inner]).max()) or 1.0
            self.plot.plot(spec.ppm[sel], np.clip(spec.real[sel] / top, -0.2, 1.1) + 1.2 * level,
                           pen=pg.mkPen("#9b9a97", width=3))
            fit = fits.get(name)
            if fit is not None:
                self.plot.plot(fit.nu / spec.mhz, fit.model / top + 1.2 * level, pen=pg.mkPen("#d9480f", width=1))
            t = self.rows()[i][0]
            label = pg.TextItem(f"{t:.1f} K" if t else "? K", color="#787774", anchor=(0, 1))
            label.setPos(hi + pad, 1.2 * level + 0.05)
            self.plot.addItem(label)
        self.region.blockSignals(True)
        self.region.setRegion((lo, hi))
        self.region.blockSignals(False)
        self.plot.addItem(self.region, ignoreBounds=True)
        self.plot.getPlotItem().vb.invertX(True)
        self.plot.setXRange(lo - pad, hi + pad, padding=0.02)
        self.plot.setYRange(-0.2, 1.2 * len(order) + 0.1, padding=0)

    def _show_eyring(self) -> None:
        self.eyring_plot.clear()
        res = self.result
        both = res.backward is not None
        for n, (barrier, name) in enumerate(((res.forward, "A→B"), (res.backward, "B→A"))):
            if barrier is None:
                continue
            good, limits = [], {"<": [], ">": []}
            for t, f in zip(res.temperature, res.fits):
                factor = f.pa / (1 - f.pa) if n else 1.0
                if f.limit == "":
                    good.append((1000 / t, np.log(f.k * factor / t), f.u_lnk))
                elif f.limit in limits:
                    limits[f.limit].append((1000 / t, np.log(f.k * factor / t)))
            x, y, u = map(np.array, zip(*good))
            color = COLORS[n]
            self.eyring_plot.plot(x, y, pen=None, symbol="o", symbolBrush=color, symbolPen=color,
                                  name=name if both else None)
            self.eyring_plot.addItem(pg.ErrorBarItem(x=x, y=y, height=3.92 * u, pen=pg.mkPen(color)))
            for sign, symbol in (("<", "t"), (">", "t1")):
                if limits[sign]:
                    a, b = zip(*limits[sign])
                    self.eyring_plot.plot(a, b, pen=None, symbol=symbol, symbolBrush=None, symbolPen=color)
            e = barrier.eyring
            xs = np.array([x.min(), x.max()])
            ys = -e.dh_kj * 1000 / vt.R * xs / 1000 + np.log(vt.K_B / vt.H) + e.ds_j / vt.R
            self.eyring_plot.plot(xs, ys, pen=pg.mkPen(color, width=1.5))

    def _show(self, res: vt.Result) -> None:
        self.result, self.shift = res, None
        both = res.backward is not None
        head = ["T (K)", "k(A→B) (s⁻¹)"] + (["k(B→A) (s⁻¹)"] if both else []) + ["ΔG‡ (kJ/mol)", "Δν (Hz)", "p(A)"]
        rows = []
        for t, f in zip(res.temperature, res.fits):
            dg = "–"
            if f.limit == "":
                value, u = vt.dg_from_k(t, f.k, f.u_lnk, res.u_t)
                dg = f"{value:.1f} ± {1.96 * u:.1f}"
            row = [f"{t:.1f}", _k_text(f)] + ([_k_text(f, f.pa / (1 - f.pa))] if both else [])
            rows.append(row + [dg, f"{f.dnu:.1f}" + ("*" if f.extrapolated else ""), f"{f.pa:.2f}"])
        out = ["<table cellpadding='3' border='0'><tr>" + "".join(f"<th align='left'>{h}</th>" for h in head) + "</tr>"]
        out += ["<tr>" + "".join(f"<td>{html.escape(c)}</td>" for c in r) + "</tr>" for r in rows]
        out.append("</table><p>" + tr("k je Richtung; A = Signal bei höherer Verschiebung. ± k: 1 Standardfehler, "
                                      "ΔG‡: 95 %. „&lt;“ / „&gt;“: nur Grenze (95 %).") +
                   (" " + tr("* fortgeschrieben (extrapoliert).") if any(f.extrapolated for f in res.fits) else "")
                   + "</p>")
        for barrier, name in ((res.forward, "A→B"), (res.backward, "B→A")):
            if barrier is None:
                continue
            e = barrier.eyring
            out.append(f"<p><b>Eyring{' ' + name if both else ''}</b> (n = {barrier.used}): "
                       f"ΔH‡ = {e.dh_kj:.1f} ± {e.dh_half:.1f} kJ/mol, ΔS‡ = {e.ds_j:.0f} ± {e.ds_half:.0f} J/(mol·K), "
                       f"ΔG‡(298 K) = {e.dg_kj:.1f} ± {e.dg_half:.1f} kJ/mol (95 %, R² = {e.r2:.4f})</p>")
        if res.coalescence:
            tc, u_tc, k, dg, u_dg = res.coalescence
            formula = "π·√((Δν² + 6J²)/2)" if self.j.value() else "π·Δν/√2"
            out.append("<p>" + html.escape(tr("Zum Vergleich Koaleszenz: Tc ≈ {tc} ± {u} K, k = {f} = {k} s⁻¹, "
                                              "ΔG‡(Tc) = {dg} ± {udg} kJ/mol.").format(
                tc=f"{tc:.0f}", u=f"{u_tc:.0f}", f=formula, k=f"{k:.3g}", dg=f"{dg:.1f}", udg=f"{1.96 * u_dg:.1f}")) + "</p>")
        out += [f"<p><i>{html.escape(tr(n))}</i></p>" for n in res.notes]
        self.text.setHtml("".join(out))
        self._csv = ([tr(h) for h in head], rows, _plain(out))
        self._draw()
        self._show_eyring()

    def _show_shift(self, c: vt.Coefficient) -> None:
        self.shift, self.result = c, None
        head = ["T (K)", "δ (ppm)"]
        rows = [[f"{t:.1f}", f"{p:.4f}"] for t, p in zip(c.temperature, c.ppm)]
        out = [f"<p><b>Δδ/ΔT = {c.ppb_per_k:.2f} ± {c.half:.2f} ppb/K</b> (95 %)</p>",
               "<p>" + html.escape(tr("Richtwert nur für Amid-NH von Peptiden und Proteinen in Wasser: Werte über "
                                      "−4,5 ppb/K sprechen für eine intramolekulare H-Brücke (Baxter, Williamson, "
                                      "J. Biomol. NMR 1997, 9, 359, DOI 10.1023/A:1018334207887).")) + "</p>",
               "<table cellpadding='3'><tr><th align='left'>T (K)</th><th align='left'>δ (ppm)</th></tr>"]
        out += [f"<tr><td>{a}</td><td>{b}</td></tr>" for a, b in rows]
        self.text.setHtml("".join(out) + "</table>")
        self._csv = (head, rows, _plain(out[:2]))
        self._draw()
        level = {t: n for n, t in enumerate(sorted(t for t, _ in self.rows()))}
        self.plot.plot(c.ppm, [1.2 * level[t] + 1.12 for t in c.temperature], pen=None, symbol="t", symbolSize=8,
                       symbolBrush="#d9480f", symbolPen=None)

    def copy_result(self) -> None:
        if self.result is not None or self.shift is not None:
            QtWidgets.QApplication.clipboard().setText(self.text.toPlainText())

    def write_csv(self, path: Path) -> None:
        from ..series import _csv

        head, rows, notes = self._csv
        _csv(path, head, rows + [[]] + [[n] for n in notes])

    def export_csv(self) -> None:
        if self.result is None and self.shift is None:
            self.status.setText(tr("Zuerst berechnen."))
            return
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, tr("CSV speichern …"), "vt_nmr.csv", "CSV (*.csv)")
        if path:
            try:
                self.write_csv(Path(path))
            except OSError as e:
                self.status.setText(str(e))

    # ------------------------------------------------------------- Sitzung
    def state(self) -> dict:
        return {"saved": {k: list(v) for k, v in self.saved.items()}, "paths": [str(s.path) for s in self.spectra],
                "region": [self.lo.value(), self.hi.value()], "mode": self.mode.currentIndex(),
                "width": self.width.value(), "u_width": self.u_width.value(), "u_t": self.u_t.value(),
                "j": self.j.value()}

    def restore(self, state: dict) -> None:
        if not state:
            return
        self.saved = {k: tuple(v) for k, v in state.get("saved", {}).items()}
        self.lo.setValue(state.get("region", [0, 0])[0])
        self.hi.setValue(state.get("region", [0, 0])[1])
        self.mode.setCurrentIndex(state.get("mode", 0))
        self.width.setValue(state.get("width", 0))
        self.u_width.setValue(state.get("u_width", 0.3))
        self.u_t.setValue(state.get("u_t", 1.0))
        self.j.setValue(state.get("j", 0))
        nmr = self.app.views[0] if getattr(self.app, "views", None) else None
        loaded = {str(d.spec.path): d.spec for d in getattr(nmr, "sets", []) if getattr(d.spec, "series", 0) is None}
        specs = [loaded[p] for p in state.get("paths", []) if p in loaded]
        if specs:
            self.set_spectra(specs)
