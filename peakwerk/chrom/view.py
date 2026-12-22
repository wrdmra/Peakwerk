"""Chromatographie-Modul (HPLC/GC): Chromatogramm (CSV/TXT) anzeigen, Peaks integrieren, Reinheit, Experimentalzeile."""

from __future__ import annotations

from ..i18n import tr, translated_items, KeyComboBox

import copy
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets

from .. import tabelle, ui
from ..nmr.view import BLUE, PEAK_C, _fill, _table
from ..plot import make_plot
from . import core, metrics as chrom_metrics, quant

OVERLAY_COLORS = ("#b4232a", "#2e7d32", "#8e44ad", "#d35400", "#00838f", "#6d4c41")


class ChromView(QtWidgets.QWidget):
    title = "HPLC/GC"

    def __init__(self) -> None:
        super().__init__()
        self.path: Path | None = None
        self.t = self.y = np.zeros(0)
        self.peaks: list[core.Peak] = []
        self._items: list[pg.GraphicsObject] = []
        self.quant = quant.empty()
        self.results: list[quant.Result] = []
        self._quant_dialog = None
        self.sig_unit = ""
        self.axes_by_user = False
        self.overlays: list[dict] = []  # {"path", "visible", "channel", "t", "y", "curve"}; t None = Datei fehlt

        self.plot, self.vb = make_plot("t / min")
        self.vb.invertX(False)
        self.vb.fit_y = self._fit_y
        self.plot.getPlotItem().showAxis("left")
        self.curve = self.plot.plot([], [], pen=pg.mkPen(BLUE, width=1.2))

        self.name = QtWidgets.QLabel("Kein Chromatogramm geladen.")
        self.name.setObjectName("infoCard")
        self.name.setWordWrap(True)
        self.method = KeyComboBox(editable=True)
        self.method.addItems(["HPLC", "UPLC", "GC", "SFC"])
        self.conditions = QtWidgets.QLineEdit(placeholderText="z. B. C18, MeCN/H2O 60:40, 1 mL/min")
        self.detector = QtWidgets.QLineEdit(placeholderText="z. B. 254 nm, FID")
        self.t_from = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0, maximum=1000, value=0, suffix=" min")
        self.t_from.setToolTip(tr("Peaks erst ab dieser Zeit (Totzeit, Lösungsmittelpeak auslassen)"))
        self.t_to = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0, maximum=1000, value=0, suffix=" min")
        self.t_to.setToolTip(tr("Peaks nur bis zu dieser Zeit (0 = bis zum Ende)"))
        self.min_pct = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0, maximum=10, value=0.05, suffix=" %")
        self.min_pct.setToolTip(tr("Kleinere Peaks (Flächen-%) werden verworfen"))
        self.snr = QtWidgets.QDoubleSpinBox(decimals=0, minimum=3, maximum=1000, value=10)
        self.snr.setToolTip(tr("Mindesthöhe eines Peaks in Vielfachen des Rauschens"))
        for w in (self.t_from, self.t_to, self.min_pct, self.snr):
            w.valueChanged.connect(lambda _: self.analyse())
        self.chiral = QtWidgets.QCheckBox("chiral: ee aus den zwei größten Peaks")
        self.chiral.setToolTip(tr("Enantiomerentrennung: ee, Haupt-/Nebenenantiomer und Auflösung Rs"))
        self.chiral.toggled.connect(lambda _: self._line())
        self.ee = ui.muted("")
        self.ee.setWordWrap(True)
        for w in (self.conditions, self.detector):
            w.editingFinished.connect(self._line)
        self.method.currentTextChanged.connect(lambda _: self._line())
        self.channel = QtWidgets.QComboBox()
        self.channel.setToolTip(tr("Signalspalte (Detektorkanal) der Datei"))
        self.channel.currentIndexChanged.connect(self._channel_changed)
        f = QtWidgets.QFormLayout()
        f.addRow("Signalspalte", self.channel)
        f.setRowVisible(self.channel, False)
        self._form = f
        f.addRow("Methode", self.method)
        f.addRow("Bedingungen", self.conditions)
        f.addRow("Detektor", self.detector)
        f.addRow("Peaks ab", self.t_from)
        f.addRow("bis", self.t_to)
        f.addRow("min. Fläche", self.min_pct)
        f.addRow("S/N", self.snr)
        self.t0 = QtWidgets.QDoubleSpinBox(decimals=3, minimum=0, maximum=1000, suffix=" min")
        self.width_method = KeyComboBox()
        self.width_method.addItems(["Halbwertsbreite", "Tangentenmethode"])
        f.addRow(tr("Totzeit t₀"), self.t0)
        f.addRow(tr("Breitenmethode"), self.width_method)
        f.addRow(self.chiral)
        f.addRow(self.ee)
        f.addRow(ui.button("Sichtbaren Bereich als Fenster", self._window_from_view,
                           "Zeitfenster auf den gezoomten Bereich setzen"))
        self.dilution = QtWidgets.QDoubleSpinBox(decimals=4, minimum=1e-4, maximum=1e9, value=1)
        self.dilution.setToolTip(tr("Verdünnungsfaktor der Probe: Gehalt = gemessene Konzentration × Faktor"))
        self.istd_conc = QtWidgets.QDoubleSpinBox(decimals=5, minimum=0, maximum=1e9)
        self.istd_conc.setToolTip(tr("Konzentration des internen Standards in der gemessenen Lösung"))
        for w in (self.dilution, self.istd_conc):
            w.valueChanged.connect(lambda _: self.quant_changed())
        qf = QtWidgets.QFormLayout()
        qf.addRow(ui.button("Quantifizieren …", self.quantify_dialog, "Kalibriergerade je Substanz, Gehalt der Probe"))
        qf.addRow("Verdünnungsfaktor", self.dilution)
        qf.addRow("ISTD-Konzentration", self.istd_conc)

        self.overlay_list = QtWidgets.QListWidget()
        self.overlay_list.setMaximumHeight(110)
        self.overlay_list.itemChanged.connect(self._overlay_toggled)
        self.normalize = QtWidgets.QCheckBox("auf aktives Signal normieren")
        self.offset = QtWidgets.QCheckBox("versetzt darstellen")
        for w in (self.normalize, self.offset):
            w.toggled.connect(lambda _: self._draw_overlays())
        overlay = QtWidgets.QVBoxLayout()
        overlay.addLayout(ui.row(ui.button("Hinzufügen …", self.overlay_dialog,
                                           "Weitere Chromatogramme darüberlegen (nur Anzeige)"),
                                 ui.button("Entfernen", self.remove_overlay)))
        for w in (self.overlay_list, self.normalize, self.offset):
            overlay.addWidget(w)

        self.x_axis = ui.axis_combo(self, {"min": "t / min", "s": "t / s"}, self.analyse)
        self.y_axis = ui.axis_combo(self, {"int": "Signal (wie Datei)", "norm": "normiert (max = 100)"}, self.analyse)
        d = QtWidgets.QFormLayout()
        d.addRow("x-Achse", self.x_axis)
        d.addRow("y-Achse", self.y_axis)
        d.addRow(ui.auto_button(self))
        side = ui.inspector(
            ui.column(ui.button("Chromatogramm öffnen …", self.open_dialog,
                                "CSV/TXT: Zeit (min oder s), Signal", primary=True), self.name),
            ui.Section("Methode & Integration", f),
            ui.Section("Quantifizierung", qf),
            ui.Section("Überlagerung", overlay),
            ui.Section("Darstellung", d))

        self._head = ["Nr.", "tR / min", "Beginn", "Ende", "Höhe", "Fläche", "Fläche %"]
        self.table = _table(self._head)
        self.table.cellDoubleClicked.connect(self._zoom)
        self.table.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.ExtendedSelection)
        self.selection_metrics = ui.Metrics()
        self.table.itemSelectionChanged.connect(self._selection_metrics)
        self.t0.valueChanged.connect(self._selection_metrics)
        self.width_method.currentIndexChanged.connect(self._selection_metrics)
        self.line_edit = ui.exp_text()
        self.metrics = ui.Metrics()
        bottom = ui.column(self.metrics, self.selection_metrics, self.table, ui.exp_card(self.line_edit, self.exp_line, ui.button(
            "Tabelle kopieren", lambda: QtWidgets.QApplication.clipboard().setText(self.table_text()))),
            margins=(0, 6, 0, 0))

        vsplit = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        vsplit.addWidget(self.plot)
        vsplit.addWidget(bottom)
        vsplit.setSizes([560, 300])
        split = QtWidgets.QSplitter()
        split.addWidget(vsplit)
        split.addWidget(side)
        split.setStretchFactor(0, 1)
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(8, 6, 0, 0)
        lay.addWidget(split)

    def open_dialog(self) -> None:
        start = ui.settings().value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Chromatogramm öffnen", start,
                                                     "Chromatogramme (*.csv *.txt *.dat *.asc *.cdf);;Alle (*)")
        if f:
            self.open_path(Path(f))

    def column(self) -> int:
        data = self.channel.currentData()
        return 1 if data is None else data

    def open_path(self, path: Path) -> None:
        try:
            cols = core.channels(path)
            names = [n for _, n in cols]
            keep = names.index(self.channel.currentText()) if self.channel.currentText() in names else 0
            self.t, self.y = core.load(path, cols[keep][0] if cols else 1)
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, tr("HPLC/GC"), tr(str(e)))
            return
        self.path = path
        self.channel.blockSignals(True)
        self.channel.clear()
        for j, n in cols:
            self.channel.addItem(n, j)
        self.channel.setCurrentIndex(keep if cols else -1)
        self.channel.blockSignals(False)
        self._form.setRowVisible(self.channel, bool(cols))
        ui.file_axes(self, *tabelle.axes("chrom", tabelle.kopf(path)))
        self._show_signal()

    def _channel_changed(self, _index: int) -> None:
        if self.path is None:
            return
        try:
            self.t, self.y = core.load(self.path, self.column())
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, tr("HPLC/GC"), tr(str(e)))
            return
        self._show_signal()

    def set_axes(self, x: str | None = None, y: str | None = None) -> None:
        ui.select_axes(self, x, y)

    def _axes(self) -> None:
        """Nur Darstellung: Daten, Zeitfenster und Tabelle bleiben in min und Dateieinheit."""
        unit = self.x_axis.currentData()
        self.plot.getAxis("bottom").affine(60.0 if unit == "s" else 1.0)
        self.plot.setLabel("bottom", f"t / {unit}")
        norm = self.y_axis.currentData() == "norm"
        top = float(np.abs(self.y).max()) if len(self.y) else 0.0
        self.plot.getAxis("left").affine(100 / top if norm and top else 1.0)
        self.plot.setLabel("left", tr("Signal (normiert, max = 100)") if norm else
                           tr("Signal") + (f" / {self.sig_unit}" if self.sig_unit else ""))

    def _show_signal(self) -> None:
        self.sig_unit = core.signal_unit(self.path, self.column())
        info = tr(f"<b>{ui.breakable(self.path.name)}</b><br>{self.t.min():.2f}–{self.t.max():.2f} min, {len(self.t)} Punkte")
        if n := self.channel.count():
            info += "<br>" + tr("{n} Signalspalten, ausgewertet: {name}").format(n=n, name=self.channel.currentText())
        self.name.setText(info)
        self.curve.setData(self.t, self.y)
        self._draw_overlays()
        self.vb.autoRange()
        self.analyse()

    def _fit_y(self) -> None:
        (a, b), _ = self.vb.viewRange()
        ys = [self.y[(self.t >= a) & (self.t <= b)]]
        for o in self.overlays:
            if o["curve"] is not None and o["curve"].isVisible():
                x, y = o["curve"].getData()
                ys.append(y[(x >= a) & (x <= b)])
        ys = np.concatenate(ys)
        if len(ys):
            lo, hi = float(ys.min()), float(ys.max())
            self.vb.setYRange(lo - 0.02 * (hi - lo), hi + 0.12 * (hi - lo) or 1.0, padding=0)

    def _window_from_view(self) -> None:
        (a, b), _ = self.vb.viewRange()
        self.t_from.setValue(max(0.0, a))
        self.t_to.setValue(b)

    def _zoom(self, row: int, _col: int = 0) -> None:
        p = self.peaks[row]
        w = max(p.end - p.start, 0.1)
        self.vb.setXRange(p.start - w, p.end + w, padding=0)
        self._fit_y()

    def analyse(self) -> None:
        self._axes()
        if not len(self.t):
            return
        self.peaks = core.find(self.t, self.y, self.t_from.value(), self.t_to.value() or None,
                               self.min_pct.value(), self.snr.value())
        main = core.main_peak(self.peaks)
        _fill(self.table, [[str(i + 1), f"{p.rt:.3f}", f"{p.start:.3f}", f"{p.end:.3f}", f"{p.height:.4g}",
                            f"{p.area:.5g}", f"{p.pct:.2f}"] for i, p in enumerate(self.peaks)])
        bold = QtGui.QFont()
        bold.setBold(True)
        for r, p in enumerate(self.peaks):
            if p is main:
                for c in range(len(self._head)):
                    self.table.item(r, c).setFont(bold)
        self.table.resizeColumnsToContents()  # fette Zeile ist breiter
        for it in self._items:
            self.plot.removeItem(it)
        self._items = []
        for i, p in enumerate(self.peaks):
            m = (self.t >= p.start) & (self.t <= p.end)
            ys = self.y[[np.argmin(np.abs(self.t - p.start)), np.argmin(np.abs(self.t - p.end))]]
            bl = pg.PlotDataItem([p.start, p.end], list(ys), pen=pg.mkPen(PEAK_C, width=1, style=QtCore.Qt.PenStyle.DashLine))
            fill = pg.FillBetweenItem(pg.PlotDataItem(self.t[m], self.y[m]),
                                      pg.PlotDataItem(self.t[m], np.interp(self.t[m], [p.start, p.end], ys)),
                                      brush=pg.mkBrush(31, 78, 156, 40))
            rt = f"{p.rt * 60:.1f}" if self.x_axis.currentData() == "s" else f"{p.rt:.2f}"
            lab = pg.TextItem(rt, color=PEAK_C, anchor=(0.5, 1.2))
            lab.setPos(p.rt, float(self.y[np.argmin(np.abs(self.t - p.rt))]))
            for it in (fill, bl, lab):
                self.plot.addItem(it)
                self._items.append(it)
        self._quantify()
        self._line()
        self._selection_metrics()

    # ------------------------------------------------------------------ Quantifizierung

    def quant_changed(self) -> None:
        self._quantify()
        self._line()

    def _quantify(self) -> None:
        """Spalten „Substanz“ und „Gehalt“ der Peaktabelle (nur wenn Substanzen angelegt sind)."""
        subs = [s for s in self.quant["substances"] if s["name"] and s["rt"] is not None]
        method = self.quant | {"substances": subs}
        self.results = quant.quantify(method, self.peaks, self.dilution.value(), self.istd_conc.value())
        head = self._head + (["Substanz", "Gehalt"] if subs else [])
        self.table.setColumnCount(len(head))
        self.table.setHorizontalHeaderLabels(translated_items(head))
        if not subs:
            return
        names = {id(p): n for n, p in quant.assign(self.peaks, subs).items() if p is not None}
        contents = {r.name: quant.text(r, self.quant["unit"]) + (f" ({'; '.join(map(tr, r.notes))})" if r.notes else "")
                    for r in self.results}
        for row, p in enumerate(self.peaks):
            name = names.get(id(p), "")
            content = "ISTD" if name and name == self.quant["istd"] else contents.get(name, "")
            for col, value in enumerate((name, content), len(self._head)):
                item = QtWidgets.QTableWidgetItem(value)
                if self.table.item(row, 0):
                    item.setFont(self.table.item(row, 0).font())
                self.table.setItem(row, col, item)
        self.table.resizeColumnsToContents()

    def quantify_dialog(self) -> None:
        from .quant_view import QuantDialog

        if self._quant_dialog is None:
            self._quant_dialog = QuantDialog(self)
        self._quant_dialog.show()
        self._quant_dialog.raise_()

    # ------------------------------------------------------------------ Überlagerung

    def overlay_dialog(self) -> None:
        start = ui.settings().value("last_dir", "")
        files, _ = QtWidgets.QFileDialog.getOpenFileNames(
            self, tr("Chromatogramme überlagern"), start, "Chromatogramme (*.csv *.txt *.dat *.asc *.cdf);;Alle (*)")
        for f in files:
            self.add_overlay(Path(f))

    def add_overlay(self, path: Path, visible: bool = True, channel: int | None = None, quiet: bool = False) -> None:
        t = y = None
        try:
            cols = [j for j, _ in core.channels(path)]
            if channel is None or cols and channel not in cols:
                channel = self.column() if self.column() in cols else (cols[0] if cols else 1)
            t, y = core.load(path, channel)
        except (OSError, ValueError) as e:
            if not quiet:  # aus der Sitzung: Eintrag behalten, damit der Verweis nicht verloren geht
                QtWidgets.QMessageBox.warning(self, tr("HPLC/GC"), tr(str(e)))
                return
        curve = None
        if t is not None:
            curve = self.plot.plot([], [], pen=pg.mkPen(OVERLAY_COLORS[len(self.overlays) % len(OVERLAY_COLORS)]))
        self.overlays.append({"path": path, "visible": visible, "channel": channel or 1, "t": t, "y": y, "curve": curve})
        item = QtWidgets.QListWidgetItem(path.name if t is not None else f"{path.name} ({tr('fehlt')})")
        item.setFlags(item.flags() | QtCore.Qt.ItemFlag.ItemIsUserCheckable)
        item.setCheckState(QtCore.Qt.CheckState.Checked if visible else QtCore.Qt.CheckState.Unchecked)
        item.setToolTip(str(path))
        if curve is not None:
            item.setForeground(curve.opts["pen"].color())
        self.overlay_list.blockSignals(True)
        self.overlay_list.addItem(item)
        self.overlay_list.blockSignals(False)
        self._draw_overlays()

    def remove_overlay(self) -> None:
        row = self.overlay_list.currentRow()
        if row < 0:
            return
        o = self.overlays.pop(row)
        if o["curve"] is not None:
            self.plot.removeItem(o["curve"])
        self.overlay_list.takeItem(row)
        self._draw_overlays()

    def _overlay_toggled(self, item) -> None:
        self.overlays[self.overlay_list.row(item)]["visible"] = item.checkState() == QtCore.Qt.CheckState.Checked
        self._draw_overlays()

    def _draw_overlays(self) -> None:
        """Nur Darstellung: Normierung (Höhe über dem Minimum wie beim aktiven Signal) und Versatz ändern keine
        ausgewerteten Daten."""
        span = float(np.ptp(self.y)) if len(self.y) else 0.0
        k = 0
        for o in self.overlays:
            if o["curve"] is None:
                continue
            o["curve"].setVisible(o["visible"])
            y = o["y"]
            if self.normalize.isChecked() and span and np.ptp(y) > 0:
                y = self.y.min() + (y - y.min()) * span / np.ptp(y)
            if o["visible"]:
                k += 1
                if self.offset.isChecked():
                    y = y + 0.15 * k * (span or float(np.ptp(y)))
            o["curve"].setData(o["t"], y)

    def _peak_widths(self, p):
        mask = (self.t >= p.start) & (self.t <= p.end)
        t, y = self.t[mask], self.y[mask]
        if len(t) < 5 or not np.all(np.diff(t) > 0):
            return {}
        y = y - np.interp(t, [t[0], t[-1]], [y[0], y[-1]])
        i = int(np.argmin(abs(t - p.rt)))
        if not 0 < i < len(t)-1 or y[i] <= 0:
            return {}
        result = {}
        for level in (.5, .05, .1):
            h = y[i]*level
            left = np.flatnonzero(y[:i] <= h)
            right = np.flatnonzero(y[i+1:] <= h)
            if len(left) and len(right):
                a = left[-1]; b = i+1+right[0]
                lo = np.interp(h, [y[a],y[a+1]], [t[a],t[a+1]])
                hi = np.interp(h, [y[b],y[b-1]], [t[b],t[b-1]])
                result[level] = (t[i]-lo,hi-t[i])
        # Tangenten an den steilsten Punkten der basislinienkorrigierten Flanken.
        slope = np.gradient(y,t)
        a, b = np.argmax(slope[:i]), i+1+np.argmin(slope[i+1:])
        if slope[a]>0 and slope[b]<0:
            lo,hi = t[a]-y[a]/slope[a],t[b]-y[b]/slope[b]
            if lo < t[i] < hi:
                result["tangent"] = (t[i]-lo,hi-t[i])
        return result

    def selected_metrics(self):
        result = dict.fromkeys(("k′", "N", "T", "As", "α", "Rs"), "–")
        rows = sorted({i.row() for i in self.table.selectedIndexes() if i.row()<len(self.peaks)})
        if not rows:
            return result
        def put(key, fn, *args):
            try:
                value = fn(*args)
                if np.isfinite(value):
                    result[key] = f"{value:.5g}"
            except (ValueError, TypeError):
                pass
        p = self.peaks[rows[0]]
        w = self._peak_widths(p)
        tangent = self.width_method.currentIndex() == 1
        level = "tangent" if tangent else .5
        put("k′", chrom_metrics.capacity_factor, p.rt, self.t0.value())
        if level in w:
            put("N", chrom_metrics.plates_tangent if tangent else chrom_metrics.plates_half_height, p.rt, sum(w[level]))
        if .05 in w:
            put("T", chrom_metrics.tailing_factor, *w[.05])
        if .1 in w:
            put("As", chrom_metrics.asymmetry_factor, *w[.1])
        if len(rows)==2:
            a,b = sorted((self.peaks[r] for r in rows),key=lambda q:q.rt)
            put("α",chrom_metrics.selectivity,a.rt,b.rt,self.t0.value())
            wa,wb = self._peak_widths(a),self._peak_widths(b)
            if level in wa and level in wb:
                put("Rs",chrom_metrics.resolution if tangent else chrom_metrics.resolution_half_height,a.rt,b.rt,sum(wa[level]),sum(wb[level]))
        return result

    def _selection_metrics(self, *_):
        self.selection_metrics.set(list(self.selected_metrics().items()))

    def _line(self) -> None:
        e = core.enantiomers(self.peaks) if self.chiral.isChecked() else None
        main = core.main_peak(self.peaks)
        tiles = [("Peaks", str(len(self.peaks)))]
        if main:
            tiles += [("Hauptpeak tR", f"{main.rt:.2f} min"), ("Reinheit (Fläche)", f"{main.pct:.1f} %")]
        if e:
            tiles += [("ee", f"{e[0]:.1f} %"), ("Auflösung Rs", f"{e[3]:.2f}", "#346538" if e[3] >= 1.5 else "#956400")]
        for r in self.results:
            if r.value is not None or r.peak is not None:
                tile = (r.name, quant.text(r, self.quant["unit"]))
                tiles.append(tile + ("#956400",) if r.notes else tile)
        self.metrics.set(tiles)
        self.ee.setText(tr(f"ee = {e[0]:.1f} % (Haupt {e[1].rt:.2f} min, Neben {e[2].rt:.2f} min), Rs ≈ {e[3]:.2f}")
                        + (tr(" – nicht basisliniengetrennt (Rs < 1,5)") if e[3] < 1.5 else "") if e else
                        tr("Weniger als zwei Peaks.") if self.chiral.isChecked() else "")
        self.line_edit.setText(self.exp_line())

    def exp_line(self) -> str:
        line = core.exp_line(self.peaks, self.method.currentText().strip() or "HPLC", self.detector.text(),
                             self.conditions.text(), self.chiral.isChecked())
        return line + quant.exp_part(self.results, self.quant) if line else ""

    def table_text(self) -> str:
        """Tabelle tabulatorgetrennt (für Excel)."""
        head = [self.table.horizontalHeaderItem(c).text() for c in range(self.table.columnCount())]
        rows = [[self.table.item(r, c).text() for c in range(self.table.columnCount())]
                for r in range(self.table.rowCount())]
        return "\n".join("\t".join(r) for r in [head] + rows)

    def write_pdf(self, path: Path) -> None:
        """PDF-Bericht (A4): Chromatogramm, Experimentalzeile, Bedingungen, Peaktabelle."""
        import html

        ui.write_pdf(path, self.plot, "".join([
            f"<h3>{tr('Experimentalteil')}</h3><p>{html.escape(self.exp_line())}</p>" if self.peaks else "",
            f"<p>{html.escape(self.metrics.text())}</p>" if self.peaks else "",
            f"<p>{html.escape(self.ee.text())}</p>" if self.ee.text() else "",
            "<p>" + tr(f"Zeitfenster {self.t_from.value():g}–{self.t_to.value() or self.t.max():g} min, "
                      f"min. Fläche {self.min_pct.value():g} %, S/N ≥ {self.snr.value():g}") + "</p>",
            f"<h3>{tr('Peaks')}</h3>" + ui.html_table(self.table) if self.table.rowCount() else "",
            "".join(f"<p>{tr('Überlagert')}: {html.escape(o['path'].name)}</p>" for o in self.overlays
                    if o["visible"] and o["curve"] is not None),
        ]), self.path.name if self.path else tr("Chromatogramm"))

    def state(self) -> dict:
        return {"path": str(self.path) if self.path else None, "method": self.method.currentText(),
                "conditions": self.conditions.text(), "detector": self.detector.text(), "t_from": self.t_from.value(),
                "t_to": self.t_to.value(), "min_pct": self.min_pct.value(), "snr": self.snr.value(),
                "chiral": self.chiral.isChecked(), "t0": self.t0.value(), "width_method": self.width_method.currentIndex(),
                "channel": self.channel.currentText(), "quant": copy.deepcopy(self.quant),
                "dilution": self.dilution.value(), "istd_conc": self.istd_conc.value(),
                "x_axis": self.x_axis.currentData(), "y_axis": self.y_axis.currentData(),
                "axes_by_user": self.axes_by_user,
                "overlays": [{"path": str(o["path"]), "visible": o["visible"], "channel": o["channel"]}
                             for o in self.overlays],
                "normalize": self.normalize.isChecked(), "offset": self.offset.isChecked()}

    def restore(self, s: dict, path: Path | None) -> None:
        for w, k, default in ((self.t_from, "t_from", 0.0), (self.t_to, "t_to", 0.0), (self.min_pct, "min_pct", 0.05),
                              (self.snr, "snr", 10.0)):
            w.blockSignals(True)
            w.setValue(s.get(k, default))
            w.blockSignals(False)
        self.t0.setValue(s.get("t0", 0.0))
        self.width_method.setCurrentIndex(s.get("width_method", 0))
        self.method.setCurrentText(s.get("method", "HPLC"))
        self.conditions.setText(s.get("conditions", ""))
        self.detector.setText(s.get("detector", ""))
        self.chiral.blockSignals(True)
        self.chiral.setChecked(s.get("chiral", False))
        self.chiral.blockSignals(False)
        if self._quant_dialog is not None:
            self._quant_dialog.close()
            self._quant_dialog.deleteLater()
            self._quant_dialog = None
        self.quant = quant.empty() | copy.deepcopy(s.get("quant") or {})
        for w, k, default in ((self.dilution, "dilution", 1.0), (self.istd_conc, "istd_conc", 0.0)):
            w.blockSignals(True)
            w.setValue(s.get(k, default))
            w.blockSignals(False)
        for w, k in ((self.normalize, "normalize"), (self.offset, "offset")):
            w.setChecked(s.get(k, False))
        overlays = [o for o in s.get("overlays") or [] if o.get("path")]
        if path is not None and path == self.path and [str(o["path"]) for o in self.overlays] == [o["path"] for o in overlays]:
            self.channel.setCurrentText(s.get("channel") or "")  # Rückgängig: Dateien sind schon gelesen
            for i, o in enumerate(overlays):
                self.overlay_list.item(i).setCheckState(QtCore.Qt.CheckState.Checked if o.get("visible", True)
                                                        else QtCore.Qt.CheckState.Unchecked)
        else:
            while self.overlays:
                self.overlay_list.setCurrentRow(0)
                self.remove_overlay()
            self.channel.blockSignals(True)  # open_path behält die gespeicherte Spalte über ihren Namen
            self.channel.clear()
            if s.get("channel"):
                self.channel.addItem(s["channel"])
            self.channel.blockSignals(False)
            if path:
                self.open_path(path)
            for o in overlays:
                self.add_overlay(Path(o["path"]), o.get("visible", True), o.get("channel"), quiet=True)
        for combo, key in ((self.x_axis, "x_axis"), (self.y_axis, "y_axis")):
            combo.setCurrentIndex(max(0, combo.findData(s.get(key))))
        ui.set_by_user(self, s.get("axes_by_user", False))
        self.analyse()
        self.quant_changed()
