"""Dialog „Quantifizieren …“: Substanzen benennen, Kalibrierpunkte sammeln, Gerade und Residuen ansehen.
Gerechnet wird in ``chrom.quant``; Änderungen gelten sofort für den HPLC/GC-Reiter."""

from __future__ import annotations

import numpy as np
import pyqtgraph as pg
from PySide6 import QtGui, QtWidgets

from .. import ui
from ..i18n import tr, translated_items
from ..tabledialog import numbers
from . import quant

W = QtWidgets


def _float(item) -> float | None:
    try:
        v = float(item.text().strip().replace(",", ".")) if item else None
    except ValueError:
        return None
    return v if v is not None and np.isfinite(v) else None


def _set(table, row: int, values) -> None:
    for c, v in enumerate(values):
        table.setItem(row, c, W.QTableWidgetItem("" if v is None else v if isinstance(v, str) else f"{v:.10g}"))


class QuantDialog(W.QDialog):
    def __init__(self, view) -> None:
        super().__init__(view)
        self.view = view
        self.setWindowTitle(tr("Quantifizieren (HPLC/GC)"))
        self.resize(1100, 560)
        self._loading = False
        self._row = -1

        self.unit = W.QComboBox(editable=True)
        self.unit.addItems(list(quant.UNITS))
        self.unit.setToolTip(tr("Einheit aller Konzentrationen (Standards, ISTD, Gehalt)"))
        self.istd = W.QComboBox()

        self.subs = W.QTableWidget(0, 3)
        self.subs.setHorizontalHeaderLabels(translated_items(["Name", "tR / min", "± min"]))
        self.subs.horizontalHeader().setStretchLastSection(True)
        self.pts = W.QTableWidget(0, 4)
        self.pts.setHorizontalHeaderLabels(translated_items(["Konz.", "Fläche", "Konz. ISTD", "Fläche ISTD"]))
        self.pts.horizontalHeader().setStretchLastSection(True)
        self.conc = W.QDoubleSpinBox(decimals=5, minimum=0, maximum=1e9)
        self.conc.setToolTip(tr("Konzentration des Standards im geöffneten Chromatogramm"))

        left = ui.column(
            W.QLabel(tr("Substanzen (Zeitfenster um t_R)")), self.subs,
            ui.row(ui.button("Aus markiertem Peak", self.add_from_peak, "Name und t_R der markierten Peaktabellen-Zeile"),
                   ui.button("Neue Zeile", lambda: self.add_substance("", None)),
                   ui.button("Löschen", self.remove_substance)))
        middle = ui.column(
            W.QLabel(tr("Kalibrierpunkte der gewählten Substanz (Strg+V fügt ein)")), self.pts,
            ui.row(W.QLabel(tr("Konz.")), self.conc,
                   ui.button("Aktuellen Peak übernehmen", self.take_peak, primary=True)),
            ui.row(ui.button("Einfügen", self.paste), ui.button("Zeile löschen", self.remove_point)))

        self.plot, self.residuals = pg.PlotWidget(), pg.PlotWidget()
        for p in (self.plot, self.residuals):
            p.setBackground("w")
            p.showGrid(x=True, y=True, alpha=0.2)
            p.setMinimumWidth(380)  # sonst drücken die Tabellen das Diagramm zusammen
        self.residuals.setXLink(self.plot)
        self.result = W.QLabel(wordWrap=True)
        right = ui.column(self.plot, self.residuals, self.result)

        self.weighting = W.QComboBox()
        for i, name in enumerate(quant.WEIGHTS):
            self.weighting.addItem(name, i)
        self.weighting.setToolTip(tr("Gewichtung der Kalibriergeraden (gilt für alle Substanzen der Methode)"))
        head = ui.row(W.QLabel(tr("Einheit")), self.unit, W.QLabel(tr("Interner Standard")), self.istd,
                      W.QLabel(tr("Gewichtung")), self.weighting)
        head.addStretch(1)
        body = W.QHBoxLayout()
        body.addWidget(left, 2)
        body.addWidget(middle, 3)
        body.addWidget(right, 3)
        lay = W.QVBoxLayout(self)
        lay.addLayout(head)
        lay.addLayout(body)

        QtGui.QShortcut(QtGui.QKeySequence.StandardKey.Paste, self.pts, self.paste)
        self.load()
        self.unit.currentTextChanged.connect(self._head_changed)
        self.istd.currentIndexChanged.connect(self._head_changed)
        self.weighting.currentIndexChanged.connect(self._head_changed)
        self.subs.itemChanged.connect(self._subs_changed)
        self.subs.currentCellChanged.connect(lambda row, *_: self.select(row))
        self.pts.itemChanged.connect(self._points_changed)

    @property
    def method(self) -> dict:
        return self.view.quant

    # ------------------------------------------------------------------ Anzeige

    def load(self) -> None:
        self._loading = True
        self.unit.setCurrentText(self.method["unit"])
        self.subs.setRowCount(len(self.method["substances"]))
        for r, s in enumerate(self.method["substances"]):
            _set(self.subs, r, [s["name"], s["rt"], s["window"]])
        self._fill_istd()
        self.weighting.blockSignals(True)
        self.weighting.setCurrentIndex(int(self.method.get("weighting") or 0))
        self.weighting.blockSignals(False)
        self._loading = False
        self._row = -1
        if self.method["substances"]:
            self.subs.setCurrentCell(0, 0)
            self.select(0)
        else:
            self.select(-1)

    def _fill_istd(self) -> None:
        self.istd.blockSignals(True)
        self.istd.clear()
        self.istd.addItem(tr("(keiner, externer Standard)"), "")
        for s in self.method["substances"]:
            if s["name"]:
                self.istd.addItem(s["name"], s["name"])
        i = self.istd.findData(self.method["istd"])
        self.istd.setCurrentIndex(max(i, 0))
        self.method["istd"] = self.istd.currentData()
        self.istd.blockSignals(False)

    def select(self, row: int) -> None:
        self._row = row if 0 <= row < len(self.method["substances"]) else -1
        points = self.method["substances"][self._row]["points"] if self._row >= 0 else []
        self._loading = True
        self.pts.clearContents()
        self.pts.setRowCount(max(6, len(points) + 1))
        for r, p in enumerate(points):
            _set(self.pts, r, p)
        self._loading = False
        self.update_fit()

    def update_fit(self) -> None:
        istd = bool(self.method["istd"])
        for c in (2, 3):
            self.pts.setColumnHidden(c, not istd)
        self.plot.clear()
        self.residuals.clear()
        self.plot.setLabel("bottom", tr("c / c(ISTD)") if istd else f"c ({self.method['unit']})")
        self.plot.setLabel("left", tr("Fläche / Fläche(ISTD)") if istd else tr("Fläche"))
        self.residuals.setLabel("left", tr("Residuum"))
        if self._row < 0:
            self.result.setText(tr("Substanz anlegen: Peak in der Peaktabelle markieren, „Aus markiertem Peak“."))
            return
        s = self.method["substances"][self._row]
        if s["name"] and s["name"] == self.method["istd"]:
            self.result.setText(tr("Interner Standard: braucht nur Name und Zeitfenster."))
            return
        try:
            cal, x, y = quant.fit(s, istd, self.weighting.currentIndex())
        except ValueError as e:
            self.result.setText(f"<i>{tr(str(e))}</i>")
            return
        fx = np.array([x.min(), x.max()])
        self.plot.plot(fx, cal.slope * fx + cal.intercept, pen=pg.mkPen("#e67e22", width=1.5))
        dots = dict(pen=None, symbol="o", symbolSize=7, symbolBrush="#2f6fb3")
        self.plot.plot(x, y, **dots)
        self.residuals.plot(x, y - (cal.slope * x + cal.intercept), **dots)
        self.residuals.addLine(y=0)
        kind = tr("Responsefaktor (Steigung)") if istd else tr("Steigung")
        unit = "c/c(ISTD)" if istd else self.method["unit"]
        self.result.setText(
            f"<b>y = {cal.slope:.5g}·x + {cal.intercept:.4g}</b> (R² = {cal.r2:.5f}, n = {cal.n})<br>"
            f"{kind} {cal.slope:.5g}; s(y/x) = {cal.s_y:.4g}<br>LOD {cal.lod:.3g}, LOQ {cal.loq:.3g} ({unit})"
            f"<br>{self._deviations(s, istd, cal, x, y)}")

    def _deviations(self, s, istd, cal, x, y) -> str:
        parts = [f"{c:g}: {v:+.1f} %" for c, v in zip(x, quant.relative(cal, x, y)) if np.isfinite(v)]
        lines = [f"{tr('Relative Abweichung je Standard')}: " + "; ".join(parts)]
        sums = quant.compare(s, istd)
        if len(sums) > 1:
            best = min(sums, key=sums.get)
            values = "; ".join(f"{quant.WEIGHTS[p]}: {v:.1f} %" for p, v in sums.items())
            lines.append(tr(f"Summe der Beträge je Gewichtung: {values}. Am kleinsten mit {quant.WEIGHTS[best]}."))
        return "<br>".join(lines)

    # ------------------------------------------------------------------ Eingaben

    def _head_changed(self, *_) -> None:
        self.method["unit"] = self.unit.currentText().strip() or quant.UNITS[0]
        self.method["istd"] = self.istd.currentData() or ""
        if self.weighting.currentIndex() or "weighting" in self.method:  # alte Methoden bleiben unverändert
            self.method["weighting"] = self.weighting.currentIndex()
        self.update_fit()
        self.view.quant_changed()

    def _subs_changed(self, *_) -> None:
        if self._loading:
            return
        old = self.method["substances"]
        new = []
        for r in range(self.subs.rowCount()):
            name = self.subs.item(r, 0)
            window = _float(self.subs.item(r, 2))
            new.append({"name": name.text().strip() if name else "", "rt": _float(self.subs.item(r, 1)),
                        "window": window if window is not None and window > 0 else quant.WINDOW,
                        "points": old[r]["points"] if r < len(old) else []})
        if 0 <= self._row < min(len(old), len(new)) and old[self._row]["name"] == self.method["istd"]:
            self.method["istd"] = new[self._row]["name"]  # ISTD umbenannt
        self.method["substances"] = new
        self._fill_istd()
        self.update_fit()
        self.view.quant_changed()

    def add_substance(self, name: str, rt: float | None) -> None:
        self.method["substances"].append({"name": name, "rt": rt, "window": quant.WINDOW, "points": []})
        r = self.subs.rowCount()
        self._loading = True
        self.subs.insertRow(r)
        _set(self.subs, r, [name, rt, quant.WINDOW])
        self._fill_istd()
        self._loading = False
        self.subs.setCurrentCell(r, 0)
        self.select(r)
        self.view.quant_changed()

    def add_from_peak(self) -> None:
        row = self.view.table.currentRow()
        if not 0 <= row < len(self.view.peaks):
            self.result.setText(tr("Erst im Reiter einen Peak in der Peaktabelle markieren."))
            return
        names = {s["name"] for s in self.method["substances"]}
        n = len(names) + 1
        while f"Substanz {n}" in names:
            n += 1
        self.add_substance(f"Substanz {n}", round(self.view.peaks[row].rt, 3))

    def remove_substance(self) -> None:
        if self._row < 0:
            return
        del self.method["substances"][self._row]
        self.load()
        self.view.quant_changed()

    def _points_changed(self, *_) -> None:
        if self._loading or self._row < 0:
            return
        points = []
        for r in range(self.pts.rowCount()):
            row = [_float(self.pts.item(r, c)) for c in range(4)]
            if None not in row:
                points.append(row)
            elif None not in row[:2]:
                points.append(row[:2])
        self.method["substances"][self._row]["points"] = points
        self.update_fit()
        self.view.quant_changed()

    def _append(self, rows: list) -> None:
        points = self.method["substances"][self._row]["points"]
        points += rows
        self.select(self._row)
        self.view.quant_changed()

    def take_peak(self) -> None:
        """Fläche der gewählten Substanz (und des ISTD) aus dem geöffneten Chromatogramm als Kalibrierpunkt."""
        if self._row < 0:
            return
        found = quant.assign(self.view.peaks, self.method["substances"])
        name, istd = self.method["substances"][self._row]["name"], self.method["istd"]
        peak = found.get(name)
        if peak is None:
            self.result.setText(tr("Kein Peak im Zeitfenster der Substanz."))
            return
        row = [self.conc.value(), peak.area]
        if istd:
            std = found.get(istd)
            if std is None or self.view.istd_conc.value() <= 0:
                self.result.setText(tr("ISTD-Peak oder ISTD-Konzentration der Probe (rechts im Reiter) fehlt."))
                return
            row += [self.view.istd_conc.value(), std.area]
        self._append([row])

    def paste(self) -> None:
        if self._row < 0:
            return
        text = W.QApplication.clipboard().text()
        rows = numbers(text, 4) if self.method["istd"] else numbers(text, 2)
        if rows:
            self._append(rows)

    def remove_point(self) -> None:
        r = self.pts.currentRow()
        if r >= 0:
            self.pts.removeRow(r)
            self._points_changed()
