"""Dialog „Peakanpassung“: Peaks der Ansicht als Startwerte, Linienform und Grundlinie wählen, anpassen, Ergebnis
als Tabelle und als Kurven über dem Spektrum. Der Rechenkern ist `peakfit.fit_peaks` (wird erst beim Anpassen geladen)."""

from __future__ import annotations

from .i18n import tr, KeyComboBox, translated_items

import importlib
from collections.abc import Callable

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from . import ui

SHAPES = [("Voigt", "voigt"), ("Gauß", "gauss"), ("Lorentz", "lorentz"), ("Pseudo-Voigt", "pseudovoigt")]
BASELINES = [("linear", "linear"), ("konstant", "const"), ("keine", "none")]
HEAD = ["Peak", "x0", "Höhe", "FWHM", "Fläche"]
KEYS = ["x0", "height", "fwhm", "area"]


def _pm(v: float, e: float | None) -> str:
    return f"{v:.5g}" if e is None or not np.isfinite(e) else f"{v:.5g} ± {e:.2g}"


class PeakFitDialog(QtWidgets.QDialog):
    """x, y: Daten in Rechengröße; peaks: Startwerte [{x0, height, width}]; `to_plot` rechnet y zurück in die
    Darstellung der Ansicht (z. B. IR-Transmission). Angepasst wird nur der gerade sichtbare x-Bereich."""

    def __init__(self, plot: pg.PlotWidget, x, y, peaks: list[dict], to_plot: Callable | None = None,
                 parent: QtWidgets.QWidget | None = None, sigma=None) -> None:
        super().__init__(parent)
        self.setWindowTitle(tr("Peakanpassung"))
        self.setModal(False)
        self.plot = plot
        self.x, self.y = np.asarray(x, float), np.asarray(y, float)
        self.peaks = peaks
        self.to_plot = to_plot or (lambda a: a)
        # Ansichten mit umstellbaren Achsen: (x, y) → Plotkoordinaten
        self.axes = getattr(parent, "plot_xy", None) or (lambda x, y: (self._x(x), y))  # x_map: nur x umgerechnet (PXRD)
        self.result = None
        self.items: list[pg.PlotDataItem] = []

        self.shape = KeyComboBox()
        for t, k in SHAPES:
            self.shape.addItem(t, k)
        self.baseline = KeyComboBox()
        for t, k in BASELINES:
            self.baseline.addItem(t, k)
        self.table = QtWidgets.QTableWidget(0, len(HEAD))
        self.table.setHorizontalHeaderLabels(translated_items(HEAD))
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.Stretch)
        self.info = ui.Hint()
        self._start_rows()

        form = QtWidgets.QFormLayout()
        form.addRow("Linienform", self.shape)
        form.addRow("Grundlinie", self.baseline)
        self.sigma = None if sigma is None else np.asarray(sigma, float)
        self.weighted = QtWidgets.QCheckBox(tr("Mit Zählstatistik gewichten (σ = √N)"))
        if self.sigma is not None:
            form.addRow(self.weighted)
        self.run = ui.button("Anpassen", self.fit, "Angepasst wird der im Plot sichtbare Bereich", primary=True)
        self.copy = ui.button("Kopieren", self.copy_text, "Ergebnistabelle als Text in die Zwischenablage")
        self.apply = ui.button("Übernehmen", self.accept, "Kurven im Plot behalten und schließen")
        self.close_btn = ui.button("Schließen", self.reject, "Kurven wieder entfernen")
        buttons = QtWidgets.QHBoxLayout()
        for b in (self.run, self.copy, self.apply, self.close_btn):
            buttons.addWidget(b)
        lay = QtWidgets.QVBoxLayout(self)
        lay.addLayout(form)
        lay.addWidget(self.table)
        lay.addWidget(self.info)
        lay.addLayout(buttons)
        self.resize(560, 420)
        self.finished.connect(self._finished)

    # ------------------------------------------------------------ Tabelle

    def _set_rows(self, rows: list[list[str]]) -> None:
        self.table.setRowCount(len(rows))
        for r, row in enumerate(rows):
            for c, t in enumerate(row):
                self.table.setItem(r, c, QtWidgets.QTableWidgetItem(t))

    def _start_rows(self) -> None:
        self.info.setText(tr("Startwerte aus der Peakliste; „Anpassen“ rechnet über den sichtbaren Bereich."))
        self._set_rows([[str(i + 1), f"{p['x0']:.5g}", f"{p['height']:.5g}", f"{p['width']:.5g}", "–"]
                        for i, p in enumerate(self.peaks)])

    def table_text(self) -> str:
        rows = [[self.table.item(r, c).text() for c in range(self.table.columnCount())]
                for r in range(self.table.rowCount())]
        head = f"Linienform {self.shape.currentText()}, Grundlinie {self.baseline.currentText()}"
        if self.result is not None and self.result.ok:
            head += f"; χ² = {self.result.chi2:.4g}, R² = {self.result.r2:.5f}"
        return "\n".join([head, "\t".join(HEAD)] + ["\t".join(r) for r in rows])

    def copy_text(self) -> None:
        QtWidgets.QApplication.clipboard().setText(self.table_text())

    # ------------------------------------------------------------ Anpassen

    def _range(self) -> tuple[float, float]:
        (a, b), _ = self.plot.getPlotItem().getViewBox().viewRange()
        shown = np.asarray(self.axes(self.x, self.y)[0], float)
        x = self.x[(shown >= min(a, b)) & (shown <= max(a, b))]  # sichtbarer Bereich in Rechengrößen
        return (float(x.min()), float(x.max())) if x.size else (1.0, 0.0)

    def fit(self) -> None:
        lo, hi = self._range()
        m = (self.x >= lo) & (self.x <= hi)
        start = [p for p in self.peaks if lo <= p["x0"] <= hi]
        if m.sum() < 5 + 3 * len(start) or not start:
            self.info.setText(tr("Im sichtbaren Bereich fehlen Peaks oder Messpunkte – Bereich anpassen."))
            return
        try:
            pf = importlib.import_module("peakwerk.peakfit")  # lazy: scipy erst beim Anpassen
            res = pf.fit_peaks(self.x[m], self.y[m], [dict(p) for p in start], self.shape.currentData(),
                               self.baseline.currentData(),
                               **({"sigma": self.sigma[m]} if self.weighted.isChecked() else {}))
        except Exception as e:  # Rechenkern darf die Oberfläche nicht beenden
            self.info.setText(tr(f"Anpassung fehlgeschlagen: {e}"))
            return
        self.result = res
        self._clear_items()
        if not res.ok:
            self.info.setText(tr(f"Anpassung nicht erfolgreich: {res.message}"))
            return
        self._set_rows([[str(i + 1)] + [_pm(p[k], e.get(k)) for k in KEYS]
                        for i, (p, e) in enumerate(zip(res.params, res.errors))])
        self.info.setText(f"χ² = {res.chi2:.4g}, R² = {res.r2:.5f}" + (f" – {res.message}" if res.message else ""))
        xs = self.x[m]
        base = np.asarray(res.baseline_curve, float)
        if base.shape != xs.shape:  # shortcut: ohne Grundlinienkurve (none) wird 0 angenommen, nachrüsten falls der Kern anders liefert
            base = np.zeros_like(xs)
        for comp in res.components:
            self._line(xs, self.to_plot(np.asarray(comp, float) + base), "#8fa6c4", 1, QtCore.Qt.PenStyle.DashLine)
        self._line(xs, self.to_plot(np.asarray(res.curve, float)), "#d62728", 1.8)

    def _line(self, xs, ys, color: str, width: float, style=QtCore.Qt.PenStyle.SolidLine) -> None:
        it = self.plot.plot(*self.axes(xs, ys), pen=pg.mkPen(color, width=width, style=style))
        self.items.append(it)

    def _x(self, xs):
        f = getattr(self.plot, "x_map", None)
        return f(xs) if f else xs

    def _clear_items(self) -> None:
        for it in self.items:
            self.plot.removeItem(it)
        self.items.clear()

    def _finished(self, _code: int) -> None:
        if _code != QtWidgets.QDialog.DialogCode.Accepted.value:
            self._clear_items()


def open_peakfit(view, x, y, peaks: list[dict], to_plot: Callable | None = None, sigma=None) -> PeakFitDialog | None:
    """Gemeinsamer Einstieg der Ansichten: alte Kurven entfernen, Dialog (nicht modal) öffnen."""
    automatic = getattr(view, "_deconvolution", None)
    if automatic is not None:
        automatic._clear_items()
        automatic.reject()
    old = getattr(view, "_peakfit", None)
    if old is not None:
        old._clear_items()
    if len(np.atleast_1d(x)) < 10 or not peaks:
        QtWidgets.QMessageBox.information(view, tr("Peakanpassung"), tr("Zuerst ein Spektrum mit Peaks laden."))
        return None
    dlg = PeakFitDialog(view.plot, x, y, peaks, to_plot, parent=view, sigma=sigma)
    view._peakfit = dlg
    dlg.show()
    return dlg
