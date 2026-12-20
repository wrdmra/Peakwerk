"""Vorhergesagte Spektren zu einem Molekül (¹H, ¹³C, MS, IR) mit Tabelle und Überlagerung einer Messung.
Rechnung in ``spectra.py``; hier nur Plot und Tabellen. Keine Netzaufrufe, RDKit und scipy werden nicht importiert."""
from __future__ import annotations

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from ..i18n import tr
from ..plot import make_plot
from . import spectra

NMR_TOL = {"1H": 0.3, "13C": 5.0}  # ppm: größter Abstand Vorhersage–Messpeak für eine Zuordnung
_PEAK = {"1H": dict(rel=0.05, merge=0.05), "13C": dict(rel=0.08, merge=0.0)}  # Peaksuche in der Messung
_COLORS = ("#d1495b", "#2e86ab", "#3a7d44")
_MEASURED = "#9a9892"


def _sticks(xs: list[float], ys: list[float]) -> tuple[np.ndarray, np.ndarray]:
    """x/y für ``connect="pairs"``: je Linie ein Strich von 0 bis zur Höhe."""
    x = np.repeat(np.asarray(xs, float), 2)
    y = np.zeros(2 * len(ys))
    y[1::2] = ys
    return x, y


class _Page(QtWidgets.QWidget):
    """Plot über Tabelle."""

    def __init__(self, xlabel: str, columns: list[str], invert: bool = True) -> None:
        super().__init__()
        self.plot, self.vb = make_plot(xlabel)
        self.vb.invertX(invert)
        self.plot.setMinimumHeight(160)
        self.table = QtWidgets.QTableWidget(0, len(columns))
        self.table.setHorizontalHeaderLabels([tr(c) for c in columns])
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.verticalHeader().setVisible(False)
        self.table.horizontalHeader().setStretchLastSection(True)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.plot, 3)
        lay.addWidget(self.table, 2)

    def fill(self, rows: list[list[str]]) -> None:
        self.table.setRowCount(len(rows))
        for r, row in enumerate(rows):
            for c, text in enumerate(row):
                it = QtWidgets.QTableWidgetItem(text)
                if c and text and text[0] in "0123456789+-−":
                    it.setTextAlignment(QtCore.Qt.AlignmentFlag.AlignRight | QtCore.Qt.AlignmentFlag.AlignVCenter)
                self.table.setItem(r, c, it)
        self.table.resizeColumnsToContents()

    def clear_plot(self) -> None:
        self.plot.clear()


class SpectraPanel(QtWidgets.QWidget):
    """Reiter ¹H / ¹³C / MS / IR zu einem ``core.Molecule``; ``overlay`` legt ein gemessenes NMR-Spektrum darüber."""

    def __init__(self, parent: QtWidgets.QWidget | None = None) -> None:
        super().__init__(parent)
        self.mhz = 400.0
        self.molecule = None
        self.signals: dict[str, list[spectra.Signal]] = {"1H": [], "13C": []}
        self.compared: dict[str, list[dict]] = {"1H": [], "13C": []}
        self.hint = QtWidgets.QLabel("")
        self.hint.setWordWrap(True)
        self.pages = {
            "1H": _Page(tr("δ (ppm)"), ["δ (ppm)", "H", "Multiplizität", "Umgebung", "Messpeak (ppm)", "Abweichung"]),
            "13C": _Page(tr("δ (ppm)"), ["δ (ppm)", "C", "Umgebung", "Quelle", "Messpeak (ppm)", "Abweichung"]),
            "MS": _Page(tr("m/z"), ["Ion", "m/z", "rel. Intensität"], invert=False),
            "IR": _Page(tr("Wellenzahl (cm⁻¹)"), ["Gruppe", "Art", "Bereich (cm⁻¹)"]),
        }
        self.tabs = QtWidgets.QTabWidget()
        for key, name in (("1H", "¹H"), ("13C", "¹³C"), ("MS", "MS"), ("IR", "IR")):
            self.tabs.addTab(self.pages[key], name)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.hint)
        lay.addWidget(self.tabs)
        for p in self.pages.values():
            p.plot.hint = tr("Kein Molekül")

    # --- Vorhersage -------------------------------------------------------------------------------------------------

    def set_molecule(self, m) -> None:
        """Vorhersagen neu rechnen und anzeigen; ``None`` leert alles."""
        self.molecule = m
        self.hint.setText("")
        for p in self.pages.values():
            p.clear_plot()
            p.fill([])
        self.signals = {"1H": [], "13C": []}
        self.compared = {"1H": [], "13C": []}
        if m is None:
            return
        errors = []
        for key, fn in (("1H", self._show_1h), ("13C", self._show_13c), ("MS", self._show_ms), ("IR", self._show_ir)):
            try:
                fn(m)
            except (ValueError, KeyError, IndexError) as e:  # z. B. Formel nicht lesbar, Atom nicht darstellbar
                errors.append(f"{key}: {e}")
        if errors:
            self.hint.setText(tr("Vorhersage nicht möglich") + " – " + "; ".join(errors))

    @staticmethod
    def _fmt(v: float | None, nd: int = 2, sign: bool = False) -> str:
        return "" if v is None else f"{v:+.{nd}f}".replace(".", ",") if sign else f"{v:.{nd}f}".replace(".", ",")

    def _draw_nmr(self, key: str, sigs: list[spectra.Signal]) -> None:
        pg_ = self.pages[key]
        xs, hs = [], []
        for s in sigs:
            if s.lines:
                xs += [x for x, _ in s.lines]
                hs += [h for _, h in s.lines]
            else:
                xs.append(s.delta)
                hs.append(float(s.n))
        top = max(hs, default=1.0) or 1.0
        x, y = _sticks(xs, [h / top for h in hs])
        pg_.plot.addItem(pg.PlotDataItem(x, y, connect="pairs", pen=pg.mkPen(_COLORS[0], width=1.5)))
        pg_.vb.autoRange()

    def _show_1h(self, m) -> None:
        sigs = spectra.predict_1h(m, self.mhz)
        self.signals["1H"] = sigs
        self._draw_nmr("1H", sigs)
        self._fill_nmr("1H")

    def _show_13c(self, m) -> None:
        sigs = spectra.predict_13c(m)
        self.signals["13C"] = sigs
        self._draw_nmr("13C", sigs)
        self._fill_nmr("13C")

    def _fill_nmr(self, key: str) -> None:
        cmp = {c["index"]: c for c in self.compared[key]}
        rows = []
        for i, s in enumerate(self.signals[key]):
            c = cmp.get(i, {})
            tail = [self._fmt(c.get("peak")), self._fmt(c.get("diff"), 2, True)]
            if key == "1H":
                rows.append([self._fmt(s.delta), str(s.n), s.mult, s.label] + tail)
            else:
                rows.append([self._fmt(s.delta, 1), str(s.n), s.label, tr(s.source)] + tail)
        self.pages[key].fill(rows)

    def _show_ms(self, m) -> None:
        pat = spectra.ms_pattern(m)
        page, rows = self.pages["MS"], []
        for k, (ion, peaks) in enumerate(pat.items()):
            x, y = _sticks([p[0] for p in peaks], [p[1] for p in peaks])
            page.plot.addItem(pg.PlotDataItem(x, y, connect="pairs", pen=pg.mkPen(_COLORS[k % 3], width=2)))
            rows += [[ion, f"{mz:.4f}".replace(".", ","), f"{100 * rel:.1f} %".replace(".", ",")] for mz, rel in peaks]
        page.fill(rows)
        page.vb.autoRange()

    def _show_ir(self, m) -> None:
        bands = spectra.ir_bands(m)
        page = self.pages["IR"]
        for b in bands:
            page.plot.addItem(pg.LinearRegionItem((b["lo"], b["hi"]), movable=False, brush=(209, 73, 91, 70)))
        page.fill([[b["group"], b["detail"], f"{b['lo']}–{b['hi']}"] for b in bands])
        if bands:
            page.vb.setXRange(max(max(b["hi"] for b in bands) + 200, 1800), min(min(b["lo"] for b in bands) - 200, 1000), padding=0)

    # --- Messung ----------------------------------------------------------------------------------------------------

    def overlay(self, ppm: np.ndarray, y: np.ndarray, nucleus: str) -> None:
        """Gemessenes Spektrum (normiert auf Höhe 1) über die Vorhersage legen; Spalten „Messpeak“ und „Abweichung“ füllen.
        ``nucleus``: ``"1H"`` oder ``"13C"``, andere Kerne werden ignoriert."""
        if nucleus not in self.signals:
            return
        ppm, y = np.asarray(ppm, float), np.asarray(y, float)
        top = float(np.nanmax(np.abs(y))) if y.size else 0.0
        if not top:
            return
        page = self.pages[nucleus]
        for it in [i for i in page.plot.listDataItems() if i.name() == "messung"]:
            page.plot.removeItem(it)
        page.plot.addItem(pg.PlotDataItem(ppm, y / top, pen=pg.mkPen(_MEASURED, width=1), name="messung",
                                          autoDownsample=True, downsampleMethod="peak"))
        peaks = spectra.pick_peaks(ppm, y, **_PEAK[nucleus])
        self.compared[nucleus] = spectra.compare(self.signals[nucleus], peaks, NMR_TOL[nucleus])
        self._fill_nmr(nucleus)
        page.vb.autoRange()
