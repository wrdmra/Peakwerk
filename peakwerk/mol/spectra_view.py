"""Vorhergesagte Spektren zu einem Molekül (¹H, ¹³C, MS, IR) mit Tabelle und Überlagerung einer Messung.
Rechnung in ``spectra.py``; hier nur Plot und Tabellen. Keine Netzaufrufe, RDKit und scipy werden nicht importiert."""
from __future__ import annotations

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtSvgWidgets, QtWidgets

from .. import ui
from ..i18n import tr
from ..plot import make_plot
from ..nmr.simulate import BREIT
from . import core, spectra
from .check import NMR_TOL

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

    def __init__(self, xlabel: str, columns: list[str], invert: bool = True, annotate: bool = False) -> None:
        super().__init__()
        self.plot, self.vb = make_plot(xlabel)
        self.vb.invertX(invert)
        self.plot.setMinimumHeight(180)
        self.table = QtWidgets.QTableWidget(0, len(columns))
        self.table.setMinimumHeight(115)
        self.table.setHorizontalHeaderLabels([tr(c) for c in columns])
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.verticalHeader().setVisible(False)
        self.table.horizontalHeader().setStretchLastSection(True)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        self.structure = None
        self.annotation_svg = ""
        if annotate:
            title = QtWidgets.QLabel(tr("Vorhergesagte Verschiebungen am Molekül (ppm)"))
            self.structure = QtSvgWidgets.QSvgWidget()
            self.structure.setFixedHeight(200)
            self.structure.setSizePolicy(QtWidgets.QSizePolicy.Policy.Expanding,
                                         QtWidgets.QSizePolicy.Policy.Fixed)
            lay.addWidget(title)
            lay.addWidget(self.structure)
        splitter = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        splitter.setChildrenCollapsible(False)
        splitter.addWidget(self.plot)
        splitter.addWidget(self.table)
        splitter.setStretchFactor(0, 3)
        splitter.setStretchFactor(1, 2)
        splitter.setSizes([300, 150])
        lay.addWidget(splitter, 1)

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

    def set_annotation(self, svg: str) -> None:
        self.annotation_svg = svg
        if self.structure is not None:
            self.structure.load(QtCore.QByteArray(svg.encode("utf-8")) if svg else QtCore.QByteArray())
            self.structure.renderer().setAspectRatioMode(QtCore.Qt.AspectRatioMode.KeepAspectRatio)
            # große Moleküle bekommen mehr Höhe, damit die Zahlen lesbar bleiben
            self.structure.setFixedHeight(max(200, min(280, self.structure.sizeHint().height())))


class SpectraPanel(QtWidgets.QWidget):
    """Reiter ¹H / ¹³C / MS / IR zu einem ``core.Molecule``; ``overlay`` legt ein gemessenes NMR-Spektrum darüber."""

    def __init__(self, parent: QtWidgets.QWidget | None = None) -> None:
        super().__init__(parent)
        self.mhz = 400.0
        self.molecule = None
        self.signals: dict[str, list[spectra.Signal]] = {"1H": [], "13C": []}
        self.compared: dict[str, list[dict]] = {"1H": [], "13C": []}
        self.hint = ui.Hint()  # ohne Text unsichtbar, sonst bliebe eine Lücke
        self.freq = QtWidgets.QLabel()
        self.freq.setObjectName("muted")
        self.pages = {
            "1H": _Page(tr("δ (ppm)"), ["δ (ppm)", "H", "Multiplizität", "Umgebung", "Streuung (ppm)", "Quelle", "Messpeak (ppm)", "Abweichung"],
                        annotate=True),
            "13C": _Page(tr("δ (ppm)"), ["δ (ppm)", "C", "Umgebung", "Quelle", "Messpeak (ppm)", "Abweichung"],
                         annotate=True),
            "MS": _Page(tr("m/z"), ["Ion", "m/z", "rel. Intensität"], invert=False),
            "IR": _Page(tr("Wellenzahl (cm⁻¹)"), ["Gruppe", "Art", "Bereich (cm⁻¹)", "Breite", "Intensität", "Bandenbild"]),
        }
        self._ir_note = QtWidgets.QLabel(tr("Schematisches IR-Spektrum der erwarteten Gruppenbanden. Lage, Breite und Intensität sind Näherungen."))
        self._ir_note.setWordWrap(True)
        self.pages["IR"].layout().insertWidget(0, self._ir_note)
        self._ir_curves: list[tuple[pg.PlotDataItem, np.ndarray]] = []
        self.ir_trans = QtWidgets.QCheckBox(tr("Als Transmission anzeigen"))
        self.ir_trans.setToolTip(tr("Normierte Transmission wie im IR-Modul"))
        self.ir_trans.toggled.connect(self._set_ir_transmission)
        self.pages["IR"].layout().insertWidget(1, self.ir_trans)
        self.pages["IR"].plot.setLabel("left", tr("Relative Absorption"))
        self.pages["IR"].plot.showAxis("left")
        self._ir_legend = self.pages["IR"].plot.addLegend(offset=(10, 10))
        self._ir_legend.hide()
        self.linewidth = {}
        for key, width in (("1H", 1.2), ("13C", 2.0)):
            page = self.pages[key]
            page.plot.setLabel("left", tr("rel. Intensität"))
            page.plot.showAxis("left")
            page.plot.getAxis("left").enableAutoSIPrefix(False)
            page.vb.fit_y = lambda p=page: self._fit_nmr_y(p)
            controls = QtWidgets.QWidget()
            row = QtWidgets.QHBoxLayout(controls)
            row.setContentsMargins(0, 0, 0, 0)
            row.addWidget(QtWidgets.QLabel(tr("Linienbreite (Hz)")))
            spin = QtWidgets.QDoubleSpinBox()
            spin.setRange(0.5, 20.0)
            spin.setSingleStep(0.5)
            spin.setDecimals(1)
            spin.setValue(width)
            spin.setToolTip(tr("Halbwertsbreite der simulierten NMR-Linien"))
            self.linewidth[key] = spin
            spin.valueChanged.connect(lambda _, k=key: self._draw_nmr(k, self.signals[k], reset_zoom=False))
            row.addWidget(spin)
            if key == "1H":
                row.addWidget(self.freq)
            row.addStretch()
            controls.setToolTip(tr("Linienbreite der Darstellung, keine gemessene Linienbreite"))
            page.layout().insertWidget(2, controls)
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
        self.freq.setText(tr("berechnet für {0} MHz").replace("{0}", f"{self.mhz:.0f}"))
        self._ir_curves.clear()
        self._ir_legend.clear()
        self._ir_legend.hide()
        self._ir_note.setText(tr("Schematisches IR-Spektrum der erwarteten Gruppenbanden. Lage, Breite und Intensität sind Näherungen."))
        for p in self.pages.values():
            p.clear_plot()
            p.fill([])
            p.plot.hint = tr("Kein Molekül") if m is None else ""
            if p.structure is not None:
                p.set_annotation("")
        self.signals = {"1H": [], "13C": []}
        self.compared = {"1H": [], "13C": []}
        if m is None:
            self.pages["1H"].set_annotation("")
            self.pages["13C"].set_annotation("")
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

    @staticmethod
    def _fit_nmr_y(page: _Page) -> None:
        lo, hi = sorted(page.vb.viewRange()[0])
        limits = []
        for item in page.plot.listDataItems():
            x, y = item.xData, item.yData
            if x is None or y is None:
                continue
            visible = y[(x >= lo) & (x <= hi)]
            visible = visible[np.isfinite(visible)]
            if visible.size:
                limits.append((float(visible.min()), float(visible.max())))
        if limits:
            bottom = min(0.0, min(a for a, _ in limits))
            top = max(b for _, b in limits)
            span = max(top - bottom, 1e-6)
            page.vb.setYRange(bottom - 0.045 * span, top + 0.08 * span, padding=0)

    def _draw_nmr(self, key: str, sigs: list[spectra.Signal], reset_zoom: bool = True) -> None:
        page = self.pages[key]
        old_range = page.vb.viewRange()[0]
        for item in list(page.plot.listDataItems()):
            if item.name() == "vorhersage":
                page.plot.removeItem(item)
        frequency = self.mhz if key == "1H" else self.mhz * 0.25145
        x, y = spectra.nmr_curve(sigs, frequency, self.linewidth[key].value())
        if x.size:
            curve = pg.PlotDataItem(x, y, name="vorhersage", pen=pg.mkPen(_COLORS[0], width=1.6),
                                    autoDownsample=True, downsampleMethod="peak")
            page.plot.addItem(curve)
            curve.setClipToView(True)
        if reset_zoom:
            page.vb.autoRange()
        else:
            page.vb.setXRange(*old_range, padding=0)
            self._fit_nmr_y(page)

    def _show_1h(self, m) -> None:
        sigs = spectra.predict_1h(m, self.mhz)
        self.signals["1H"] = sigs
        self.pages["1H"].set_annotation(self._annotated_structure(m, sigs, 2))
        self._draw_nmr("1H", sigs)
        self._fill_nmr("1H")

    def _show_13c(self, m) -> None:
        sigs = spectra.predict_13c(m)
        self.signals["13C"] = sigs
        self.pages["13C"].set_annotation(self._annotated_structure(m, sigs, 1))
        self._draw_nmr("13C", sigs)
        self._fill_nmr("13C")

    @staticmethod
    def _annotated_structure(m, sigs: list[spectra.Signal], decimals: int) -> str:
        """2D-Struktur mit der berechneten Verschiebung an jedem zugeordneten Schweratom."""
        from .depict import labelled

        mol = core.mol(m)
        if mol is None:
            return ""
        values: dict[int, list[str]] = {}
        for signal in sigs:
            shift = f"{signal.delta:.{decimals}f}".replace(".", ",")
            if signal.source == BREIT:  # OH/NH: kein genauer Wert
                shift = "≈" + f"{signal.delta:.1f}".replace(".", ",")
            for atom in signal.atoms:
                if 0 <= atom < mol.GetNumAtoms():
                    if shift not in values.setdefault(atom, []):
                        values[atom].append(shift)
        svg = labelled(mol, {atom: " / ".join(shifts) for atom, shifts in values.items()})
        # RDKit deklariert ISO-8859-1, geladen wird UTF-8 („≈“)
        return svg.replace("encoding='iso-8859-1'", "encoding='utf-8'")

    def _fill_nmr(self, key: str) -> None:
        cmp = {c["index"]: c for c in self.compared[key]}
        rows = []
        for i, s in enumerate(self.signals[key]):
            c = cmp.get(i, {})
            tail = [self._fmt(c.get("peak")), self._fmt(c.get("diff"), 2, True)]
            if key == "1H":
                delta = "≈ " + self._fmt(s.delta, 1) if s.source == BREIT else self._fmt(s.delta)
                sd = "–" if s.sd is None else "±" + self._fmt(s.sd)
                rows.append([delta, str(s.n), s.mult, s.label, sd, tr(s.source)] + tail)
            else:
                rows.append([self._fmt(s.delta, 1), str(s.n), s.label, tr(s.source)] + tail)
        self.pages[key].fill(rows)

    def _show_ms(self, m) -> None:
        pat = spectra.ms_pattern(m)
        page, rows = self.pages["MS"], []
        for k, (ion, peaks) in enumerate(pat.items()):
            x, y = _sticks([p[0] for p in peaks], [p[1] for p in peaks])
            page.plot.addItem(pg.PlotDataItem(x, y, connect="pairs", pen=pg.mkPen(_COLORS[k % 3], width=2)))
            if peaks:  # welches Ion welche Farbe hat
                label = pg.TextItem(ion, color=_COLORS[k % 3], anchor=(0, 0) if k % 2 else (1, 0))
                label.setPos(*max(peaks, key=lambda p: p[1]))
                page.plot.addItem(label, ignoreBounds=True)
            rows += [[ion, f"{mz:.4f}".replace(".", ","), f"{100 * rel:.1f} %".replace(".", ",")] for mz, rel in peaks]
        page.fill(rows)
        page.vb.autoRange()

    def _show_ir(self, m) -> None:
        bands = spectra.ir_bands(m)
        page = self.pages["IR"]
        for b in bands:
            region = pg.LinearRegionItem((b["lo"], b["hi"]), movable=False, brush=(209, 73, 91, 22),
                                         pen=pg.mkPen((209, 73, 91, 55)))
            region.setToolTip(f"{b['group']} · {tr(b['detail'])}\n{tr(b['width'])}, {tr(b['intensity'])}\n{tr(b['shape'])}")
            region.setZValue(-10)
            page.plot.addItem(region, ignoreBounds=True)
        page.fill([[tr(b["group"]), tr(b["detail"]), f"{b['lo']}–{b['hi']}", tr(b["width"]), tr(b["intensity"]),
                    tr(b["shape"])] for b in bands])
        page.plot.hint = "" if bands else tr("Keine typischen Gruppenbanden erkannt")
        page.plot.viewport().update()
        if bands:
            x, total, components = spectra.ir_curve(bands)
            for b, y in zip(bands, components):
                component = pg.PlotDataItem(x, y, pen=pg.mkPen((110, 125, 145, 145), width=1.0,
                                                               style=QtCore.Qt.PenStyle.DashLine))
                component.setToolTip(f"{b['group']} · {tr(b['detail'])}")
                page.plot.addItem(component)
                self._ir_curves.append((component, y))
            curve = pg.PlotDataItem(x, total, name="vorhersage", pen=pg.mkPen(_COLORS[0], width=1.8),
                                    fillLevel=0, brush=(209, 73, 91, 30))
            page.plot.addItem(curve)
            self._ir_curves.append((curve, total))
            page.vb.setXRange(400, 4000, padding=0)
            self._set_ir_transmission()

    def _set_ir_transmission(self) -> None:
        """Wie im IR-Modul: normierte Absorption 0–1 ↔ relative Transmission 100·(1−A)."""
        page = self.pages["IR"]
        transmission = self.ir_trans.isChecked()
        baseline = 100.0 if transmission else 0.0
        page.plot.setLabel("left", tr("Transmission (normiert, %)" if transmission else "Relative Absorption"))
        page.vb.y_base = baseline
        if not self._ir_curves:
            return
        lo, hi = sorted(page.vb.viewRange()[0])
        for curve, absorbance in self._ir_curves:
            y = 100.0 * (1.0 - absorbance) if transmission else absorbance
            curve.setData(curve.xData, y)
            if curve.name() == "vorhersage":
                curve.setFillLevel(baseline)
        page.vb.setXRange(lo, hi, padding=0)
        minimum = min(0.0, *(float(y.min()) for _, y in self._ir_curves))
        page.vb.setYRange(*((-8.0, 102.0 - 100.0 * minimum) if transmission else (minimum - 0.02, 1.08)), padding=0)

    # --- Messung ----------------------------------------------------------------------------------------------------

    def overlay_ir(self, wavenumber: np.ndarray, absorbance: np.ndarray) -> bool:
        """Aktuelle IR-Messung als zweite, relativ normierte Kurve einblenden."""
        x, y = np.asarray(wavenumber, float), np.asarray(absorbance, float)
        if self.molecule is None or x.ndim != 1 or y.shape != x.shape:
            return False
        finite = np.isfinite(x) & np.isfinite(y)
        x, y = x[finite], y[finite]
        if x.size < 2 or y.max() <= 0 or x.min() == x.max():
            return False
        order = np.argsort(x)
        x, y = x[order], y[order] / y.max()
        page = self.pages["IR"]
        for curve, _ in self._ir_curves:
            if curve.name() == "messung":
                page.plot.removeItem(curve)
        self._ir_curves = [(curve, data) for curve, data in self._ir_curves if curve.name() != "messung"]
        measurement = pg.PlotDataItem(x, y, name="messung", pen=pg.mkPen(_COLORS[1], width=1.5))
        measurement.setZValue(5)
        page.plot.addItem(measurement)
        self._ir_curves.append((measurement, y))
        self._ir_legend.clear()
        for curve, _ in self._ir_curves:
            if curve.name() == "vorhersage":
                self._ir_legend.addItem(curve, tr("Vorhersage"))
        self._ir_legend.addItem(measurement, tr("Messung"))
        self._ir_legend.show()
        self._ir_note.setText(tr("Schematisches IR-Spektrum der erwarteten Gruppenbanden. Lage, Breite und Intensität sind Näherungen.")
                              + " " + tr("Messung und Vorhersage sind separat normiert."))
        page.plot.hint = ""
        page.vb.setXRange(min(400, x[0]), max(4000, x[-1]), padding=0)
        self._set_ir_transmission()
        return True

    def overlay(self, ppm: np.ndarray, y: np.ndarray, nucleus: str, mhz: float | None = None) -> None:
        """Gemessenes Spektrum (normiert auf Höhe 1) über die Vorhersage legen; Spalten „Messpeak“ und „Abweichung“ füllen.
        ``nucleus``: ``"1H"`` oder ``"13C"``, andere Kerne werden ignoriert. ``mhz``: Messfrequenz dieses Kerns; die
        ¹H-Vorhersage wird darauf umgerechnet, weil Multipletts in ppm mit dem Feld schmaler werden."""
        if nucleus not in self.signals:
            return
        ppm, y = np.asarray(ppm, float), np.asarray(y, float)
        ok = np.isfinite(ppm) & np.isfinite(y)
        ppm, y = ppm[ok], y[ok]
        top = float(np.abs(y).max()) if y.size else 0.0
        if not top:
            return
        proton = mhz / (1.0 if nucleus == "1H" else 0.25145) if mhz else self.mhz
        if abs(proton - self.mhz) > 1 and self.molecule is not None:
            self.mhz = proton
            self.set_molecule(self.molecule)
        page = self.pages[nucleus]
        for it in [i for i in page.plot.listDataItems() if i.name() == "messung"]:
            page.plot.removeItem(it)
        page.plot.addItem(pg.PlotDataItem(ppm, y / top, pen=pg.mkPen(_MEASURED, width=1), name="messung",
                                          autoDownsample=True, downsampleMethod="peak"))
        peaks = spectra.pick_peaks(ppm, y, **_PEAK[nucleus])
        self.compared[nucleus] = spectra.compare(self.signals[nucleus], peaks, NMR_TOL[nucleus])
        self._fill_nmr(nucleus)
        page.vb.autoRange()
