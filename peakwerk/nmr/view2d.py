"""2D-Ansicht: Konturdarstellung wie in TopSpin mit Projektionen, Cursor und Kreuzpeaks."""

from __future__ import annotations

from ..i18n import tr, KeyComboBox, translated_items

from dataclasses import dataclass, field

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from .. import ui
from ..undo import UndoStack
import copy
from ..plot import SpectrumViewBox
from . import core2d

N_LEVELS, FACTOR = 14, 1.4  # Konturniveaus: Schwelle · 1.4^k


def _ramp(c0: tuple[int, int, int], c1: tuple[int, int, int]) -> np.ndarray:
    t = np.linspace(0, 1, N_LEVELS)[:, None]
    return (np.array(c0) * (1 - t) + np.array(c1) * t).astype(np.uint8)


POS_COLORS = _ramp((140, 170, 255), (10, 30, 140))  # positiv: blau, hell → dunkel
NEG_COLORS = _ramp((255, 160, 150), (150, 20, 10))  # negativ (z. B. CH2 im editierten HSQC): rot


@dataclass(eq=False)  # Vergleich nach Identität, siehe view.Dataset
class Dataset2D:
    spec: core2d.Spectrum2D
    level: float = 0.0  # Absolutwert der untersten Konturlinie
    peaks: list[core2d.CrossPeak] = field(default_factory=list)
    regions: list[list[float]] = field(default_factory=list)  # [f2a, f2b, f1a, f1b, Integral]

    def __post_init__(self) -> None:
        if not self.level:
            self.level = max(8 * self.spec.noise(), 0.01 * float(np.abs(self.spec.data).max()))

    @property
    def name(self) -> str:
        s = self.spec
        return f"{s.path.parent.name} / {s.path.name}  –  {s.kind}  {s.pulprog}"


def contour_image(data: np.ndarray, level: float, negative: bool = True) -> np.ndarray:
    """RGBA-Bild: Bänder zwischen geometrisch gestaffelten Niveaus (gefüllte Konturen)."""
    rgba = np.zeros(data.shape + (4,), np.uint8)
    for sign, colors in ((1, POS_COLORS), (-1, NEG_COLORS)):
        if sign < 0 and not negative:
            break
        v = sign * data
        mask = v >= level
        k = np.minimum((np.log(v[mask] / level) / np.log(FACTOR)).astype(int), N_LEVELS - 1)
        rgba[mask, :3] = colors[k]
        rgba[mask, 3] = 255
    return rgba


class Nmr2DPanel:
    """Liefert ``center`` (Plot mit Projektionen) und ``side`` (Werkzeuge) für die NMR-Ansicht."""

    def __init__(self) -> None:
        self.ds: Dataset2D | None = None
        self.undo_stack = UndoStack()
        self.proj: tuple[tuple[np.ndarray, np.ndarray] | None, tuple[np.ndarray, np.ndarray] | None] = (None, None)

        g = pg.GraphicsLayoutWidget()
        self.center = g
        self.top = g.addPlot(row=0, col=1)
        self.left = g.addPlot(row=1, col=0)
        self.vb = SpectrumViewBox()
        self.vb.invertY(True)  # F1 wie in TopSpin: ppm nach unten steigend
        self.vb.zoom_axis = None
        self.vb.on_wheel = self._wheel
        self.main = g.addPlot(row=1, col=1, viewBox=self.vb)
        self.main.showAxis("right")
        self.main.hideAxis("left")
        lay = g.ci.layout
        lay.setColumnStretchFactor(0, 1)
        lay.setColumnStretchFactor(1, 6)
        lay.setRowStretchFactor(0, 1)
        lay.setRowStretchFactor(1, 5)
        for p in (self.top, self.left):
            p.hideAxis("left")
            p.hideAxis("bottom")
            p.setMouseEnabled(False, False)
        # gleiche Achsenmaße wie im Hauptplot, sonst sind die verlinkten Projektionen gegeneinander verschoben
        for p in (self.top, self.main):
            p.showAxis("right")
            p.getAxis("right").setWidth(55)
        self.top.getAxis("right").setStyle(showValues=False)
        for p in (self.left, self.main):
            p.showAxis("top")
            p.showAxis("bottom")
            p.getAxis("top").setHeight(12)
            p.getAxis("bottom").setHeight(35)
            p.getAxis("top").setStyle(showValues=False)
        self.left.getAxis("bottom").setStyle(showValues=False)
        for ax in ("top", "bottom"):
            self.left.getAxis(ax).setPen(pg.mkPen(None))
        self.top.getAxis("right").setPen(pg.mkPen(None))
        self.top.setXLink(self.main)
        self.left.setYLink(self.main)
        self.top.getViewBox().invertX(True)
        self.left.getViewBox().invertX(True)  # Intensität nach links
        self.left.getViewBox().invertY(True)
        self.image = pg.ImageItem(axisOrder="row-major")
        self.main.addItem(self.image)
        self.top_curve = self.top.plot(pen=pg.mkPen("#1f4e9c"))
        self.left_curve = self.left.plot(pen=pg.mkPen("#1f4e9c"))
        self.peak_marks = pg.ScatterPlotItem(symbol="x", size=9, pen=pg.mkPen("#c0392b", width=1.5), brush=None)
        self.main.addItem(self.peak_marks)
        self.vline = pg.InfiniteLine(angle=90, pen=pg.mkPen((0, 0, 0, 90)))
        self.hline = pg.InfiniteLine(angle=0, pen=pg.mkPen((0, 0, 0, 90)))
        for ln in (self.vline, self.hline):
            self.main.addItem(ln, ignoreBounds=True)
        self.main.scene().sigMouseMoved.connect(self._moved)

        side = QtWidgets.QWidget()
        side.setFixedWidth(310)  # wie der 1D-Inspektor, sonst verbreitert der Stapel die rechte Spalte
        self.side = side
        v = QtWidgets.QVBoxLayout(side)
        self.info = QtWidgets.QLabel()
        self.info.setWordWrap(True)
        v.addWidget(self.info)
        self.cursor = QtWidgets.QLabel("Cursor: –")
        v.addWidget(self.cursor)
        f = QtWidgets.QFormLayout()
        self.level = QtWidgets.QDoubleSpinBox(decimals=1, minimum=0.1, maximum=1e6, singleStep=1, suffix=" × Rauschen")
        self.level.setToolTip(tr("Unterste Konturlinie. Mausrad im Spektrum: Schwelle ändern, Strg+Mausrad: Zoom"))
        self.level.valueChanged.connect(self._level_changed)
        f.addRow("Konturschwelle", self.level)
        self.neg = QtWidgets.QCheckBox("Negative Signale zeigen (rot)")
        self.neg.setChecked(True)
        self.neg.toggled.connect(self.redraw)
        f.addRow(self.neg)
        self.proj_mode = KeyComboBox()
        self.proj_mode.addItems(core2d.PROJECTIONS)
        self.proj_mode.setToolTip(tr("Was oben und links gezeigt wird; ohne 1D-Spektrum der Probe: Betrag-Maximum"))
        self.proj_mode.currentIndexChanged.connect(lambda _: self.ds and self._projections())
        f.addRow("Projektionen", self.proj_mode)
        self.predicted = QtWidgets.QCheckBox(tr("Erwartete Kreuzpeaks (Struktur)"))
        self.predicted.setToolTip(tr("HSQC, HMBC (2J/3J) und COSY aus dem Molekül im Molekül-Reiter. Rechteck: Streuung der "
                                     "vorhergesagten Verschiebungen."))
        self.predicted.toggled.connect(self.redraw)
        f.addRow(self.predicted)
        self.predicted_note = ui.muted("")
        self.predicted_note.setWordWrap(True)
        self._pred_items: list = []
        v.addLayout(f)
        v.addWidget(self.predicted_note)  # im Formularlayout würde die umbrochene Zeile abgeschnitten
        reser = QtWidgets.QPushButton("Aus SER neu verarbeiten (Betrag)")
        reser.clicked.connect(self._reprocess)
        v.addWidget(reser)
        self.sym = QtWidgets.QPushButton("Symmetrisieren (sym)")
        self.sym.setToolTip(tr("Wie TopSpin sym: entfernt t1-Rauschen und einseitige Artefakte (nur homonuklear)"))
        self.sym.clicked.connect(self._symmetrize)
        v.addWidget(self.sym)
        pick = QtWidgets.QPushButton("Kreuzpeaks im sichtbaren Bereich picken")
        pick.clicked.connect(self._pick)
        v.addWidget(pick)
        self.table = QtWidgets.QTableWidget(0, 4)
        self.table.verticalHeader().hide()
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.cellDoubleClicked.connect(self._goto)
        v.addWidget(self.table)
        row = QtWidgets.QHBoxLayout()
        copy = QtWidgets.QPushButton("Liste kopieren")
        copy.clicked.connect(self._copy)
        clear = QtWidgets.QPushButton("Löschen")
        clear.clicked.connect(lambda: self._set_peaks([]))
        row.addWidget(copy)
        row.addWidget(clear)
        v.addLayout(row)
        self.noesy = QtWidgets.QPushButton(tr("NOESY/ROESY auswerten …"))
        self.noesy.setToolTip(tr("Kreuzpeak-Volumina, Abstände über ein Referenzpaar, Vergleich mit der Kristallstruktur"))
        self.noesy.clicked.connect(self._noesy)
        v.addWidget(self.noesy)
        self.noe_marks = pg.ScatterPlotItem(symbol="s", size=20, pen=pg.mkPen("#d68910", width=2.5), brush=None)
        self.main.addItem(self.noe_marks, ignoreBounds=True)
        self.assignment = lambda ds: ("", [])  # wird von der NMR-Ansicht gesetzt: (SMILES, 1H-Zuordnungszeilen)
        rrow = QtWidgets.QHBoxLayout()
        integ = QtWidgets.QPushButton("Sichtbaren Bereich integrieren")
        integ.setToolTip(tr("Rechteck aufziehen (Zoom), dann integrieren: Summe aller Punkte, wie TopSpin int2d"))
        integ.clicked.connect(self._integrate_view)
        rclear = QtWidgets.QPushButton("Bereiche löschen")
        rclear.clicked.connect(lambda: self._set_edit("regions", []))
        rrow.addWidget(integ)
        rrow.addWidget(rclear)
        v.addLayout(rrow)
        self.reg_table = QtWidgets.QTableWidget(0, 3)
        self.reg_table.verticalHeader().hide()
        self.reg_table.horizontalHeader().setStretchLastSection(True)
        self.reg_table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.reg_table.setHorizontalHeaderLabels(translated_items(["F2 (ppm)", "F1 (ppm)", "Integral (rel. zu 1)"]))
        self.reg_table.setMaximumHeight(120)
        v.addWidget(self.reg_table)
        self._reg_items: list = []
        hint = QtWidgets.QLabel("Fenster aufziehen: Zoom · Doppelklick: ganzes Spektrum · Mausrad: Konturschwelle · "
                                "Strg+Mausrad: Zoom · Doppelklick in der Tabelle: zum Peak")
        hint.setWordWrap(True)
        hint.setStyleSheet("color:#888")
        v.addWidget(hint)
        self.reprocessed = lambda ds: None  # wird von der NMR-Ansicht gesetzt

    # ------------------------------------------------------------ Anzeigen

    def show(self, ds: Dataset2D, top: tuple | None, left: tuple | None) -> None:
        self.ds = ds
        self.proj = (top, left)
        s = ds.spec
        self.sym.setEnabled(s.nuc1 == s.nuc2 and not s.sym)
        self.noesy.setEnabled(s.nuc1 == s.nuc2 == "1H")
        self.highlight([])
        self.info.setText(tr(f"<b>{ui.breakable(s.path.parent.name + " / " + s.path.name)}</b> – {s.kind}<br>"
                          f"F2 {s.nuc2}, F1 {s.nuc1}, {s.mhz2:.0f} MHz, {s.solvent or '?'}, {s.pulprog}<br>"
                          f"{tr('Quelle')}: {tr('aus SER (Betrag)') if s.from_ser else 'pdata/1 (TopSpin)'}"
                          f"{'' if top is None else '<br>' + tr('Projektionen: 1D-Spektren der Probe')}"))
        self.neg.setEnabled(s.signed)
        self.level.blockSignals(True)
        self.level.setValue(ds.level / s.noise())
        self.level.blockSignals(False)
        self.table.setHorizontalHeaderLabels(translated_items([f"δ F2 ({s.nuc2})", f"δ F1 ({s.nuc1})", "Vorzeichen", "Volumen (rel.)"]))
        self.redraw()  # erst das Bild setzen: setRect rechnet mit dessen Pixelzahl
        f2a, f1a = np.sort(s.f2[[0, -1]]), np.sort(s.f1[[0, -1]])
        self.image.setRect(QtCore.QRectF(f2a[0], f1a[0], f2a[1] - f2a[0], f1a[1] - f1a[0]))
        self.vb.autoRange(padding=0)
        self._projections()

    def redraw(self) -> None:
        ds = self.ds
        if not ds:
            return
        s = ds.spec
        img = contour_image(s.data, ds.level, s.signed and self.neg.isChecked())
        self.image.setImage(img[::-1, ::-1], autoLevels=False)  # aufsteigende ppm für setRect
        self.peak_marks.setData([p.f2 for p in ds.peaks], [p.f1 for p in ds.peaks])
        for it in self._reg_items:
            self.main.removeItem(it)
        self._reg_items = []
        self._draw_predicted()
        ref = ds.regions[0][4] if ds.regions and ds.regions[0][4] else 1.0
        self.reg_table.setRowCount(len(ds.regions))
        for r, (a, b, c, d, val) in enumerate(ds.regions):
            box = QtWidgets.QGraphicsRectItem(min(a, b), min(c, d), abs(b - a), abs(d - c))
            box.setPen(pg.mkPen("#1e8449", width=1.5, cosmetic=True))
            self.main.addItem(box, ignoreBounds=True)
            self._reg_items.append(box)
            for k, txt in enumerate((f"{max(a, b):.2f} – {min(a, b):.2f}", f"{max(c, d):.2f} – {min(c, d):.2f}",
                                     f"{val / ref:.3f}")):
                self.reg_table.setItem(r, k, QtWidgets.QTableWidgetItem(txt))
        self.table.setRowCount(len(ds.peaks))
        vmax = max((abs(p.volume) for p in ds.peaks), default=0.0) or 1.0
        for r, p in enumerate(ds.peaks):
            for c, val in enumerate((f"{p.f2:.3f}", f"{p.f1:.2f}" if s.nuc1 != "1H" else f"{p.f1:.3f}",
                                     "+" if p.height > 0 else "−", f"{p.volume / vmax:.3f}")):
                self.table.setItem(r, c, QtWidgets.QTableWidgetItem(val))

    def _draw_predicted(self) -> None:
        for it in self._pred_items:
            self.main.removeItem(it)
        self._pred_items = []
        note, s = "", self.ds.spec
        if self.predicted.isChecked():
            m = getattr(self.side.window(), "probe_molecule", lambda: (None, None))()[0]
            if m is None:
                note = tr("Kein Molekül im Molekül-Reiter.")
            elif s.kind not in ("HSQC", "HMBC", "COSY") or (s.nuc2, s.nuc1) != ("1H", "1H" if s.kind == "COSY" else "13C"):
                note = tr("Nur für ¹H-HSQC, -HMBC und -COSY.")
            else:
                from ..mol import twod

                try:
                    peaks = [p for p in twod.cross_peaks(m) if p["type"] == s.kind]
                except ValueError as e:
                    peaks, note = [], str(e)
                for p in peaks:
                    box = QtWidgets.QGraphicsRectItem(p["f2"] - p["sd2"], p["f1"] - p["sd1"], 2 * p["sd2"], 2 * p["sd1"])
                    box.setPen(pg.mkPen((230, 126, 34, 200), width=1.2, cosmetic=True, style=QtCore.Qt.PenStyle.DashLine))
                    box.setToolTip(p["text"])
                    self.main.addItem(box, ignoreBounds=True)
                    self._pred_items.append(box)
                note = note or tr("{n} erwartete Kreuzpeaks (orange)").format(n=len(peaks))
        self.predicted_note.setText(note)
        self.predicted_note.setVisible(bool(note))

    def _projections(self) -> None:
        s = self.ds.spec
        mode = self.proj_mode.currentIndex()
        top, left = self.proj if mode == 0 else (None, None)
        if top is None:  # ohne 1D der Probe: berechnete Projektion (Vorgabe Betrag-Maximum)
            top = (s.f2, core2d.projection(s, 0, mode or 1))
        if left is None:
            left = (s.f1, core2d.projection(s, 1, mode or 1))
        self.top_curve.setData(*top)
        self.left_curve.setData(left[1], left[0])
        for y, set_range in ((top[1], self.top.getViewBox().setYRange), (left[1], self.left.getViewBox().setXRange)):
            lo, hi = min(0.0, float(np.min(y))), max(float(np.max(y)), 1e-12)  # Summe kann negativ sein
            set_range(lo * 1.05, hi * 1.05)

    # ------------------------------------------------------------ Aktionen

    def _wheel(self, delta: int) -> None:
        if self.ds:
            self.level.setValue(self.level.value() * (1 / 1.25 if delta > 0 else 1.25))

    def _level_changed(self, val: float) -> None:
        if self.ds:
            self.ds.level = val * self.ds.spec.noise()
            self.redraw()

    def _moved(self, pos) -> None:
        if not self.ds or not self.main.sceneBoundingRect().contains(pos):
            return
        p = self.vb.mapSceneToView(pos)
        self.vline.setPos(p.x())
        self.hline.setPos(p.y())
        self.cursor.setText(tr(f"Cursor: F2 {p.x():.3f} ppm · F1 {p.y():.{2 if self.ds.spec.nuc1 != '1H' else 3}f} ppm"))

    def _pick(self) -> None:
        if not self.ds:
            return
        (x0, x1), (y0, y1) = self.vb.viewRange()
        pk = core2d.pick_peaks(self.ds.spec, self.ds.level)
        core2d.volumes(self.ds.spec, pk, self.ds.level)
        self._set_peaks([p for p in pk if min(x0, x1) <= p.f2 <= max(x0, x1) and min(y0, y1) <= p.f1 <= max(y0, y1)])

    def _integrate_view(self) -> None:
        if not self.ds:
            return
        (x0, x1), (y0, y1) = self.vb.viewRange()
        region = [x0, x1, y0, y1, core2d.box_integral(self.ds.spec, x0, x1, y0, y1)]
        self._set_edit("regions", self.ds.regions + [region])

    def _set_peaks(self, peaks: list) -> None:
        self._set_edit("peaks", peaks)

    def _set_edit(self, field, values):
        ds = self.ds
        if ds is None:
            return
        before = copy.deepcopy(getattr(ds, field))
        after = copy.deepcopy(values)

        def restore(snapshot):
            setattr(ds, field, copy.deepcopy(snapshot))
            if self.ds is ds:
                self.redraw()

        restore(after)
        self.undo_stack.push(lambda: restore(after), lambda: restore(before),
                             {"peaks": "Kreuzsignale", "regions": "2D-Integrale"}.get(field, field))

    def _noesy(self) -> None:
        if not self.ds:
            return
        from .noe_view import NoesyDialog

        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        try:
            self._noe_dialog = NoesyDialog(self, self.side.window())
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        self._noe_dialog.show()

    def highlight(self, points: list[tuple[float, float]]) -> None:
        """Kreuzpeaks (F2, F1) mit einem Rahmen markieren; leere Liste entfernt die Rahmen."""
        self.noe_marks.setData([x for x, _ in points], [y for _, y in points])

    def _goto(self, row: int, _col: int) -> None:
        p = self.ds.peaks[row]
        s = self.ds.spec
        w2, w1 = 0.05 * abs(s.f2[0] - s.f2[-1]), 0.05 * abs(s.f1[0] - s.f1[-1])
        self.vb.setRange(xRange=(p.f2 - w2, p.f2 + w2), yRange=(p.f1 - w1, p.f1 + w1), padding=0)

    def _copy(self) -> None:
        if self.ds:
            QtWidgets.QApplication.clipboard().setText(
                "\n".join(f"{p.f2:.3f}\t{p.f1:.3f}\t{p.height:.0f}\t{p.volume:.6g}" for p in self.ds.peaks))

    def _symmetrize(self) -> None:
        if not self.ds:
            return
        try:
            new = Dataset2D(core2d.symmetrize(self.ds.spec), level=self.ds.level)
        except ValueError as e:
            QtWidgets.QMessageBox.warning(self.side, tr("Symmetrisieren"), tr(str(e)))
            return
        self.reprocessed(new)

    def _reprocess(self) -> None:
        if not self.ds:
            return
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        try:
            new = Dataset2D(core2d.load(self.ds.spec.path, from_ser=True))
        except Exception as e:
            QtWidgets.QMessageBox.warning(self.side, tr("SER"), tr(str(e)))
            return
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        self.reprocessed(new)
