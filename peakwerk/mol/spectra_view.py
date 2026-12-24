"""Vorhergesagte Spektren zu einem Molekül (¹H, ¹³C, MS, IR) mit Tabelle und Überlagerung einer Messung.
Rechnung in ``spectra.py``; hier nur Plot und Tabellen. Keine Netzaufrufe, RDKit und scipy werden nicht importiert."""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtSvg, QtSvgWidgets, QtWidgets

from .. import ui
from ..i18n import tr
from ..plot import SpectrumCurve, make_plot
from ..nmr import c13net
from ..nmr.core import solvent_key
from ..nmr.simulate import BREIT
from . import core, spectra
from .check import NMR_TOL

_PEAK = {"1H": dict(rel=0.05, merge=0.05), "13C": dict(rel=0.08, merge=0.0)}  # Peaksuche in der Messung
_COLORS = ("#d1495b", "#2e86ab", "#3a7d44")
_MEASURED = "#9a9892"
_PALE = "#7590a3"  # unsichere Zahl: blasser als depict.COLOR, auf Weiß noch 3,3:1
_EXPORT_WIDTH = 1800  # Pixel für 12 cm Breite (381 dpi)


def uncertain(s: spectra.Signal, nucleus: str) -> bool:
    """Unsicherheit unbekannt oder größer als die Zuordnungstoleranz des Kerns."""
    return s.sd is None or s.sd > NMR_TOL[nucleus]


class _Structure(QtSvgWidgets.QSvgWidget):
    """Strukturbild; meldet das angeklickte Atom (Zahl oder Atom), ``None`` für die freie Fläche."""

    picked = QtCore.Signal(object)

    def __init__(self) -> None:
        super().__init__()
        self.positions: dict[int, tuple[float, float]] = {}
        self.boxes: dict[int, tuple[float, float, float, float]] = {}  # Zahlen, SVG-Koordinaten
        self.tips: dict[int, str] = {}  # nur Atome mit Zahl sind anklickbar
        self.setMouseTracking(True)
        self.setFocusPolicy(QtCore.Qt.FocusPolicy.ClickFocus)  # damit Esc ankommt

    def _transform(self) -> tuple[float, float, float] | None:
        """(Faktor, x-Rand, y-Rand) von SVG- zu Widgetkoordinaten bei KeepAspectRatio."""
        view = self.renderer().viewBoxF()
        if view.isEmpty():
            return None
        f = min(self.width() / view.width(), self.height() / view.height())
        return f, (self.width() - view.width() * f) / 2 - view.x() * f, (self.height() - view.height() * f) / 2 - view.y() * f

    def widget_point(self, x: float, y: float) -> QtCore.QPointF:
        f, dx, dy = self._transform()
        return QtCore.QPointF(x * f + dx, y * f + dy)

    def atom_at(self, point: QtCore.QPointF) -> int | None:
        t = self._transform()
        if t is None:
            return None
        x, y = (point.x() - t[1]) / t[0], (point.y() - t[2]) / t[0]
        for atom, (left, top, right, bottom) in self.boxes.items():
            if left - 3 <= x <= right + 3 and top - 3 <= y <= bottom + 3:
                return atom
        near = [(np.hypot(x - p[0], y - p[1]), a) for a, p in self.positions.items() if a in self.tips]
        best = min(near, default=None)
        return best[1] if best and best[0] <= 13 else None

    def mousePressEvent(self, ev) -> None:  # noqa: N802
        if ev.button() == QtCore.Qt.MouseButton.LeftButton:
            self.picked.emit(self.atom_at(ev.position()))

    def mouseMoveEvent(self, ev) -> None:  # noqa: N802
        hit = self.atom_at(ev.position()) is not None
        self.setCursor(QtCore.Qt.CursorShape.PointingHandCursor if hit else QtCore.Qt.CursorShape.ArrowCursor)

    def event(self, ev) -> bool:
        if ev.type() == QtCore.QEvent.Type.ToolTip:
            atom = self.atom_at(QtCore.QPointF(ev.pos()))
            if atom is None:
                QtWidgets.QToolTip.hideText()
            else:
                QtWidgets.QToolTip.showText(ev.globalPos(), self.tips[atom], self)
            return True
        return super().event(ev)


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
        self.plot.setMinimumHeight(132 if annotate else 140)  # klein genug für 760 px Fensterhöhe
        self.table = QtWidgets.QTableWidget(0, len(columns))
        self.table.setMinimumHeight(90)
        self.table.setHorizontalHeaderLabels([tr(c) for c in columns])
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.verticalHeader().setVisible(False)
        self.table.horizontalHeader().setStretchLastSection(True)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        self.structure = None
        self.annotation_svg = ""  # ohne Hervorhebung, so wird sie auch exportiert
        self.selected: set[int] = set()  # Signalindizes
        self.marked: list[int] = []  # am Molekül hinterlegte Atome
        self.marks: list[pg.InfiniteLine] = []
        if annotate:
            self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
            title = QtWidgets.QLabel(tr("Verschiebungen am Molekül (ppm)"))
            self.source = QtWidgets.QComboBox()
            self.source.addItems([tr("vorhergesagt"), tr("gemessen")])
            legend = QtWidgets.QLabel(tr("blass = unsicher"))
            legend.setStyleSheet(f"color: {_PALE}")
            legend.setToolTip(tr("Blasse Zahl: Unsicherheit unbekannt oder größer als die Zuordnungstoleranz (¹H 0,3 ppm, ¹³C 5 ppm)."))
            self.copy_button = ui.button(tr("Bild kopieren"), self.copy_image, "Struktur mit Verschiebungen in die Zwischenablage")
            self.save_button = ui.button(tr("Bild speichern …"), lambda: self.save_dialog(), "Als SVG oder PNG speichern")
            self.structure = _Structure()
            self._structure_height(200)
            self.structure.setSizePolicy(QtWidgets.QSizePolicy.Policy.Expanding,
                                         QtWidgets.QSizePolicy.Policy.Preferred)
            lay.addLayout(ui.row(title, legend, self.source, self.copy_button, self.save_button))
            lay.addWidget(self.structure)
            esc = QtGui.QShortcut(QtGui.QKeySequence(QtCore.Qt.Key.Key_Escape), self)
            esc.setContext(QtCore.Qt.ShortcutContext.WidgetWithChildrenShortcut)
            self.escape = esc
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
        self.marks = []

    def _structure_height(self, height: int) -> None:
        """Höchstens ``height``; im niedrigen Fenster darf das Molekül bis 130 px schrumpfen."""
        self.structure.setMinimumHeight(130)
        self.structure.setMaximumHeight(height)

    def show_svg(self, svg: str) -> None:
        self.structure.load(QtCore.QByteArray(svg.encode("utf-8")) if svg else QtCore.QByteArray())
        self.structure.renderer().setAspectRatioMode(QtCore.Qt.AspectRatioMode.KeepAspectRatio)
        # große Moleküle bekommen mehr Höhe, damit die Zahlen lesbar bleiben
        self._structure_height(max(200, min(280, self.structure.sizeHint().height())))
        self.structure.update()

    def image(self) -> QtGui.QImage:
        """Struktur mit Verschiebungen, weiß hinterlegt, 12 cm breit bei 381 dpi."""
        renderer = QtSvg.QSvgRenderer(QtCore.QByteArray(self.annotation_svg.encode("utf-8")))
        size = renderer.defaultSize()
        img = QtGui.QImage(_EXPORT_WIDTH, round(_EXPORT_WIDTH * size.height() / size.width()),
                           QtGui.QImage.Format.Format_ARGB32)
        img.fill(QtGui.QColor("white"))
        painter = QtGui.QPainter(img)
        renderer.render(painter)
        painter.end()
        img.setDotsPerMeterX(round(_EXPORT_WIDTH / 0.12))
        img.setDotsPerMeterY(round(_EXPORT_WIDTH / 0.12))
        return img

    def copy_image(self) -> None:
        if self.annotation_svg:
            QtWidgets.QApplication.clipboard().setImage(self.image())

    def save_image(self, path: Path) -> bool:
        """PNG oder SVG nach Endung schreiben."""
        if path.suffix.lower() != ".svg":
            return self.image().save(str(path), "PNG")
        try:
            path.write_text(self.annotation_svg, encoding="utf-8")
        except OSError:
            return False
        return True

    def save_dialog(self) -> None:
        if not self.annotation_svg:
            return
        name, chosen = QtWidgets.QFileDialog.getSaveFileName(self, tr("Bild speichern …"), "verschiebungen.png",
                                                             "PNG (*.png);;SVG (*.svg)")
        if not name:
            return
        if not name.lower().endswith((".png", ".svg")):
            name += ".svg" if chosen.startswith("SVG") else ".png"
        if not self.save_image(Path(name)):
            QtWidgets.QMessageBox.warning(self, tr("Bild speichern …"),
                                          tr("Datei konnte nicht gespeichert werden: {x}").format(x=name))


class SpectraPanel(QtWidgets.QWidget):
    """Reiter ¹H / ¹³C / MS / IR zu einem ``core.Molecule``; ``overlay`` legt ein gemessenes NMR-Spektrum darüber."""

    def __init__(self, parent: QtWidgets.QWidget | None = None) -> None:
        super().__init__(parent)
        self.mhz = 400.0
        self.molecule = None
        self.signals: dict[str, list[spectra.Signal]] = {"1H": [], "13C": []}
        self.compared: dict[str, list[dict]] = {"1H": [], "13C": []}
        self._peaks: list[float] = []  # gemessene ¹³C-Peaks der Überlagerung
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
            page.structure.picked.connect(lambda atom, k=key: self._pick_atom(k, atom))
            page.table.itemSelectionChanged.connect(lambda k=key: self._pick_rows(k))
            page.plot.scene().sigMouseClicked.connect(lambda ev, k=key: self._pick_plot(k, ev))
            page.escape.activated.connect(lambda k=key: self.select(k, set()))
            page.source.currentIndexChanged.connect(lambda _, k=key: self._annotate(k))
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
            else:
                row.addWidget(QtWidgets.QLabel(tr("Lösungsmittel")))
                self.solvent = QtWidgets.QComboBox()
                self.solvent.addItem(tr("unbekannt"), None)
                for solvent, name in c13net.SOLVENTS.items():
                    self.solvent.addItem(tr(name), solvent)
                self.solvent.setToolTip(tr("Lösungsmittel für die ¹³C-Vorhersage; „Mit Messung vergleichen“ übernimmt es aus dem Spektrum"))
                self.solvent.currentIndexChanged.connect(self._solvent_changed)
                row.addWidget(self.solvent)
            row.addStretch()
            controls.setToolTip(tr("Linienbreite der Darstellung, keine gemessene Linienbreite"))
            page.layout().insertWidget(2, controls)
            self._update_source(key)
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
            p.selected = set()
        self.signals = {"1H": [], "13C": []}
        self.compared = {"1H": [], "13C": []}
        self._peaks = []
        for key in self.signals:
            self._update_source(key)
            self._annotate(key)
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
            curve = SpectrumCurve(x, y, name="vorhersage", pen=pg.mkPen(_COLORS[0], width=1.6))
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
        self._annotate("1H")
        self._draw_nmr("1H", sigs)
        self._fill_nmr("1H")

    def _solvent_changed(self) -> None:
        """Nur die ¹³C-Vorhersage neu rechnen; Zoom und überlagerte Messung bleiben."""
        if not self.signals["13C"]:
            return
        self.pages["13C"].selected = set()
        self.signals["13C"] = spectra.predict_13c(self.molecule, self.solvent.currentData())
        if self._peaks:
            self.compared["13C"] = spectra.compare(self.signals["13C"], self._peaks, NMR_TOL["13C"])
        self._draw_nmr("13C", self.signals["13C"], reset_zoom=False)
        self._fill_nmr("13C")
        self._update_source("13C")
        self._annotate("13C")

    def _show_13c(self, m) -> None:
        sigs = spectra.predict_13c(m, self.solvent.currentData())
        self.signals["13C"] = sigs
        self._annotate("13C")
        self._draw_nmr("13C", sigs)
        self._fill_nmr("13C")

    # --- Molekül, Auswahl --------------------------------------------------------------------------------------------

    def _update_source(self, key: str) -> None:
        """„gemessen“ geht erst, wenn der Vergleich mindestens ein Signal zugeordnet hat."""
        combo = self.pages[key].source
        ok = any(c["peak"] is not None for c in self.compared[key])
        if not ok:
            combo.setCurrentIndex(0)
        combo.setEnabled(ok)
        combo.setToolTip(tr("Vorhergesagte oder zugeordnete gemessene Verschiebungen zeigen") if ok else
                         tr("Erst mit „Mit Messung vergleichen“ ein Spektrum mit zugeordneten Peaks laden."))

    def _values(self, key: str) -> list[float | None]:
        """Je Signal die am Molekül gezeigte Verschiebung; ``None`` = keine Zahl."""
        if self.pages[key].source.currentIndex():
            peaks = {c["index"]: c["peak"] for c in self.compared[key]}
            return [peaks.get(i) for i in range(len(self.signals[key]))]
        return [s.delta for s in self.signals[key]]

    def _annotate(self, key: str) -> None:
        """2D-Struktur mit der Verschiebung an jedem zugeordneten Schweratom neu zeichnen."""
        from .depict import _text_box, labelled

        page, sigs = self.pages[key], self.signals[key]
        mol = core.mol(self.molecule) if self.molecule is not None and sigs else None
        page.annotation_svg = ""
        widget = page.structure
        widget.positions, widget.boxes, widget.tips = {}, {}, {}
        if mol is None:
            page.show_svg("")
            return
        measured, decimals = bool(page.source.currentIndex()), 2 if key == "1H" else 1
        texts: dict[int, list[str]] = {}
        tips: dict[int, list[str]] = {}
        pale: set[int] = set()
        for s, value in zip(sigs, self._values(key)):
            if value is None:
                continue
            text = self._fmt(value, decimals)
            if not measured and s.source == BREIT:  # OH/NH: kein genauer Wert
                text = "≈" + self._fmt(value, 1)
            sd = tr("unbekannt") if s.sd is None else f"±{self._fmt(s.sd)} ppm"
            tip = (f"{tr(s.label)}\nδ {text} ppm ({tr('gemessen' if measured else 'vorhergesagt')})\n"
                   f"{tr('Unsicherheit der Vorhersage')}: {sd}\n{tr('Quelle')}: {tr(s.source)}")
            for atom in s.atoms:
                if 0 <= atom < mol.GetNumAtoms():
                    if text not in texts.setdefault(atom, []):
                        texts[atom].append(text)
                    tips.setdefault(atom, []).append(tip)
                    if not measured and uncertain(s, key):
                        pale.add(atom)
        positions: dict[int, tuple[float, float]] = {}
        svg = labelled(mol, {a: " / ".join(t) for a, t in texts.items()}, positions=positions)
        # RDKit deklariert ISO-8859-1, geladen wird UTF-8 („≈“)
        svg = svg.replace("encoding='iso-8859-1'", "encoding='utf-8'")
        for atom in pale:
            svg = re.sub(rf"(<text class='label-{atom}' [^>]*fill=')[^']*'", rf"\g<1>{_PALE}'", svg)
        page.annotation_svg = svg
        widget.positions, widget.tips = positions, {a: "\n\n".join(t) for a, t in tips.items()}
        for atom, x, y, text in re.findall(r"<text class='label-(\d+)' x='([^']*)' y='([^']*)'[^>]*>([^<]*)</text>", svg):
            atom = int(atom)
            x0, y0 = float(x), float(y)
            box = _text_box(text, x0, y0)
            shift = (box[3] - box[1]) / 2  # y ist die Grundlinie, die Box soll um die Textmitte liegen
            widget.boxes[atom] = (box[0], box[1] - shift, box[2], box[3] - shift)
        self._highlight(key)

    def _highlight(self, key: str) -> None:
        """Auswahl am Molekül (hinterlegt), im Spektrum (Balken an den Linien) und in der Tabelle zeigen."""
        page, sigs = self.pages[key], self.signals[key]
        chosen = [sigs[i] for i in sorted(page.selected)]
        widget = page.structure
        marks = []
        page.marked = sorted({a for s in chosen for a in s.atoms} & widget.positions.keys())
        for atom in page.marked:
            x, y = widget.positions[atom]
            marks.append(f"<circle class='mark-{atom}' cx='{x:.1f}' cy='{y:.1f}' r='10' fill='#fff4c2' stroke='#b7791f'/>")
            if atom in widget.boxes:
                left, top, right, bottom = widget.boxes[atom]
                marks.append(f"<rect x='{left - 3:.1f}' y='{top - 2:.1f}' width='{right - left + 6:.1f}' "
                             f"height='{bottom - top + 4:.1f}' rx='4' fill='#fff4c2' stroke='#b7791f'/>")
        svg = page.annotation_svg
        if marks and "<path" in svg:  # hinter Bindungen und Zahlen
            svg = svg.replace("<path", "".join(marks) + "<path", 1)
        elif marks:
            svg = svg.replace("<text", "".join(marks) + "<text", 1)
        page.show_svg(svg)

        for line in page.marks:
            page.plot.removeItem(line)
        page.marks = []
        peaks = {c["index"]: c["peak"] for c in self.compared[key]}
        for i in sorted(page.selected):
            s = sigs[i]
            where = [(p, (183, 121, 31, 120)) for p, _ in (s.lines or [(s.delta, 1.0)])]
            if peaks.get(i) is not None:
                where.append((peaks[i], (46, 134, 171, 150)))
            for ppm, color in where:
                line = pg.InfiniteLine(ppm, angle=90, movable=False, pen=pg.mkPen(color, width=5))
                line.setZValue(-5)
                page.plot.addItem(line, ignoreBounds=True)
                page.marks.append(line)

        table = page.table
        selection = QtCore.QItemSelection()
        for i in page.selected:
            index = table.model().index(i, 0)
            selection.select(index, index)
        table.blockSignals(True)
        flags = QtCore.QItemSelectionModel.SelectionFlag
        table.selectionModel().select(selection, flags.ClearAndSelect | flags.Rows)
        table.blockSignals(False)
        if page.selected and table.item(min(page.selected), 0) is not None:
            table.scrollToItem(table.item(min(page.selected), 0))
        table.viewport().update()

    def select(self, key: str, indices: set[int]) -> None:
        """Signale auswählen (leer = Auswahl aufheben)."""
        self.pages[key].selected = {i for i in indices if 0 <= i < len(self.signals[key])}
        self._highlight(key)

    def _pick_atom(self, key: str, atom: int | None) -> None:
        values = self._values(key)
        self.select(key, {i for i, s in enumerate(self.signals[key]) if atom in s.atoms and values[i] is not None})

    def _pick_rows(self, key: str) -> None:
        self.select(key, {i.row() for i in self.pages[key].table.selectionModel().selectedRows()})

    def _pick_plot(self, key: str, ev) -> None:
        page = self.pages[key]
        if (ev.button() != QtCore.Qt.MouseButton.LeftButton or ev.double()
                or not page.vb.sceneBoundingRect().contains(ev.scenePos())):
            return
        self.pick_ppm(key, page.vb.mapSceneToView(ev.scenePos()).x())

    def pick_ppm(self, key: str, x: float) -> None:
        """Signale an der Stelle ``x`` wählen (bis 8 Pixel daneben), sonst Auswahl aufheben."""
        px = abs(self.pages[key].vb.viewPixelSize()[0])
        peaks = {c["index"]: c["peak"] for c in self.compared[key]}
        dist = {}
        for i, s in enumerate(self.signals[key]):
            at = [p for p, _ in s.lines] or [s.delta]
            d = 0.0 if min(at) <= x <= max(at) else min(abs(x - p) for p in at)
            if peaks.get(i) is not None:
                d = min(d, abs(x - peaks[i]))
            if d <= 8 * px:
                dist[i] = d
        best = min(dist.values(), default=0.0)
        self.select(key, {i for i, d in dist.items() if d <= best + px})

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

    def overlay(self, ppm: np.ndarray, y: np.ndarray, nucleus: str, mhz: float | None = None,
                solvent: str | None = None) -> None:
        """Gemessenes Spektrum (normiert auf Höhe 1) über die Vorhersage legen; Spalten „Messpeak“ und „Abweichung“ füllen.
        ``nucleus``: ``"1H"`` oder ``"13C"``, andere Kerne werden ignoriert. ``mhz``: Messfrequenz dieses Kerns; die
        ¹H-Vorhersage wird darauf umgerechnet, weil Multipletts in ppm mit dem Feld schmaler werden.
        ``solvent``: Name aus dem Spektrum, gilt für die ¹³C-Vorhersage (unbekannte Namen ändern nichts)."""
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
        index = self.solvent.findData(solvent_key(solvent)) if solvent and nucleus == "13C" else -1
        if index > 0:
            self.solvent.setCurrentIndex(index)  # rechnet bei Änderung neu
        page = self.pages[nucleus]
        page.selected = set()
        for it in [i for i in page.plot.listDataItems() if i.name() == "messung"]:
            page.plot.removeItem(it)
        up = np.argsort(ppm)
        curve = SpectrumCurve(ppm[up], y[up] / top, pen=pg.mkPen(_MEASURED, width=1), name="messung")
        page.plot.addItem(curve)
        curve.setClipToView(True)
        peaks = spectra.pick_peaks(ppm, y, **_PEAK[nucleus])
        if nucleus == "13C":
            self._peaks = peaks
        self.compared[nucleus] = spectra.compare(self.signals[nucleus], peaks, NMR_TOL[nucleus])
        self._fill_nmr(nucleus)
        self._update_source(nucleus)
        self._annotate(nucleus)
        page.vb.autoRange()
