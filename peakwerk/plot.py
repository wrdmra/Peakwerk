"""Spektrenplot mit Modi wie in TopSpin: Zoomen, Bereich ziehen (Integral, Multiplett), Klick (Referenz)."""

from __future__ import annotations

from .i18n import tr

import math
from typing import Callable

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets

pg.setConfigOptions(antialias=True, background="w", foreground="#5f5e5b")


def _abbildungsdialog(scene) -> None:
    """Rechtsklick „Export…“: unser Dialog statt des pyqtgraph-Wegs (dessen SVG-Export mit dieser Qt-Version
    abstürzt)."""
    from .abbildung_view import exportieren

    item = scene.contextMenuItem
    while item is not None and not isinstance(item, pg.PlotItem):
        item = item.parentItem()
    if item is not None and scene.views():
        exportieren(scene.views()[0], item)


pg.GraphicsScene.showExportDialog = _abbildungsdialog


# pyqtgraph-Menü auf Deutsch; „Plot Options“ (FFT, log …) und „Mouse Mode“ (störte das Zoomen) ausgeblendet
_MENU = {"View All": "Alles zeigen", "X axis": "X-Achse", "Y axis": "Y-Achse", "Export...": "Abbildung exportieren …",
         "Link Axis:": "Achse koppeln:", "Auto": "Automatisch", "Manual": "Manuell", "Invert Axis": "Achse umkehren",
         "Mouse Enabled": "Maus aktiv", "Visible Data Only": "Nur sichtbare Daten", "Auto Pan Only": "Nur verschieben"}
_AUSGEBLENDET = ("Mouse Mode", "Plot Options")
_parent_menus = pg.GraphicsScene.addParentContextMenus


def _bild_kopieren(item) -> None:
    from .abbildung_view import bild_kopieren

    try:
        bild_kopieren(item)
    except (ValueError, OSError) as exc:
        QtWidgets.QMessageBox.warning(None, tr("Bild kopieren"), tr(str(exc)))


def _deutsches_menue(scene, item, menu, event):
    menu = _parent_menus(scene, item, menu, event)
    for action in menu.actions():
        if action.text() in _AUSGEBLENDET:
            action.setVisible(False)
        elif action.text() in _MENU:
            action.setText(tr(_MENU[action.text()]))
        for inner in action.menu().actions() if action.menu() else ():
            if isinstance(inner, QtWidgets.QWidgetAction) and inner.defaultWidget():
                for w in inner.defaultWidget().findChildren(QtWidgets.QWidget):
                    if isinstance(w, (QtWidgets.QAbstractButton, QtWidgets.QLabel)) and w.text() in _MENU:
                        w.setText(tr(_MENU[w.text()]))
                    w.setToolTip("")
    plot = item
    while plot is not None and not isinstance(plot, pg.PlotItem):
        plot = plot.parentItem()
    if plot is not None and not any(a.objectName() == "bildKopieren" for a in menu.actions()):
        action = menu.addAction(tr("Bild kopieren"))
        action.setObjectName("bildKopieren")
        action.triggered.connect(lambda _=False, p=plot: _bild_kopieren(p))
    return menu


pg.GraphicsScene.addParentContextMenus = _deutsches_menue


class SpectrumViewBox(pg.ViewBox):
    """Im Modus ``zoom`` zieht Linksziehen ein Zoomfenster auf; sonst liefert es einen x-Bereich
    an ``on_range``. Ein Klick liefert x an ``on_click``. Doppelklick: ganzes Spektrum."""

    def __init__(self) -> None:
        super().__init__()
        self.mode = "zoom"
        self.on_range: Callable[[float, float], None] | None = None
        self.on_click: Callable[[float], None] | None = None
        self.on_wheel: Callable[[int], None] | None = None  # gesetzt (2D): Mausrad ändert die Konturschwelle
        self.zoom_axis: int | None = 0  # Strg+Mausrad zoomt diese Achse (None: beide)
        # gesetzt (1D): Zoomen wie TopSpin nur in x, danach passt fit_y die Höhe an; Mausrad skaliert um y_base
        self.fit_y: Callable[[], None] | None = None
        self.y_base = 0.0  # Mausrad skaliert um diese Höhe (Basislinie; IR-Transmission: 100 %)
        self.setMouseMode(pg.ViewBox.RectMode)
        self.invertX(True)
        self._band = pg.LinearRegionItem(movable=False, brush=(80, 140, 255, 60))
        self._band.setZValue(100)

    def autoRange(self, *a, **k):  # noqa: N802
        # Kurven mit clipToView kennen nur die Punkte im alten Sichtfenster; nach dem Wechsel des Spektrums
        # (¹H → ¹³C) ergäbe autoRange dann einen winzigen Bereich und die Kurve wäre „nicht geladen“.
        clipped = [i for i in self.addedItems if getattr(i, "opts", {}).get("clipToView")]
        for it in clipped:
            it.setClipToView(False)
        try:
            super().autoRange(*a, **k)
        finally:
            for it in clipped:
                it.setClipToView(True)
        if self.fit_y:
            self.fit_y()

    def mouseDragEvent(self, ev, axis=None):  # noqa: N802 (Qt-Name)
        x_zoom = self.mode == "zoom" and self.fit_y is not None
        if (self.mode == "zoom" and not x_zoom) or ev.button() != QtCore.Qt.MouseButton.LeftButton:
            return super().mouseDragEvent(ev, axis)
        ev.accept()
        a = self.mapSceneToView(ev.buttonDownScenePos()).x()
        b = self.mapSceneToView(ev.scenePos()).x()
        if self._band.scene() is None:
            self.addItem(self._band, ignoreBounds=True)
        self._band.setRegion((a, b))
        if ev.isFinish():
            self.removeItem(self._band)
            if abs(a - b) <= 0:
                return
            if x_zoom:
                self.setXRange(min(a, b), max(a, b), padding=0)
                self.fit_y()
            elif self.on_range:
                self.on_range(min(a, b), max(a, b))

    def mouseClickEvent(self, ev):  # noqa: N802
        if ev.double() and ev.button() == QtCore.Qt.MouseButton.LeftButton:
            ev.accept()
            self.autoRange()
            return
        if ev.button() == QtCore.Qt.MouseButton.LeftButton and self.on_click and self.mode != "zoom":
            ev.accept()
            self.on_click(self.mapSceneToView(ev.scenePos()).x())
            return
        super().mouseClickEvent(ev)

    def wheelEvent(self, ev, axis=None):  # noqa: N802
        # Mausrad skaliert die Intensität bzw. (2D) die Konturschwelle wie in TopSpin; mit Strg wird gezoomt
        if ev.modifiers() & QtCore.Qt.KeyboardModifier.ControlModifier:
            return super().wheelEvent(ev, axis=self.zoom_axis)
        if self.on_wheel:
            ev.accept()
            return self.on_wheel(ev.delta())
        if self.fit_y:  # Intensität um die Basislinie (y = 0) skalieren, sie bleibt an ihrem Platz
            ev.accept()
            f = 1.25 ** (ev.delta() / 120)
            (y0, y1), b = self.viewRange()[1], self.y_base
            return self.setYRange(b + (y0 - b) / f, b + (y1 - b) / f, padding=0)
        return super().wheelEvent(ev, axis=1)


def thin(x: np.ndarray, y: np.ndarray, step: int, start: int = 0) -> np.ndarray:
    """Indizes der Punkte, die beim Zeichnen zählen: je ``step`` Punkte der erste, höchste, tiefste und letzte.
    ``start``: Lage von ``x[0]`` im ganzen Spektrum, damit die Teilstücke beim Verschieben nicht wandern."""
    edges = np.unique(np.r_[0, np.arange(step - start % step, len(x), step), len(x)])
    first, size = edges[:-1], np.diff(edges)
    keep = [first, edges[1:] - 1]
    for extreme in (np.maximum, np.minimum):
        hits = np.flatnonzero(y == np.repeat(extreme.reduceat(y, first), size))
        part = np.searchsorted(edges, hits, side="right")
        keep.append(hits[np.r_[True, part[1:] != part[:-1]]] if len(hits) else hits)
    return np.unique(np.concatenate(keep))


class SpectrumCurve(pg.PlotDataItem):
    """Kurve mit vielen Punkten: gezeichnet wird nur, was auf dem Bildschirm zu sehen ist, an der echten Stelle.
    pyqtgraphs „peak“ legt Höchst- und Tiefstwert auf dieselbe x-Lage, die Flanken werden Treppen (unscharf).
    Nach dem Hinzufügen ``setClipToView(True)`` (addItem setzt es zurück); dafür muss ``x`` steigen."""

    _thinned = None

    def setExportMode(self, export, opts=None):  # noqa: N802
        super().setExportMode(export, opts)
        self._datasetDisplay = None  # Abbildungen werden vergrößert ausgegeben und brauchen mehr Punkte
        self.updateItems(styleUpdate=False)

    def _getDisplayDataset(self):  # noqa: N802
        data = super()._getDisplayDataset()
        view = self.getViewBox()
        if (data is None or data is self._thinned or not isinstance(view, pg.ViewBox) or len(data.x) < 2
                or data.connect is not None):
            return data
        dx = abs(float(data.x[-1] - data.x[0])) / (len(data.x) - 1)
        pixels = view.width()
        parts = 16 if self._exportOpts else 2  # Teilstücke je Pixel
        step = int(view.viewRect().width() / dx / pixels / parts) if dx and pixels else 1
        if step > 4:  # sonst blieben alle Punkte übrig
            k = thin(data.x, data.y, step, int(np.searchsorted(self._dataset.x, data.x[0])))
            data = type(data)(data.x[k], data.y[k], data.xAllFinite, data.yAllFinite)
        self._thinned = self._datasetDisplay = data
        return data


class SpectrumPlot(pg.PlotWidget):
    """Plot, der ohne Daten einen grauen Hinweis in der Mitte zeigt (``hint``, leer = keiner)."""

    hint = ""

    def __init__(self, *args, **kwargs) -> None:
        super().__init__(*args, **kwargs)
        # pyqtgraph speichert den Hintergrund zwischen; sonst bliebe der Hinweis nach dem Laden stehen
        self.setCacheMode(QtWidgets.QGraphicsView.CacheModeFlag.CacheNone)

    def drawBackground(self, p: QtGui.QPainter, rect) -> None:  # noqa: N802
        super().drawBackground(p, rect)
        if not self.hint or any(len(it.getData()[0] if it.getData()[0] is not None else ())
                                for it in self.getPlotItem().listDataItems()):
            return
        p.save()
        p.resetTransform()  # in Fensterkoordinaten zeichnen, unabhängig vom Zoom
        f = QtGui.QFont(["Segoe UI Variable Text", "Segoe UI"])
        f.setPointSizeF(11)
        p.setFont(f)
        p.setPen(QtGui.QColor("#a5a4a0"))
        p.drawText(self.viewport().rect(), QtCore.Qt.AlignmentFlag.AlignCenter, self.hint)
        p.restore()


def make_plot(xlabel: str) -> tuple[SpectrumPlot, SpectrumViewBox]:
    vb = SpectrumViewBox()
    w = SpectrumPlot(viewBox=vb, axisItems={"left": ClippedAxis("left"), "bottom": ClippedAxis("bottom")})
    w.setLabel("bottom", tr(xlabel))
    for name in ("bottom", "left"):  # leise Achsen: helle Linie, graue Beschriftung
        ax = w.getAxis(name)
        ax.setPen(pg.mkPen("#d6d4cf"))
        ax.setTextPen(pg.mkPen("#787774"))
    w.getPlotItem().hideAxis("left")
    w.getPlotItem().layout.setContentsMargins(1, 1, 1, 6)  # pyqtgraph setzt den Achsentitel 5 px unter die Achse
    w.showGrid(x=False, y=False)
    return w, vb


def spread(xs: list[float], gap: float) -> list[float]:
    """Beschriftungen in einer Zeile: Positionen mit Mindestabstand ``gap``, möglichst nah an ``xs`` (sortiert).
    Überlappende Gruppen werden um ihren Mittelwert zentriert und, falls nötig, mit Nachbargruppen vereinigt."""
    groups: list[list[float]] = []  # [Start, Anzahl, Summe der Wunschpositionen]
    for x in xs:
        groups.append([x, 1, x])
        while len(groups) > 1 and groups[-2][0] + groups[-2][1] * gap > groups[-1][0]:
            n, tot = groups[-1][1], groups[-1][2]
            groups.pop()
            g = groups[-1]
            g[1] += n
            g[2] += tot
            g[0] = g[2] / g[1] - (g[1] - 1) * gap / 2
    return [g[0] + i * gap for g in groups for i in range(int(g[1]))]


def label_font() -> QtGui.QFont:
    """Schrift der Spektrenbeschriftung (8 pt)."""
    f = QtGui.QFont(["Segoe UI Variable Text", "Segoe UI"])
    f.setPointSizeF(8)
    return f


def text_px(text: str) -> float:
    """Breite der längsten Zeile von ``text`` in Pixeln (für Abstände und die Höhe der Beschriftungszeilen)."""
    fm = QtGui.QFontMetricsF(label_font())
    return max((fm.horizontalAdvance(x) for x in text.split("\n")), default=0.0)


class ClippedAxis(pg.AxisItem):
    """Achse, die nur Werte in ``limits`` beschriftet (IR: keine Transmission unter 0 % in der Beschriftungszeile)."""

    limits: tuple[float, float] | None = None
    a, b = 1.0, 0.0  # Beschriftung = a · Plotkoordinate + b (Einheitenwahl; die Daten bleiben unverändert)

    def getSIPrefixEnableRanges(self):  # noqa: N802
        # sonst steht A = 0,8 als „800 (x0.001)“ da; setSIPrefixEnableRanges reicht nicht, setLabel setzt es zurück
        return (0.0, 1e-3), (1e9, float("inf"))

    def affine(self, a: float = 1.0, b: float = 0.0) -> None:
        self.a, self.b = float(a), float(b)
        self.enableAutoSIPrefix(self.a == 1.0 and self.b == 0.0)  # sonst zusätzlich „(x0.001)“ an der Einheit
        if not self.autoSIPrefix:
            self.autoSIPrefixScale = 1.0  # sonst bleibt der alte Vorsatzfaktor in den Zahlen stehen
            self._updateLabel()
        self.picture = None
        self.update()

    def tickValues(self, minVal, maxVal, size):  # noqa: N802, N803
        a, b = self.a, self.b
        out = super().tickValues(a * minVal + b, a * maxVal + b, size)  # runde Werte in der angezeigten Einheit
        out = [(sp and sp / abs(a), [(v - b) / a for v in vals]) for sp, vals in out]  # sp None: log-Zwischenstriche
        if self.limits is None:
            return out
        a, b = self.limits
        return [(sp, [v for v in vals if a - 1e-9 <= v <= b + 1e-9]) for sp, vals in out]

    def tickStrings(self, values, scale, spacing):  # noqa: N802
        return super().tickStrings([self.a * v + self.b for v in values], scale, spacing and abs(self.a) * spacing)

    def logTickStrings(self, values, scale, spacing):  # noqa: N802
        """Schlichte Zahlen (20, 50, 100) statt 2·10¹; beschriftet wird nur, was nebeneinander Platz hat."""
        lo, hi = sorted(self.range)
        side = self.orientation in ("left", "right")
        decade = (self.height() if side else self.width()) / max(hi - lo, 1e-9)
        need = 18 if side else 26  # Platz je Beschriftung in px
        # kleinster Abstand der Beschriftungen in Dekaden: 1–9 → lg(10/9), 1-2-5 → lg 2
        shown = range(1, 10) if decade * 0.0458 >= need else (1, 2, 5) if decade * 0.301 >= need else (1,)
        out = []
        for v, text in zip(values, super().logTickStrings(values, scale, spacing)):
            x = 10.0 ** float(v) * scale
            digit = round(x / 10.0 ** math.floor(math.log10(x) + 1e-9)) if x > 0 else 0
            out.append("" if digit not in shown else f"{x:.6g}" if 1e-3 <= x < 1e5 else text)
        return out
