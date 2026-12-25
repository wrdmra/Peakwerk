"""Spektrenplot mit Modi wie in TopSpin: Zoomen, Bereich ziehen (Integral, Multiplett), Klick (Referenz)."""

from __future__ import annotations

from .i18n import tr

import math
import sys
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


# Rechtsklick-Menü erst beim ersten Rechtsklick bauen: 29 Diagramme brächten beim Start 1700 unsichtbare Bedienelemente
_viewbox = sys.modules[pg.ViewBox.__module__]
_ViewBoxMenu, _viewbox.ViewBoxMenu = _viewbox.ViewBoxMenu, lambda view: None


def _view_menu(self, ev=None):
    if self.menu is None and self.menuEnabled():
        self.menu = _ViewBoxMenu(self)
    return self.menu


pg.ViewBox.getMenu = _view_menu
pg.ViewBox.getContextMenus = lambda self, event: _view_menu(self).actions() if self.menuEnabled() else []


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
        super().autoRange(*a, **k)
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


def thin(y: np.ndarray, columns: np.ndarray) -> np.ndarray:
    """Indizes der Punkte, die beim Zeichnen zählen: von aufeinanderfolgenden Punkten derselben Spalte der erste,
    höchste, tiefste und letzte."""
    first = np.r_[0, np.flatnonzero(np.diff(columns)) + 1]
    size = np.diff(np.r_[first, len(y)])
    part = np.repeat(np.arange(len(first)), size)
    keep = [first, first + size - 1]
    for extreme in (np.maximum, np.minimum):
        hits = np.flatnonzero(y == extreme.reduceat(y, first)[part])
        keep.append(hits[np.r_[True, np.diff(part[hits]) > 0]])
    return np.unique(np.concatenate(keep))


def _visible(curve: pg.PlotCurveItem, view: QtCore.QRectF, scale: float) -> tuple[np.ndarray, np.ndarray]:
    """Punkte, die das Bild bestimmen, wenn eine Einheit in x ``scale`` Spalten breit ist."""
    x, y = curve.xData, curve.yData
    if len(x) < 2000 or not scale:
        return x, y
    sticks = curve.opts["connect"] == "pairs"
    if sticks:  # Strichspektrum: je Spalte der höchste und der tiefste Strich
        if len(x) % 2 or (x[::2] != x[1::2]).any() or (y[::2] != y[0]).any():
            return x, y
        x, y = x[1::2], y[1::2]
    bad = ~np.isfinite(x + y)
    with np.errstate(invalid="ignore"):
        columns = np.clip(np.floor((x - view.left()) * scale), -1, np.ceil(view.width() * scale))
    if bad.any():  # Lücken in der Kurve bleiben Lücken
        columns, y = np.where(bad, -2, columns), np.where(bad, 0, y)
    k = thin(y, columns)
    if sticks:
        k = np.column_stack([2 * k, 2 * k + 1]).ravel()
    return curve.xData[k], curve.yData[k]


def _pieces(curve: pg.PlotCurveItem, x: np.ndarray, y: np.ndarray) -> list[QtGui.QPainterPath]:
    """Linienzug in Häppchen. Qt braucht für eine Linie breiter als 1 px am Stück bis zu 100-mal so lange."""
    connect, n = curve.opts["connect"], 16
    joint = connect != "pairs"
    return [pg.arrayToQPath(x[i:i + n + joint], y[i:i + n + joint], connect=connect) for i in range(0, len(x) - 1, n)]


_paint_curve = pg.PlotCurveItem.paint
_CACHES = {"path": None, "fillPath": None, "_fillPathList": None, "_lineSegments": None, "_lineSegmentsRendered": False,
           "_mouseShape": None}
DENSE = 300_000  # px Linienlänge: darüber ist die Kurve ein Band, die Linienbreite nicht zu sehen, 1 px geht schneller


def _paint_visible(self, painter, opt, widget) -> None:
    """Jede Kurve zeichnet nur, was auf dem Bildschirm zu sehen ist, an der echten Stelle: 60 000 verrauschte Punkte
    brauchten sonst über 1 s je Bild. Die Daten der Kurve bleiben vollständig."""
    view, pen = self.viewRect(), self.opts["pen"]
    if self.xData is None or view is None or self.opts["stepMode"] or not isinstance(self.opts["connect"], str):
        return _paint_curve(self, painter, opt, widget)
    m, export = painter.deviceTransform(), bool(self._exportOpts)
    key = (view, m.m11(), m.m22(), export, self.opts["connect"], self.opts["fillLevel"])
    known = self.__dict__.get("_drawn")  # gleicher Ausschnitt (Maus bewegt, Markierung gezogen): nicht neu rechnen
    if not (known and known[0] is self.xData and known[1] is self.yData and known[2] == key):
        x, y = _visible(self, view, abs(m.m11()) * (16 if export else 2))  # Teilstücke je Pixel
        with np.errstate(invalid="ignore"):
            length = np.nansum(abs(np.diff(np.clip(y, view.top(), view.bottom())))) * abs(m.m22())
        known = self._drawn = (self.xData, self.yData, key, {"xData": x, "yData": y, **_CACHES}, [], length)
    drawn, pieces, length = known[3:]
    split = (pen is not None and pen.widthF() > 1 and pen.style() == QtCore.Qt.PenStyle.SolidLine and pen.isSolid()
             and pen.color().alpha() == 255 and not self.opts["fillOutline"]
             and painter.paintEngine().type() == QtGui.QPaintEngine.Type.Raster)
    whole = {n: getattr(self, n) for n in drawn}
    self.__dict__.update(drawn)
    if split:
        self.opts["pen"] = None
    try:
        _paint_curve(self, painter, opt, widget)
    finally:
        drawn.update({n: getattr(self, n) for n in drawn})
        self.__dict__.update(whole)
        self.opts["pen"] = pen
    if not split:
        return
    if length > DENSE and not export:
        pen = QtGui.QPen(pen)
        pen.setWidthF(1)
        painter.setPen(pen)
        path = drawn["path"]
        if path is None:
            path = drawn["path"] = pg.arrayToQPath(drawn["xData"], drawn["yData"], connect=self.opts["connect"])
        painter.drawPath(path)
        return
    painter.setPen(pen)
    if not pieces:
        pieces += _pieces(self, drawn["xData"], drawn["yData"])
    for path in pieces:
        painter.drawPath(path)


pg.PlotCurveItem.paint = _paint_visible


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


_range_changed = pg.PlotDataItem.viewRangeChanged


def _points_stay(self, vb=None, ranges=None, changed=None):
    """Reine Punktwolken beim Zoomen nicht neu setzen: pyqtgraph tat das bei jeder y-Änderung dreimal
    (``dynamicRangeLimit``, nur für Linien nötig; Punkte außerhalb des Bildes werden ohnehin nicht gezeichnet)."""
    if self.opts["pen"] is None and self.opts["fillBrush"] is None:
        self.opts["dynamicRangeLimit"] = None
    _range_changed(self, vb, ranges, changed)


pg.PlotDataItem.viewRangeChanged = _points_stay
