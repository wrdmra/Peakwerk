"""Spektrenplot mit Modi wie in TopSpin: Zoomen, Bereich ziehen (Integral, Multiplett), Klick (Referenz)."""

from __future__ import annotations

from typing import Callable

import pyqtgraph as pg
from PySide6 import QtCore

pg.setConfigOptions(antialias=True, background="w", foreground="k")


class SpectrumViewBox(pg.ViewBox):
    """Im Modus ``zoom`` zieht Linksziehen ein Zoomfenster auf; sonst liefert es einen x-Bereich
    an ``on_range``. Ein Klick liefert x an ``on_click``. Doppelklick: ganzes Spektrum."""

    def __init__(self) -> None:
        super().__init__()
        self.mode = "zoom"
        self.on_range: Callable[[float, float], None] | None = None
        self.on_click: Callable[[float], None] | None = None
        self.setMouseMode(pg.ViewBox.RectMode)
        self.invertX(True)
        self._band = pg.LinearRegionItem(movable=False, brush=(80, 140, 255, 60))
        self._band.setZValue(100)

    def mouseDragEvent(self, ev, axis=None):  # noqa: N802 (Qt-Name)
        if self.mode == "zoom" or ev.button() != QtCore.Qt.MouseButton.LeftButton:
            return super().mouseDragEvent(ev, axis)
        ev.accept()
        a = self.mapSceneToView(ev.buttonDownScenePos()).x()
        b = self.mapSceneToView(ev.scenePos()).x()
        if self._band.scene() is None:
            self.addItem(self._band, ignoreBounds=True)
        self._band.setRegion((a, b))
        if ev.isFinish():
            self.removeItem(self._band)
            if self.on_range and abs(a - b) > 0:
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
        # Mausrad skaliert nur die Intensität (wie in TopSpin); mit Strg wird x gezoomt
        if ev.modifiers() & QtCore.Qt.KeyboardModifier.ControlModifier:
            return super().wheelEvent(ev, axis=0)
        return super().wheelEvent(ev, axis=1)


def make_plot(xlabel: str) -> tuple[pg.PlotWidget, SpectrumViewBox]:
    vb = SpectrumViewBox()
    w = pg.PlotWidget(viewBox=vb)
    w.setLabel("bottom", xlabel)
    w.getPlotItem().hideAxis("left")
    w.showGrid(x=False, y=False)
    return w, vb
