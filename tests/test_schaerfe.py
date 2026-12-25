"""Kurven werden beim Zeichnen ausgedünnt, sehen aber aus wie vollständig gezeichnet (2.16.1: Flanken als Treppen)."""
import os
from pathlib import Path

import numpy as np
import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from PySide6 import QtGui, QtWidgets  # noqa: E402

DATA = Path(__file__).parent / "data"


def picture(x, y, xr, yr, *, full=False, size=(1100, 500), **kw):
    """(Graubild, Zahl der gezeichneten Punkte); ``full`` zeichnet wie pyqtgraph alle."""
    import pyqtgraph as pg

    from peakwerk import plot as module

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = pg.PlotWidget()
    w.resize(*size)
    item = w.plot(x, y, **kw)
    w.setXRange(*xr, padding=0)
    w.setYRange(*yr, padding=0)
    w.show()
    app.processEvents()
    with pytest.MonkeyPatch.context() as m:
        if full:  # die Zeichenfunktion selbst zu tauschen wirkt nicht: Qt merkt sie sich
            m.setattr(module, "_visible", lambda curve, view, scale: (curve.xData, curve.yData))
            m.setattr(module, "_pieces", lambda curve, x, y: [pg.arrayToQPath(x, y, connect=curve.opts["connect"])])
            m.setattr(module, "DENSE", float("inf"))
        item.curve._drawn = None
        im = w.grab().toImage().convertToFormat(QtGui.QImage.Format.Format_Grayscale8)
    a = np.frombuffer(im.constBits(), np.uint8).reshape(im.height(), im.bytesPerLine()).astype(int)
    drawn = len(item.curve._drawn[3]["xData"])
    assert not full or drawn == len(x)
    assert len(item.curve.getData()[0]) == len(x)  # die Kurve selbst behält alle Punkte
    w.close()
    w.deleteLater()
    return a, drawn


def test_thin_behaelt_spitzen_an_ihrer_stelle():
    from peakwerk.plot import thin

    y = np.random.default_rng(1).normal(size=10_000)
    columns = np.arange(10_000) // 50
    k = thin(y, columns)
    assert len(k) <= 800 and k[0] == 0 and k[-1] == 9999 and (np.diff(k) > 0).all()
    assert {int(y.argmax()), int(y.argmin())} <= set(k)
    assert len(thin(np.zeros(10_000), columns)) == 400  # Ebene: nur erster und letzter Punkt je Spalte
    # Hin- und Rücklauf (CV) derselben Spalte sind getrennte Stücke
    assert list(thin(np.array([0, 5, 1, 9, 2.0]), np.array([1, 1, 2, 1, 1]))) == [0, 1, 2, 3, 4]


@pytest.mark.parametrize("window", [(-1, 11), (0.5, 8), (6.9, 7.5)])
@pytest.mark.parametrize("width", [1, 1.3])
def test_kurve_sieht_aus_wie_voll_gezeichnet(window, width):
    import pyqtgraph as pg

    from peakwerk.nmr import core

    s = core.load(DATA / "ibuprofen_1h")
    top = s.real[(s.ppm > window[0]) & (s.ppm < window[1])].max()
    args = s.ppm, s.real, window, (-0.05 * top, top)
    full, _ = picture(*args, full=True, pen=pg.mkPen("#1254b1", width=width))
    ours, n = picture(*args, pen=pg.mkPen("#1254b1", width=width))
    assert n < 10_000
    # ohne die Grundlinie, die mit allen Punkten durch Überzeichnen dicker wird; mit „peak“ wichen 41 bis 79 % ab
    ours, full = ours[:420], full[:420]
    assert (abs(ours - full) > 40).sum() < 0.2 * (full < 200).sum()


def test_luecken_striche_und_schleifen():
    """Lücken bleiben Lücken, im Strichspektrum bleibt der höchste Strich, eine CV-Schleife behält beide Äste."""
    import pyqtgraph as pg

    x = np.linspace(0, 10, 40_000)
    y = np.sin(x)
    y[15_000:25_000] = np.nan
    pen = pg.mkPen("k", width=2)
    gap, n = picture(x, y, (0, 10), (-1.1, 1.1), pen=pen)
    full, _ = picture(x, y, (0, 10), (-1.1, 1.1), pen=pen, full=True)
    assert n < 10_000 and (abs(gap - full) > 60).mean() < 0.001

    mz = np.repeat(np.sort(np.random.default_rng(1).uniform(100, 1000, 50_000)), 2)
    height = np.zeros(100_000)
    height[1::2] = 1
    height[50_001] = 100
    sticks, n = picture(mz, height, (100, 1000), (0, 110), pen=pen, connect="pairs")
    full, _ = picture(mz, height, (100, 1000), (0, 110), pen=pen, connect="pairs", full=True)
    assert n < 10_000 and (abs(sticks - full) > 60).mean() < 0.002

    t = np.linspace(0, 2 * np.pi, 40_000)
    loop, n = picture(np.cos(t), np.sin(t), (-1.1, 1.1), (-1.1, 1.1), pen=pen)
    full, _ = picture(np.cos(t), np.sin(t), (-1.1, 1.1), (-1.1, 1.1), pen=pen, full=True)
    assert n < 15_000 and (abs(loop - full) > 60).mean() < 0.001


def test_verrauschte_kurve_zeichnet_schnell():
    """60 000 verrauschte Punkte mit 1,3 px Linie brauchten je Bild über 1 s (Chromatogramm, PXRD, Raman)."""
    import time

    import pyqtgraph as pg

    rng = np.random.default_rng(1)
    start = time.perf_counter()
    picture(np.arange(60_000.0), rng.normal(size=60_000), (0, 60_000), (-4, 4), pen=pg.mkPen("b", width=1.3))
    assert time.perf_counter() - start < 1.5  # zwei Bilder samt Fenster, hier 0,1 s


def test_export_zeichnet_feiner():
    import pyqtgraph as pg

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    plot = pg.PlotWidget()
    plot.resize(300, 200)
    item = plot.plot(np.linspace(0, 1, 200_000), np.random.default_rng(1).normal(size=200_000))
    plot.show()

    def points():
        app.processEvents()
        plot.grab()
        return len(item.curve._drawn[3]["xData"])

    screen = points()
    plot.resize(600, 200)  # breiteres Fenster, gleicher Bereich: gleich nachziehen, sonst bliebe es grob
    assert points() > 1.5 * screen
    screen = points()
    item.curve.setExportMode(True, {"resolutionScale": 4})
    assert points() > 5 * screen
    item.curve.setExportMode(False)
    assert points() == screen
    plot.close()
    plot.deleteLater()


def test_rechtsklickmenue_entsteht_erst_beim_ersten_mal():
    from peakwerk.plot import make_plot

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w, vb = make_plot("x")
    assert vb.menu is None
    menu = vb.getMenu(None)
    assert menu is vb.menu and vb.getMenu(None) is menu and vb.getContextMenus(None) == menu.actions()
    w.deleteLater()


def test_punktwolke_wird_beim_zoomen_nicht_neu_gesetzt():
    import pyqtgraph as pg

    from peakwerk import plot as module  # noqa: F401  (greift in pyqtgraph ein)

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = pg.PlotWidget()
    w.setLogMode(y=True)
    item = w.plot(np.arange(3000.0), np.arange(1.0, 3001), pen=None, symbol="o")
    w.show()
    app.processEvents()
    calls = []
    item.scatter.setData = lambda *a, **k: calls.append(1)
    w.setYRange(0, 2, padding=0)
    w.setXRange(100, 200, padding=0)
    app.processEvents()
    assert not calls and len(item.scatter.data) == 3000
    w.close()
    w.deleteLater()
