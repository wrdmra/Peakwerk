"""Spektren werden zum Zeichnen ausgedünnt, sehen aber aus wie vollständig gezeichnet (2.16.1: Flanken als Treppen)."""
import os
from pathlib import Path

import numpy as np
import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from PySide6 import QtGui, QtWidgets  # noqa: E402

DATA = Path(__file__).parent / "data"


def test_thin_behaelt_spitzen_an_ihrer_stelle():
    from peakwerk.plot import thin

    rng = np.random.default_rng(1)
    x, y = np.arange(10_000.0), rng.normal(size=10_000)
    for start in (0, 7):
        k = thin(x, y, 50, start)
        assert len(k) < 850 and k[0] == 0 and k[-1] == 9999 and (np.diff(k) > 0).all()
        assert {int(y.argmax()), int(y.argmin())} <= set(k)
    # verschobener Ausschnitt: dieselben Punkte, sonst flimmert die Kurve
    whole = thin(x, y, 50)
    part = thin(x[333:5000], y[333:5000], 50, 333) + 333
    assert set(part[(part >= 400) & (part < 4900)]) == set(whole[(whole >= 400) & (whole < 4900)])
    assert len(thin(x, np.zeros(10_000), 50)) == 400  # Ebene: nur erster und letzter Punkt je Teilstück


@pytest.mark.parametrize("window", [(-1, 11), (0.5, 8), (6.9, 7.5)])
def test_kurve_sieht_aus_wie_voll_gezeichnet(window):
    import pyqtgraph as pg

    from peakwerk.nmr import core
    from peakwerk.plot import SpectrumCurve

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    s = core.load(DATA / "ibuprofen_1h")
    x, y = s.ppm[::-1], s.real[::-1]
    top = y[(x > window[0]) & (x < window[1])].max()

    def picture(cls):
        plot = pg.PlotWidget()
        plot.resize(1100, 500)
        item = cls(x, y, pen=pg.mkPen("#1254b1", width=1.3))
        plot.addItem(item)
        item.setClipToView(cls is SpectrumCurve)
        plot.setXRange(*window, padding=0)
        plot.setYRange(0, top)
        plot.show()
        app.processEvents()
        im = plot.grab().toImage().convertToFormat(QtGui.QImage.Format.Format_Grayscale8)
        a = np.frombuffer(im.constBits(), np.uint8).reshape(im.height(), im.bytesPerLine()).astype(int)
        n = len(item.curve.getData()[0])
        plot.close()
        plot.deleteLater()
        return a, n

    full, _ = picture(pg.PlotDataItem)
    ours, n = picture(SpectrumCurve)
    assert n < 10_000
    # ohne die Grundlinie, die mit allen Punkten durch Überzeichnen dicker wird; mit „peak“ wichen 41 bis 79 % ab
    ours, full = ours[:440], full[:440]
    assert (abs(ours - full) > 40).sum() < 0.2 * (full < 200).sum()


def test_export_zeichnet_feiner():
    import pyqtgraph as pg

    from peakwerk.plot import SpectrumCurve

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    plot = pg.PlotWidget()
    plot.resize(300, 200)
    item = SpectrumCurve(np.linspace(0, 1, 200_000), np.random.default_rng(1).normal(size=200_000))
    plot.addItem(item)
    item.setClipToView(True)
    plot.show()
    app.processEvents()

    def points():
        return len(item.curve.getData()[0])

    screen = points()
    plot.resize(600, 200)  # breiteres Fenster, gleicher Bereich: gleich nachziehen, sonst bliebe es grob
    app.processEvents()
    assert points() > 1.5 * screen
    screen = points()
    item.setExportMode(True, {"resolutionScale": 4})
    assert points() > 5 * screen
    item.setExportMode(False)
    assert points() == screen
    plot.close()
    plot.deleteLater()
