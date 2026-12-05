"""Beschriftung in festen Zeilen (wie MestReNova) und Zoom wie TopSpin."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pathlib import Path  # noqa: E402

import pyqtgraph as pg  # noqa: E402
from PySide6 import QtCore, QtWidgets  # noqa: E402

from aprogram.app import MainWindow  # noqa: E402
from aprogram.plot import spread  # noqa: E402

DATA = Path(__file__).parent / "data"


def test_spread():
    assert spread([0, 50], 10) == [0, 50]
    assert spread([0, 1, 2], 10) == [-9, 1, 11]  # um den Mittelwert zentriert
    out = spread([0, 5, 100, 104, 108], 10)
    assert all(b - a >= 10 - 1e-9 for a, b in zip(out, out[1:]))


def test_nmr_rows_and_zoom():
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.resize(1400, 900)
    w.show()
    w.open_path(DATA)
    v = w.views[0]
    v.list.setCurrentRow(1)  # 1H
    v._auto()
    v._auto_integrals()
    v._pick()
    v.vb.autoRange()
    app.processEvents()
    texts = [t for t in v._ann if isinstance(t, pg.TextItem)]
    red = [t for t in texts if t.color.name() == "#9f2f2d"]
    green = [t for t in texts if t.color.name() == "#346538"]
    # Peak-Werte und Integralwerte stehen je in einer Zeile, ohne Überlappung
    assert red and len({round(t.pos().y(), 6) for t in red}) == 1
    assert len(green) == len(v.ds.integrals) and len({round(t.pos().y(), 6) for t in green}) == 1
    px = abs(v.vb.viewPixelSize()[0])
    xs = sorted(t.pos().x() for t in red)
    assert all(b - a >= 12 * px * 0.999 for a, b in zip(xs, xs[1:]))
    # keine grünen Integralkurven und keine Balken über die ganze Höhe
    assert not [o for o in v._overlay if isinstance(o, pg.LinearRegionItem)]
    # Integralwerte unter der Basislinie, Peak-Werte über dem höchsten Signal
    (_, _), (y0, y1) = v.vb.viewRange()
    assert all(t.pos().y() < 0 for t in green) and all(t.pos().y() > v.ds.spec.real.max() for t in red)
    # Zoom nur in x: die Höhe passt sich dem sichtbaren Bereich an
    v.vb.setXRange(0.7, 1.1, padding=0)
    v._fit_y()
    (_, _), (z0, z1) = v.vb.viewRange()
    sl = v.ds.spec.window(0.7, 1.1)
    assert z1 > v.ds.spec.real[sl].max() and z1 - z0 < 3 * v.ds.spec.real[sl].max()
    # Mausrad: Intensität um die Basislinie, y = 0 bleibt an derselben Stelle
    before = (0 - z0) / (z1 - z0)

    class Wheel:  # nur, was wheelEvent liest
        def modifiers(self):
            return QtCore.Qt.KeyboardModifier.NoModifier

        def delta(self):
            return 120

        def accept(self):
            pass

    v.vb.wheelEvent(Wheel())
    (_, _), (a, b) = v.vb.viewRange()
    assert b < z1 and abs((0 - a) / (b - a) - before) < 1e-6
    # Esc-Modus: zurück zum Zoom
    v._set_mode("integral")
    assert v.vb.mode == "integral"
    v._set_mode("zoom")
    assert v.vb.mode == "zoom" and [a.data() for a in v.modes.actions() if a.isChecked()] == ["zoom"]
