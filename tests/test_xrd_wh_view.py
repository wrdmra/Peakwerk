"""PXRD-Ansicht: Williamson–Hall-Kachel."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
import numpy as np
from PySide6 import QtWidgets

from peakwerk.xrd.view import XrdView


def test_kachel_williamson_hall():
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = XrdView()
    v.tt = np.linspace(20, 90, 3000)
    y = np.zeros_like(v.tt)
    for c, w in ((28.4, 0.2), (47.3, 0.25), (56.1, 0.28), (69.1, 0.34), (76.4, 0.38)):
        y += 1000 * np.exp(-0.5 * ((v.tt - c) / (w / 2.355)) ** 2)
    v.y = y + 5
    got = []
    v.metrics.set = lambda tiles: got.extend(tiles)
    v.analyse()
    assert len(v.refl) >= 3
    wh = [t for t in got if t[0] == "Williamson–Hall"]
    assert wh and "ε =" in wh[0][1]
