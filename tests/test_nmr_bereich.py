"""Wechsel zwischen 1H und 13C: der sichtbare Bereich muss das ganze neue Spektrum zeigen (Fehler im Video vom 18.12.2026:
clipToView ließ autoRange nur den alten Ausschnitt sehen, das 13C-Spektrum erschien leer)."""
import os
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from PySide6 import QtWidgets

from peakwerk.nmr.view import NmrView

DATA = Path(__file__).parent / "data"


def test_wechsel_1h_13c_zeigt_ganzes_spektrum():
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = NmrView()
    v.open_path(DATA / "ibuprofen_1h")
    v.open_path(DATA / "ibuprofen_13c")
    rows = {s.spec.nucleus: i for i, s in enumerate(v.sets) if hasattr(s, "spec")}
    assert {"1H", "13C"} <= set(rows)
    for _ in range(2):
        for nuc in ("1H", "13C", "1H", "13C"):
            v.list.setCurrentRow(rows[nuc])
            app.processEvents()
            ppm = v.ds.spec.ppm
            x0, x1 = sorted(v.vb.viewRange()[0])
            assert x0 <= float(ppm.min()) + 0.1 * (ppm.max() - ppm.min())
            assert x1 >= float(ppm.max()) - 0.1 * (ppm.max() - ppm.min())


def test_zoom_laesst_kurve_sichtbar():
    """pyqtgraph-clipToView setzt aufsteigendes x voraus, die ppm-Achse fällt: nach dem Zoomen blieben 2 Punkte (Video 17:14)."""
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = NmrView()
    v.open_path(DATA / "ibuprofen_1h")
    app.processEvents()
    for lo, hi in ((6.4, 8.8), (0.0, 2.0), (-0.5, 10.5)):
        v.vb.setXRange(lo, hi, padding=0)
        v._fit_y()
        app.processEvents()
        x, y = v.curve.getData()
        assert ((x >= lo) & (x <= hi)).sum() > 50
