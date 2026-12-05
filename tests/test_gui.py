"""Rauchtest der Oberfläche (ohne Bildschirm)."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pathlib import Path  # noqa: E402

from PySide6 import QtWidgets  # noqa: E402

from aprogram.app import MainWindow  # noqa: E402

DATA = Path(__file__).parent / "data"


def test_open_and_analyse(tmp_path):
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.open_path(DATA)
    v = w.views[0]
    assert len(v.sets) == 4
    v.list.setCurrentRow(2)  # COSY
    assert v.center.currentIndex() == 1 and v.panel2d.proj[0] is not None  # 1H der Probe als Projektion
    v.panel2d._pick()
    assert len(v.panel2d.ds.peaks) >= 8
    v.panel2d._wheel(120)
    v.list.setCurrentRow(1)
    v.vb.mode = "mult"
    v._range(2.40, 2.50)
    v.vb.mode = "integral"
    v._range(0.86, 0.95)
    v._pick()
    v.ph0.setValue(10)
    assert v.ds.mults[0].kind == "d" and v.ds.integrals and v.ds.peaks
    csv = tmp_path / "ir.csv"
    csv.write_text("x,y\n" + "\n".join(f"{400 + 2 * i},{1.0 if abs(400 + 2 * i - 1715) > 10 else 0.2}" for i in range(1800)))
    w.open_path(csv)
    w.views[1].analyse()
    assert w.views[1].res["peaks"]
    app.processEvents()


def test_auto_and_sample_assignment():
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.open_path(DATA)
    v = w.views[0]
    v.list.setCurrentRow(1)  # 1H
    v._auto()
    assert [m.kind for m in v.ds.mults] == ["d", "d", "q", "d", "m", "d", "d"]
    assert "0.90 (d, J = 6.6 Hz, 6H)" in v.report.toPlainText()
    v.assign_sample()
    r = v._dialog.r
    assert "COSY" in r.used and len(r.carbons) >= 9
    app.processEvents()
