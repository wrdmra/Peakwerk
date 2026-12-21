"""IR-Ansicht: „Referenz abziehen“ zeichnet die Differenz Probe − k·Referenz."""
import os
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
import numpy as np
from PySide6 import QtWidgets

from peakwerk.ir.view import IrView

DATA = Path(__file__).parent / "data" / "ir"


def test_differenz_mit_referenz():
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = IrView()
    v.open_path(DATA / "aceton.jdx")
    v.set_reference(DATA / "ethanol.jdx")
    assert len(v.diff_curve.getData()[0] if v.diff_curve.getData()[0] is not None else []) == 0  # aus
    v.diff_cb.setChecked(True)
    x, y = v.diff_curve.getData()
    assert x is not None and len(x) > 100 and np.all(np.isfinite(y))
    assert "Differenz (grün)" in v.compare.text()
    v.diff_k.setValue(0.5)
    assert "0.500" in v.compare.text() or "0,500" in v.compare.text()
    v.diff_cb.setChecked(False)
    assert v.diff_curve.getData()[0] is None or len(v.diff_curve.getData()[0]) == 0


def test_differenz_zoom_text_und_ladefehler(tmp_path, monkeypatch):
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    monkeypatch.setattr(QtWidgets.QMessageBox, "warning", lambda *a: None)
    v = IrView()
    v.open_path(DATA / "aceton.jdx")
    v.set_reference(DATA / "ethanol.jdx")
    v.diff_cb.setChecked(True)
    v.vb.setXRange(1600, 1800, padding=0)
    v.diff_k.setValue(0.7)
    assert max(v.vb.viewRange()[0]) < 2000  # Faktor ändern lässt den Zoom stehen
    v.diff_cb.setChecked(False)
    assert "Differenz" not in v.compare.text()
    v.diff_cb.setChecked(True)
    bad = tmp_path / "kurz.csv"
    bad.write_text("x;y\n1;2\n")
    v.open_path(bad)
    assert v.diff_curve.getData()[0] is None or not len(v.diff_curve.getData()[0])


def test_atr_gruppen_auch_mit_basislinie_aus_rohmessung():
    from peakwerk import baseline
    from peakwerk.ir import analyze_arrays, irlib

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    cfg = {"method": "arpls", "lam": 1e7}
    v = IrView()
    v.open_path(DATA / "aceton.jdx")
    v.atr.setChecked(True)
    v.baseline_config = cfg
    v.analyse()
    x, y, meta = irlib.load(str(DATA / "aceton.jdx"))
    raw = analyze_arrays(x, baseline.subtract(x, y, **cfg)[0].tolist(), meta, v.prom.value())
    assert v.res["groups"] == raw["groups"]
