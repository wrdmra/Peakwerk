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
