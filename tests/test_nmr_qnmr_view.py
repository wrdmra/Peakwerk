"""NMR-Ansicht: qNMR-Gehalt mit Unsicherheit."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from types import SimpleNamespace

from PySide6 import QtWidgets

from peakwerk.nmr.view import NmrView


def test_qnmr_zeigt_unsicherheit():
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = NmrView()
    v.ds = SimpleNamespace(integrals=[(0, 1, 2.0), (2, 3, 1.0)])
    v.q["na"].setValue(2)
    v.q["ns"].setValue(2)
    assert "±" not in v.q_result.text()
    v.q["uia"].setValue(2.0)
    t = v.q_result.text()
    assert "±" in t and "Integral" in t and "100%" in t
    assert "uia" in v.q  # damit in der Sitzung gespeichert
