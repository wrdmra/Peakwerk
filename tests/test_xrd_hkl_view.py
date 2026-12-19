"""PXRD-Ansicht: hkl-Spalte aus einer Elementarzelle (Vorgabe für die Oberfläche, Tests zuerst; noch nicht gegen eine Lösung geprüft)."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
import numpy as np
from PySide6 import QtWidgets

from peakwerk.xrd.view import XrdView

NACL = (5.6402, 5.6402, 5.6402, 90.0, 90.0, 90.0)
LAGEN = (27.37, 31.71, 45.45, 53.86, 56.47, 66.22)  # Cu Kα, (111) (200) (220) (311) (222) (400)


def _view():
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = XrdView()
    v.tt = np.linspace(20, 80, 6000)
    y = np.full_like(v.tt, 5.0)
    for c in LAGEN:
        y += 1000 * np.exp(-0.5 * ((v.tt - c) / 0.1) ** 2)
    v.y = y
    v.analyse()
    return v


def _spalten(v):
    return [v.table.horizontalHeaderItem(c).text() for c in range(v.table.columnCount())]


def test_ohne_zelle_keine_hkl_spalte():
    v = _view()
    assert "hkl" not in _spalten(v)


def test_zelle_fuegt_hkl_spalte_hinzu_und_entfernt_sie_wieder():
    v = _view()
    v.set_cell(NACL)
    kopf = _spalten(v)
    assert kopf[-1] == "hkl"
    zellen = [v.table.item(r, len(kopf) - 1).text() for r in range(v.table.rowCount())]
    assert zellen == ["(111)", "(200)", "(220)", "(311)", "(222)", "(400)"]
    v.set_cell(None)
    assert "hkl" not in _spalten(v)


def test_nicht_passende_zelle_laesst_zellen_leer():
    v = _view()
    v.set_cell((3.0, 3.0, 3.0, 90.0, 90.0, 90.0))
    kopf = _spalten(v)
    assert kopf[-1] == "hkl"
    zellen = [v.table.item(r, len(kopf) - 1).text() for r in range(v.table.rowCount())]
    assert zellen.count("") + zellen.count("–") >= 3  # die meisten Reflexe passen nicht


def test_zelle_steht_in_der_sitzung():
    v = _view()
    v.set_cell(NACL)
    s = v.state()
    w = _view()
    w.restore(s, None)
    assert _spalten(w)[-1] == "hkl"
