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


def test_hkl_grosse_zelle_und_referenz_ausserhalb_des_messbereichs(tmp_path):
    from peakwerk.xrd import lattice

    tt = np.arange(5, 40, 0.02)
    peak = lambda x, pos, h: h * np.exp(-4 * np.log(2) * ((x - pos) / 0.1) ** 2)  # noqa: E731
    hoch = lattice.two_theta(0, 0, 9, 8, 9, 25, 1.540598)
    np.savetxt(tmp_path / "m.xy", np.c_[tt, 10 + peak(tt, 10, 1000) + peak(tt, hoch, 600)])
    lang = np.arange(5, 80, 0.02)
    np.savetxt(tmp_path / "r.xy", np.c_[lang, 10 + peak(lang, 10, 1000) + peak(lang, 60, 500)])
    v = _view()
    v.open_path(tmp_path / "m.xy")
    v.set_reference(tmp_path / "r.xy")
    assert [m.found is not None for m in v.matches] == [True]
    v.set_cell((8, 9, 25, 90, 90, 90))
    spalte = _spalten(v).index("hkl")
    assert v.table.item(v.table.rowCount() - 1, spalte).text() == "(009)"
