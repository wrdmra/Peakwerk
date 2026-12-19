from pathlib import Path
import pytest
from PySide6 import QtWidgets
from peakwerk.cif.view import CifView
from peakwerk.nmr import karplus
DATA=Path(__file__).parent/'data/cif'


def test_karplus():
    app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v=CifView(); v.open_path(DATA/'sucrose.cif')
    assert v.tors_table.columnCount()==6
    rows=[r for r in range(v.tors_table.rowCount()) if v.tors_table.item(r,5).text()]
    assert rows
    for r in rows:
        angle=float(v.tors_table.item(r,4).text()); j=float(v.tors_table.item(r,5).text())
        assert j==pytest.approx(karplus.karplus(angle),abs=.025)
    assert '7.76' in v.tors_table.horizontalHeaderItem(5).toolTip()
    v.open_path(DATA/'test.cif')
    if 'H' not in v.struct.elements:
        assert all(not v.tors_table.item(r,5).text() for r in range(v.tors_table.rowCount()))
