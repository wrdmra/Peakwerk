import os
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pytest
from PySide6 import QtWidgets
from peakwerk.cif import superpose

DATA = Path(__file__).parent / "data" / "cif"

def test_graph_renamed_ethanol():
    a = SimpleNamespace(labels=["C1","C2","O1"], elements=["C","C","O"], xyz=np.array([[0,0,0],[1.5,0,0],[2.2,1.2,0]]))
    order = [2,0,1]
    b = SimpleNamespace(labels=["X","Y","Z"], elements=[a.elements[i] for i in order], xyz=a.xyz[order]+3)
    result = superpose.compare(a,b,by="graph")
    assert result.rmsd < 1e-8
    assert result.pairs == [(0,1),(1,2),(2,0)]
    assert result.unmatched_a == result.unmatched_b == 0

def test_dialog_overlay():
    from peakwerk.cif.view import CifView
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    view = CifView()
    view.open_path(DATA / "sucrose.cif")
    view.rmsd_dialog(DATA / "sucrose.cif", refinement=True)
    d = view._rmsd_dialog
    assert d.table.rowCount() >= 3 and d.geometry.count() == 2
    d.overlay.setChecked(True)
    assert len(view.plot.overlay_xyz)
    d.overlay.setChecked(False)
    assert not len(view.plot.overlay_xyz)
    d.manual()
    assert d.result.rmsd < 1e-8
    d.close()

def test_refinement_esd():
    a = SimpleNamespace(labels=["C1","C2","O1"], elements=["C","C","O"], xyz=np.array([[0.,0,0],[1.5,0,0],[2.2,1.2,0]]))
    b = SimpleNamespace(labels=a.labels, elements=a.elements, xyz=a.xyz.copy())
    b.xyz[1,0] = 1.52
    result = superpose.compare(a,b)
    d = superpose.refinement_differences(a,b,{("C1","C2"):"1.500(2)"},{("C1","C2"):"1.520(2)"},result.pairs)
    row = next(r for r in d[2] if r[0] == "C1–C2")
    assert row[3] == pytest.approx(.02)
    assert row[4] == pytest.approx(.02/(2**.5*.002))

def test_neue_struktur_schliesst_vergleich():
    from peakwerk.cif.view import CifView
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    view = CifView()
    view.open_path(DATA / "sucrose.cif")
    view.rmsd_dialog(DATA / "sucrose.cif")
    d = view._rmsd_dialog
    d.overlay.setChecked(True)
    view.open_path(DATA / "sucrose.cif")
    assert not d.isVisible() and not len(view.plot.overlay_xyz)
