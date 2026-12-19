import os
from pathlib import Path
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PySide6 import QtCore, QtWidgets
from peakwerk import session
from peakwerk.app import MainWindow
from peakwerk.tabledialog import dosy_dialog, calibration_dialog, arrhenius_dialog
from peakwerk.ir.view import IrView
from peakwerk.xrd.view import XrdView
from peakwerk.nmr.view2d import Nmr2DPanel, Dataset2D
from peakwerk.nmr import core2d

DATA = Path(__file__).parent / "data"


@pytest.fixture
def app():
    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


def test_ir_differenz(app):
    view = IrView()
    view.open_path(DATA / "ir/aceton.jdx")
    view.set_reference(DATA / "ir/ethanol.jdx")
    view.diff_k.setValue(0.75)
    view.diff_cb.setChecked(True)
    state = view.state()
    restored = IrView()
    restored.restore(state, view.path, view.ref)
    assert restored.state() == state
    assert restored.diff_curve.getData()[0] is not None


def test_wh(app):
    view = XrdView()
    view.open_path(DATA / "xrd/XRD-918-16_10.xrdml")
    assert view.table.rowCount()
    item = view.table.item(0, 6)
    item.setCheckState(QtCore.Qt.CheckState.Unchecked if item.checkState() == QtCore.Qt.CheckState.Checked else QtCore.Qt.CheckState.Checked)
    state = view.state()
    assert state["wh_selection"] is not None
    other = XrdView()
    other.restore(state, view.path)
    assert other.state() == state


@pytest.mark.parametrize("factory", [dosy_dialog, calibration_dialog, arrhenius_dialog])
def test_tabellendialog(app, factory):
    d = factory()
    d.set_rows([(1, 2), (3, 4), (5, 6)])
    d.table.setItem(4, 0, QtWidgets.QTableWidgetItem("2,2"))
    other = factory()
    other.restore(d.state())
    assert other.state() == d.state()


def test_sitzung(app, tmp_path):
    w = MainWindow()
    w._tool("calibration_dialog")
    w._tool_dialog.set_rows([(1, 2), (3, 4)])
    w._tool_dialog.close()
    expected = w.table_tool_state()
    filename = tmp_path / "test.aprog"
    session.save(w, filename)
    assert session.load(w, filename) == []
    assert w.table_tool_state() == expected
    state = session.to_dict(w, tmp_path)
    assert "language" not in state
    state.pop("table_tools")
    state["ir"].pop("diff")
    state["xrd"].pop("wh_selection")
    import json
    filename.write_text(json.dumps(state), encoding="utf-8")
    assert session.load(w, filename) == []
    assert w.table_tool_state() == {}
    w._saved = w._state()
    w.close()


def test_ir_undo(app):
    view = IrView()
    view.open_path(DATA / "ir/aceton.jdx")
    view.analyse()
    assert view.res is not None
    count = len(view.res["peaks"])
    view.peaks.selectRow(0)
    view._delete_peaks()
    assert len(view.res["peaks"]) == count - 1
    view.undo_stack.undo()
    assert len(view.res["peaks"]) == count
    view.undo_stack.redo()
    assert len(view.res["peaks"]) == count - 1


def test_2d_undo(app):
    panel = Nmr2DPanel()
    ds = Dataset2D(core2d.load(DATA / "ibuprofen_cosy"))
    panel.show(ds, None, None)
    peak = core2d.CrossPeak(float(ds.spec.f2[0]), float(ds.spec.f1[0]), 1.0, 1.0)
    panel._set_peaks([peak])
    panel._set_peaks([])
    panel.undo_stack.undo()
    assert len(ds.peaks) == 1
    panel.undo_stack.redo()
    assert ds.peaks == []
