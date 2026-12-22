"""Dialoge „Phasen suchen“ und „Zelle verfeinern“: Rechnung im Thread, Sitzung, Dateiwechsel."""
import os
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
import json

import numpy as np
import pytest
from PySide6 import QtWidgets

from peakwerk.xrd import view as xrd_view

from test_xrd_phases import library, pattern  # noqa: F401


def wait(dialog):
    app = QtWidgets.QApplication.instance()
    end = time.time() + 120
    while dialog.running and time.time() < end:
        app.processEvents()
        time.sleep(0.02)
    assert not dialog.running


@pytest.fixture
def measured(library, tmp_path, monkeypatch):  # noqa: F811
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    monkeypatch.setattr("peakwerk.xrd.fit_views.data_dir", lambda name: tmp_path / name)
    tt, y = pattern(library, {"NaCl": 30, "TiO2": 12})
    path = tmp_path / "gemisch.xy"
    np.savetxt(path, np.column_stack([tt, y]), fmt="%.2f")
    return path, library


def test_phasen_und_verfeinerung_mit_sitzung(measured):
    path, library_dir = measured
    v = xrd_view.XrdView()
    v.open_path(path)
    d = v.phase_dialog()
    d.folder.setText(str(library_dir))
    d.start()
    wait(d)
    assert [r[1] for r in v.phase_state["found"]] == ["NaCl.cif", "TiO2.cif"]
    d.copy()
    assert "NaCl.cif" in QtWidgets.QApplication.clipboard().text()
    d.write_pdf(path.with_suffix(".pdf"))
    assert path.with_suffix(".pdf").stat().st_size > 1000
    d.use_reference()
    assert v.ref_path.name == "NaCl.cif"
    d.use_refine()
    r = v.refine_dialog()
    assert r.cell[0].value() == pytest.approx(5.6402) and r.spacegroup.currentText() == "F m -3 m"
    r.start()
    wait(r)
    result = v.pawley_state["result"]
    assert result["cell"][0] == pytest.approx(5.6402, abs=0.002)
    assert r.refl.rowCount() > 3 and len(r.items[1].getData()[0]) == len(v.tt)
    r.write_pdf(path.with_suffix(".zelle.pdf"))
    r.use_cell()
    assert v.cell[0] == pytest.approx(result["cell"][0])

    state = json.loads(json.dumps(v.state()))
    w = xrd_view.XrdView()
    w.restore(state, path)
    assert w.phase_state["found"] == v.phase_state["found"]
    again = w.refine_dialog()
    assert again.params.rowCount() == r.params.rowCount() and len(again.items[1].getData()[0]) == len(w.tt)
    w.open_path(path)  # neue Messung: keine veralteten Ergebnisse
    assert not w.pawley_state and "found" not in w.phase_state and again.params.rowCount() == 0
    old = {k: v for k, v in state.items() if k not in ("phases", "pawley")}
    xrd_view.XrdView().restore(old, path)


def test_abbrechen(measured):
    path, library_dir = measured
    v = xrd_view.XrdView()
    v.open_path(path)
    r = v.refine_dialog()
    r.spacegroup.setCurrentText("F m -3 m")
    for spin in r.cell[:3]:
        spin.setValue(5.64)
    r.start()
    r.cancel()
    wait(r)
    assert "result" not in v.pawley_state
