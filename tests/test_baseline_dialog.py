import os
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from pathlib import Path
import numpy as np
from PySide6 import QtWidgets
DATA=Path(__file__).parent/"data"

def test_xrd_vorschau_undo_sitzung():
    from peakwerk.xrd.view import XrdView
    app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v=XrdView()
    path=DATA/"xrd/XRD-918-16_10.xrdml"
    v.open_path(path)
    original=v.y.copy()
    d=v.open_baseline()
    d.method.setCurrentIndex(d.method.findData("poly"))
    d.preview()
    assert len(d.base_curve.getData()[0])==len(original)
    assert np.array_equal(v.y,original)
    d.apply()
    assert not np.array_equal(v.y,original)
    state=v.state()
    restored=XrdView()
    restored.restore(state,path)
    assert np.allclose(restored.y,v.y)
    v.baseline_undo.undo()
    assert np.array_equal(v.y,original)

def test_ir_basislinie_sitzung():
    from peakwerk.ir.view import IrView
    app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    path=DATA/"ir/aceton.jdx"
    v=IrView()
    v.open_path(path)
    before=np.asarray(v.curve.getData()[1]).copy()
    d=v.open_baseline()
    d.method.setCurrentIndex(d.method.findData("poly"))
    d.preview()
    d.apply()
    after=np.asarray(v.curve.getData()[1]).copy()
    assert not np.allclose(before,after)
    restored=IrView()
    restored.restore(v.state(),path)
    assert np.allclose(restored.curve.getData()[1],after)
    v.baseline_undo.undo()
    assert np.allclose(v.curve.getData()[1],before)

def test_ir_analyse_nach_korrektur(tmp_path):
    from peakwerk.ir.view import IrView
    app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v=IrView()
    v.open_path(DATA/"ir/aceton.jdx")
    v.analyse()
    assert v.res
    d=v.open_baseline()
    d.method.setCurrentIndex(d.method.findData("poly"))
    d.apply()
    assert v.res and v.baseline_config
    v.baseline_undo.undo()
    assert v.res and v.baseline_config is None
