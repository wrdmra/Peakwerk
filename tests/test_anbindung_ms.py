import numpy as np
import pytest
from PySide6 import QtWidgets
from peakwerk.ms.view import MsView
from peakwerk.ms import core, kendrick, adducts


def test_kendrick_adduct(tmp_path):
    app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    neutral=core.mass(core.parse_formula('C6H12O')); m=adducts.mz(neutral,'[M+H]+')
    masses=[m+j*kendrick.CH2 for j in range(3)]
    x=np.arange(m-1,masses[-1]+1,.002); y=sum(np.exp(-((x-a)/.008)**2) for a in masses)
    path=tmp_path/'ms.csv'; np.savetxt(path,np.c_[x,y],delimiter=',')
    v=MsView(); v.open_path(path); d=v.kendrick_dialog()
    assert len(d.groups)==1 and len(d.groups[0])==3
    assert d.defects[0]==pytest.approx(kendrick.kendrick_defect(d.masses[0]),abs=1e-8)
    d.select_peak(0); assert v.peak_t.currentRow()>=0
    v.formula.setText('C6H12O'); v.adduct.setCurrentText('[M+H]+'); v.found.setText(str(m)); v.calculate()
    assert '[M+H]+' in v.explanation.text()
    v.search(); assert any('[M+H]+' in v.cand_t.item(r,5).text() for r in range(v.cand_t.rowCount()))
    d.base.setValue(28.0313); d.nominal.setValue(28)
    other=MsView(); other.restore(v.state(),path); assert other.kendrick_dialog().base.value()==pytest.approx(28.0313)
    empty=MsView().kendrick_dialog(); assert not empty.masses
