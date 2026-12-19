import os
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
import numpy as np
from PySide6 import QtWidgets
from peakwerk import peakfit

def test_dialog_fit_selection_and_state(tmp_path):
    from peakwerk.raman.view import RamanView
    app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    path=tmp_path/"raman.csv"
    x=np.linspace(200,300,401)
    y=.05+peakfit._profile(x,241,7,.2,"voigt")+.8*peakfit._profile(x,252,7,.3,"voigt")
    np.savetxt(path,np.column_stack((x,y)),delimiter=",",header="cm-1,Intensity",comments="")
    v=RamanView()
    v.use_base.setChecked(False)
    v.open_path(path)
    d=v.open_deconvolution()
    d.nmax.setValue(3)
    d.fit()
    assert d.result.n==2
    assert d.ranking.rowCount()==3
    d.select_model(1)
    assert d.table.rowCount()==d.result.ranking[1].n
    state=v.state()
    restored=RamanView()
    restored.restore(state,path)
    other=restored.open_deconvolution()
    assert other.table.rowCount()==d.table.rowCount()
    d.close()
    other.close()
