import numpy as np
import pytest
from PySide6 import QtWidgets, QtCore
from peakwerk.chrom import metrics
from peakwerk.chrom.view import ChromView


def test_chrom_metrics(tmp_path):
    app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    t=np.linspace(0,10,2001); y=np.exp(-.5*((t-3)/.1)**2)+.8*np.exp(-.5*((t-6)/.15)**2)
    path=tmp_path/'chrom.csv'; np.savetxt(path,np.c_[t,y],delimiter=',',header='Time/min,Signal',comments='')
    v=ChromView(); v.open_path(path)
    v.table.selectRow(0)
    assert v.selected_metrics()['k′']=='–'
    v.t0.setValue(1)
    m=v.selected_metrics(); p=v.peaks[0]
    assert float(m['k′'])==pytest.approx(metrics.capacity_factor(p.rt,1),rel=.001)
    assert float(m['N'])==pytest.approx(metrics.plates_half_height(p.rt,2.355*.1),rel=.03)
    v.width_method.setCurrentIndex(1)
    assert float(v.selected_metrics()['N'])==pytest.approx(metrics.plates_tangent(p.rt,.4),rel=.03)
    v.table.selectionModel().select(v.table.model().index(1,0),QtCore.QItemSelectionModel.SelectionFlag.Select | QtCore.QItemSelectionModel.SelectionFlag.Rows)
    assert float(v.selected_metrics()['α'])==pytest.approx(metrics.selectivity(3,6,1),rel=.001)
    other=ChromView(); other.restore(v.state(),path); assert other.t0.value()==1 and other.width_method.currentIndex()==1
    other.restore({},None); assert other.t0.value()==0
