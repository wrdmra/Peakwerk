import numpy as np
import pytest
from PySide6 import QtWidgets
from peakwerk.thermal.view import ThermalView
from peakwerk.thermal import kinetics


def test_kinetics(tmp_path):
    app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    t=np.linspace(20,250,501); y=np.exp(-((t-150)/10)**2)
    path=tmp_path/'dsc.csv'; np.savetxt(path,np.c_[t,y],delimiter=',',header='Temp/°C,Heat flow W/g',comments='')
    v=ThermalView(); v.open_path(path); v.endo_up.setChecked(True)
    dialog=v.kinetics_dialog(); dialog.calculate(); assert 'Mindestens 3' in dialog.result.text()
    rates=[5,10,20,40]; temps=[410,420,430,440]
    dialog.set_rows(np.c_[rates,temps]); dialog.calculate()
    assert dialog.fits[0].ea_kj==pytest.approx(kinetics.kissinger(rates,temps).ea_kj)
    assert dialog.fits[1].ea_kj==pytest.approx(kinetics.ozawa(rates,temps).ea_kj)
    assert '±' in dialog.result.text()
    dialog.params['melt'].setValue(80); dialog.params['standard'].setValue(100); dialog.params['cold'].setValue(10)
    dialog.params['filler'].setValue(.2); dialog.calculate_crystallinity()
    assert dialog.crystallinity==pytest.approx(kinetics.crystallinity(80,100,10,.2))
    dialog.set_rows([[5,400],[10,400],[20,410]]); dialog.calculate(); assert 'verschieden' in dialog.result.text()
    other=ThermalView(); other.restore(v.state(),path); assert other.kinetics_dialog().state()==dialog.state()


def test_series_source(tmp_path):
    from peakwerk import series
    app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    parent=QtWidgets.QWidget(); parent.series=series.new()
    for rate,temp in [(5,130),(10,140),(20,150)]:
        parent.series['samples'].append({'template':{'thermal':{'rate':rate}},'results':{'thermal':{'kind':'DSC','events':[['endo',temp-3,temp,temp+3,10]]}}})
    v=ThermalView(); v.setParent(parent); v.kind.setCurrentText('DSC')
    rows,_,_=v._kinetics_rows()
    assert np.asarray(rows)==pytest.approx(np.array([[5,403.15],[10,413.15],[20,423.15]]))
