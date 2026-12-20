import numpy as np
import pytest
from PySide6 import QtWidgets
from peakwerk.cv.view import CvView
from peakwerk.cv import randles


def test_diffusion_dialog(tmp_path):
    app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    t=np.linspace(-.2,.8,201); e=np.r_[t,t[::-1]]
    i=np.r_[np.exp(-((t-.35)/.05)**2),-np.exp(-((t[::-1]-.29)/.05)**2)]*1e-5
    file=tmp_path/'cv.csv'; np.savetxt(file,np.c_[e,i],delimiter=',',header='Potential/V,Current/A',comments='')
    v=CvView(); v.open_path(file); dialog=v.diffusion_dialog()
    assert len(dialog.values()) >= 1
    dialog.calculate(); assert 'mindestens' in dialog.result.text().lower()
    rates=np.array([.025,.05,.1,.2]); expected=1e-5
    currents=[randles.peak_current(1,.1,.001/1000,expected,r) for r in rates]
    dialog.params['area'].setValue(.1); dialog.params['conc'].setValue(.001)
    dialog.set_rows(np.c_[rates,currents]); dialog.calculate()
    assert dialog.diffusion == pytest.approx(expected,rel=.001)
    assert 'reversibel' in dialog.result.text()
    other=CvView(); other.restore(v.state(),file); assert other.diffusion_dialog().state()==dialog.state()


def test_multiple_scan_rates(tmp_path):
    app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    t=np.linspace(-.2,.8,201)
    rows=[]
    for rate in (25.,50.,100.):
        e=np.r_[t if not rows else t[1:],t[-2::-1]]
        up=len(e)-200
        i=np.r_[np.exp(-((e[:up]-.35)/.05)**2),-np.exp(-((e[up:]-.29)/.05)**2)]*np.sqrt(rate)*1e-6
        rows.extend(np.c_[e,i,np.full(len(e),rate)])
    path=tmp_path/'rates.csv'; np.savetxt(path,rows,delimiter=',',header='Potential/V,Current/A,Scan rate (mV/s)',comments='')
    v=CvView(); v.open_path(path); d=v.diffusion_dialog()
    assert np.unique(d.values()[:,0])==pytest.approx([.025,.05,.1])
    d.calculate(); assert d.diffusion is not None


@pytest.mark.parametrize("unit,scale,enc", [("A", 1.0, "utf-8"), ("µA", 1e6, "utf-8"), ("µA", 1e6, "cp1252"), ("μA", 1e6, "utf-8"), ("nA", 1e9, "utf-8"), ("mA", 1e3, "utf-8")])
def test_stromeinheit_der_csv(tmp_path, unit, scale, enc):
    """Peakströme aus der CSV werden in A umgerechnet, auch bei nA und cp1252-kodiertem µ."""
    app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    t=np.linspace(-.2,.8,201); e=np.r_[t,t[::-1]]
    i=np.r_[np.exp(-((t-.35)/.05)**2),-np.exp(-((t[::-1]-.29)/.05)**2)]*1e-5
    path=tmp_path/'cv.csv'; np.savetxt(path,np.c_[e,i*scale],delimiter=',',header=f'Potential/V,Current/{unit}',comments='',encoding=enc)
    v=CvView(); v.open_path(path)
    rows,_,_=v._diffusion_rows()
    assert rows[0][1]==pytest.approx(1e-5,rel=.05)
