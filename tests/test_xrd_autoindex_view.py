import numpy as np
from PySide6 import QtWidgets
from peakwerk.xrd.view import XrdView
from test_xrd_autoindex import pattern


def test_autoindex_dialog(tmp_path):
    app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v=XrdView()
    tt=pattern('cubic',(5.64,)*3,'F',noise=0)[:10]
    v.tt=np.arange(10,tt[-1]+1,.01); v.y=np.full_like(v.tt,5.)
    for t in tt: v.y+=1000*np.exp(-.5*((v.tt-t)/.04)**2)
    v.analyse()
    dialog=v.autoindex_dialog()
    for name,w in dialog.systems.items(): w.setChecked(name=='cubic')
    dialog.calculate()
    from time import monotonic,sleep
    limit=monotonic()+15
    while dialog.running and monotonic()<limit:
        app.processEvents(); sleep(.01)
    assert not dialog.running and dialog.results
    dialog.table.selectRow(0); dialog.accept_cell()
    assert v.cell and v.spacegroup=='F m -3 m'
    assert v.table.item(0,7).text()=='(111)'
    other=XrdView(); other.tt=v.tt; other.y=v.y; other.analyse(); other.restore(v.state(),None)
    assert other.spacegroup==v.spacegroup and other.cell==v.cell
    other.set_cell(v.cell,spacegroup='P m -3 m'); assert other.spacegroup=='P m -3 m'
    dialog.close(); v.close(); other.close()


def test_reference_spacegroup_and_field():
    from pathlib import Path
    from PySide6 import QtCore
    from peakwerk.xrd.lattice import two_theta
    app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v=XrdView()
    v.set_reference(Path(__file__).parent/'data/cif/sucrose.cif')
    assert v.ref_spacegroup=='P 1 21 1'
    cell=(5.64,)*3+(90,)*3
    angle=two_theta(1,0,0,*cell[:3],1.540598,*cell[3:])
    v.tt=np.arange(angle-1,angle+1,.01); v.y=5+1000*np.exp(-.5*((v.tt-angle)/.04)**2); v.analyse()
    v.set_cell(cell); assert v.table.item(0,7).text()=='(100)'
    seen=[]
    def enter():
        d=app.activeModalWidget()
        field=d.findChild(QtWidgets.QLineEdit)
        seen.append(field.text()); field.setText('225')
        d.findChild(QtWidgets.QDialogButtonBox).button(QtWidgets.QDialogButtonBox.StandardButton.Ok).click()
    QtCore.QTimer.singleShot(0,enter)
    v.cell_dialog()
    assert seen==['P 1 21 1'] and v.spacegroup=='225'
    assert v.table.item(0,7).text()==''
    v.close()
