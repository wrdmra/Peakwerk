from PySide6 import QtWidgets
from peakwerk.tabledialog import dosy_dialog
from test_dosy_map import mixture, DELTA, BIG


def test_panel_roundtrip(tmp_path):
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    spec, signals = mixture(True)
    dialog = dosy_dialog(); dialog.show()
    panel = dialog.map_panel
    panel.set_source(lambda: (spec,[p for p,_ in signals]+[4],DELTA,BIG))
    panel.calculate()
    assert panel.table.rowCount() == 5
    assert panel.components.rowCount() == 2
    panel.table.selectRow(4)
    assert len(panel.decay.listDataItems()) == 2
    assert panel.image.image is not None
    panel.window.setValue(.07)
    panel.log.setChecked(True)
    state = dialog.state()
    other = dosy_dialog(); other.restore(state)
    assert other.state() == state
    panel.save_csv(tmp_path/'dosy.csv')
    assert 'ppm' in (tmp_path/'dosy.csv').read_text(encoding='utf-8-sig')
    panel.export_image(tmp_path/"dosy.png")
    assert (tmp_path/"dosy.png").stat().st_size>100
    dialog.close(); other.close()


def test_session_roundtrip(tmp_path):
    from peakwerk.app import MainWindow
    from peakwerk import session
    from peakwerk.nmr.core import Peak
    from test_werkzeuge_messdaten import synthetic_dosy
    import numpy as np
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.views[0].open_path(synthetic_dosy(tmp_path))
    ds = w.views[0].ds
    peak = float(ds.spec.ppm[np.argmax(ds.spec.real)])
    ds.peaks = [Peak(peak, float(ds.spec.real.max()))]
    w._tool('dosy_dialog')
    panel = w._tool_dialog.map_panel
    panel.model.setCurrentIndex(1)
    panel.window.setValue(.035)
    panel.tolerance.setValue(.15)
    panel.calculate()
    assert panel.table.rowCount()==1 and panel.image.image is not None
    assert panel.selected == peak
    state = panel.state()
    path = tmp_path/'dosy.aprog'
    session.save(w,path)
    other = MainWindow()
    assert session.load(other,path)==[]
    other._tool('dosy_dialog')
    assert other._tool_dialog.map_panel.state()==state
    w._saved=w._state(); w.close()
    other._saved=other._state(); other.close()
