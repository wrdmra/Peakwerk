"""MS-Ansicht: berechnetes Isotopenmuster als Stabreihe, Umschalter und Sitzung."""
from PySide6 import QtWidgets

from peakwerk.ms import core


def _view():
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk.ms.view import MsView
    return MsView()


def test_isotopenmuster_schalter_und_sitzung():
    v = _view()
    v.formula.setText("C13H18O2")
    v.adduct.setCurrentText("[M+Na]+")
    v.calculate()
    f = core.parse_formula("C13H18O2")
    expect = core.mz(f, "[M+Na]+")
    x = list(v.sticks.opts["x"])
    assert x and abs(x[0] - expect) < 1e-3
    v.show_iso.setChecked(False)
    assert len(v.sticks.opts["x"]) == 0
    s = v.state()
    assert s["iso"] is False
    w = _view()
    w.restore(s, None)
    assert not w.show_iso.isChecked() and len(w.sticks.opts["x"]) == 0
    w.show_iso.setChecked(True)
    assert abs(list(w.sticks.opts["x"])[0] - expect) < 1e-3
