"""Rückgängig/Wiederholen: Befehlsstapel und NMR-Ansicht."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pathlib import Path  # noqa: E402

from PySide6 import QtCore, QtWidgets  # noqa: E402
from PySide6.QtTest import QTest  # noqa: E402

from peakwerk.undo import UndoStack  # noqa: E402


def test_stapel():
    x = []
    st = UndoStack(limit=3)
    for i in range(5):
        x.append(i)
        st.push(lambda i=i: x.append(i), lambda: x.pop(), f"a{i}")
    assert st.undo() == "a4" and x == [0, 1, 2, 3]
    assert st.redo() == "a4" and x == [0, 1, 2, 3, 4]
    st.undo(); st.undo(); st.undo()
    assert not st.can_undo and st.can_redo  # Grenze 3
    st.redo()
    st.push(lambda: None, lambda: None, "neu")
    assert not st.can_redo
    st.clear()
    assert st.undo() is None and st.redo() is None


def test_nmr_integral_rueckgaengig():
    from peakwerk.nmr.view import NmrView
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = NmrView()
    v.show()
    v.open_path(Path(__file__).parent / "data" / "ibuprofen_1h")
    assert not v.undo_stack.can_undo  # nach dem Laden leer
    v.activateWindow()
    v.setFocus()
    QtWidgets.QApplication.processEvents()
    v.vb.mode = "integral"
    v._range(1.0, 2.0)
    assert len(v.ds.integrals) == 1
    key, mod = QtCore.Qt.Key.Key_Z, QtCore.Qt.KeyboardModifier.ControlModifier
    QTest.keyClick(QtWidgets.QApplication.focusWidget() or v, key, mod)
    QTest.keyRelease(QtWidgets.QApplication.focusWidget() or v, key, mod)
    assert v.ds.integrals == []
    key = QtCore.Qt.Key.Key_Y
    QTest.keyClick(QtWidgets.QApplication.focusWidget() or v, key, mod)
    QTest.keyRelease(QtWidgets.QApplication.focusWidget() or v, key, mod)
    assert len(v.ds.integrals) == 1
    v.vb.mode = "zoom"
    v.close()


def _nmr(*namen):
    from peakwerk.nmr.view import NmrView
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = NmrView()
    for n in namen:
        v.open_path(Path(__file__).parent / "data" / n)
    return v


def test_nmr_undo_bei_doppelt_geladenem_experiment():
    v = _nmr("ibuprofen_1h", "ibuprofen_1h")
    v.list.setCurrentRow(1)
    v._auto()
    v._undo()  # Feldvergleich der Datensätze warf hier ValueError
    assert v.ds is v.sets[1] and v.ds.mults == []


def test_nmr_referenz_verschiebt_alles_und_leert_undo():
    v = _nmr("ibuprofen_1h", "ibuprofen_cosy")
    v.list.setCurrentRow(0)
    v.sets[1].spec.path = v.ds.spec.path.parent / "3"  # gleiche Probe
    v.sets[1].regions = [[7.0, 7.2, 3.0, 3.2, 1.0]]
    v.vb.setXRange(7.0, 7.3, padding=0)
    v._deconvolve()
    n, x = len(v.ds.decon), v.ds.decon[0].ppm
    v._undo()
    assert n and v.ds.decon == []  # Linienzerlegung ist rückgängig zu machen
    v._redo()
    v._shift(0.5)
    assert v.ds.decon[0].ppm == x + 0.5 and v.sets[1].regions[0][:4] == [7.5, 7.7, 3.5, 3.7]
    assert not v.undo_stack.can_undo  # alte Schnappschüsse hätten die alten ppm-Werte


def test_nmr_autophase_und_topspin_phase_rueckgaengig():
    from peakwerk.nmr.view import NmrView
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = NmrView()
    v.open_path(Path(__file__).parent / "data" / "ibuprofen_13c")
    good = v.ds.spec
    assert v._autophase() == "Phase war schon besser, nicht geändert"
    assert v.ds.spec is good and not v.undo_stack.can_undo
    v.ph0.setValue(60)  # von Hand verdreht
    assert v._autophase() == "automatisch gephast"
    auto = v.ph0.value()
    assert abs(auto) < 30
    v._undo()
    assert v.ds.spec.ph0 == v.ph0.value() == 60
    v._redo()
    assert v.ph0.value() == auto
    v._topspin_phase()
    assert v.ds.spec.ph0 == v.ds.spec.ph1 == v.ph0.value() == 0
    v._undo()
    assert v.ph0.value() == auto
