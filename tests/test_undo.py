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
