import pytest
"""Jede Methode hat eine Kurzhilfe: vorhanden, nicht leer, höchstens 1200 Zeichen, ohne Platzhalter."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")


def test_alle_methoden_haben_hilfe():
    from peakwerk import hilfe
    from peakwerk.app import MODULES

    namen = {cls.__name__ for cls in MODULES}
    assert set(hilfe.HILFE) == namen
    for name, text in hilfe.HILFE.items():
        assert text.strip(), f"{name}: Text fehlt"
        assert len(text) <= 1200, f"{name}: {len(text)} Zeichen"
        assert "TODO" not in text, name
        assert len(text.strip().splitlines()) >= 4, f"{name}: weniger als 4 Zeilen"


@pytest.mark.slow
def test_f1_zeigt_hilfe(monkeypatch):
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtWidgets

    from peakwerk import app, hilfe

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = app.MainWindow()
    shown = []
    monkeypatch.setattr(QtWidgets.QMessageBox, "information", lambda *a: shown.append(a[2]))
    monkeypatch.setitem(hilfe.HILFE, type(w.tabs.currentWidget()).__name__, "Testtext")
    w.show_help()
    assert shown == ["Testtext"]
