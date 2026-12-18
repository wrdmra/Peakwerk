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
