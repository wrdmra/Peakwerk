"""Mitgeliefertes Beispielprojekt (Hilfe → Beispiel öffnen)."""

from pathlib import Path

import pytest
from PySide6 import QtWidgets

import peakwerk

FOLDER = Path(peakwerk.__file__).parent / "beispiel"


def snapshot():
    return sorted((p.relative_to(FOLDER).as_posix(), p.stat().st_size, p.stat().st_mtime_ns) for p in FOLDER.rglob("*"))


@pytest.mark.slow
def test_beispiel_oeffnen(monkeypatch):
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk import app as main

    warnings = []
    monkeypatch.setattr(QtWidgets.QMessageBox, "warning", lambda *a, **k: warnings.append(a))
    before = snapshot()
    assert sum(size for _n, size, _t in before) < 3_000_000
    w = main.MainWindow()
    try:
        recent = main.settings().value("recent", [], list)
        w.open_example()
        nmr, mol = w.views[0], w.views[16]
        assert not warnings and nmr.ds.spec.nucleus == "1H" and nmr.ds.mults
        assert mol.molecule.formula == "C15H14O6"
        assert w.session_path is None and not w.changed()  # Speichern fragt nach einem eigenen Namen
        assert main.settings().value("recent", [], list) == recent
        # ungesicherte Änderung: vorhandene Nachfrage, „Abbrechen“ lässt alles stehen
        asked = []
        monkeypatch.setattr(QtWidgets.QMessageBox, "question", lambda *a, **k: (
            asked.append(a), QtWidgets.QMessageBox.StandardButton.Cancel)[1])
        w.sample = {"name": "meine Probe"}
        w.open_example()
        assert asked and w.sample == {"name": "meine Probe"} and w.views[0] is nmr
        assert snapshot() == before
    finally:
        w._saved = w._state()
        w.close()
        w.deleteLater()
