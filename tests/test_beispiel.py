"""Mitgeliefertes Beispielprojekt (Hilfe → Beispiel öffnen)."""

from pathlib import Path

import pytest
from PySide6 import QtWidgets

import peakwerk

FOLDER = Path(peakwerk.__file__).parent / "beispiel"


def snapshot():
    return sorted((p.relative_to(FOLDER).as_posix(), p.stat().st_size, p.stat().st_mtime_ns) for p in FOLDER.rglob("*"))


def spalte(view, k):
    return [view.table.item(r, k).text() for r in range(view.table.rowCount())]


def pruefwerte(w):
    """Die Liste in ``docs/VALIDIERUNG.md`` („Endprüfung nach der Installation“); beides zusammen ändern."""
    nmr, ms, xrd, epr, cif = (w.views[i] for i in (0, 2, 6, 10, 13))
    mults = nmr.ds.mults
    assert len(mults) == 13
    # ¹H in DMSO-d6: H2, H3, H4a, H4b, H6/H8 von Epicatechin
    for shift in (4.69, 3.96, 2.64, 2.45, 5.85, 5.67):
        assert min(abs(m.center - shift) for m in mults) < 0.02
    peaks = {round(x): y for x, y in ms.peaks}
    assert (ms.method.currentText(), ms.adduct.currentText(), ms.found.text()) == ("EI", "[M]+", "106.0000")
    assert "+0 u" in ms.result.text() and "found" not in ms.line()  # Nennmassen: keine ppm, keine HRMS-Angabe
    assert max(peaks, key=peaks.get) == 91 and 106 in peaks
    # Quarz (101) 26,64° und (100) 20,86° bei Cu-Kα1
    stark = {float(t): int(i) for t, i in zip(spalte(xrd, 0), spalte(xrd, 2))}
    assert stark[26.62] == 100 and stark[20.84] == 20
    assert float(spalte(epr, 1)[0]) == pytest.approx(2.147, abs=0.001)
    cell = dict(zip(spalte(cif, 0), spalte(cif, 1)))
    assert cell["Raumgruppe"] == "P -1"
    assert [cell[k] for k in ("a / Å", "b / Å", "c / Å")] == ["2.4473(10)", "3.4688(14)", "3.5144(13)"]


@pytest.mark.slow
def test_beispiel_oeffnen(monkeypatch, tmp_path):
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk import app as main, session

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
        assert w.tabs.currentWidget() is nmr  # nicht auf einem leeren Reiter öffnen
        assert mol.molecule.formula == "C15H14O6"
        pruefwerte(w)
        # Projektkopie nimmt beide Dateien eines Bruker-EPR-Spektrums mit
        session.export_project(w, tmp_path / "kopie")
        assert sorted(p.suffix for p in (tmp_path / "kopie").rglob("CuSO4_001.*")) == [".par", ".spc"]
        assert not w._sources_button.isHidden()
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
