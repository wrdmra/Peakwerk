import os
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from peakwerk import chem
from peakwerk.nmr import hose


def _shifts(smiles):
    return {r["atom"]: r["shift"] for r in hose.predict(chem.parse_smiles(smiles))}


def test_schluessel_kekule_gleich_aromatisch():
    a = hose.keys(chem.parse_smiles("c1ccccc1C"), 0)
    b = hose.keys(chem.parse_smiles("C1=CC=CC=C1C"), 0)
    assert a == b and len(a) == hose.MAX_SPHERE + 1


def test_essigester():
    s = _shifts("CC(=O)OCC")
    for atom, ref in {0: 21.0, 1: 171.1, 4: 60.5, 5: 14.2}.items():
        assert abs(s[atom] - ref) < 1.5


def test_acetophenon():
    s = _shifts("CC(=O)c1ccccc1")
    assert abs(s[1] - 198.0) < 3 and abs(s[0] - 26.5) < 2


def test_ohne_tabelle(monkeypatch):
    monkeypatch.setattr(hose, "table", lambda: {})
    assert all(r["shift"] is None for r in hose.predict(chem.parse_smiles("CCO")))


def test_rechner_dialog():
    from PySide6 import QtWidgets
    from peakwerk.calcdialog import CALCULATORS, CalcDialog
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    d = CalcDialog()
    d.menu.setCurrentRow(next(i for i, c in enumerate(CALCULATORS) if c.name == "¹³C-Vorhersage"))
    assert "ppm" in d.result.toPlainText() and "NMRShiftDB2" in d.result.toPlainText()
    d.close()
