import os
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PySide6 import QtWidgets
from peakwerk.calcdialog import CALCULATORS, CalcDialog


@pytest.fixture
def dialog():
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    d = CalcDialog()
    yield d
    d.close()


@pytest.mark.parametrize("index, expected", [
    (0, "20000"), (1, "2.79"), (2, "101.0073"), (3, "Retentionsfaktor k₁: 4"),
    (4, "Spitzenabstand: 0.056"), (5, "Zellvolumen: 125"), (6, "Kristallinität: 50"),
    (7, "Linienlage: 116.1803"), (8, "Kendrick-Defekt: 0"),
])
def test_rechner(dialog, index, expected):
    dialog.menu.setCurrentRow(index)
    assert expected in dialog.result.toPlainText()
    field = next(w for w in dialog.fields if isinstance(w, QtWidgets.QLineEdit))
    field.setText("")
    dialog.calculate()
    assert "Eingabefehler" in dialog.result.toPlainText()


def test_kopieren(dialog):
    dialog.fields[1].setText("500,0")
    dialog.calculate()
    assert "20000" in dialog.result.toPlainText()
    dialog.copy.click()
    assert QtWidgets.QApplication.clipboard().text() == dialog.result.toPlainText()


def test_menue():
    from peakwerk.app import MainWindow
    from PySide6.QtGui import QAction
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    actions = [a for a in w.findChildren(QAction) if a.text() == "Rechner …"]
    assert len(actions) == 1 and actions[0].shortcut().toString() == "Ctrl+Shift+R"
    w.close()
