"""Oberflächentests des DC-Laufmittelrechners."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PySide6.QtWidgets import QApplication
from peakwerk.dc import core
from peakwerk.dc.view import DcView


@pytest.fixture
def view():
    app = QApplication.instance() or QApplication([])
    widget = DcView()
    yield widget
    widget.close()


def test_standardeingabe(view):
    assert view.table.rowCount() == 20
    assert [view.table.item(0, i).text() for i in (1, 2, 3)] == [
        "Petroleumether (40–60 °C)", "Ethylacetat", "70:30"]
    view._take_alternative(0, 0)
    assert view.a.currentText() == "Petroleumether (40–60 °C)"


def test_phasenwechsel(view):
    view.phase.setCurrentText("RP-18")
    assert [view.a.itemText(i) for i in range(view.a.count())] == core.solvents("RP-18")
    assert view.a.currentText() != view.b.currentText()


def test_identische_laufmittel(view):
    view.b.setCurrentText(view.a.currentText())
    assert "identisch" in view.status.text()
    assert view.table.rowCount() == 0


def test_state_restore(view):
    view.phase.setCurrentText("RP-18")
    view.a.setCurrentText("Wasser")
    view.b.setCurrentText("Methanol")
    view.part_a.setValue(50)
    view.part_b.setValue(50)
    view.no_chlorinated.setChecked(True)
    other = DcView()
    other.restore(view.state())
    assert other.state() == view.state()
    assert other.table.rowCount() == view.table.rowCount()
    other.close()


def test_mehrere_rezepte(view, tmp_path):
    path = tmp_path / "rezepte.csv"
    path.write_text("A,B,Anteil A,Anteil B,Phase\nToluol,Aceton,80,20,Aluminiumoxid\nWasser,Methanol,50,50,RP-18\n",
                    encoding="utf-8")
    view.open_path(path)
    assert view.a.currentText() == "Toluol"
    view.recipe.setCurrentIndex(1)
    assert view.a.currentText() == "Wasser"
    assert view.phase.currentText() == "RP-18"
