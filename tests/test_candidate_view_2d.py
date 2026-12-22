"""2D-Anzeige im Kandidatenvergleich (Stub-Daten in der Schnittstellenform von Comparison.cross)."""
from types import SimpleNamespace

from PySide6 import QtWidgets as W

from peakwerk.app import MainWindow
from peakwerk.candidate_view import CandidateDialog

W.QApplication.instance() or W.QApplication([])


def peak(kind, f2, f1, text):
    return {"type": kind, "f2": f2, "f1": f1, "text": text}


def dialog():
    return CandidateDialog(MainWindow())


def rows(d):
    t = d.cross_table
    return [[t.item(i, j).text() for j in range(5)] for i in range(t.rowCount())]


def test_cross_tabelle_status_und_punktzahl():
    d = dialog()
    r = SimpleNamespace(cross_score=0.67, cross={
        "matched": [peak("HSQC", 3.6, 58.0, "CH2")],
        "unexplained": [peak("HMBC", 1.2, 20.0, "frei")],
        "missing": [peak("COSY", 1.2, 3.6, "CH3-CH2")]})
    d.show_cross(r)
    assert d.cross_label.text() == "2D-Punktzahl: 0.67"
    assert [x[:2] for x in rows(d)] == [["√ Treffer", "HSQC"], ["! Nicht erklärt", "HMBC"], ["× Fehlt", "COSY"]]
    assert rows(d)[0][2:] == ["3.60", "58.00", "CH2"]


def test_cross_ohne_2d_und_ohne_felder():
    d = dialog()
    d.show_cross(SimpleNamespace())  # älteres Comparison ohne cross/cross_score
    assert d.cross_label.text() == "Keine 2D-Daten."
    assert rows(d) == []
    d.show_cross(SimpleNamespace(cross_score=None, cross={"matched": [peak("HSQC", 1, 2, "x")]}))
    assert len(rows(d)) == 1 and d.cross_label.text() == "Keine 2D-Daten."
