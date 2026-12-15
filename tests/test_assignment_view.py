"""Interaktiver Abgleich. Reale Qt-Klicks und dieselben Zuordnungen wie im Kandidatenvergleich."""
from itertools import combinations
from pathlib import Path

import pytest
from PySide6 import QtCore as C, QtWidgets as W
from PySide6.QtTest import QTest

from peakwerk import candidates as ca
from peakwerk.app import MainWindow
from peakwerk.assignment_view import AssignmentDialog, positions
from peakwerk.candidate_view import CandidateDialog, spectra
from peakwerk.nmr.core import Multiplet

DATA = Path(__file__).parent / "data"
IBU = "CC(C)Cc1ccc(cc1)C(C)C(=O)O"


def test_geometry():
    smiles = set(ca.EXAMPLES) | {"c1ccc2ccccc2c1", "C1CC2CCC1C2", "CC(C)(C)C"}
    for n in range(1, 7):
        for h, o in [(2*n+2, 1), (2*n, 1), (2*n, 2)]:
            formula = ca.ms.hill(dict(C=n, H=h, O=o))
            smiles.update(ca.generate(ca.Measurements(formula=formula)))
    for text in smiles:
        mol = ca.parse_candidate(text)
        xy = positions(mol)
        assert len(xy) == len(mol.atoms)
        assert all(abs(a-b) > 0.6 for a, b in combinations(xy, 2)), text
        for i, atom in enumerate(mol.atoms):
            for j, _ in atom.nbrs:
                assert 0.7 < abs(xy[i]-xy[j]) < 1.3, text


def test_click_both_directions():
    app = W.QApplication.instance() or W.QApplication([])
    w = MainWindow()
    w.open_path(DATA / "ibuprofen_1h")
    w.open_path(DATA / "ibuprofen_13c")
    nmr = w.views[0]
    data, notes = spectra(nmr)
    d = AssignmentDialog(w, IBU, data, "\n".join(notes))
    d.show()
    app.processEvents()
    z = d.xy[5]
    pt = d.graph.mapFromScene(C.QPointF(z.real*100, z.imag*100))
    QTest.mouseClick(d.graph.viewport(), C.Qt.MouseButton.LeftButton, pos=pt)
    assert d.selected == {5, 9} and d.marker.isVisible()
    assert d.marker.value() == pytest.approx(7.22, abs=.02)
    d.select_atom(0)
    assert d.selected == {0, 2} and d.marker.value() == pytest.approx(0.90, abs=.02)
    assert all(r.nh is None for r in d.matches["1H"].rows)
    assert d.plot.viewRange()[1][1] >= 1
    d.nucleus.setCurrentIndex(1)
    app.processEvents()
    assert not d.selected and not d.marker.isVisible()
    box = d.plot.getViewBox()
    pt = d.plot.mapFromScene(box.mapViewToScene(C.QPointF(180.56, 0.2)))
    QTest.mouseClick(d.plot.viewport(), C.Qt.MouseButton.LeftButton, pos=pt)
    assert d.selected == {12} and d.marker.value() == pytest.approx(180.56, abs=.03)
    d.select_atom(14)
    assert not d.marker.isVisible() and "keine" in d.info.text()
    assert all(not ds.peaks and not ds.mults for ds in nmr.sets)
    d.close()


def test_contacts_and_empty_data():
    W.QApplication.instance() or W.QApplication([])
    d = AssignmentDialog(None, "CCO", ca.Measurements())
    assert d.table.rowCount() == 3 and not d.contact.isEnabled()
    d.select_atom(0)
    assert not d.marker.isVisible() and "offen" in d.info.text()
    d.close()
    h = [Multiplet(1.1, 1.3, 1.2, "t", [], nh=3), Multiplet(3.5, 3.7, 3.6, "q", [], nh=2)]
    contacts = [("COSY", 1.2, 3.6), ("HSQC", 1.2, 18), ("HMBC", 1.2, 58), ("COSY", 5, 6)]
    data = ca.Measurements(h=h, c=[18, 58], contacts=contacts)
    d = AssignmentDialog(None, "CCO", data)
    assert len(d.links) == 3
    d.contact.setCurrentIndex(1)
    assert d.second.isVisible() and d.selected == {0}
    d.contact.setCurrentIndex(2)
    assert "HSQC" in d.info.text() and not d.second.isVisible()
    d.nucleus.setCurrentIndex(1)
    d.contact.setCurrentIndex(3)
    assert d.marker.value() == 58 and "HMBC" in d.info.text()
    d.contact.setCurrentIndex(0)
    assert not d.marker.isVisible() and not d.selected
    d.close()


def test_open_from_both_views(monkeypatch):
    W.QApplication.instance() or W.QApplication([])
    w = MainWindow()
    w.open_path(DATA / "ibuprofen_1h")
    nmr = w.views[0]
    nmr.smiles.setText(IBU)
    seen = []
    monkeypatch.setattr(AssignmentDialog, "exec", lambda d: seen.append((len(d.xy), d.key)))
    nmr.show_assignment()
    dialog = CandidateDialog(w)
    dialog.editor.setPlainText(IBU + " Test")
    dialog.examples.setChecked(False)
    dialog.library.setChecked(False)
    dialog.evaluate()
    dialog.visual.click()
    assert seen == [(15, "1H"), (15, "1H")]
    dialog.editor.clear()
    assert not dialog.visual.isEnabled()
    dialog.close()
