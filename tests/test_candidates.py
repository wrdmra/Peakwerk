"""Gemeinsame Strukturaufklärung, inklusive Chemie- und Sitzungstests."""
from pathlib import Path
from types import SimpleNamespace

import pytest
from PySide6 import QtWidgets as W

from aprogram import candidates as ca
from aprogram import session
from aprogram.app import MainWindow
from aprogram.candidate_view import CandidateDialog, spectra
from aprogram.ms import core as ms
from aprogram.nmr.core import Multiplet

DATA = Path(__file__).parent / "data"


def test_same_mass_different_nmr():
    d = ca.Measurements(found=59.04914)
    options = {"CCC=O": "Propanal", "CC(C)=O": "Aceton", "CCO": "Ethanol"}
    results, errors = ca.rank(options, d, generate_isomers=True)
    assert not errors and len(results) == 3
    assert results[0].rank == results[1].rank and results[2].conflicts
    d.h = [Multiplet(2, 2.2, 2.1, "s", [], nh=6)]
    d.c = [30, 207]
    d.groups = [{"group": "Keton", "p": 0.95}]
    d.contacts = [("HSQC", 2.1, 30), ("HMBC", 2.1, 207), ("COSY", 2.1, 2.1), ("HSQC", 2.1, 207)]
    results, _ = ca.rank(options, d)
    best = results[0]
    assert best.name == "Aceton" and best.rank < results[1].rank
    assert best.cells["2D"] == "2/3" and best.cells["13C"] == "2/2"
    assert "C=O" in best.report() and "207.00" in best.report()
    assert "HRMS" in results[-1].conflicts


@pytest.mark.parametrize(("formula", "count"), [("C2H6O", 2), ("C4H8O2", 6), ("C6H14O", 32),
                                                ("C3H6O", 2), ("C7H16O", 0), ("C3H6", 0)])
def test_generated_isomers(formula, count):
    results, errors = ca.rank({}, ca.Measurements(formula=formula), generate_isomers=True)
    assert not errors and len(results) == count
    assert all(r.formula == formula and not r.conflicts and not r.cells for r in results)


def test_adduct_tolerance_and_conflicting_formula():
    mass = ms.mz(ms.parse_formula("C2H6O"), "[M+Na]+")
    d = ca.Measurements(formula="H6C2O", found=mass * 1.000007, adduct="[M+Na]+", tolerance=8)
    results, _ = ca.rank({"CCO": "Alkohol", "CC": "Ethan"}, d)
    assert not results[0].conflicts and len(results[1].conflicts) == 2
    d.tolerance = 5
    assert ca.rank({"CCO": ""}, d)[0][0].conflicts
    for invalid in [ca.Measurements(), ca.Measurements(found=float("nan")), ca.Measurements(found=-1)]:
        with pytest.raises(ValueError):
            ca.rank({"CCO": ""}, invalid)


def test_cosy_checks_neighbors_and_ignores_diagonal():
    d = ca.Measurements(h=[Multiplet(1.1, 1.3, 1.2, "t", [], nh=3),
                           Multiplet(3.5, 3.7, 3.6, "q", [], nh=2)],
                        contacts=[("COSY", 1.2, 1.2), ("COSY", 1.2, 3.6)])
    result = ca.rank({"CCO": "Ethanol"}, d)[0][0]
    assert result.cells["2D"] == "1/1" and "COSY" in result.report()


def test_invalid_smiles_do_not_remove_good_candidates():
    bad = ["C)", "C=", "C()", "C1C1", "C(C)(C)(C)(C)C", "foo", "[Na+]", "C.O"]
    results, errors = ca.rank(dict.fromkeys([*bad, "CO"], ""), ca.Measurements(formula="CH4O"))
    assert len(errors) == len(bad) and [r.smiles for r in results] == ["CO"]


def test_ambiguous_spectra_are_not_silently_combined():
    spec = SimpleNamespace(derived=False, pulprog="zg", nucleus="1H", path="test")
    first = SimpleNamespace(spec=spec, mults=[1], h_user=True)
    second = SimpleNamespace(spec=spec, mults=[2], h_user=True)
    nmr = SimpleNamespace(ds=None, _sample_sets=lambda: ("test", [first, second]))
    data, notes = spectra(nmr)
    assert not data.h and "ausgelassen" in notes[0]
    nmr.ds = second
    assert spectra(nmr)[0].h == [2]


def test_gui_library_and_session(tmp_path):
    W.QApplication.instance() or W.QApplication([])
    w = MainWindow()
    w.open_path(DATA / "ibuprofen_1h")
    w.open_path(DATA / "ibuprofen_13c")
    nmr, ir, mass = w.views[:3]
    nmr.lib_path = tmp_path / "lib.json"
    nmr.lib_path.write_text('[{"smiles":"CO","name":"Aus Bibliothek"}]')
    ir.lib_path = tmp_path / "ir.json"
    mass.found.setText("229,1201")
    d = CandidateDialog(w)
    assert d.results[0].name == "Ibuprofen" and d.results[0].cells["13C"] == "10/10"
    assert any(r.name == "Aus Bibliothek" for r in d.results)
    assert all(not ds.mults and not ds.peaks for ds in nmr.sets)
    d.editor.setPlainText("CCO Eigene Probe")
    assert not d.results and not d.copy.isEnabled()
    d.examples.setChecked(False)
    d.evaluate()
    assert any(r.name == "Eigene Probe" for r in d.results)
    d.table.selectRow(1)
    assert d.results[1].name in d.details.toPlainText()
    d.close()
    saved = tmp_path / "test.aprog"
    session.save(w, saved)
    w.candidate_text = ""
    assert not session.load(w, saved)
    assert w.candidate_text == "CCO Eigene Probe"


def test_ir_and_mass_without_nmr(tmp_path):
    W.QApplication.instance() or W.QApplication([])
    w = MainWindow()
    nmr, ir, mass = w.views[:3]
    nmr.lib_path = ir.lib_path = tmp_path / "empty.json"
    w.open_path(DATA / "ir" / "aceton.jdx")
    ir.analyse()
    mass.adduct.setCurrentText("[M+H]+")
    mass.found.setText("59,04914")
    d = CandidateDialog(w)
    d.examples.setChecked(False)
    d.evaluate()
    assert len(d.results) == 2 and d.results[0].rank == d.results[1].rank
    assert "1738" in d.notes and "gleichauf" in d.summary.text()
    assert "IR" in d.results[0].cells and "1H" not in d.results[0].cells
    d.use_ir.setChecked(False)
    d.evaluate()
    assert "IR" not in d.results[0].cells
    mass.found.setText("Fehler")
    d.evaluate()
    assert not d.results and "Ungültiges" in d.summary.text()
