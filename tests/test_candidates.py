"""Gemeinsame Strukturaufklärung, inklusive Chemie- und Sitzungstests."""
from pathlib import Path
from types import SimpleNamespace

import pytest
from PySide6 import QtWidgets as W

from peakwerk import candidates as ca
from peakwerk import session
from peakwerk.app import MainWindow
from peakwerk.candidate_view import CandidateDialog, spectra
from peakwerk.ms import core as ms
from peakwerk.nmr.core import Multiplet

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
    bad = ["C)", "C=", "C()", "C1C1", "C(C)(C)(C)(C)C", "foo", "[Xx]"]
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
    d.table.selectRow(0)  # Übersicht: Widersprüche zuerst, Doppelklick springt zum Signal
    signs, statuses = zip(*(d.findings.item(i, 0).text().split(" ", 1) for i in range(d.findings.rowCount())))
    assert all(sign == {"widerspricht": "×", "offen": "?", "passt": "√"}[s] for sign, s in zip(signs, statuses))
    statuses = list(statuses)
    assert statuses == sorted(statuses, key=["widerspricht", "offen", "passt"].index) and "passt" in statuses
    row = next(i for i, f in enumerate(d.shown) if f["target"] and f["target"][0] == "13C")
    d.goto(row)
    assert nmr.ds.spec.nucleus == "13C" and w.tabs.currentWidget() is nmr
    lo, hi = nmr._visible()
    assert lo < d.shown[row]["target"][1] < hi and hi - lo < 10
    d.decision.setText("Ausgeschlossen: Probe ist kristallin")
    d.decision.editingFinished.emit()
    assert "Ausgeschlossen: Probe ist kristallin" in d.report_text() and "nicht bewertet" in d.report_text()
    d.close()
    saved = tmp_path / "test.aprog"
    session.save(w, saved)
    w.candidate_text, w.candidate_choice = "", {}
    assert not session.load(w, saved)
    assert w.candidate_text == "CCO Eigene Probe"
    assert list(w.candidate_choice["notes"].values()) == ["Ausgeschlossen: Probe ist kristallin"]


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


def test_unique_2d_correlation_changes_order_only_when_enabled():
    """Abnahme 1.12.0: gleiche Formel, gleich gute 1D-Daten – Gleichstand bleibt sichtbar; eine eindeutige
    COSY-Korrelation ändert die Reihenfolge nachvollziehbar, die bisherige bleibt als ``position`` erhalten."""
    opts = {"CCC(=O)OC": "Methylpropionat", "CCCC(=O)O": "Buttersäure"}
    d = ca.Measurements(formula="C4H8O2", h=[Multiplet(1.2, 1.3, 1.25, "t", [7.1]), Multiplet(2.0, 2.1, 2.05, "s", []),
                                             Multiplet(3.6, 3.7, 3.65, "q", [7.1])])
    plain, _ = ca.rank(opts, d)
    assert plain[0].rank == plain[1].rank  # Gleichstand ohne 2D
    d.contacts = [("COSY", 2.05, 3.65)]
    off, _ = ca.rank(opts, d)
    assert [r.name for r in off] == [r.name for r in plain]  # ohne Schalter zählt 2D nicht
    on, _ = ca.rank(opts, d, use_2d=True)
    assert [(r.name, r.position, r.cells["2D"]) for r in on] == [("Buttersäure", 2, "1/1"), ("Methylpropionat", 1, "0/1")]
    statuses = {f["method"]: f["status"] for f in on[1].findings}
    assert statuses["COSY"] == "widerspricht" and statuses["13C"] == "offen" and statuses["HRMS"] == "offen"
    assert any(f["target"] == ("COSY", 2.05, 3.65) for f in on[1].findings)


def test_goto_cross_peak():
    W.QApplication.instance() or W.QApplication([])
    w = MainWindow()
    w.open_path(DATA / "ibuprofen_cosy")
    nmr = w.views[0]
    assert nmr.goto(("COSY", 1.85, 0.9)) and nmr.panel2d.ds.spec.kind == "COSY"
    (x0, x1), (y0, y1) = nmr.panel2d.vb.viewRange()
    assert min(x0, x1) < 1.85 < max(x0, x1) and min(y0, y1) < 0.9 < max(y0, y1)
    assert not nmr.goto(("HMBC", 1.0, 20.0))  # keine HMBC-Messung in der Probe


def test_crystal_formula_connectivity_salt_and_solvate():
    """1.12.0 Teil 3: Kristallstruktur gegen Kandidaten; Salz und Solvat werden genannt, nicht gewertet."""
    from peakwerk import chem
    from peakwerk.cif import core as cif_core, molecules

    comps = molecules.components(cif_core.structure(*cif_core.read(DATA / "cif" / "benzol.res")))
    assert [(molecules._hill(e), nh) for e, _, nh in comps] == [("C6", 6)]
    check = lambda smi, crystal=comps: molecules.compare(chem.parse_smiles(smi), crystal)  # noqa: E731
    assert [s for s, _ in check("c1ccccc1")] == ["passt", "passt", "offen"]
    assert ("widerspricht", "12 H im Kandidaten, 6 H im Kristallmolekül") in check("C1CCCCC1")
    assert check("C=CC=CC=C")[0] == ("widerspricht", "Schweratome C6 wie im Kristall, aber andere Konnektivität")
    assert check("Cc1ccccc1")[0][0] == "widerspricht" and len(check("Cc1ccccc1")) == 2  # C6 ist kein Zusatz
    salt = comps + [(["O"], [[]], 2), (["Cl"], [[]], 0)]
    texts = [t for _, t in check("c1ccccc1", salt)]
    assert "Kristall enthält zusätzlich O: Solvat? (Wasser)" in texts
    assert "Kristall enthält zusätzlich Cl: Salz oder Gegenion?" in texts
    results, _ = ca.rank({"c1ccccc1": "Benzol", "C1CCCCC1": "Cyclohexan"}, ca.Measurements(crystal=comps))
    assert {r.name: r.cells["Kristall"] for r in results} == {"Benzol": "passt", "Cyclohexan": "abweichend"}
    assert all(not r.conflicts for r in results) and results[0].rank == results[1].rank  # keine Wertung


def test_crystal_in_dialog():
    W.QApplication.instance() or W.QApplication([])
    w = MainWindow()
    w.open_path(DATA / "cif" / "benzol.res")
    d = CandidateDialog(w)
    assert d.use_cif.isEnabled() and d.use_cif.isChecked()
    d.examples.setChecked(False)
    d.library.setChecked(False)
    d.editor.setPlainText("c1ccccc1 Benzol\nC1CCCCC1 Cyclohexan")
    d.evaluate()
    col = 7
    assert d.table.horizontalHeaderItem(col).text() == "Kristall"
    assert sorted(d.table.item(i, col).text() for i in range(d.table.rowCount())) == ["abweichend", "passt"]
    assert "muss nicht die in Lösung sein" in d.report_text()
    d.close()


def test_smiles_aus_chemdraw_mit_stereo_und_ladung():
    # ChemDraw schreibt Stereozentren immer als Klammeratom; früher wurde jedes „[“ abgelehnt
    mol = ca.parse_candidate("C[C@@H]1CC[C@@H](C(C)C)[C@H](OS(=O)(c2ccc(C)cc2)=O)C1")
    assert ca.chem.formula(mol) == "C17H26O3S"
    assert ca.chem.formula(ca.parse_candidate("O=[N+]([O-])c1ccccc1")) == "C6H5NO2"
    # Salze mit „.“ seit 2.5.0 erlaubt: der organische Hauptteil zählt, das Gegenion steht in den Hinweisen
    salt = ca.parse_candidate("C[NH3+].[Cl-]")
    assert ca.chem.formula(salt) == "CH6ClN" and ca.chem.formula_main(salt) == "CH6N"
