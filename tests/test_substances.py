"""Chargen, Suchfilter und Fremdsignale mit isolierten Bibliotheken."""
import sqlite3
from pathlib import Path
from types import SimpleNamespace

import pytest
from PySide6 import QtWidgets as W

from peakwerk import candidates, chem, substances as db
from peakwerk.app import MainWindow
from peakwerk.candidate_view import CandidateDialog
from peakwerk.nmr import core, library
from peakwerk.substance_view import SubstanceDialog

DATA = Path(__file__).parent / "data"
IBU = "CC(C)Cc1ccc(cc1)C(C)C(=O)O"


def test_storage(tmp_path):
    path = tmp_path / "substanzen.sqlite3"
    assert db.load(path) == [] and not path.exists()
    r = db.Record("Äther", "A", "CCOCC", "Versuch '1'", h=[1.2, 3.4])
    db.save(path, r)
    with pytest.raises(ValueError, match="existieren"):
        db.save(path, db.Record("äTHER ", "a", "C"))
    db.save(path, db.Record("Äther", "B", "CCOCC"))
    assert db.load(path)[0] == r and len(db.load(path)) == 2
    for bad in [db.Record("leer"), db.Record(" ", smiles="CC"), db.Record("bad", smiles="C)")]:
        with pytest.raises(ValueError):
            db.save(path, bad)
    assert len(db.load(path)) == 2
    path.write_bytes(b"keine Datenbank")
    with pytest.raises(sqlite3.DatabaseError):
        db.save(path, r)
    assert path.read_bytes() == b"keine Datenbank"


@pytest.mark.parametrize(("target", "query", "part", "full"), [
    ("CC(=O)O", "OC=O", True, False), ("CC(=O)O", "OC(C)=O", True, True),
    ("CCO", "C=O", False, False), ("CCC", "C1CC1", False, False),
    ("c1ccccc1", "C1CCCCC1", False, False), (IBU, "c1ccccc1", True, False),
    ("CC(C)C", "CCCC", False, False), ("CC(C)C", "C(C)(C)C", True, True)])
def test_structure_filter(target, query, part, full):
    a, b = map(chem.parse_smiles, (target, query))
    assert db.contains(a, b) is part
    assert db.contains(a, b, True) is full


def test_closest_one_to_one():
    assert db.align([0.98, 1.0], [1.0], .03) == ([.98], [])
    assert db.align([1, 1.04], [1.02, 1.07], .03) == ([], [])
    assert db.align([1], [1, 1.01], .03) == ([], [1.01])
    a = db.Record("A", h=[1, 1.5], solvent_h="CDCl3", c=[21], grid=[1.0]*90)
    b = db.Record("B", h=[1], solvent_h="chloroform", c=[22], grid=[1.0]*90)
    scores, _ = db.compare(a, b)
    assert scores == {"¹H": 2/3, "¹³C": 0}
    b.solvent_h = "DMSO-d6"
    assert "¹H" not in db.compare(a, b)[0]


def test_foreign_signals():
    spec = SimpleNamespace(solvent="CDCl3", nucleus="1H")
    data = candidates.Measurements(spectra={"1H": spec}, h=[
        core.Multiplet(x-.005, x+.005, x, "s", []) for x in [1.56, 2.17, 3.9, 6.6, 8.2]])
    target = db.Record("Produkt", solvent_h="CDCl3", h=[2.17])
    other = db.Record("Edukt", solvent_h="CDCl3", h=[3.9, 6.6])
    one = db.Record("Einzeltreffer", solvent_h="CDCl3", h=[8.2])
    text = "\n".join(db.impurities(data, target, [target, other, one]))
    assert "Wasser" in text and "Aceton" in text and "auch in Referenz" in text
    assert "Edukt" in text and "Einzeltreffer" not in text and "8.200" in text
    target.h = [9.5]
    assert "Edukt" not in "\n".join(db.impurities(data, target, [other]))
    target.solvent_h = "DMSO-d6"
    assert "Zusätzlich" not in "\n".join(db.impurities(data, target, [other]))


def test_window_save_compare_and_candidates(tmp_path, monkeypatch):
    W.QApplication.instance() or W.QApplication([])
    w = MainWindow()
    w.substance_path = tmp_path / "test.sqlite3"
    nmr, ir = w.views[:2]
    nmr.lib_path = tmp_path / "nmr.json"
    ir.lib_path = tmp_path / "ir.json"
    library.add_entry(nmr.lib_path, "Literatur", "¹H NMR (400 MHz, CDCl3) δ 7.22 (d, 2H), 7.10 (d, 2H).", "1H")
    original = nmr.lib_path.read_bytes()
    w.open_path(DATA / "ibuprofen_1h")
    w.open_path(DATA / "ibuprofen_13c")
    w.open_path(DATA / "ir" / "aceton.jdx")
    d = SubstanceDialog(w)
    assert d.rows[0][1].source == "NMR" and d.rows[0][1].h
    assert d.current.grid and len(d.current.c) == 10
    d.use_ir.setChecked(False)
    def accept(box):
        name, batch, smi = box.findChildren(W.QLineEdit)
        name.setText("Ibuprofen")
        batch.setText("01")
        smi.setText(IBU)
        return 1
    monkeypatch.setattr(W.QDialog, "exec", accept)
    d.add_current()
    saved = db.load(w.substance_path)[0]
    assert not saved.grid and saved.h == d.current.h
    assert d.rows[0][3]["¹H"] == 1 and "7.259" in d.foreign.toPlainText()
    db.save(w.substance_path, db.Record("Ibuprofen", "02", IBU, h=[1.5], solvent_h="CDCl3"))
    d.reload()
    d.fragment.setText("C(=O)O")
    assert len(d.rows) == 2
    d.exact.setChecked(True)
    assert not d.rows
    d.fragment.clear()
    d.search.setText("C13H18O2")
    assert len(d.rows) == 2
    d.sample.setCurrentIndex(1)
    assert len(d.rows) == 1 and d.rows[0][1].batch == "02"
    assert "Nur Probe" in d.details.toPlainText()
    assert nmr.lib_path.read_bytes() == original and ir.path and not any(ds.mults for ds in nmr.sets)
    candidate = CandidateDialog(w)
    candidate.examples.setChecked(False)
    assert IBU in candidate.entries([])
    candidate.close()
    d.close()
