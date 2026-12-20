"""M7: Probenmolekül verteilt sich auf die Reiter, Substanz-Record, Bericht und Projekt über zwei Ordner."""
import dataclasses
import json
import shutil
import sqlite3
from pathlib import Path

from PySide6 import QtWidgets

from peakwerk import probe, publication, session, substances, ui
from peakwerk.app import MainWindow
from peakwerk.mol import core as molcore, pubchem

DATA = Path(__file__).parent / "data"
IBU = "CC(C)Cc1ccc(cc1)C(C)C(=O)O"


def _window() -> MainWindow:
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    return MainWindow()


def _ibuprofen():
    return dataclasses.replace(molcore.parse_local(IBU, "smiles"), name="Ibuprofen")


def _props() -> pubchem.Props:
    e = [pubchem.Entry("75-77 °C", "HSDB", 76.0, 75.0, 77.0), pubchem.Entry("76 °C", "CAMEO", 76.0, 76.0, 76.0)]
    return pubchem.Props(cid=3672, fetched="2026-12-20", entries={"melting_point": e, "density": [
        pubchem.Entry("1.03 g/cm3", "HSDB", unit="g/cm3")]})


def test_vorbelegung_und_anzeige():
    w = _window()
    nmr, ir, ms = w.views[:3]
    ir.smiles.setText("CC(C)=O")  # vom Nutzer eingetragen: bleibt
    m = _ibuprofen()
    w.views[16]._show(m)
    assert nmr.smiles.text() == m.smiles and ms.formula.text() == m.formula
    assert ir.smiles.text() == "CC(C)=O"
    assert "Ibuprofen" in w.probe_label.text() and m.formula in w.probe_label.text()
    assert w.probe_candidate() == f"{m.smiles} Ibuprofen"
    # anderes Molekül: selbst eingetragene Werte werden mitgeführt, Nutzereingaben nicht
    other = molcore.parse_local("CCO", "smiles")
    w.views[16]._show(other)
    assert nmr.smiles.text() == "CCO" and ms.formula.text() == "C2H6O" and ir.smiles.text() == "CC(C)=O"
    w.views[16]._show(None)
    assert nmr.smiles.text() == "" and w.probe_label.text() == "" and w.probe_molecule() == (None, None)


def test_record_rueckwaertskompatibel(tmp_path):
    old = {"name": "Alt", "batch": "1", "smiles": "CCO", "note": "", "h": [1.0], "c": [], "grid": [],
           "solvent_h": "", "solvent_c": "", "source": "Datenbank"}  # Stand vor M7
    path = tmp_path / "s.sqlite3"
    with sqlite3.connect(path) as db:
        db.execute("CREATE TABLE samples (name TEXT, batch TEXT, record TEXT, PRIMARY KEY(name,batch))")
        db.execute("INSERT INTO samples VALUES (?,?,?)", ("alt", "1", json.dumps(old)))
    r, = substances.load(path)
    assert r.inchikey == "" and r.cid is None and r.known == {}
    m = _ibuprofen()
    new = substances.Record("Ibu", h=[1.0])
    probe.fill_record(new, m, _props())
    substances.save(path, new)
    got = [x for x in substances.load(path) if x.name == "Ibu"][0]
    assert got.smiles == m.smiles and got.inchikey == m.inchikey and got.mol_name == "Ibuprofen"
    assert got.known["melting_point"]["value"] == "76.0 °C" and "PubChem" in got.known["melting_point"]["source"]
    assert got.known["density"]["value"] == "1.03 g/cm3"


def test_bericht_zeilen():
    m = _ibuprofen()
    p = __import__("peakwerk.mol.predict", fromlist=["predict"]).predict(m)
    rows = probe.rows(m, _props(), p)
    kinds = {(g, a) for g, _, a, _ in rows}
    assert ("Schmelzpunkt", "bekannt") in kinds and ("Siedepunkt", "vorhergesagt") in kinds
    assert ("logP", "vorhergesagt") in kinds and all(q for *_, q in rows)  # jede Zeile mit Quelle
    assert m.inchikey in probe.text(m, _props(), p) and "<table>" in probe.html(m, None, p)


def test_projekt_zwei_ordner(tmp_path, monkeypatch):
    w = _window()
    m = _ibuprofen()
    w.views[16]._show(m)
    w.views[0].open_path(DATA / "ibuprofen_1h")
    w.views[1].open_path(DATA / "ir" / "aceton.jdx")
    w.views[2].open_path(DATA / "ms" / "ethylbenzene_ei.jdx")
    assert w.views[0].sets and w.views[1].path and w.views[2].path
    pc1 = tmp_path / "pc1" / "Projekt"
    pc1.parent.mkdir()
    session.export_project(w, pc1)
    pc2 = tmp_path / "pc2" / "Projekt"  # „zweiter PC“: Ordner an anderer Stelle
    pc2.parent.mkdir()
    shutil.copytree(pc1, pc2)
    shutil.rmtree(tmp_path / "pc1")
    w2 = _window()
    assert not session.load(w2, pc2 / "Auswertung.aprog")
    nmr, ir, ms, *_ = w2.views
    assert w2.views[16].molecule.name == "Ibuprofen" and w2.views[16].molecule.inchikey == m.inchikey
    assert nmr.sets and ir.path and ms.path
    assert nmr.smiles.text() == m.smiles and ms.formula.text() == m.formula
    assert "Ibuprofen" in w2.probe_label.text()
    # Publikation: Abschnitt „Molekül“ mit Strukturbild und Kennungen
    sec = [s for s in publication.collect(w2) if s.label == "Molekül"]
    assert len(sec) == 1 and not sec[0].plot.isNull() and m.inchikey in sec[0].block
    _, front, figures = publication.contents(sec, "T", "", "Deutsch", "ACS")
    assert front[0][0] == "Molekül" and figures
    # Probenbericht: Molekül steht vor den Messungen
    seen = {}
    monkeypatch.setattr(ui, "write_report", lambda path, title, intro, sections: seen.update(sections=sections))
    assert w2.sample_report(tmp_path / "b.pdf")
    head, image, body = seen["sections"][0]
    assert head.startswith("Molekül") and not image.isNull() and m.inchikey in body and "Ibuprofen" in head


def test_ohne_molekuel_kein_abschnitt():
    w = _window()
    assert not [s for s in publication.collect(w) if s.label == "Molekül"]
