"""Substanz am NMR erkennen: Zuordnung, Rangfolge, Lösungsmittel, Formelgrenze, echte Ibuprofen-Daten, Dialog."""
import json
import os
import gc
import time
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

from peakwerk import lookup
from peakwerk.nmr import core, suche

DATA = Path(__file__).parent / "data"
IBUPROFEN = "HEFNNWSXXWATRW"
S = suche.Signal


def key(letter):
    return f"{letter * 14}-UHFFFAOYSA-N"


def table(**compounds):
    return {key(name): [i, [], [["CDCl3", 100.0, [[v, m] for v, m in signals]]]]
            for i, (name, signals) in enumerate(compounds.items(), 1)}


IDX = suche.build_index(table(
    A=[(18.0, "Q"), (22.4, "Q"), (22.4, "Q"), (30.2, "D"), (45.1, "D"), (127.3, "D"), (127.3, "D"), (137.0, "S")],
    B=[(30.2, "D")],
    C=[(18.0, "Q"), (60.0, "T"), (170.0, "S")],
    D=[(45.00, "D"), (45.12, "T")]))
QUERY = [S(18.1), S(22.4), S(30.1), S(45.0), S(127.3), S(137.0)]


def test_liste_lesen():
    assert [(s.ppm, s.mult) for s in suche.parse_list("180.6 S, 45.0 dq\n30.1;")] == [(180.6, "S"), (45.0, "DQ"), (30.1, "")]
    assert [s.ppm for s in suche.parse_list("45,03 30,1")] == [45.03, 30.1]
    assert suche.parse_list("") == []
    with pytest.raises(ValueError):
        suche.parse_list("45.0 ppm")


def test_rang_symmetrie_und_wenige_signale():
    hits = suche.search(QUERY, idx=IDX)
    first = hits[0]
    assert first.key == key("A") and first.level == "voll"
    assert not first.missing and not first.extra  # doppelte Werte zählen einmal
    assert hits[1].score < 0.4  # ein Stoff mit nur einem passenden Signal bleibt unten
    # ein Referenzsignal dicht neben einem zugeordneten fehlt nicht
    d = next(h for h in suche.search([S(45.05)], idx=IDX) if h.key == key("D"))
    assert d.missing == []


def test_eins_zu_eins_fehlend_ueberzaehlig():
    hit = suche.search(QUERY[1:] + [S(99.0)], idx=IDX)[0]
    assert hit.missing == [18.0] and hit.extra == [99.0] and hit.level != "voll"


def test_versatz_und_multiplizitaet():
    shifted = suche.search([S(s.ppm + 0.3) for s in QUERY], idx=IDX)[0]
    assert shifted.offset == pytest.approx(-0.3, abs=0.11) and shifted.level == "voll"
    wrong = suche.search([S(s.ppm, "T") for s in QUERY], idx=IDX)[0]
    assert wrong.mult_wrong == 6 and wrong.score < suche.search(QUERY, idx=IDX)[0].score / 2


def test_mischung_laesst_signale_uebrig():
    mix = QUERY + [S(60.0), S(170.0)]
    hits = suche.search(mix, mixture=True, idx=IDX)
    assert hits[0].key == key("A") and not hits[0].missing and len(hits[0].extra) == 2
    assert [h.key for h in hits].index(key("B")) > 0  # ein Einzelsignal führt auch in der Mischung nicht


def test_summenformel_schliesst_nur_zu_grosse_aus():
    assert key("A") not in [h.key for h in suche.search(QUERY, formula="C6H12", idx=IDX)]
    assert suche.search(QUERY, formula="C13H18O2", idx=IDX)[0].key == key("A")


def test_loesungsmittel():
    keep, out = suche.split_solvent([S(0.0), S(30.1), S(76.84), S(77.16), S(77.48)], "CDCl3", 100.0)
    assert [s.ppm for s in keep] == [30.1] and len(out) == 4
    keep, out = suche.split_solvent([S(1.56), S(7.10), S(7.26)], "CDCl3", nucleus="1H")
    assert [s.ppm for s in keep] == [7.10]


def test_pubchem_nur_inchikey():
    urls = []

    def fetch(url):
        urls.append(url)
        return json.dumps({"PropertyTable": {"Properties": [{"CID": 3672, "MolecularFormula": "C13H18O2",
                           "MolecularWeight": "206.3", "SMILES": "CC(C)Cc1ccc(cc1)C(C)C(=O)O", "Title": "Ibuprofen"}]}})

    k = f"{IBUPROFEN}-UHFFFAOYSA-N"
    assert lookup.lookup_inchikey(k, fetch)[0].name == "Ibuprofen"
    assert f"compound/inchikey/{k}/property/" in urls[0]
    with pytest.raises(ValueError):
        lookup.lookup_inchikey("../x", fetch)


def test_ibuprofen_echt():
    spec = core.load(DATA / "ibuprofen_13c")
    signals, out = suche.split_solvent([S(round(p.ppm, 2)) for p in core.pick_peaks(spec)], spec.solvent, spec.mhz)
    suche.index()
    gc.collect()  # sonst fällt die Speicherbereinigung des Tabellenaufbaus in die Messung (in der ganzen Suite über 1 s)
    start = time.perf_counter()
    hits = suche.search(signals)
    assert time.perf_counter() - start < 1.0
    assert hits[0].key.startswith(IBUPROFEN) and hits[0].level == "voll" and all(76 < s.ppm < 78 for s in out) and out


def test_dialog(monkeypatch):
    from PySide6 import QtWidgets

    from peakwerk.app import MainWindow
    from peakwerk.nmr import suche_view

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    monkeypatch.setattr(w, "_confirm_changes", lambda _: True)  # sonst fragt das Schließen nach dem Speichern
    try:
        nmr = w.views[0]
        nmr.open_path(DATA / "ibuprofen_13c")
        w.substance_search()
        d = w._substance_search
        assert "77." in d.c_edit.toPlainText() and d.solvent.currentData() == "cdcl3"
        d.run()
        assert d.hits[0].key.startswith(IBUPROFEN) and "77." in d.summary.text()
        assert nmr.hit_lines[0] == f"NMRShiftDB2 {d.hits[0].ident}"  # Treffer liegt über dem Spektrum
        props = {"CID": 1, "MolecularFormula": "C13H18O2", "MolecularWeight": "206.3", "SMILES": "CC(C)Cc1ccc(cc1)C(C)C(=O)O",
                 "Title": "Ibuprofen"}
        d.fetch = lambda url: json.dumps({"PropertyTable": {"Properties": [props]}})
        d.fetch_selected()
        end = time.time() + 20
        while d.busy and time.time() < end:
            app.processEvents()
            time.sleep(0.02)
        assert d.table.item(0, 10).text() == "Ibuprofen"
        # Formelprüfung: andere Formel (hier ein geladener Stoff) ausblenden; nach einer neuen Suche nichts ausblenden
        def wait():
            end = time.time() + 20
            while d.busy and time.time() < end:
                app.processEvents()
                time.sleep(0.02)

        monkeypatch.setattr(suche_view, "FORMULA_CHECK", 2)
        props["MolecularFormula"] = "Fe+2"
        d.formula.setText("C13H18O2")
        d.check_formula()
        wait()
        assert not d.table.isRowHidden(0) and d.table.isRowHidden(1)
        d.compounds.clear()
        d.check_formula()
        d.c_edit.setPlainText("170.0, 60.0, 20.0")
        d.run()
        wait()
        assert d.hits and not any(d.table.isRowHidden(r) for r in range(len(d.hits)))
        d.reject()
        assert nmr.hit_lines is None
    finally:
        w.close()
        w.deleteLater()
