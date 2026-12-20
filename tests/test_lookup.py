"""PubChem/COD-Abfrage: Vorgabe für ``peakwerk.lookup`` (Tests zuerst, ohne Netz)."""
import json

import pytest

from peakwerk import lookup as lk

PUB = json.dumps({"PropertyTable": {"Properties": [
    {"CID": 702, "MolecularFormula": "C2H6O", "MolecularWeight": "46.07", "SMILES": "CCO", "IUPACName": "ethanol"},
    {"CID": 5, "MolecularFormula": "X", "MolecularWeight": "1.0"},  # ohne SMILES
    {"CID": 8, "MolecularFormula": "C3H6O", "MolecularWeight": "58.08", "ConnectivitySMILES": "CC(=O)C"}]}})
COD = json.dumps([{"file": "2242624", "formula": "- C12 H22 O11 -", "commonname": "sucrose"},
                  {"file": "1000001", "formula": "- Fe -", "chemname": "Eisen"}, {"formula": "ohne Nummer"}])


def test_parse_pubchem():
    r = lk.parse_pubchem(PUB)
    assert [c.cid for c in r] == [702, 8]
    assert r[0] == lk.Compound(702, "C2H6O", 46.07, "CCO", "ethanol")
    assert r[1].smiles == "CC(=O)C" and r[1].name == "" and r[1].mass == pytest.approx(58.08)
    for bad in ("kein json", "{}", '{"Fault": {}}'):
        with pytest.raises(ValueError):
            lk.parse_pubchem(bad)


def test_lookup_name_baut_url_und_faengt_404():
    urls = []

    def fetch(u):
        urls.append(u)
        return PUB

    assert len(lk.lookup_name("2-Propanol/CAS 67-63-0", fetch)) == 2
    assert "2-Propanol%2FCAS%2067-63-0" in urls[0] and urls[0].startswith("https://pubchem.ncbi.nlm.nih.gov/")

    def nf(u):
        raise LookupError("nicht gefunden")

    assert lk.lookup_name("gibtesnicht", nf) == []
    with pytest.raises(ValueError):
        lk.lookup_name("  ", fetch)


def test_parse_cod_und_suche():
    r = lk.parse_cod(COD)
    assert r == [lk.CodEntry("2242624", "- C12 H22 O11 -", "sucrose"), lk.CodEntry("1000001", "- Fe -", "Eisen")]
    for bad in ("kein json", '{"a": 1}'):
        with pytest.raises(ValueError):
            lk.parse_cod(bad)
    seen = []
    assert len(lk.search_cod("sucrose", lambda u: seen.append(u) or COD)) == 2 and "text=sucrose" in seen[0]
    with pytest.raises(ValueError):
        lk.search_cod("", lambda u: COD)


def test_fetch_cod_cif():
    assert lk.fetch_cod_cif("2242624", lambda u: "\ndata_2242624\n_cell_length_a 1\n").startswith("\ndata_")
    seen = []
    lk.fetch_cod_cif("2242624", lambda u: seen.append(u) or "data_x")
    assert seen == ["https://www.crystallography.net/cod/2242624.cif"]
    for bad in ("224262", "22426245", "abc1234", ""):
        with pytest.raises(ValueError):
            lk.fetch_cod_cif(bad, lambda u: "data_x")
    with pytest.raises(ValueError):
        lk.fetch_cod_cif("2242624", lambda u: "<html>Fehler</html>")


def test_fetch_cod_cif_mit_kommentarkopf():
    # echte COD-Dateien beginnen mit Kommentarzeilen vor data_ (am 20.12.2026 gegen den Live-Dienst gefunden)
    assert lk.fetch_cod_cif("2012349", lambda u: "#----\n#$Date: x $\n#----\ndata_2012349\n_cell_length_a 1\n")
