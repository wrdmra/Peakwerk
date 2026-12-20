import json

import pytest

from peakwerk.mol import core

ASPIRIN = {"CID": 2244, "SMILES": "CC(=O)OC1=CC=CC=C1C(=O)O", "ConnectivitySMILES": "CC(=O)OC1=CC=CC=C1C(=O)O",
           "IUPACName": "2-acetyloxybenzoic acid", "Title": "Aspirin"}
SYN = {"InformationList": {"Information": [{"CID": 2244, "Synonym": ["aspirin", "50-78-2", "Acylpyrin"]}]}}


def fake(calls):
    def fetch(url):
        calls.append(url)
        if "/synonyms/" in url:
            return json.dumps(SYN)
        if "nichtda" in url:
            raise LookupError("nicht gefunden")
        return json.dumps({"PropertyTable": {"Properties": [ASPIRIN]}})
    return fetch


@pytest.mark.parametrize("text,expected", [
    ("CCO", "smiles"), ("c1ccccc1", "smiles"), ("InChI=1S/CH4/h1H4", "inchi"), ("50-78-2", "cas"),
    ("2244", "cid"), ("CID 2244", "cid"), ("BSYNRYMUTXBXSQ-UHFFFAOYSA-N", "inchikey"), ("Coffein", "name"),
    ("acetic acid", "name"), ("\n  RDKit\n\n  0  0  0  0  0  0  0  0  0  0999 V2000\nM  END", "molfile")])
def test_eingabeart(text, expected):
    assert core.kind(text) == expected


def test_cas_pruefziffer():
    assert core.cas_valid("50-78-2") and core.cas_valid("7732-18-5") and core.cas_valid("64-17-5")
    assert not core.cas_valid("50-78-3") and not core.cas_valid("5078-2")


def test_smiles_lokal_ohne_netz():
    def no_net(url):
        raise AssertionError("kein Netz erwartet")
    [m] = core.resolve("OCC", no_net)
    assert m.smiles == "CCO" and m.formula == "C2H6O" and m.source == "SMILES"
    assert m.mass == pytest.approx(46.069, abs=1e-3) and m.exact == pytest.approx(46.041865, abs=1e-5)
    assert m.inchikey == "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"


def test_inchi_und_molfile_rundweg():
    [m] = core.resolve("InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3")
    assert m.smiles == "CCO"
    m.name = "Ethanol"
    [back] = core.resolve(core.molblock(m))
    assert back.smiles == "CCO" and back.name == "Ethanol" and back.source == "Molfile"


def test_ungueltige_eingaben():
    with pytest.raises(ValueError):
        core.resolve("  ")
    with pytest.raises(ValueError, match="Prüfziffer"):
        core.resolve("50-78-3")
    with pytest.raises(ValueError):
        core.parse_local("C1CC", "smiles")


def test_cas_ueber_pubchem_mit_zwischenspeicher(tmp_path):
    calls = []
    [m] = core.resolve("50-78-2", fake(calls), tmp_path)
    assert (m.name, m.cid, m.cas, m.formula, m.source) == ("Aspirin", 2244, "50-78-2", "C9H8O4", "PubChem")
    assert "/name/50-78-2/" in calls[0]
    n = len(calls)
    assert core.resolve("50-78-2", fake(calls), tmp_path) == [m] and len(calls) == n  # aus dem Speicher


def test_name_cid_inchikey_und_cas_aus_synonymen():
    calls = []
    [m] = core.resolve("Acetylsalicylsäure", fake(calls))
    assert m.cas == "50-78-2" and "/name/Acetylsalicyls%C3%A4ure/" in calls[0]
    core.resolve("CID 2244", fake(calls))
    assert "/cid/2244/" in calls[-2]
    core.resolve("BSYNRYMUTXBXSQ-UHFFFAOYSA-N", fake(calls))
    assert "/inchikey/BSYNRYMUTXBXSQ-UHFFFAOYSA-N/" in calls[-2]


def test_nicht_gefunden_und_netzfehler():
    assert core.resolve("nichtda xyz", fake([])) == []

    def down(url):
        raise ConnectionError("offline")
    with pytest.raises(ConnectionError):
        core.resolve("Aspirin", down)


def test_strukturbild_und_alte_daten():
    [m] = core.resolve("c1ccccc1O")
    s = core.svg(m, numbers=True)
    assert s.lstrip().startswith("<?xml") and "<svg" in s
    assert core.Molecule.from_dict({**m.to_dict(), "neu": 1}) == m


def test_sniff(tmp_path):
    [m] = core.resolve("CCO")
    p = tmp_path / "e.mol"
    p.write_text(core.molblock(m))
    assert core.sniff(p) and not core.sniff(tmp_path / "x.mol")


def test_atomnummern_ab_eins():
    """RDKit zeichnet Text als Pfade: mit Notiz „1“ selbst gezeichnet muss dasselbe Bild ergeben."""
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    from rdkit.Chem.Draw import rdMolDraw2D

    [m] = core.resolve("C")
    rd = Chem.MolFromSmiles("C")
    rdDepictor.Compute2DCoords(rd)
    rd.GetAtomWithIdx(0).SetProp("atomNote", "1")
    d = rdMolDraw2D.MolDraw2DSVG(420, 320)
    d.drawOptions().clearBackground = False
    rdMolDraw2D.PrepareAndDrawMolecule(d, rd)
    d.FinishDrawing()
    assert core.svg(m, numbers=True) == d.GetDrawingText() != core.svg(m)
