import pytest

from peakwerk import chem

IBU = "CC(C)Cc1ccc(cc1)C(C)C(=O)O"


def test_ibuprofen_formula_dbe():
    m = chem.parse_smiles(IBU)
    assert chem.formula(m) == "C13H18O2"
    assert chem.dbe(m) == 5


@pytest.mark.parametrize("smi,f,d", [("CCO", "C2H6O", 0), ("CC(=O)O", "C2H4O2", 1), ("c1ccccc1", "C6H6", 4),
                                      ("C1=CC=CC=C1", "C6H6", 4), ("CC#N", "C2H3N", 2), ("ClCCl", "CH2Cl2", 0),
                                      ("c1ccncc1", "C5H5N", 4), ("c1cc[nH]c1", "C4H5N", 3), ("[Na", None, None)])
def test_formula(smi, f, d):
    if f is None:
        with pytest.raises(ValueError):
            chem.parse_smiles(smi)
    else:
        m = chem.parse_smiles(smi)
        assert (chem.formula(m), chem.dbe(m)) == (f, d)


def test_environments_ibuprofen():
    m = chem.parse_smiles(IBU)
    c = chem.environments(m, "13C")
    assert len(c) == 10 and sum(e.n for e in c) == 13  # 13 C, 10 Umgebungen
    h = chem.environments(m, "1H")
    assert sorted(e.n for e in h) == [1, 1, 1, 2, 2, 2, 3, 6]  # inkl. COOH
    assert sum(e.n for e in h) == 18
    assert "CH3 an CH" in {e.label for e in h}
    assert [e.exchangeable for e in h].count(True) == 1


def test_bad_smiles():
    for s in ("", "C(C", "C1CC", "C?C"):
        with pytest.raises(ValueError):
            chem.parse_smiles(s)


def test_aromatische_heteroatome_ohne_erfundene_h():
    """Thiophen, N-substituierte Azole und Coffein bekamen je Heteroatom ein H zu viel."""
    from peakwerk import chem
    from peakwerk.nmr import bereiche, hose

    for s, f in (("c1ccsc1", "C4H4S"), ("Cn1cccc1", "C5H7N"), ("c1cc[nH]c1", "C4H5N"), ("c1ccncc1", "C5H5N"),
                 ("Cn1cnc2c1c(=O)n(C)c(=O)n2C", "C8H10N4O2"), ("c1cscn1", "C3H3NS"), ("c1ccoc1", "C4H4O")):
        assert chem.formula(chem.parse_smiles(s)) == f
    thiophen = chem.parse_smiles("c1ccsc1")
    assert all(r["sphere"] == 4 and abs(r["shift"] - 126.5) < 2 for r in hose.predict(thiophen))
    assert bereiche.umgebung("1H", chem._skey(thiophen, 2))  # Statistikschlüssel weiter gültig
