"""¹³C-Netz: Übereinstimmung mit shiftpred 1.2.0, Literaturwerte, Lösungsmittel, Rückfall auf die Schalentabelle."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

from peakwerk import chem
from peakwerk.nmr import c13net, hose

REF = {  # (SMILES, Lösungsmittel): Werte aus shiftpred 1.2.0 mit PyTorch
    ("CC(=O)OCC", None): [20.98, 170.9, 60.33, 14.23],
    ("CC(=O)OCC", "cdcl3"): [21.12, 171.03, 60.43, 14.27],
    ("CC(=O)OCC", "d2o"): [22.09, 172.43, 60.51, 14.34],
    ("Cn1cnc2c1c(=O)n(C)c(=O)n2C", "dmso"): [33.48, 142.28, 148.71, 107.12, 154.45, 28.01, 151.13, 29.34],
    ("N#Cc1ccncc1", None): [116.6, 119.84, 125.47, 150.88, 150.88, 125.47],
    ("C[N+](C)(C)CC([O-])=O", "d2o"): [55.19, 55.19, 55.19, 71.2, 173.22],
}


def _shifts(smiles, solvent=None):
    return [p["shift"] for p in c13net.predict(chem.parse_smiles(smiles), solvent)]


@pytest.mark.parametrize("key", list(REF))
def test_wie_original(key):
    assert _shifts(*key) == pytest.approx(REF[key], abs=0.05)


def test_literatur_schwachstellen_der_schalentabelle():
    assert _shifts("CCO")[1] == pytest.approx(58, abs=2)
    assert _shifts("Cc1ccccc1")[2] == pytest.approx(129, abs=1.5)


def test_kekule_gleich_aromatisch():
    assert _shifts("C1=CC=CC=C1C") == pytest.approx(_shifts("c1ccccc1C"), abs=1e-3)


@pytest.mark.parametrize("smiles", ["C", "CC(=O)[O-].[Na+]", "C[Si](C)(C)C", "[13CH3]O", "[2H]C([2H])([2H])O"])
def test_randfaelle_ohne_rueckfall(smiles):
    res = c13net.predict(chem.parse_smiles(smiles))
    assert res and all(p["source"] == c13net.SOURCE and -20 < p["shift"] < 240 and p["sd"] > 0 for p in res)


def test_rueckfall(monkeypatch, tmp_path):
    mol = chem.parse_smiles("CCO")
    want = [p["shift"] for p in hose.predict(mol)]
    c13net._weights.cache_clear()
    monkeypatch.setattr(c13net, "DATA", tmp_path / "fehlt.npz")
    res = c13net.predict(mol)
    assert [p["shift"] for p in res] == want and res[0]["source"] == "Schalentabelle"
    monkeypatch.undo()
    mol.atoms[0].h = 5  # fünf H am Kohlenstoff nimmt RDKit nicht an
    assert c13net.predict(mol)[0]["source"] == "Schalentabelle"
