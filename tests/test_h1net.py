"""¹H-Kopf ``h1net``: gleiche Zahlen wie das Trainingsskript, Rückfall, Streuung, lazy Import."""
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from peakwerk import chem
from peakwerk.nmr import c13net, h1net, hose, simulate

ROOT = Path(__file__).resolve().parents[1]
SMILES = ("CCOC(C)=O", "CC(C)Cc1ccc(C(C)C(=O)O)cc1", "Cn1cnc2c1c(=O)n(C)c(=O)n2C", "C=CC(=O)OCC1CCCCC1")


def mol(smiles):
    m = chem.parse_smiles(smiles)
    m.classes = chem._classes(m.atoms)
    return m


def test_wie_im_trainingsskript(monkeypatch):
    pytest.importorskip("rdkit")
    monkeypatch.syspath_prepend(str(ROOT / "tools"))
    import build_h1net

    for s in SMILES:
        m = mol(s)
        sig = {i: [0.0] for i, a in enumerate(m.atoms) if a.el == "C" and a.h}
        d = build_h1net.collect([(m, sig)], hose.table_h())
        want, sd = h1net.combine(h1net.model(), d["h"], d["rows"])
        got = h1net.predict(mol(s))
        assert [p["atom"] for p in got] == list(sig)
        assert [p["shift"] for p in got] == pytest.approx(want.tolist(), abs=1e-4)
        assert [p["sd"] for p in got] == pytest.approx(sd.tolist(), abs=1e-4)
        assert all(p["source"] == c13net.SOURCE and 0 < p["sd"] < 2 for p in got)


def test_kopf_aendert_die_tabelle_und_wird_von_der_simulation_benutzt():
    m = mol("C=CC(=O)OCC1CCCCC1")
    net, table = h1net.predict(m), hose.predict_h(m)
    assert max(abs(a["shift"] - b["shift"]) for a, b in zip(net, table)) > 0.01
    shifts = [e.delta for e in simulate.environments(chem.parse_smiles("CCOC(C)=O"), 400.0)]
    want = [p["shift"] for p in h1net.predict(mol("CCOC(C)=O"))]
    assert sorted(shifts) == pytest.approx(sorted(want), abs=1e-6)


def test_rueckfall_ohne_gewichte_und_am_metall(monkeypatch, tmp_path):
    m = mol("CN1C=CN(C)C1=[Ag]Cl")
    for p, t in zip(h1net.predict(m), hose.predict_h(m)):
        if chem.am_metall(m, p["atom"]):
            assert p == t
    monkeypatch.setattr(h1net, "DATA", tmp_path / "fehlt.npz")
    h1net.model.cache_clear()
    try:
        assert h1net.predict(mol("CCO")) == hose.predict_h(mol("CCO"))
    finally:
        h1net.model.cache_clear()


def test_rueckfall_wenn_rdkit_ablehnt(monkeypatch):
    def fail(mol):
        raise ValueError("Valenz")

    monkeypatch.setattr(h1net, "trunk", fail)
    assert h1net.predict(mol("CCO")) == hose.predict_h(mol("CCO"))


def test_import_ohne_rdkit_und_gewichte():
    code = ("import sys; from peakwerk.nmr import simulate, h1net; "
            "assert 'rdkit' not in sys.modules; assert h1net.model.cache_info().currsize == 0")
    subprocess.run([sys.executable, "-c", code], cwd=ROOT, check=True)
    assert np.load(h1net.DATA)["seeds"] == 3
