"""Erwartete Kreuzpeaks je Kandidat gegen gepickte 2D-Peaks."""
from peakwerk import candidates as ca
from peakwerk.nmr.core import Multiplet

H = [Multiplet(1.1, 1.3, 1.2, "t", [], nh=3), Multiplet(3.5, 3.7, 3.6, "q", [], nh=2)]
C = [18.0, 58.0]


def _rank(smiles, contacts, **kw):
    d = ca.Measurements(h=H, c=C, contacts=contacts, **kw)
    return ca.rank({smiles: "x"}, d)[0][0]


def test_ethanol_explains_all_peaks():
    contacts = [("HSQC", 1.2, 18.0), ("HSQC", 3.6, 58.0), ("COSY", 1.2, 3.6), ("HMBC", 1.2, 58.0), ("HMBC", 3.6, 18.0)]
    r = _rank("CCO", contacts)
    assert not r.cross["unexplained"] and not r.cross["missing"]
    assert [m["type"] for m in r.cross["matched"]].count("HSQC") == 2
    assert r.cross_score == 1.0
    assert {"type", "f2", "f1", "text"} == set(r.cross["matched"][0])


def test_missing_and_unexplained():
    # HSQC CH3 fehlt, dafür ein HSQC-Peak, den Ethanol nicht erklärt; fehlender HMBC zählt nicht
    r = _rank("CCO", [("HSQC", 3.6, 58.0), ("HSQC", 1.2, 58.0), ("COSY", 1.2, 3.6)])
    assert [m["type"] for m in r.cross["missing"]].count("HSQC") == 1
    assert r.cross["unexplained"] == [{"type": "HSQC", "f2": 1.2, "f1": 58.0, "text": r.cross["unexplained"][0]["text"]}]
    assert 0 < r.cross_score < 1


def test_wrong_isomer_scores_worse():
    contacts = [("HSQC", 1.2, 18.0), ("HSQC", 3.6, 58.0), ("COSY", 1.2, 3.6)]
    good, bad = _rank("CCO", contacts), _rank("COC", contacts)
    assert good.cross_score == 1.0
    assert bad.cross_score < good.cross_score
    assert bad.cross["unexplained"] or bad.cross["missing"]


def test_without_2d_nothing_changes():
    r = ca.rank({"CCO": "x"}, ca.Measurements(h=H, c=C))[0][0]
    assert r.cross == {} and r.cross_score is None
