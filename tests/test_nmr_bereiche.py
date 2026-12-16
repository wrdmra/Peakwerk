"""Statistische Verschiebungsbereiche (peakwerk/nmr/data/bereiche.json) und Rückfall auf die Regeln."""
import json

from peakwerk import chem
from peakwerk.nmr import bereiche

IBUPROFEN = "CC(C)Cc1ccc(cc1)C(C)C(=O)O"  # wie tests/data/ibuprofen_1h und _13c


def test_tabelle_klein_und_geladen():
    assert bereiche.DATEI.stat().st_size < 2_000_000
    t = bereiche.tabelle()
    assert t["umgebung"]["13C"] and t["umgebung"]["1H"] and t["dichte"]["1H"]["klassen"]


def test_gruppen_ohne_struktur():
    assert bereiche.gruppen("1H", 7.1)[0] == "Aromat Ar-H"
    assert bereiche.gruppen("1H", 0.9)[0] == "CH3 aliphatisch"
    assert bereiche.gruppen("1H", 2.45)[0] == "Ar-CH3 / Ar-CH2"
    assert bereiche.gruppen("13C", 207)[0] == "Keton C=O"
    assert bereiche.gruppen("13C", 128)[0] == "Aromat"
    assert bereiche.gruppen("13C", 177)[0].startswith(("Ester", "Carbons"))
    assert bereiche.gruppen("13C", 900) == [] and len(bereiche.gruppen("1H", 7.1)) <= 4


def test_ibuprofen_signale_liegen_in_den_bereichen():
    """Gemessene Verschiebungen (tests/data/ibuprofen_*) liegen in den Bereichen ihrer Umgebung."""
    m = chem.parse_smiles(IBUPROFEN)
    c = {e.label: (e.lo, e.hi) for e in chem.environments(m, "13C")}
    h = {e.label: (e.lo, e.hi) for e in chem.environments(m, "1H")}
    assert c["C=O an CH, O, OH"][0] <= 181 <= c["C=O an CH, O, OH"][1]
    assert c["CH3 an CH"][0] <= 18.1 <= c["CH3 an CH"][1] and c["CH3 an CH"][0] <= 22.4 <= c["CH3 an CH"][1]
    assert h["CH3 an CH"][0] <= 0.9 <= h["CH3 an CH"][1]
    assert h["ArCH an ArC, ArCH"][0] <= 7.1 <= h["ArCH an ArC, ArCH"][1]


def test_rueckfall_ohne_datei(monkeypatch, tmp_path):
    monkeypatch.setattr(bereiche, "DATEI", tmp_path / "fehlt.json")
    bereiche.tabelle.cache_clear()
    try:
        assert bereiche.tabelle() == {} and bereiche.gruppen("1H", 7.1) == []
        m = chem.parse_smiles("CC(C)=O")
        assert {e.label: (e.lo, e.hi) for e in chem.environments(m, "13C")}["C=O an CH3, O"] == (195, 220)
    finally:
        monkeypatch.undo()
        bereiche.tabelle.cache_clear()


def test_organometall_bleibt_bei_den_regeln():
    m = chem.parse_smiles("C[Si](C)(C)C")
    assert next(e for e in chem.environments(m, "1H")).lo == -0.1
    assert json.loads(bereiche.DATEI.read_text(encoding="utf-8"))["min_n"] >= 30
