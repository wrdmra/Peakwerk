from pathlib import Path

import numpy as np
import pytest

from peakwerk.epr import core

D = Path(__file__).parent / "data" / "epr"


@pytest.mark.parametrize("name", ["130406SB_CaWO4_Er_CW_5K_20.DSC", "130406SB_CaWO4_Er_CW_5K_20.DTA"])
def test_bes3t(name):
    b, y, info = core.read(D / name)  # eine der beiden Dateien genügt
    assert len(b) == len(y) == 1024 and b[0] == pytest.approx(10.0) and b[-1] == pytest.approx(610.0)  # 100–6100 G
    assert info["nu_ghz"] == pytest.approx(9.704197) and y.max() == 87530.0 and y.min() == -77926.0
    assert core.load(D / name)[0][1] == pytest.approx(10.0 + 600 / 1023)


@pytest.mark.parametrize("name", ["CuSO4_001.par", "CuSO4_001.spc"])
def test_esp(name):
    b, y, info = core.read(D / name)
    assert len(b) == 1024 and b[0] == pytest.approx(200.0) and b[-1] == pytest.approx(500.0)  # 2000–5000 G
    assert info["nu_ghz"] == pytest.approx(9.402987) and y.min() == pytest.approx(-3016.8193)
    ls = core.lines(b, y, info["nu_ghz"])
    assert len(ls) == 1 and ls[0].g == pytest.approx(2.147, abs=0.005)


def test_bes3t_komplex_und_einheit(tmp_path):
    n = 5
    (tmp_path / "k.DSC").write_text("#DESC\t1.2\nBSEQ\tLIT\nIKKF\tCPLX\nIRFMT\tF\nXPTS\t5\nXMIN\t300\nXWID\t4\nXUNI\t'mT'\nMWFQ 3.4e10\n")
    np.arange(2 * n, dtype="<f4").tofile(tmp_path / "k.DTA")
    b, y, info = core.read(tmp_path / "k.DSC")
    assert list(b) == [300, 301, 302, 303, 304] and list(y) == [0, 2, 4, 6, 8] and info["nu_ghz"] == pytest.approx(34.0)
    (tmp_path / "k.DSC").write_text("#DESC\nBSEQ BIG\nIKKF REAL\nIRFMT D\nXPTS 5\nXMIN 0\nXWID 4\nXUNI 's'\n")
    with pytest.raises(ValueError, match="Feldeinheiten"):
        core.read(tmp_path / "k.DSC")


def test_defekt(tmp_path):
    (tmp_path / "a.DSC").write_text("#DESC\nXPTS 10\nXMIN 0\nXWID 1\nIRFMT D\nBSEQ BIG\n")
    (tmp_path / "a.DTA").write_bytes(bytes(8))
    with pytest.raises(ValueError):
        core.read(tmp_path / "a.DTA")
    (tmp_path / "b.par").write_text("ANZ 4\nHCF 3000\nHSW 100\n")
    (tmp_path / "b.spc").write_bytes(bytes(8))
    with pytest.raises(ValueError):
        core.read(tmp_path / "b.spc")
    with pytest.raises(ValueError):
        core.read(tmp_path / "ohne.par")  # kein .spc daneben


def test_sniff():
    for p in D.iterdir():
        if p.suffix.lower() in (".dsc", ".dta", ".par", ".spc"):
            assert core.sniff(p), p


def test_sniff_negativ(tmp_path):
    csv = tmp_path / "a.csv"
    csv.write_text("100,1\n200,2\n")
    assert not core.sniff(csv)
    galactic = tmp_path / "g.spc"  # Galactic-SPC ohne .par
    galactic.write_bytes(b"\x00\x4b" + bytes(100))
    assert not core.sniff(galactic)
    gamry = tmp_path / "x.DTA"  # Gamry ohne .DSC
    gamry.write_text("EXPLAIN\tTAG\tCV\n")
    assert not core.sniff(gamry)
    (tmp_path / "x.DSC").write_text("kein Bruker")  # DSC ohne #DESC
    assert not core.sniff(gamry) and not core.sniff(tmp_path / "x.DSC")
    assert not core.sniff(tmp_path / "gibtsnicht.par")
