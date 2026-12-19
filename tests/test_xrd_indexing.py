"""hkl-Zuordnung: Vorgabe für ``peakwerk.xrd.indexing`` (Tests zuerst)."""
import pytest

from peakwerk.xrd import indexing as ix
from peakwerk.xrd.lattice import two_theta

NACL = (5.6402, 5.6402, 5.6402, 90.0, 90.0, 90.0)
CU = 1.5406


def calc(h, k, l, cell=NACL):
    return two_theta(h, k, l, *cell[:3], CU, *cell[3:])


def test_kubische_zelle_wird_zugeordnet():
    messung = [calc(1, 1, 1) + 0.03, calc(2, 0, 0) + 0.03, calc(2, 2, 0) - 0.05]
    r = ix.assign_hkl(messung, NACL, CU)
    assert [m.hkl for m in r] == [(1, 1, 1), (2, 0, 0), (2, 2, 0)]
    assert r[0].two_theta_calc == pytest.approx(calc(1, 1, 1))
    assert r[0].delta == pytest.approx(-0.03) and r[2].delta == pytest.approx(0.05)


def test_gleichstand_bevorzugt_das_groesste_tupel():
    r = ix.assign_hkl([calc(2, 2, 0)], NACL, CU)
    assert r[0].hkl == (2, 2, 0)  # (2,0,2) und (0,2,2) liegen gleich weit


def test_nichts_passt():
    assert ix.assign_hkl([20.0, calc(2, 0, 0) + 0.03], NACL, CU)[0] is None
    assert ix.assign_hkl([calc(2, 0, 0) + 0.03], NACL, CU, tol_deg=0.01) == [None]
    assert ix.assign_hkl([calc(2, 2, 0)], NACL, CU, max_index=1) == [None]
    assert ix.assign_hkl([], NACL, CU) == []


def test_hexagonale_zelle():
    cell = (4.9134, 4.9134, 5.4052, 90.0, 90.0, 120.0)
    r = ix.assign_hkl([calc(1, 0, 0, cell), calc(0, 0, 1, cell), calc(1, 0, 1, cell)], cell, CU)
    assert [m.hkl for m in r] == [(1, 0, 0), (0, 0, 1), (1, 0, 1)]


def test_friedel_paare_nur_einmal():
    r = ix.assign_hkl([calc(1, 1, 1)], NACL, CU)
    assert r[0].hkl == (1, 1, 1) and all(x >= 0 for x in (r[0].hkl[0],))


@pytest.mark.parametrize("kw", [dict(cell=(5, 5, 5)), dict(wavelength=0.0), dict(tol_deg=-0.1), dict(max_index=0)])
def test_ungueltige_eingaben(kw):
    args = dict(cell=NACL, wavelength=CU) | kw
    with pytest.raises(ValueError):
        ix.assign_hkl([30.0], **args)
