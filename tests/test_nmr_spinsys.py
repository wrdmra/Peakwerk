import numpy as np
import pytest

from peakwerk.nmr.spinsys import lines


def _J(n, pairs):
    J = np.zeros((n, n))
    for (i, j), v in pairs.items():
        J[i, j] = J[j, i] = v
    return J


def test_a2_singulett():
    L = lines(np.array([100.0, 100.0]), _J(2, {(0, 1): 7.0}))
    # entartete Linien werden nicht zusammengefasst: alle bei 100 Hz, Summe 2
    assert all(f == pytest.approx(100.0) for f, _ in L)
    assert sum(i for _, i in L) == pytest.approx(2.0)


def test_ax_zwei_dubletts():
    L = lines(np.array([0.0, 1000.0]), _J(2, {(0, 1): 8.0}))
    assert len(L) == 4
    f = [x[0] for x in L]
    assert f[1] - f[0] == pytest.approx(8.0, abs=0.05)
    assert f[3] - f[2] == pytest.approx(8.0, abs=0.05)
    assert sum(x[1] for x in L) == pytest.approx(2.0)
    assert all(x[1] == pytest.approx(0.5, abs=0.01) for x in L)


def test_ab_dacheffekt():
    dnu, j = 20.0, 10.0
    L = lines(np.array([0.0, dnu]), _J(2, {(0, 1): j}))
    assert len(L) == 4
    c = np.hypot(dnu, j)
    # Linienlage: Mitte +-C/2 +- J/2; innere Linien 1+J/C, äußere 1-J/C (Summe 4 -> hier 2 normiert)
    f = [x[0] for x in L]
    assert f[1] - f[0] == pytest.approx(j, abs=1e-6)
    assert f[2] - f[0] == pytest.approx(c, abs=1e-6)
    i = [x[1] for x in L]
    assert i[1] == pytest.approx(i[2])
    assert i[0] == pytest.approx(i[3])
    assert i[1] > i[0]
    assert i[1] / i[0] == pytest.approx((c + j) / (c - j), rel=1e-6)


def test_amx_zwoelf_linien():
    L = lines(np.array([0.0, 1000.0, 2500.0]), _J(3, {(0, 1): 5.0, (0, 2): 9.0, (1, 2): 13.0}))
    assert len(L) == 12
    assert sum(x[1] for x in L) == pytest.approx(3.0)


def test_abx_plausibel():
    L = lines(np.array([0.0, 20.0, 3000.0]), _J(3, {(0, 1): 10.0, (0, 2): 6.0, (1, 2): 3.0}))
    assert 8 <= len(L) <= 14
    assert sum(x[1] for x in L) == pytest.approx(3.0, rel=0.01)


def test_zu_viele_spins():
    with pytest.raises(ValueError):
        lines(np.zeros(9), np.zeros((9, 9)))
