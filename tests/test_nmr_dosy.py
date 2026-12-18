"""DOSY: Vorgabe für ``peakwerk.nmr.dosy`` (Tests zuerst)."""
import numpy as np
import pytest

from peakwerk.nmr import dosy

G = np.linspace(0.05, 0.5, 12)
DELTA, BIG = 2e-3, 0.1


def test_b_wert():
    b = dosy.b_value(G, DELTA, BIG)
    assert b[0] == pytest.approx((dosy.GAMMA_H * 0.05 * DELTA) ** 2 * (BIG - DELTA / 3))
    assert np.all(np.diff(b) > 0)


def test_fit_findet_d():
    b = dosy.b_value(G, DELTA, BIG)
    i = 5.0 * np.exp(-1.0e-9 * b)
    f = dosy.fit_diffusion(G, i, DELTA, BIG)
    assert f.d == pytest.approx(1.0e-9, rel=1e-9) and f.i0 == pytest.approx(5.0)
    assert f.r2 == pytest.approx(1.0) and f.sd < 1e-15


def test_fit_mit_rauschen_hat_fehler():
    b = dosy.b_value(G, DELTA, BIG)
    i = 5.0 * np.exp(-1.0e-9 * b) * (1 + np.random.default_rng(2).normal(scale=0.02, size=len(G)))
    f = dosy.fit_diffusion(G, i, DELTA, BIG)
    assert f.d == pytest.approx(1.0e-9, rel=0.1) and f.sd > 0 and f.r2 < 1.0


def test_nichtpositive_punkte_werden_ausgelassen():
    b = dosy.b_value(G, DELTA, BIG)
    i = 5.0 * np.exp(-1.0e-9 * b)
    i[-1] = 0.0
    i[-2] = -1.0
    assert dosy.fit_diffusion(G, i, DELTA, BIG).d == pytest.approx(1.0e-9, rel=1e-9)


def test_stokes_einstein():
    assert dosy.stokes_einstein_radius(1.0e-9) == pytest.approx(2.45e-10, rel=0.01)  # Wasser, 25 °C
    assert dosy.stokes_einstein_radius(2.0e-9) < dosy.stokes_einstein_radius(1.0e-9)


def test_fehlerfaelle():
    with pytest.raises(ValueError):
        dosy.fit_diffusion(G[:2], [1.0, 0.9], DELTA, BIG)
    with pytest.raises(ValueError):
        dosy.fit_diffusion(G, np.ones(5), DELTA, BIG)
    with pytest.raises(ValueError):
        dosy.fit_diffusion([0.1, 0.1, 0.1, 0.1], [1, 0.9, 0.8, 0.7], DELTA, BIG)
    with pytest.raises(ValueError):
        dosy.stokes_einstein_radius(0.0)
    with pytest.raises(ValueError):
        dosy.stokes_einstein_radius(1e-9, temperature=-1)
