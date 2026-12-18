"""Kinetik: Vorgabe für ``peakwerk.kinetics`` (Tests zuerst)."""
import numpy as np
import pytest

from peakwerk import kinetics as kin

T = np.array([280.0, 290.0, 300.0, 310.0, 320.0])


def test_arrhenius():
    k = 1e10 * np.exp(-50e3 / (kin.R * T))
    a = kin.arrhenius(T, k)
    assert a.ea_kj == pytest.approx(50.0, rel=1e-9) and a.ln_a == pytest.approx(np.log(1e10), rel=1e-9)
    assert a.r2 == pytest.approx(1.0)


def test_eyring():
    k = kin.K_B * T / kin.H * np.exp(-60e3 / (kin.R * T) + (-20.0) / kin.R)
    e = kin.eyring(T, k)
    assert e.dh_kj == pytest.approx(60.0, rel=1e-9) and e.ds_j == pytest.approx(-20.0, rel=1e-9)
    assert e.dg_kj == pytest.approx(60.0 + 298.15 * 20.0 / 1000, rel=1e-9)
    assert e.r2 == pytest.approx(1.0)


def test_streuung_senkt_r2():
    k = 1e10 * np.exp(-50e3 / (kin.R * T)) * (1 + np.array([0.05, -0.04, 0.03, -0.05, 0.02]))
    assert 0.9 < kin.arrhenius(T, k).r2 < 1.0


def test_fehlerfaelle():
    for fn in (kin.arrhenius, kin.eyring):
        with pytest.raises(ValueError):
            fn(T[:2], [1.0, 2.0])
        with pytest.raises(ValueError):
            fn(T, np.ones(4))
        with pytest.raises(ValueError):
            fn([-1.0, 300, 310], [1, 2, 3])
        with pytest.raises(ValueError):
            fn(T, [1, 2, 0, 4, 5])
        with pytest.raises(ValueError):
            fn([300, 300, 300], [1, 2, 3])
