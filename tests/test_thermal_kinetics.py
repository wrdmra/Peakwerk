"""Thermoanalyse-Kinetik: Vorgabe für ``peakwerk.thermal.kinetics`` (Tests zuerst)."""
import math

import pytest

from peakwerk.thermal import kinetics as k

R = k.R
TP = [430.0, 440.0, 450.0, 460.0, 470.0]


def test_kissinger_findet_ea():
    ea, a = 80e3, 1e10
    beta = [t * t * a * math.exp(-ea / (R * t)) for t in TP]  # ln(β/T²) = ln a − Ea/(R·T)
    f = k.kissinger(beta, TP)
    assert f.ea_kj == pytest.approx(80.0, rel=1e-9) and f.intercept == pytest.approx(math.log(a), rel=1e-9)
    assert f.r2 == pytest.approx(1.0)


def test_ozawa_findet_ea():
    ea = 120e3
    beta = [math.exp(25.0 - 1.052 * ea / (R * t)) for t in TP]
    f = k.ozawa(beta, TP)
    assert f.ea_kj == pytest.approx(120.0, rel=1e-9) and f.intercept == pytest.approx(25.0, rel=1e-9)
    assert f.r2 == pytest.approx(1.0)


def test_streuung_senkt_r2():
    beta = [t * t * 1e10 * math.exp(-80e3 / (R * t)) * (1 + e) for t, e in zip(TP, [0.05, -0.04, 0.03, -0.05, 0.02])]
    assert 0.9 < k.kissinger(beta, TP).r2 < 1.0


def test_kristallinitaet():
    assert k.crystallinity(100.0, 200.0) == pytest.approx(50.0)
    assert k.crystallinity(100.0, 200.0, dh_cold=20.0) == pytest.approx(40.0)
    assert k.crystallinity(80.0, 200.0, filler_fraction=0.2) == pytest.approx(50.0)
    assert k.crystallinity(0.0, 200.0) == 0.0


@pytest.mark.parametrize("fn", [k.kissinger, k.ozawa])
def test_fehler_der_geradenmethoden(fn):
    with pytest.raises(ValueError):
        fn([5, 10], [430, 440])
    with pytest.raises(ValueError):
        fn([5, 10, 15], [430, 440])
    with pytest.raises(ValueError):
        fn([5, 0, 15], [430, 440, 450])
    with pytest.raises(ValueError):
        fn([5, 10, 15], [430, -1, 450])
    with pytest.raises(ValueError):
        fn([5, 10, 15], [440, 440, 440])


@pytest.mark.parametrize("call", [
    lambda: k.crystallinity(10, 0), lambda: k.crystallinity(10, -5), lambda: k.crystallinity(10, 100, filler_fraction=1.0),
    lambda: k.crystallinity(10, 100, filler_fraction=-0.1), lambda: k.crystallinity(-1, 100), lambda: k.crystallinity(10, 100, dh_cold=-1),
    lambda: k.crystallinity(10, 100, dh_cold=20),
])
def test_fehler_kristallinitaet(call):
    with pytest.raises(ValueError):
        call()
