"""Einheiten-Umrechnung: Vorgabe für ``peakwerk.units`` (Tests zuerst)."""
import math

import pytest

from peakwerk import units as u


def test_wellenzahl():
    assert u.nm_to_wavenumber(500.0) == pytest.approx(20000.0)
    assert u.wavenumber_to_nm(20000.0) == pytest.approx(500.0)
    assert u.wavenumber_to_nm(u.nm_to_wavenumber(254.3)) == pytest.approx(254.3)


def test_energie():
    assert u.nm_to_ev(1239.841984) == pytest.approx(1.0)
    assert u.nm_to_ev(620.0) == pytest.approx(2.0, rel=1e-3)
    assert u.ev_to_nm(u.nm_to_ev(380.0)) == pytest.approx(380.0)


def test_verschiebung():
    assert u.ppm_to_hz(7.26, 400.0) == pytest.approx(2904.0)
    assert u.hz_to_ppm(2904.0, 400.0) == pytest.approx(7.26)
    assert u.ppm_to_hz(-1.5, 600.0) == pytest.approx(-900.0)
    assert u.hz_to_ppm(u.ppm_to_hz(3.3, 500.13), 500.13) == pytest.approx(3.3)


def test_streuvektor():
    # Cu Kα, 2θ = 30°: q = 4π·sin(15°)/1.5406
    assert u.two_theta_to_q(30.0, 1.5406) == pytest.approx(4 * math.pi * math.sin(math.radians(15)) / 1.5406)
    assert u.two_theta_to_q(0.0, 1.5406) == 0.0
    assert u.q_to_two_theta(u.two_theta_to_q(47.3, 1.5406), 1.5406) == pytest.approx(47.3)
    assert u.q_to_two_theta(4 * math.pi / 1.5406, 1.5406) == pytest.approx(180.0)


@pytest.mark.parametrize("call", [
    lambda: u.nm_to_wavenumber(0), lambda: u.nm_to_wavenumber(-5), lambda: u.wavenumber_to_nm(0),
    lambda: u.nm_to_ev(0), lambda: u.ev_to_nm(-1), lambda: u.ppm_to_hz(1, 0), lambda: u.hz_to_ppm(1, -400),
    lambda: u.two_theta_to_q(30, 0), lambda: u.two_theta_to_q(-1, 1.54), lambda: u.two_theta_to_q(181, 1.54),
    lambda: u.q_to_two_theta(-0.1, 1.54), lambda: u.q_to_two_theta(10, 1.54), lambda: u.q_to_two_theta(1, 0),
])
def test_ungueltige_eingaben(call):
    with pytest.raises(ValueError):
        call()
