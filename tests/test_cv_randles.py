"""Randles–Ševčík: Vorgabe für ``peakwerk.cv.randles`` (Tests zuerst)."""
import math

import pytest

from peakwerk.cv import randles as r


def test_spitzenstrom_bekannter_wert():
    # n = 1, A = 0,0707 cm², C = 1 mM = 1e-6 mol/cm³, D = 7e-6 cm²/s, v = 0,1 V/s, 298,15 K
    ip = r.peak_current(1, 0.0707, 1e-6, 7e-6, 0.1)
    assert ip == pytest.approx(1.5891e-5, rel=2e-3)


def test_skalierung():
    base = r.peak_current(1, 0.07, 1e-6, 7e-6, 0.1)
    assert r.peak_current(1, 0.07, 1e-6, 7e-6, 0.4) == pytest.approx(2 * base)  # ∝ √v
    assert r.peak_current(1, 0.07, 2e-6, 7e-6, 0.1) == pytest.approx(2 * base)  # ∝ C
    assert r.peak_current(2, 0.07, 1e-6, 7e-6, 0.1) == pytest.approx(2 ** 1.5 * base)  # ∝ n^1,5


def test_diffusion_aus_steigung_ist_umkehrung():
    n, a, c, d = 1, 0.0707, 1e-6, 7e-6
    slope = r.peak_current(n, a, c, d, 1.0)  # ip bei √v = 1
    assert r.diffusion_from_slope(slope, n, a, c) == pytest.approx(d, rel=1e-9)
    n = 2
    slope = r.peak_current(n, a, c, d, 1.0, 310.0)
    assert r.diffusion_from_slope(slope, n, a, c, 310.0) == pytest.approx(d, rel=1e-9)


def test_nernst_und_reversibel():
    assert r.nernst_delta_ep(1) == pytest.approx(0.0570, abs=2e-4)
    assert r.nernst_delta_ep(2) == pytest.approx(r.nernst_delta_ep(1) / 2)
    assert r.reversible(0.060, 1) is True
    assert r.reversible(0.0570 * 1.15 + 1e-6, 1) is False
    assert r.reversible(0.0, 1) is True


@pytest.mark.parametrize("call", [
    lambda: r.peak_current(0, 0.07, 1e-6, 7e-6, 0.1), lambda: r.peak_current(1, 0, 1e-6, 7e-6, 0.1),
    lambda: r.peak_current(1, 0.07, -1e-6, 7e-6, 0.1), lambda: r.peak_current(1, 0.07, 1e-6, 0, 0.1),
    lambda: r.peak_current(1, 0.07, 1e-6, 7e-6, 0), lambda: r.peak_current(1, 0.07, 1e-6, 7e-6, 0.1, 0),
    lambda: r.diffusion_from_slope(0, 1, 0.07, 1e-6), lambda: r.diffusion_from_slope(1e-5, 0, 0.07, 1e-6),
    lambda: r.nernst_delta_ep(0), lambda: r.nernst_delta_ep(1, -5), lambda: r.reversible(-0.01, 1),
    lambda: r.reversible(0.06, 1, tolerance=-0.1),
])
def test_ungueltige_eingaben(call):
    with pytest.raises(ValueError):
        call()
