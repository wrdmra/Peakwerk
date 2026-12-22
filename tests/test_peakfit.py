"""Tests für peakwerk.peakfit mit synthetischen Spektren (festes Rauschen)."""
import math

import numpy as np

from peakwerk import peakfit
from peakwerk.peakfit import fit_peaks
import pytest

FW_G = math.sqrt(math.pi / (4 * math.log(2)))


def _spec(shape, comps, base=(0.0, 0.0), noise=0.01, seed=1, n=600, rng=(0, 100)):
    x = np.linspace(*rng, n)
    y = base[0] + base[1] * x
    for x0, h, w, eta in comps:
        y = y + h * peakfit._profile(x, x0, w, eta, shape)
    return x, y + np.random.default_rng(seed).normal(0, noise, n)


def _within(par, err, true, k=4.0):
    assert abs(par - true) <= k * max(err, 1e-9), (par, err, true)


def test_gauss_parameter_und_flaeche():
    x, y = _spec("gauss", [(50, 10, 4, 0)], base=(1, 0.01))
    r = fit_peaks(x, y, [{"x0": 49, "height": 8, "width": 3}], shape="gauss", baseline="linear")
    assert r.ok and r.r2 > 0.999
    p, e = r.params[0], r.errors[0]
    _within(p["x0"], e["x0"], 50)
    _within(p["height"], e["height"], 10)
    _within(p["fwhm"], e["fwhm"], 4)
    assert math.isclose(p["area"], p["height"] * p["fwhm"] * FW_G, rel_tol=1e-9)
    assert e["area"] > 0 and e["eta"] == 0.0


def test_lorentz_flaeche():
    x, y = _spec("lorentz", [(40, 5, 3, 1)], rng=(0, 200), n=2000)
    r = fit_peaks(x, y, [{"x0": 41, "height": 4, "width": 2}], shape="lorentz", baseline="none")
    p = r.params[0]
    assert r.ok and math.isclose(p["area"], p["height"] * p["fwhm"] * math.pi / 2, rel_tol=1e-9)
    _within(p["fwhm"], r.errors[0]["fwhm"], 3)


def test_voigt_und_pseudovoigt():
    for shape in ("voigt", "pseudovoigt"):
        x, y = _spec(shape, [(50, 10, 5, 0.4)], base=(2, 0))
        r = fit_peaks(x, y, [{"x0": 51, "height": 7, "width": 4}], shape=shape, baseline="const")
        assert r.ok, r.message
        p, e = r.params[0], r.errors[0]
        _within(p["x0"], e["x0"], 50)
        _within(p["height"], e["height"], 10)
        _within(p["fwhm"], e["fwhm"], 5)
        _within(p["eta"], e["eta"], 0.4)


def test_voigt_flaeche_numerisch():
    x = np.linspace(-400, 400, 400001)
    num = np.trapezoid(3.0 * peakfit._profile(x, 0, 2.0, 0.3, "voigt"), x)
    assert math.isclose(peakfit._area(3.0, 2.0, 0.3, "voigt"), num, rel_tol=2e-3)


def test_zwei_ueberlappende_peaks():
    comps = [(48, 10, 5, 0.3), (54, 6, 4, 0.3)]
    x, y = _spec("pseudovoigt", comps, base=(0.5, 0.0))
    r = fit_peaks(x, y, [{"x0": 47, "height": 8, "width": 4}, {"x0": 55, "height": 5, "width": 3}],
                  shape="pseudovoigt", baseline="const")
    assert r.ok and len(r.params) == 2 and len(r.components) == 2
    for p, e, (x0, h, w, _) in zip(r.params, r.errors, comps):
        _within(p["x0"], e["x0"], x0)
        _within(p["height"], e["height"], h)
        _within(p["fwhm"], e["fwhm"], w)
    assert np.allclose(r.curve, r.baseline_curve + sum(r.components))


def test_grenzen_eingehalten():
    x, y = _spec("gauss", [(50, 10, 4, 0)])
    # Standard: x0 ± halbe Startbreite -> Peak bei 50 ist nicht erreichbar, Startwert 46 mit width 4 -> max 48
    r = fit_peaks(x, y, [{"x0": 46, "height": 5, "width": 4}], shape="gauss", baseline="none")
    assert 44 - 1e-9 <= r.params[0]["x0"] <= 48 + 1e-9
    # Überschrieben
    r = fit_peaks(x, y, [{"x0": 46, "height": 5, "width": 4}], shape="gauss", baseline="none",
                  bounds={"x0": (-3, 8), "fwhm": (3.5, 4.5), "height": (0, 9)})
    p = r.params[0]
    assert math.isclose(p["x0"], 50, abs_tol=0.1) and p["height"] <= 9 + 1e-9 and 3.5 <= p["fwhm"] <= 4.5


def test_rueckfall_bei_muell():
    assert not fit_peaks([], [], [{"x0": 1, "height": 1, "width": 1}]).ok
    assert not fit_peaks([1, 2], [1, 2], [{"x0": 1, "height": 1, "width": 1}]).ok
    assert not fit_peaks([1, 2, 3], [1, np.nan, 3], [{"x0": 1, "height": 1, "width": 1}]).ok
    x = np.linspace(0, 10, 50)
    assert not fit_peaks(x, x, []).ok
    assert not fit_peaks(x, x, [{"x0": 1, "height": 1, "width": 0}]).ok
    assert not fit_peaks(x, x, [{"x0": 1, "height": 1, "width": 1}], shape="quatsch").ok
    assert not fit_peaks(x, x[:10], [{"x0": 1, "height": 1, "width": 1}]).ok
    r = fit_peaks(x, np.random.default_rng(3).normal(size=50), [{"x0": 5, "height": 1, "width": 1}])
    assert isinstance(r.ok, bool) and len(r.params) == 1  # Rauschen: keine Exception


def test_gewichtung_nach_unsicherheit_je_punkt():
    x = np.linspace(0, 10, 201)
    true = 100 * np.exp(-4 * np.log(2) * (x - 5) ** 2)
    y, sigma = true.copy(), np.ones_like(x)
    y[95] += 40  # ein Ausreißer mit großer Unsicherheit darf die Höhe nicht mehr verschieben
    sigma[95] = 1e4
    peak = [{"x0": 5.0, "height": 90.0, "width": 1.0}]
    plain = fit_peaks(x, y, peak, "gauss", "none")
    weighted = fit_peaks(x, y, peak, "gauss", "none", sigma=sigma)
    assert weighted.params[0]["height"] == pytest.approx(100, abs=1e-3)
    assert plain.params[0]["height"] > 100.5
    same = fit_peaks(x, y, peak, "gauss", "none", sigma=np.full_like(x, 7.0))
    assert same.params[0]["height"] == pytest.approx(plain.params[0]["height"], rel=1e-6)
    assert same.errors[0]["height"] == pytest.approx(plain.errors[0]["height"], rel=1e-4)


def test_zaehlstatistik_aus_xrdml(tmp_path):
    from peakwerk.xrd import core

    p = tmp_path / "a.xrdml"
    p.write_text('<xrdMeasurements><xrdMeasurement><scan><dataPoints><positions axis="2Theta"><startPosition>10'
                 '</startPosition><endPosition>12</endPosition></positions><commonCountingTime>4</commonCountingTime>'
                 '<counts unit="counts">100 400 0</counts></dataPoints></scan></xrdMeasurement></xrdMeasurements>',
                 encoding="utf-8")
    assert core.read(p)[1].tolist() == [25, 100, 0]
    assert core.counting_sigma(p).tolist() == [2.5, 5, 0.25]
    assert core.counting_sigma(tmp_path / "a.xy") is None
