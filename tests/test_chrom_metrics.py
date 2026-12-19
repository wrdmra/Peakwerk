"""Chromatographie-Kennzahlen: Vorgabe für ``peakwerk.chrom.metrics`` (Tests zuerst)."""
import pytest

from peakwerk.chrom import metrics as m


def test_retention():
    assert m.capacity_factor(5.0, 1.0) == pytest.approx(4.0)
    assert m.capacity_factor(1.0, 1.0) == pytest.approx(0.0)
    assert m.selectivity(5.0, 6.0, 1.0) == pytest.approx(1.25)
    assert m.selectivity(5.0, 5.0, 1.0) == pytest.approx(1.0)


def test_aufloesung():
    assert m.resolution(5.0, 6.0, 0.5, 0.5) == pytest.approx(2.0)
    assert m.resolution(6.0, 5.0, 0.5, 0.5) == pytest.approx(2.0)  # Betrag
    assert m.resolution_half_height(5.0, 6.0, 0.25, 0.25) == pytest.approx(1.18 * 1.0 / 0.5)


def test_bodenzahl():
    assert m.plates_half_height(10.0, 0.5) == pytest.approx(5.54 * 400)
    assert m.plates_tangent(10.0, 0.5) == pytest.approx(16 * 400)
    assert m.plate_height(150.0, 10000.0) == pytest.approx(0.015)


def test_symmetrie():
    assert m.tailing_factor(0.1, 0.1) == pytest.approx(1.0)
    assert m.tailing_factor(0.1, 0.3) == pytest.approx(2.0)
    assert m.asymmetry_factor(0.1, 0.15) == pytest.approx(1.5)


@pytest.mark.parametrize("call", [
    lambda: m.capacity_factor(1.0, 0.0), lambda: m.capacity_factor(0.5, 1.0),
    lambda: m.selectivity(1.0, 2.0, 1.0), lambda: m.selectivity(6.0, 5.0, 1.0), lambda: m.selectivity(5.0, 6.0, 0.0),
    lambda: m.resolution(5, 6, 0.0, 0.5), lambda: m.resolution(5, 6, 0.5, -1), lambda: m.resolution(-1, 6, 0.5, 0.5),
    lambda: m.resolution_half_height(5, 6, 0.0, 0.5), lambda: m.resolution_half_height(5, -6, 0.5, 0.5),
    lambda: m.plates_half_height(0, 0.5), lambda: m.plates_half_height(10, 0), lambda: m.plates_tangent(10, -1),
    lambda: m.plates_tangent(-1, 1), lambda: m.tailing_factor(0, 0.1), lambda: m.tailing_factor(0.1, 0),
    lambda: m.asymmetry_factor(0, 1), lambda: m.asymmetry_factor(1, -1), lambda: m.plate_height(0, 100), lambda: m.plate_height(100, 0),
])
def test_ungueltige_eingaben(call):
    with pytest.raises(ValueError):
        call()
