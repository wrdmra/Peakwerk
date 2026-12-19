"""Karplus: Vorgabe für ``peakwerk.nmr.karplus`` (Tests zuerst)."""
import pytest

from peakwerk.nmr import karplus as k


def test_karplus_werte():
    assert k.karplus(0) == pytest.approx(8.06)
    assert k.karplus(180) == pytest.approx(10.26)
    assert k.karplus(90) == pytest.approx(1.40)
    assert k.karplus(60) == pytest.approx(2.79)
    assert k.karplus(-60) == pytest.approx(k.karplus(60)) and k.karplus(420) == pytest.approx(k.karplus(60))
    assert k.karplus(0, a=10.0, b=0.0, c=0.0) == pytest.approx(10.0)


def test_dihedral_zwei_loesungen():
    w = k.dihedral_from_j(2.79)
    assert len(w) == 2 and w == sorted(w)
    assert w[0] == pytest.approx(60.0, abs=1e-4) and w[1] == pytest.approx(110.99, abs=0.01)
    assert all(k.karplus(x) == pytest.approx(2.79) for x in w)


def test_dihedral_rand_und_eine_loesung():
    assert k.dihedral_from_j(10.26) == pytest.approx([180.0], abs=1e-3)  # x = −1; die andere Wurzel liegt über 1
    assert k.dihedral_from_j(8.06) == pytest.approx([0.0, 149.12], abs=0.01)  # x = 1 und x ≈ −0,858
    w = k.dihedral_from_j(1.40)
    assert w == pytest.approx([81.84, 90.0], abs=0.02)


def test_dihedral_keine_loesung():
    assert k.dihedral_from_j(1.0) == []  # unter dem Minimum
    assert k.dihedral_from_j(12.0) == []  # über dem Maximum
    assert k.dihedral_from_j(3.0, a=0.0) == []


def test_j_bereich():
    lo, hi = k.j_range()
    assert lo == pytest.approx(1.40 - 1.10**2 / (4 * 7.76))
    assert hi == pytest.approx(10.26)
    with pytest.raises(ValueError):
        k.j_range(a=0.0)
    with pytest.raises(ValueError):
        k.j_range(a=-1.0)
    assert k.j_range(a=1.0, b=4.0, c=0.0) == pytest.approx((-3.0, 5.0))  # Minimum x = −2 liegt außerhalb → Rand x = −1
