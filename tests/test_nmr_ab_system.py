"""AB-System: Vorgabe für ``peakwerk.nmr.ab_system`` (Tests zuerst)."""
import math

import pytest

from peakwerk.nmr import ab_system as ab

C = math.sqrt(30.0**2 + 10.0**2) / 2  # 15,8114


def test_linien_eines_ab_systems():
    lines = ab.ab_lines(1000.0, 10.0, 30.0)
    assert [x for x, _ in lines] == pytest.approx([1000 + C + 5, 1000 + C - 5, 1000 - C + 5, 1000 - C - 5])
    ints = [i for _, i in lines]
    assert ints == pytest.approx([1 - 10 / (2 * C), 1 + 10 / (2 * C), 1 + 10 / (2 * C), 1 - 10 / (2 * C)])
    assert sum(ints) == pytest.approx(4.0)


def test_parameter_und_umkehrung():
    freqs = [x for x, _ in ab.ab_lines(1000.0, 10.0, 30.0)]
    p = ab.ab_parameters(*freqs)
    assert p.j == pytest.approx(10.0) and p.delta_nu == pytest.approx(30.0) and p.center == pytest.approx(1000.0)
    q = ab.ab_parameters(freqs[2], freqs[0], freqs[3], freqs[1])  # beliebige Reihenfolge
    assert (q.j, q.delta_nu, q.center) == pytest.approx((p.j, p.delta_nu, p.center))


def test_grenzfall_ohne_verschiebungsunterschied():
    lines = ab.ab_lines(500.0, 8.0, 0.0)
    assert [x for x, _ in lines] == pytest.approx([508.0, 500.0, 500.0, 492.0])
    assert [i for _, i in lines] == pytest.approx([0.0, 2.0, 2.0, 0.0])


def test_erste_ordnung():
    assert ab.is_first_order(100.0, 7.0) is True
    assert ab.is_first_order(50.0, 7.0) is False
    assert ab.is_first_order(70.0, 7.0) is True  # Grenze: Verhältnis genau 10
    assert ab.is_first_order(-100.0, 7.0) is True  # Betrag
    assert ab.is_first_order(0.0, 0.0) is True


@pytest.mark.parametrize("call", [
    lambda: ab.ab_parameters(10, 10, 5, 0), lambda: ab.ab_parameters(10, 8, 6, 5),  # J-Abstände 2 und 1: > 10 %
    lambda: ab.ab_lines(0, 0, 10), lambda: ab.ab_lines(0, -3, 10), lambda: ab.ab_lines(0, 5, -1),
    lambda: ab.is_first_order(10, 1, ratio=0), lambda: ab.is_first_order(10, 1, ratio=-2),
])
def test_ungueltige_eingaben(call):
    with pytest.raises(ValueError):
        call()
