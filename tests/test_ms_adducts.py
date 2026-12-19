"""Addukte: Vorgabe für ``peakwerk.ms.adducts`` (Tests zuerst)."""
import pytest

from peakwerk.ms import adducts as ad

M = 46.041865  # Ethanol, C2H6O


@pytest.mark.parametrize("name, soll", [
    ("[M+H]+", 47.049141), ("[M+Na]+", 69.031083), ("[M+K]+", 85.005023), ("[M+NH4]+", 64.075688),
    ("[M+H-H2O]+", 29.038576), ("[2M+H]+", 93.091006), ("[M+2H]2+", 24.028209), ("[M-H]-", 45.034589),
    ("[M+Cl]-", 81.011267), ("[M+HCOO]-", 91.040069),
])
def test_mz(name, soll):
    assert ad.mz(M, name) == pytest.approx(soll, abs=1e-6)


def test_umkehrung_fuer_alle_addukte():
    for name in ad.ADDUCTS:
        assert ad.neutral_mass(ad.mz(M, name), name) == pytest.approx(M, abs=1e-9)


def test_explain_findet_addukt_und_sortiert():
    r = ad.explain(47.0491, [100.0, M, 200.0])
    assert [(e.neutral, e.adduct) for e in r] == [(M, "[M+H]+")]
    assert abs(r[0].ppm) < 1 and r[0].ppm == pytest.approx((47.0491 - 47.049141) / 47.049141 * 1e6)
    # zwei Massen erklären denselben Peak: der kleinere Fehler zuerst
    m1, m2 = 300.000000, 300.000600
    r = ad.explain(ad.mz(m1, "[M+Na]+") + 0.0001, [m2, m1], tol_ppm=50)
    assert [e.neutral for e in r][:2] == [m1, m2] and abs(r[0].ppm) < abs(r[1].ppm)
    assert all(abs(e.ppm) <= 50 for e in r)
    assert ad.explain(47.0491, [M], tol_ppm=0.1) == []


def test_fehlerfaelle():
    with pytest.raises(ValueError):
        ad.mz(M, "[M+Xx]+")
    with pytest.raises(ValueError):
        ad.mz(0, "[M+H]+")
    with pytest.raises(ValueError):
        ad.neutral_mass(-1.0, "[M+H]+")
    with pytest.raises(ValueError):
        ad.neutral_mass(50.0, "unbekannt")
    with pytest.raises(ValueError):
        ad.explain(0.0, [M])
    with pytest.raises(ValueError):
        ad.explain(47.0, [M, -1.0])
    with pytest.raises(ValueError):
        ad.explain(47.0, [M], tol_ppm=-1)
