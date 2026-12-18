"""Williamson–Hall: Vorgabe für ``peakwerk.xrd.williamson_hall`` (Tests zuerst)."""
import numpy as np
import pytest

from peakwerk.xrd.williamson_hall import williamson_hall

LAM = 1.5406
TT = np.array([28.4, 47.3, 56.1, 69.1, 76.4, 88.0])


def _fwhm(size_nm, strain, inst=0.0):
    th = np.radians(TT / 2)
    beta = (0.9 * LAM / (size_nm * 10) + 4 * strain * np.sin(th)) / np.cos(th)  # rad
    return np.sqrt(np.degrees(beta) ** 2 + inst**2)


def test_findet_groesse_und_verspannung():
    r = williamson_hall(TT, _fwhm(30.0, 0.002), LAM)
    assert r.size_nm == pytest.approx(30.0, rel=1e-6)
    assert r.strain == pytest.approx(0.002, rel=1e-6)
    assert r.r2 == pytest.approx(1.0)


def test_geraetebreite_wird_abgezogen():
    r = williamson_hall(TT, _fwhm(30.0, 0.002, inst=0.08), LAM, instrument_deg=0.08)
    assert r.size_nm == pytest.approx(30.0, rel=1e-6) and r.strain == pytest.approx(0.002, rel=1e-6)
    assert williamson_hall(TT, _fwhm(30.0, 0.002, inst=0.08), LAM).size_nm != pytest.approx(30.0, rel=1e-3)


def test_nur_verspannung_gibt_keine_groesse():
    assert williamson_hall(TT, _fwhm(1e9, 0.004), LAM).size_nm is None or williamson_hall(TT, _fwhm(1e9, 0.004), LAM).size_nm > 1e6
    th = np.radians(TT / 2)
    beta_deg = np.degrees((4 * 0.004 * np.sin(th) - 1e-4) / np.cos(th))  # negativer Achsenabschnitt
    assert williamson_hall(TT, beta_deg, LAM).size_nm is None


def test_fehlerfaelle():
    with pytest.raises(ValueError):
        williamson_hall(TT[:2], [0.2, 0.3], LAM)
    with pytest.raises(ValueError):
        williamson_hall(TT, np.ones(5), LAM)
    with pytest.raises(ValueError):
        williamson_hall(TT, -np.ones(6), LAM)
    with pytest.raises(ValueError):
        williamson_hall(TT, np.ones(6), 0.0)
