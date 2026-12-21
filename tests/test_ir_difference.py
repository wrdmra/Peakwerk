"""Differenzspektrum: Vorgabe für ``peakwerk.ir.difference`` (Tests zuerst)."""
import numpy as np
import pytest

from peakwerk.ir import difference as d


def _gauss(x, c, w):
    return np.exp(-((x - c) / w) ** 2)


X = np.linspace(4000, 400, 1801)  # absteigend wie in IR-Dateien
PROBE = _gauss(X, 1700, 30)
LOESUNG = _gauss(X, 1450, 20) + 0.5 * _gauss(X, 2900, 40)


def test_loesungsmittelabzug_stellt_probe_wieder_her():
    y = PROBE + 0.5 * LOESUNG
    x, diff, k = d.difference(X, y, X, LOESUNG, window=(1300, 1600))  # Fenster nur mit Lösungsmittelbande
    assert k == pytest.approx(0.5, abs=1e-3)
    assert np.allclose(x, X)
    assert np.max(np.abs(diff - PROBE)) < 2e-3


def test_fester_faktor_wird_unveraendert_benutzt():
    y = PROBE + 0.5 * LOESUNG
    _, diff, k = d.difference(X, y, X, LOESUNG, k=0.5)
    assert k == 0.5 and np.allclose(diff, PROBE)


def test_referenz_auf_anderem_gitter_und_aufsteigend():
    xr = np.linspace(500, 3800, 700)  # aufsteigend, anderes Gitter, kleinerer Bereich
    yr = _gauss(xr, 1450, 20)
    y = PROBE + 0.3 * _gauss(X, 1450, 20)
    x, diff, k = d.difference(X, y, xr, yr, window=(1350, 1550))
    assert k == pytest.approx(0.3, abs=5e-3)
    assert x.min() >= 500 and x.max() <= 3800 and len(x) == len(diff) < len(X)


def test_scale_factor_ohne_fenster_nutzt_gemeinsamen_bereich():
    k = d.scale_factor(X, 2.0 * LOESUNG, X, LOESUNG)
    assert k == pytest.approx(2.0)


def test_eingaben_bleiben_unveraendert():
    y, yr = PROBE.copy(), LOESUNG.copy()
    d.difference(X, y, X, yr)
    assert np.array_equal(y, PROBE) and np.array_equal(yr, LOESUNG)


def test_fehlerfaelle():
    with pytest.raises(ValueError):  # keine Überlappung
        d.scale_factor(X, PROBE, X + 10000, LOESUNG)
    with pytest.raises(ValueError):  # Referenz ist null
        d.scale_factor(X, PROBE, X, np.zeros_like(X))
    with pytest.raises(ValueError):  # Fenster ohne Punkte
        d.scale_factor(X, PROBE, X, LOESUNG, window=(10, 20))


def test_ohne_ueberlappung_auch_mit_festem_faktor():
    import numpy as np
    import pytest

    from peakwerk.ir.difference import difference
    with pytest.raises(ValueError):
        difference(np.arange(10.0), np.ones(10), np.arange(100.0, 110), np.ones(10), k=1.0)
