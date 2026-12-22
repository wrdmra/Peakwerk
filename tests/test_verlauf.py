"""Verläufe auswerten (X7): Modelle wie in der Reaktionsverfolgung, LSW, Sättigung (NIST), Deckung, Arrhenius mit u(k)."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pytest
from PySide6 import QtWidgets

from peakwerk import kinetics, reaction as rx, tabledialog, trend

T = np.array([0, 5, 10, 20, 30, 45, 60, 90, 120, 180], float)


def _points(t, y):
    return [trend.Point(f"p{i}", float(a), float(b), None, 1) for i, (a, b) in enumerate(zip(t, y))]


def _by_key(found):
    return {m.key: m for m in found}


def test_gleich_wie_reaktionsverfolgung():
    y = 0.2 + 0.8 * np.exp(-0.03 * T) + np.random.default_rng(1).normal(0, 0.01, len(T))
    ref = rx.analyse(T, y)
    found = _by_key(trend.models(_points(T, y), "min", "nm")[0])
    for order, f in ref.fits.items():
        m = found[f"o{order}"]
        assert m.aicc == f.aicc and np.array_equal(m.residuals, f.residuals)
    assert found["o1"].k == ref.fits[1].k and found["o1"].k_se == ref.fits[1].k_se


def test_lsw_bekannte_konstanten():
    d = np.cbrt(20.0 ** 3 + 900 * T)
    f = rx.fit_lsw(T, d)
    assert f.d0 == pytest.approx(20, rel=1e-5) and f.k == pytest.approx(900, rel=1e-5)
    found, _ = trend.models(_points(T, d + np.random.default_rng(2).normal(0, 0.3, len(T))), "min", "nm", lsw=True)
    assert min(found, key=lambda m: m.aicc).key == "lsw" and "nm³·min⁻¹" in _by_key(found)["lsw"].params
    with pytest.raises(ValueError, match="Zunahme"):
        rx.fit_lsw(T, d[::-1])
    assert "lsw" not in _by_key(trend.models(_points(T, d), "min", "nm")[0])  # nur für Teilchengrößen


def test_saettigung_nist_misra1d():
    """NIST StRD „Misra1d“ (Misra 1978): y = b1·b2·x / (1 + b2·x), zertifizierte Werte und Standardfehler."""
    y = [10.07, 14.73, 17.94, 23.93, 29.61, 35.18, 40.02, 44.82, 50.76, 55.05, 61.01, 66.40, 75.47, 81.78]
    x = [77.6, 114.9, 141.1, 190.8, 239.9, 289.0, 332.8, 378.4, 434.8, 477.3, 536.8, 593.1, 689.1, 760.0]
    f = rx.fit_order(x, y, 2, 0.0, None, replicates=True)  # so rechnet „Sättigung aus null“
    assert f.yinf == pytest.approx(4.3736970754e2, rel=1e-5) and f.kappa == pytest.approx(3.0227324449e-4, rel=1e-5)
    assert f.yinf_se == pytest.approx(3.6489174345, rel=1e-3) and f.k_se == pytest.approx(2.9334354479e-6, rel=1e-3)
    assert f.rss == pytest.approx(5.6419295283e-2, rel=1e-6)


def test_fallzahl_keine_rangliste():
    y = [1.0, 2.1, 2.9, 3.6, 4.1]
    found, errors = trend.models(_points(range(5), y), "h", "nm")
    assert trend.ranking(found) is None and any(np.isnan(m.aicc) for m in found)
    found, _ = trend.models(_points(T, np.sqrt(T + 1) + np.random.default_rng(3).normal(0, 0.05, len(T))), "h", "")
    assert min(trend.ranking(found).values()) == 0


def test_wiederholungen_zur_selben_zeit():
    t = np.repeat([0.0, 10, 20, 40], 2)
    y = np.exp(-0.05 * t) + np.random.default_rng(4).normal(0, 0.005, len(t))
    assert _by_key(trend.models(_points(t, y), "s", "")[0])["o1"].k == pytest.approx(0.05, rel=0.1)
    with pytest.raises(ValueError, match="ansteigen"):
        rx.analyse(t, y)  # Reaktionsverfolgung bleibt streng
    assert rx.per_second(86400, "d") == 1


def test_deckung_lsw_und_wert_zur_zeit():
    rng, runs, hit = np.random.default_rng(5), 400, np.zeros(3)
    for _ in range(runs):
        f = rx.fit_lsw(T, np.cbrt(8000 + 900 * T) + rng.normal(0, 0.5, len(T)))
        hit += [abs(f.k - 900) <= f.k_half, abs(f.d0 - 20) <= f.d0_half,
                abs(f.curve(75) - np.cbrt(8000 + 900 * 75)) <= f.band(75)]
    assert np.all((hit / runs > 0.91) & (hit / runs < 0.98)), hit / runs


def test_deckung_arrhenius_gewichtet():
    temp = np.array([280.0, 290, 300, 310, 320])
    ea, a, rel = 60e3, 1e8, np.array([0.02, 0.1, 0.03, 0.08, 0.05])
    k = a * np.exp(-ea / (kinetics.R * temp))
    ds = (np.log(a) - 1 - np.log(kinetics.K_B / kinetics.H * 300)) * kinetics.R
    rng, runs, hit = np.random.default_rng(6), 2000, np.zeros(2)
    for _ in range(runs):
        noisy = k * np.exp(rng.normal(0, rel))
        ar, ey = kinetics.arrhenius(temp, noisy, rel * noisy), kinetics.eyring(temp, noisy, rel * noisy)
        hit += [abs(ar.ea_kj - 60) <= ar.ea_half, abs(ey.ds_j - ds) <= ey.ds_half]
    assert abs(hit[0] / runs - 0.95) < 0.02, hit / runs
    assert hit[1] / runs > 0.9, hit / runs  # ΔS‡ bei 300 K genähert (Eyring ist nicht exakt Arrhenius)


def test_dialog_mit_und_ohne_unsicherheit():
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    d = tabledialog.arrhenius_dialog()
    d.restore({"headers": ["T", "k (1/s)"], "rows": [["20", "1"], ["30", "2.1"], ["40", "3.9"], ["50", "8.4"]]})
    d.calculate()
    plain = d.result.text()
    assert "±" not in plain and d.table.horizontalHeaderItem(2).text() == "u(k) (1/s)"  # alte Sitzung wie bisher
    d.set_rows([(20, 1, 0.01), (30, 2.1, 0.5), (40, 3.9, 0.04), (50, 8.4, 0.1)])
    d.calculate()
    assert "±" in d.result.text() and "ungewichtet" in d.result.text()
    assert d.result.text().replace(" ungewichtet", "").split("kJ")[0].startswith(plain.split("kJ")[0].rstrip())
    d.params["weighted"].setChecked(True)
    d.calculate()
    assert "gewichtet mit" in d.result.text()
    d.set_rows([(20, 1, 0.01), (30, 2.1), (40, 3.9, 0.04)])
    d.calculate()
    assert "Unsicherheit" in d.result.text()


def test_ansicht_modelle(tmp_path, monkeypatch):
    from test_vergleich_methoden import make

    from peakwerk.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w._ask_temp = lambda: "keep"
    w.compare("xrd", [make("xrd", tmp_path, k) for k in range(8)])
    view = w._vergleich_dialog.view("xrd")
    for k, s in enumerate(view.samples):
        s["q"] = 10.0 * k
    view.refresh()
    real = trend.points
    monkeypatch.setattr(trend, "points", lambda *a: ([p._replace(y=float(np.exp(-0.04 * p.x))) for p in real(*a)[0]],
                                                     []))
    panel = view.trend
    panel.fit.setCurrentIndex(panel.fit.findData("models"))
    m = panel.models
    assert "o1" in [x.key for x in m.found] and "lsw" not in [x.key for x in m.found]
    assert not m.residual_plot.isHidden() and m.residual_plot.listDataItems()
    m.at.setText("500")
    m._set("trend_at", "500")
    assert m.table.columnCount() == 4 and "außerhalb" in panel.info.text()
    m.at.setText("35")
    m._set("trend_at", "35")
    assert m.table.columnCount() == 5 and view.state["trend_at"] == "35"
    m.temperature.setValue(300)
    m.hand_over()
    m.hand_over()  # zweiter Klick zählt nicht doppelt
    rows = w._tool_dialogs["arrhenius_dialog"].values()
    assert rows[0, 0] == 300 and rows[0, 1] == pytest.approx(0.04 / 60, rel=1e-3) and rows.shape == (1, 3)
    out = tmp_path / "t.csv"
    panel.write_csv(out)
    assert "Residu" in out.read_text(encoding="utf-8-sig")
    panel.fit.setCurrentIndex(panel.fit.findData("plain"))
    assert panel.line is not None and m.residual_plot.isHidden() and not panel.tabs.isTabVisible(1)
