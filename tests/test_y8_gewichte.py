"""Y8a: Unsicherheiten je Messpunkt als Gewichte 1/s² in Verläufen und Titration."""

import os

import numpy as np
import pytest

from peakwerk import titration as ti
from peakwerk import trend

T = np.arange(9.0)
Y = 0.1 + 0.9 * np.exp(-0.3 * T) + np.array([0.004, -0.003, 0.002, -0.005, 0.001, 0.003, -0.002, 0.004, -0.001])


def pts(sd=None, n=1, y=Y):
    sd = [None] * len(T) if sd is None else np.broadcast_to(sd, len(T)).tolist()
    return [trend.Point("p", float(t), float(v), s, n) for t, v, s in zip(T, y, sd)]


def numbers(found):
    return {m.key: (m.params, m.aicc, m.residuals.tolist(), m.band(T).tolist()) for m in found[0]}


def test_gleiche_oder_fehlende_unsicherheit_aendert_nichts():
    plain = numbers(trend.models(pts(), "min", "u", lsw=False))
    equal = numbers(trend.models(pts(0.02, 6), "min", "u"))
    for key, (params, aicc, res, band) in plain.items():
        assert equal[key][0] == params and equal[key][1] == pytest.approx(aicc)
        assert equal[key][2] == pytest.approx(res) and equal[key][3] == pytest.approx(band)
    assert numbers(trend.models(pts(0.02, 6), "min", "u", weighting="none")) == plain
    assert all(m.chi2 is None for m in trend.models(pts(), "min", "u")[0])


def test_nur_gewichtet_wenn_jeder_punkt_eine_sd_hat():
    sd = [0.01] * 8 + [None]
    mixed = [p._replace(sd=s, n=6) for p, s in zip(pts(), sd)]
    assert trend.uncertainties(mixed) == (None, None)
    assert all(m.chi2 is None for m in trend.models(mixed, "min", "u")[0])
    assert trend.uncertainties(pts(0.0, 6)) == (None, None)


def test_genauer_punkt_zaehlt_mehr():
    y = Y.copy()
    y[4] += 0.3  # Ausreißer mit großer Unsicherheit
    sd = np.where(np.arange(9) == 4, 1.0, 0.005)
    k = {w: next(m for m in trend.models(pts(sd, 6, y), "min", "u", weighting=w)[0] if m.key == "o1") for w in
         ("auto", "none")}
    assert abs(k["auto"].k - 0.3) < 0.02 < abs(k["none"].k - 0.3)
    assert 1 < k["auto"].chi2 < 5 and k["none"].chi2 is None  # Streuung um 0,003 gegen SEM 0,002


def test_wenige_wiederholungen_werden_gepoolt():
    sd = [0.01, 0.03] * 4 + [0.01]
    few = pts(sd, 3)
    s, source = trend.uncertainties(few)
    assert source == "pooled" and np.ptp(s) == 0 and s[0] == pytest.approx(np.sqrt(np.mean(np.square(sd)) / 3))
    assert trend.uncertainties(few, "each")[1] == "each" and trend.uncertainties(pts(sd, 5))[1] == "each"


H0, G0 = np.full(12, 1e-3), np.linspace(0, 6e-3, 12)


def signals():
    y = 7 + 0.5 * ti.complex_conc(800, H0, G0) / H0
    return (y + 0.002 * np.sin(np.arange(12) * 2.3))[None]


@pytest.mark.parametrize("fit", [ti.analyse, ti.analyse_12])
def test_titration_s_je_punkt(fit):
    y = signals()
    if fit is ti.analyse_12:  # Daten mit zweiter Bindung, sonst ist das Minimum flach
        _, hg, hg2, _ = ti.species_12(2000, 200, H0, G0)
        y = (7 + 0.5 * hg / H0 + 1.2 * hg2 / H0)[None] + signals() - (7 + 0.5 * ti.complex_conc(800, H0, G0) / H0)
    one, same = fit(H0, G0, y), fit(H0, G0, y, sigma=np.full(y.shape, 0.003))
    assert same.log_k == pytest.approx(one.log_k, abs=1e-5) and same.aicc == pytest.approx(one.aicc)


def test_titration_ausreisser_mit_grosser_unsicherheit():
    y = signals()
    y[0, 5] += 0.05
    s = np.full(y.shape, 0.002)
    s[0, 5] = 1.0
    w = ti.analyse(H0, G0, y, sigma=s)
    assert abs(w.log_k - np.log10(800)) < 0.03 < abs(ti.analyse(H0, G0, y).log_k - np.log10(800))
    assert w.residuals[0, 5] == pytest.approx(0.05, abs=0.01)  # Residuen in Signaleinheiten
    with pytest.raises(ValueError):
        ti.analyse(H0, G0, y, sigma=np.zeros(y.shape))


def test_titrationsdialog_s_spalten_und_sitzung():
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtWidgets

    from peakwerk.titration_view import MAX_SIGNALS, TitrationDialog

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    d = TitrationDialog()
    y = signals()[0]
    d.set_rows([[1.0, g * 1e3, "", v] for g, v in zip(G0, y)])
    d.calculate()
    plain = d.result.log_k
    assert "Ungewichtet" in d.report()
    d.point_sigma.setChecked(True)
    assert not d.table.isColumnHidden(3 + MAX_SIGNALS) and not d.sigma.isEnabled()
    d.calculate()
    assert d.result.log_k == plain and "Ungewichtet (nicht jeder Punkt" in d.report()
    for r in range(12):
        d.table.setItem(r, 3 + MAX_SIGNALS, QtWidgets.QTableWidgetItem("0,002" if r % 2 else "0,01"))
    d.calculate()
    assert d.result.log_k != plain and "χ²_red" in d.report() and "s 1" in d.csv_rows()[0]
    other = TitrationDialog()
    other.restore(d.state())
    assert other.result.log_k == d.result.log_k and other.point_sigma.isChecked()
