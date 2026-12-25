"""NMR bei mehreren Temperaturen: künstliche Reihen mit bekannter Rate (Kern und Fenster)."""

import numpy as np
import pytest

from peakwerk.nmr import vt

DH, DS = 65.0, -10.0  # kJ/mol, J/(mol·K)
TEMPS = (253, 273, 298, 308, 318, 328, 343)


def rate(t):
    return vt.K_B * t / vt.H * np.exp(DS / vt.R - DH * 1000 / (vt.R * t))


def series(pa=0.5, dnu=lambda t: 60.0, width=1.5, temps=TEMPS, noise=0.005, seed=1):
    rng = np.random.default_rng(seed)
    nu = np.arange(-150, 150, 0.4)
    out = []
    for i, t in enumerate(temps):
        d = dnu(t)
        y = vt.lineshape(nu, (1 - pa) * d, -pa * d, rate(t), pa, width)
        y = y + noise * y.max() * rng.standard_normal(len(nu))
        out.append(vt.Signal(nu, y, float(t), reference=i == 0, label=str(t)))
    return out


def check(res, pa=0.5, slack=2.6):
    for f, t in zip(res.fits, res.temperature):
        if f.limit == "":
            assert abs(np.log(f.k / rate(t))) <= slack * f.u_lnk + 1e-3, (t, f.k, rate(t))
        elif f.limit == "<":
            assert rate(t) <= f.k
        else:
            assert f.limit == ">" and rate(t) >= f.k
    e = res.forward.eyring
    assert abs(e.dg_kj - (DH - 298.15 * DS / 1000)) <= e.dg_half
    assert abs(e.dh_kj - DH) <= e.dh_half
    assert e.dg_half < 3


def test_linienform_grenzfaelle():
    nu = np.linspace(-4000, 4000, 80001)
    for k in (0.0, 1.0, 100.0, 1e4):
        y = vt.lineshape(nu, 40, -20, k, 1 / 3, 2.0)
        assert np.trapezoid(y, nu) == pytest.approx(1, abs=2e-3)  # Fläche bleibt
    slow = vt.lineshape(np.array([40.0, -20.0]), 40, -20, 1e-6, 1 / 3, 2.0)
    assert slow[1] / slow[0] == pytest.approx(2, rel=2e-3)  # zwei Linien im Verhältnis der Populationen
    fast = vt.lineshape(nu, 40, -20, 1e6, 1 / 3, 2.0)
    assert nu[np.argmax(fast)] == pytest.approx(0, abs=0.2)  # eine Linie bei der gewichteten Mitte


def test_koaleszenz_formel_und_linienform():
    dnu = 60.0
    k = vt.coalescence_k(dnu)
    assert k == pytest.approx(np.pi * dnu / np.sqrt(2))
    assert vt.coalescence_k(dnu, 7) == pytest.approx(np.pi * np.sqrt((dnu ** 2 + 6 * 49) / 2))
    nu = np.linspace(-60, 60, 4001)

    def dip(factor):
        y = vt.lineshape(nu, dnu / 2, -dnu / 2, factor * k, 0.5, 0.01)
        return y[2000] < y.max() * 0.999

    assert dip(0.9) and not dip(1.1)  # Einsattelung verschwindet bei k = π·Δν/√2


@pytest.mark.parametrize("pa", [0.5, 0.7])
def test_reihe_raten_und_barriere(pa):
    res = vt.analyse(series(pa), width=(1.5, 0.3))
    check(res, pa)
    assert res.fits[0].limit == "<"  # k ≪ Δν: nur Grenze, keine Zahl
    assert (res.backward is not None) == (pa != 0.5)
    if pa == 0.5:
        tc, u_tc, k, dg, u_dg = res.coalescence
        assert abs(dg - vt.dg_from_k(tc, rate(tc))[0]) < 1.96 * u_dg + 0.5
    else:
        assert res.coalescence is None
        e = res.backward.eyring
        expected = DH - 298.15 * DS / 1000 - vt.R * 298.15 * np.log(pa / (1 - pa)) / 1000
        assert abs(e.dg_kj - expected) <= e.dg_half


def test_falsche_basisbreite_bleibt_in_der_unsicherheit():
    check(vt.analyse(series(), width=(1.9, 0.5)))


def test_basisbreite_aus_referenz():
    res = vt.analyse(series())
    check(res)
    assert any("Basisbreite" in n for n in res.notes)


def test_schneller_grenzfall():
    res = vt.analyse(series(temps=(253, 298, 318, 420)), width=(1.5, 0.3))
    assert res.fits[-1].limit == ">" and res.fits[-1].k <= rate(420)


def test_delta_nu_linear_fortgeschrieben():
    def dnu(t):
        return 60 - 0.05 * (t - 253)

    signals = series(dnu=dnu, temps=(243, 253, 263, 298, 308, 318, 328))
    for s in signals[:3]:
        s.reference = True
    res = vt.analyse(signals, "linear", width=(1.5, 0.3))
    assert res.fits[-1].extrapolated and res.fits[-1].dnu == pytest.approx(dnu(328), abs=1)
    check(res)
    with pytest.raises(ValueError):
        vt.analyse(series(), "linear")


def test_wenig_temperaturen_und_abbruch():
    res = vt.analyse(series(temps=(253, 298, 308, 318)), width=(1.5, 0.3))
    assert any("Weniger als 4" in n for n in res.notes)
    with pytest.raises(InterruptedError):
        vt.analyse(series(), stop=lambda: True)


def test_temperaturfehler_vergroessert_die_unsicherheit():
    t = np.array([290.0, 300, 310, 320, 330])
    k = rate(t)
    exact, rough = (vt.barrier(t, k, np.full(5, 0.02), u).eyring for u in (0.0, 2.0))
    assert rough.dg_half > 3 * exact.dg_half and rough.dh_half > exact.dh_half


def test_ppb_je_kelvin():
    ppm = np.linspace(9, 7, 4001)
    spectra = [(t, ppm, 1 / (1 + ((ppm - (8.0 - 0.0062 * (t - 298))) / 0.005) ** 2)) for t in (283, 293, 303, 313, 323)]
    c = vt.temperature_coefficient(spectra, 7.9, 8.2)  # das Signal wandert aus dem Startfenster
    assert c.ppb_per_k == pytest.approx(-6.2, abs=0.05) and 0 < c.half < 1
    with pytest.raises(ValueError):
        vt.temperature_coefficient(spectra[:2], 7.9, 8.2)


def test_fenster(tmp_path):
    from PySide6 import QtCore, QtWidgets

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk.nmr import core
    from peakwerk.nmr.vt_view import VtDialog

    specs = []
    mhz = 400.0
    for s in series(temps=(253, 288, 308, 318, 328, 343)):
        folder = tmp_path / s.label
        folder.mkdir()
        (folder / "acqus").write_text(f"##$TE= {s.temperature}\n")
        ppm = 3.0 + s.nu[::-1] / mhz
        specs.append(core.Spectrum(folder, s.y[::-1] + 0j, ppm, "1H", mhz, "DMSO", "zg30", "", False))
    dialog = VtDialog()
    dialog.set_spectra(specs[::-1])
    assert [t for t, _ in dialog.rows()] == [253, 288, 308, 318, 328, 343]
    assert [r for _, r in dialog.rows()] == [True] + [False] * 5
    dialog.width.setValue(1.5)
    dialog.calculate()
    for _ in range(600):
        QtWidgets.QApplication.processEvents()
        if dialog.result is not None:
            break
        QtCore.QThread.msleep(50)
    assert dialog.result is not None, dialog.status.text()
    assert "ΔH‡" in dialog.text.toPlainText()
    dialog.write_csv(tmp_path / "vt.csv")
    assert "k(A→B)" in (tmp_path / "vt.csv").read_text(encoding="utf-8-sig")
    copy = VtDialog()
    copy.restore(dialog.state())
    assert copy.width.value() == 1.5 and copy.saved == dialog.saved
    dialog.coefficient()  # Signal hier zwei Linien: liefert Zahl oder Meldung, aber keinen Absturz
    for _ in range(200):
        QtWidgets.QApplication.processEvents()
        if not dialog.cancel_button.isEnabled():
            break
        QtCore.QThread.msleep(20)
    dialog.close()
    app.processEvents()
