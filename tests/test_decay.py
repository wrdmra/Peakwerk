import math

import numpy as np
import pytest

from peakwerk.decay import core

T = np.arange(0, 50, 0.025)  # ns, 2000 Kanäle


def _irf(t0=5.0, w=0.15):
    return np.exp(-0.5 * ((T - t0) / w) ** 2)


def _decay(amps, taus, bg=5.0, peak=10000, seed=0):
    irf = _irf()
    dec = sum(a * np.exp(-T / tau) for a, tau in zip(amps, taus))
    y = np.convolve(irf / irf.sum(), dec)[: len(T)]
    y = bg + peak * y / y.max()
    return np.random.default_rng(seed).poisson(y).astype(float)


@pytest.mark.parametrize("tau", [1.0, 3.0, 6.0])
def test_lifetime_recovery(tau):
    errors = []
    for seed in range(11, 16):
        y = _decay([1], [tau], seed=seed)
        r = core.fit(T, y, 1, lo=6.0)
        errors.append(r.taus[0] / tau - 1)
    print(f"τ {tau:g} ns max |Δ| = {max(map(abs, errors)):.3%}")
    assert all(abs(e) <= 0.02 for e in errors)


def test_mono_tail_und_laden(tmp_path):
    y = _decay([1], [3.0])
    f = tmp_path / "d.txt"
    f.write_text("Time [s]\tCounts\n" + "\n".join(f"{a * 1e-9:.6e}\t{b:.0f}" for a, b in zip(T, y)))
    t, y2 = core.load(f)
    assert t[-1] == pytest.approx(T[-1])
    r = core.fit(t, y2, 1, lo=6.0)  # Tail ab 1 ns hinter dem Maximum
    assert r.taus[0] == pytest.approx(3.0, rel=0.02) and 0.8 < r.chi2 < 1.3
    assert core.exp_line(r, "ns", 375, 450, "CH2Cl2") == f"τ = {r.taus[0]:.3g} ns (λex = 375 nm, λem = 450 nm, CH2Cl2)"


def test_bi_reconvolution_und_raten():
    y = _decay([0.6, 0.4], [0.5, 4.0])
    r = core.fit(T, y, 2, irf=_irf(), lo=3.0, hi=40.0)
    assert r.taus == pytest.approx([0.5, 4.0], rel=0.05) and 0.8 < r.chi2 < 1.3
    assert r.fractions[1] == pytest.approx(0.4 * 4 / (0.6 * 0.5 + 0.4 * 4), abs=0.03)
    assert r.tau_amp == pytest.approx(0.6 * 0.5 + 0.4 * 4.0, rel=0.05)
    mono = core.fit(T, y, 1, irf=_irf(), lo=3.0, hi=40.0)
    assert mono.chi2 > 3 and mono.warnings  # ein Term passt nicht
    kr, knr = core.rates(4.0, 0.4)
    assert kr == pytest.approx(1e8) and knr == pytest.approx(1.5e8)
    line = core.exp_line(r, phi=0.4)
    assert line.startswith(f"τ1 = {r.taus[0]:.3g} ns (16%), τ2 = {r.taus[1]:.3g} ns (84%), τav = {r.tau_amp:.3g} ns;") and "kr = 2.1 × 10^8 s−1" in line


def test_ansicht_und_sitzung(tmp_path):
    from PySide6 import QtWidgets

    from peakwerk import session
    from peakwerk.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    f, g = tmp_path / "d.txt", tmp_path / "irf.txt"
    f.write_text("\n".join(f"{a}\t{b:.0f}" for a, b in zip(T, _decay([0.6, 0.4], [0.5, 4.0]))))
    g.write_text("\n".join(f"{a}\t{b * 5000:.0f}" for a, b in zip(T, _irf())))
    w = MainWindow()
    d = w.views[9]
    d.open_path(f)
    d.set_irf(g)
    d.n.setValue(2)
    d.phi.setValue(0.4)
    assert d.res.taus == pytest.approx([0.5, 4.0], rel=0.05) and not d.res.tail
    assert "τ1 = " in d.exp_line() and d.exp_line().split(";")[0] in w.characterisation_text()
    s = tmp_path / "a.aprog"
    session.save(w, s)
    w2 = MainWindow()
    session.load(w2, s)
    assert w2.views[9].exp_line() == d.exp_line()


def test_stern_volmer():
    q = [0, 2, 4, 6, 8, 10]  # mM
    tau = [5.0 / (1 + 250 * x / 1000) for x in q]  # KSV = 250 M⁻¹, τ0 = 5 ns → kq = 5·10¹⁰ M⁻¹ s⁻¹
    sv = core.stern_volmer(q, tau)
    assert sv.ksv == pytest.approx(250) and sv.icpt == pytest.approx(1) and sv.r2 == pytest.approx(1)
    assert core.sv_line(sv, 5.0, "ns", True) == "KSV = 2.5 × 10^2 M−1, kq = 5.0 × 10^10 M−1 s−1 (Stern–Volmer, τ0/τ)"
    assert core.stern_volmer([0, 1], [1, 2]) is None


def test_stern_volmer_dialog_und_sitzung(tmp_path):
    from PySide6 import QtWidgets

    from peakwerk import session
    from peakwerk.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    f = tmp_path / "d.txt"
    f.write_text("\n".join(f"{a}\t{b:.0f}" for a, b in zip(T, _decay([1], [3.0]))))
    w = MainWindow()
    d = w.views[9]
    d.open_path(f)
    d.lo.setValue(6.0)
    d.stern_volmer_dialog()
    t = d._sv_dialog.findChild(QtWidgets.QTableWidget)
    for r, q in enumerate([0, 5, 10, 20]):
        t.setItem(r, 0, QtWidgets.QTableWidgetItem(str(q)))
        t.setItem(r, 1, QtWidgets.QTableWidgetItem(f"{1000 / (1 + 100 * q / 1000):.2f}".replace(".", ",")))
    d._sv_dialog.findChild(QtWidgets.QComboBox).setCurrentIndex(1)  # Intensitäten
    assert "KSV = 1.0 × 10^2 M−1, kq = 3." in d.exp_line() and "(Stern–Volmer, I0/I)" in d.exp_line()  # τ0 aus dem Fit
    d._sv_dialog.findChild(QtWidgets.QComboBox).setCurrentIndex(0)  # dieselben Zahlen als τ in ns: τ0 = 1000 ns
    assert "kq = 1.0 × 10^8 M−1 s−1" in d.exp_line()
    d._sv_dialog.findChild(QtWidgets.QComboBox).setCurrentIndex(1)
    s = tmp_path / "a.aprog"
    session.save(w, s)
    w2 = MainWindow()
    session.load(w2, s)
    assert w2.views[9].exp_line() == d.exp_line()


def test_einheit_irf_und_stern_volmer(tmp_path, monkeypatch):
    import numpy as np
    from PySide6 import QtWidgets

    from peakwerk.decay import core
    from peakwerk.decay.view import DecayView
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    warn = []
    monkeypatch.setattr(QtWidgets.QMessageBox, "warning", lambda *a: warn.append(a))

    def csv(name, x, y):
        f = tmp_path / name
        f.write_text("".join(f"{a};{b}\n" for a, b in zip(x, y)))
        return f

    t = np.arange(500) * 1e-10
    s = csv("s.csv", t, 1000 * np.exp(-t / 5e-9) + 1)
    v = DecayView()
    v.unit.setCurrentText("µs")
    v.open_path(s)
    assert v.unit.currentText() == "ns"  # Sekunden wurden in ns umgerechnet
    v.set_irf(csv("fern.csv", np.arange(1000, 1050), np.ones(50)))
    assert warn and v.irf_path is None and "Ohne IRF" in v.irf_label.text()
    irf = csv("irf.csv", np.arange(50) * 0.1, 1000 * np.exp(-((np.arange(50) - 20) / 3) ** 2))
    v.set_irf(irf)
    irf.unlink()
    v.open_path(s)
    assert v.irf_path is None and "Ohne IRF" in v.irf_label.text()
    assert core.stern_volmer([1, 1, 1], [1, 2, 3]) is None


def _kww(tau, beta, irf=False, seed=1, peak=20000, bg=5.0):
    """Gestreckte Kurve mit Poisson-Rauschen; mit IRF auf 8-fach feinerem Raster gefaltet und dann gebinnt."""
    if irf:
        fine = np.arange(len(T) * 8) * 0.025 / 8
        y = np.convolve(np.exp(-0.5 * ((fine - 5.0) / 0.15) ** 2), np.exp(-(fine / tau) ** beta))[: len(fine)]
        y = y.reshape(-1, 8).mean(axis=1)
    else:
        y = np.exp(-(T / tau) ** beta)
    return np.random.default_rng(seed).poisson(bg + peak * y / y.max()).astype(float)


@pytest.mark.parametrize("beta", [0.5, 0.8])
def test_gestreckt_findet_bekannte_werte(beta):
    r = core.fit(T, _kww(3.0, beta), stretched=True)
    assert r.beta == pytest.approx(beta, rel=0.03) and r.taus[0] == pytest.approx(3.0, rel=0.05)
    true = 3.0 / beta * math.gamma(1 / beta)
    assert abs(r.tau_amp - true) < 4 * r.mean_err and 0 < r.mean_err < 0.1 * true and 0.8 < r.chi2 < 1.3
    assert core.fit(T, _kww(3.0, beta), 1).aicc > r.aicc + 10
    line = core.exp_line(r, phi=0.4)
    assert "β = " in line and "⟨τ⟩ = " in line and "approximate" in line


def test_gestreckt_mit_irf():
    r = core.fit(T, _kww(3.0, 0.7, irf=True), irf=_irf(), lo=3.0, stretched=True)
    assert r.beta == pytest.approx(0.7, rel=0.04) and r.taus[0] == pytest.approx(3.0, rel=0.08) and r.chi2 < 1.3
    assert r.tau_amp == pytest.approx(3.0 / 0.7 * math.gamma(1 / 0.7), rel=0.05)


def test_beta_eins_ist_monoexponentiell_und_wird_gemeldet():
    y = _kww(3.0, 1.0)
    r, mono = core.fit(T, y, stretched=True), core.fit(T, y, 1)
    assert r.beta > 0.98 and r.tau_amp == pytest.approx(mono.taus[0], rel=0.01)
    if r.beta > 0.995:
        assert any("obere" in w for w in r.warnings)
    fits = dict(core.compare(T, y))
    assert set(fits) == {"1 exp", "2 exp", "3 exp", "stretched"} and fits["1 exp"].bic <= fits["stretched"].bic


def test_gestreckt_ansicht_und_sitzung(tmp_path):
    from PySide6 import QtWidgets

    from peakwerk.decay.view import DecayView

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    f = tmp_path / "d.txt"
    f.write_text("\n".join(f"{a}\t{b:.0f}" for a, b in zip(T, _kww(3.0, 0.6))))
    v = DecayView()
    v.open_path(f)
    v.model.setCurrentIndex(1)
    assert not v.n.isEnabled() and v.res.beta == pytest.approx(0.6, rel=0.05)
    v.compare_models()
    assert v.cmp_table.rowCount() == 4
    w = DecayView()
    w.restore(v.state(), f)
    assert w.exp_line() == v.exp_line() and w.model.currentIndex() == 1
    w.restore({"n": 2}, f)  # alte Sitzung ohne Modellangabe
    assert w.model.currentIndex() == 0 and len(w.res.taus) == 2
