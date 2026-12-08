import numpy as np
import pytest

from aprogram.decay import core

T = np.arange(0, 50, 0.025)  # ns, 2000 Kanäle


def _irf(t0=5.0, w=0.15):
    return np.exp(-0.5 * ((T - t0) / w) ** 2)


def _decay(amps, taus, bg=5.0, peak=10000, seed=0):
    irf = _irf()
    dec = sum(a * np.exp(-T / tau) for a, tau in zip(amps, taus))
    y = np.convolve(irf / irf.sum(), dec)[: len(T)]
    y = bg + peak * y / y.max()
    return np.random.default_rng(seed).poisson(y).astype(float)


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

    from aprogram import session
    from aprogram.app import MainWindow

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
