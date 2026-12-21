import numpy as np
import pytest

from peakwerk.cd import core

X = np.arange(200, 450, 0.5)


def _g(c, w, h):
    return h * np.exp(-0.5 * ((X - c) / w) ** 2)


def test_umrechnung_cotton_couplet_g(tmp_path):
    c, d = 1e-4, 1.0
    de = _g(260, 10, 12.0) + _g(290, 10, -8.0) + _g(360, 15, 3.0)  # Δε
    mdeg = de * c * d * core.MDEG_PER_DA
    p = tmp_path / "cd.txt"
    p.write_text("Wavelength [nm]\tCD [mdeg]\n" + "\n".join(f"{a}\t{b:.5f}" for a, b in zip(X[::-1], mdeg[::-1])))
    x, y = core.load(p)
    de2 = core.to_delta_eps(y, "mdeg", c, d)
    assert de2 == pytest.approx(de, abs=1e-3)
    assert core.to_delta_eps(y, "mdeg", 0, d) is None and core.to_delta_eps(de, "Δε", 0, 0) is de
    assert core.molar_ellipticity(np.array([1.0]))[0] == pytest.approx(3298.2)
    bs = core.cotton(x, de2)
    assert [b.nm for b in bs] == pytest.approx([260, 290, 360], abs=1) and bs[1].value < 0
    zc = core.zero_crossings(x, de2)
    assert len(zc) == 2 and 270 < zc[0] < 280 and 310 < zc[1] < 330  # Couplet zwischen 260 (+) und 290 (−)
    eps = 20000 * np.exp(-0.5 * ((X - 270) / 30) ** 2)
    core.g_factor(bs, (X, eps * c * d), c, d)
    assert bs[0].g == pytest.approx(bs[0].value / np.interp(bs[0].nm, X, eps), rel=1e-3)
    assert core.exp_line(bs, "MeCN", c) == "CD (MeCN, c = 1.0 × 10^−4 M): λ (Δε) = 260 (+11.9), 290 (−7.9), 360 (+3.0) nm."


def test_ansicht_mit_uv_und_sitzung(tmp_path):
    from PySide6 import QtWidgets

    from peakwerk import session
    from peakwerk.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    c = 1e-4
    de = _g(260, 10, 12.0) + _g(290, 10, -8.0)
    p, u = tmp_path / "cd.txt", tmp_path / "uv.csv"
    p.write_text("\n".join(f"{a}\t{b * c * core.MDEG_PER_DA:.5f}" for a, b in zip(X, de)))
    u.write_text("\n".join(f"{a};{2.0 * np.exp(-0.5 * ((a - 270) / 30) ** 2):.5f}" for a in X))  # ε = 20 000
    w = MainWindow()
    w.views[3].open_path(u)
    v = w.views[12]
    v.open_path(p)
    assert not v.converted and "Konzentration" in v.info.text()
    v.conc.setValue(100)
    assert v.converted and v.bs[0].value == pytest.approx(12.0, abs=0.1)
    assert v.bs[0].g == pytest.approx(12.0 / (20000 * np.exp(-0.5 * (10 / 30) ** 2)), rel=0.01)
    assert v.exp_line() == "CD (MeCN, c = 1.0 × 10^−4 M): λ (Δε) = 260 (+11.9), 290 (−7.9) nm."
    assert v.exp_line() in w.characterisation_text()
    s = tmp_path / "a.aprog"
    session.save(w, s)
    w2 = MainWindow()
    assert session.load(w2, s) == []
    assert w2.views[12].exp_line() == v.exp_line()


def test_zeile_bei_delta_a_ohne_konzentration():
    from peakwerk.cd import core
    s = core.exp_line([core.Band(254, -2.3e-4)], "MeCN", 0, False, "ΔA")
    assert "(ΔA) = 254 (−2.3e−04)" in s
