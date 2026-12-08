import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

from aprogram.uv import core  # noqa: E402

X = np.arange(190, 700.5, 0.5)
# zwei Banden (254 nm A 0,8; 310 nm A 0,25) und die Lösungsmittelkante unter 200 nm
Y = (0.8 * np.exp(-((X - 254) / 12) ** 2) + 0.25 * np.exp(-((X - 310) / 15) ** 2)
     + 2.0 * np.exp(-(X - 190) / 4))


def _csv(tmp_path, y, x=X, name="uv.csv"):
    f = tmp_path / name
    f.write_text("nm;A\n" + "\n".join(f"{a:.1f};{b:.5f}".replace(".", ",") for a, b in zip(x, y)))
    return f


def test_bands_epsilon_line(tmp_path):
    x, y = core.load(_csv(tmp_path, Y))
    b = core.bands(x, y)
    assert [round(v.nm) for v in b] == [254, 310]  # Kante unter 200 nm zählt nicht
    c = core.molar(0.020628, 206.28, None)  # 0,1 mmol/L
    assert c == pytest.approx(1e-4, rel=1e-3)
    for v in b:
        v.eps = core.epsilon(v.a, c)
    assert b[0].eps == pytest.approx(8000, rel=0.01)
    assert core.exp_line(b, "MeCN") == "UV/Vis (MeCN): λmax (lg ε) = 254 (3.90), 310 nm (3.40)."
    assert core.exp_line([core.Band(254, 0.8)]) == "UV/Vis: λmax = 254 nm."
    assert 1239.84 / core.band_gap(x, y, b[-1].nm) == pytest.approx(335, abs=5)  # Flanke der 310-nm-Bande


def test_transmission_and_wavenumber(tmp_path):
    x, y = core.load(_csv(tmp_path, 100 * 10 ** -Y, name="t.csv"))  # %T
    assert y.max() == pytest.approx(Y.max(), rel=1e-3)
    x2, y2 = core.load(_csv(tmp_path, Y[::-1], x=1e7 / X[::-1], name="cm.csv"))  # Wellenzahl
    assert x2.min() == pytest.approx(190, abs=0.1) and [round(v.nm) for v in core.bands(x2, y2)] == [254, 310]


def test_band_gap():
    x = np.arange(300, 800, 1.0)
    y = 1 / (1 + np.exp((x - 500) / 8))  # Kante bei 500 nm
    g = core.band_gap(x, y)
    assert 1239.84 / g == pytest.approx(516, abs=3)  # Wendetangente schneidet die Grundlinie bei ≈ 500 + 2·8


def test_tauc_direkt_indirekt_kubelka_munk(tmp_path):
    x = np.arange(250, 800, 0.5)
    e = 1239.84 / x
    d = np.clip(e - 2.5, 0, None)
    a_dir = 2 * np.sqrt(d) / e + np.random.default_rng(1).normal(0, 0.002, len(x))  # (αhν)² linear, Eg 2,5 eV
    t = core.tauc(x, a_dir, direct=True)
    assert t.eg == pytest.approx(2.5, abs=0.03) and t.lo < t.hi
    a_ind = 0.5 * d ** 2 / e
    assert core.tauc(x, a_ind, direct=False).eg == pytest.approx(2.5, abs=0.03)
    f = 2 * np.sqrt(d) / e  # Kubelka-Munk-Funktion vorgegeben → R in % → Laden wie eine Datei
    r = 1 + f - np.sqrt(f * f + 2 * f)
    p = tmp_path / "drs.csv"
    p.write_text("\n".join(f"{a};{100 * b:.5f}" for a, b in zip(x, r)))
    x2, y2 = core.load(p)
    assert core.kubelka_munk(y2) == pytest.approx(f[np.argsort(x)], abs=1e-3)
    assert core.tauc(x2, y2, km=True).eg == pytest.approx(2.5, abs=0.03)
    assert core.tauc(x2, y2, km=True, lo=2.6, hi=2.9).eg == pytest.approx(2.5, abs=0.02)  # Bereich von Hand


def test_view_session_pdf(tmp_path):
    from PySide6 import QtWidgets

    from aprogram import session
    from aprogram.app import MainWindow
    from aprogram.uv.view import UvView

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    v = w.views[3]
    assert isinstance(v, UvView)
    w.tabs.setCurrentWidget(v)
    f = _csv(tmp_path, Y)
    w.open_path(f)  # CSV im UV-Reiter → UV/Vis
    assert v.path == f and w.views[1].path is None
    v.formula.setText("CC(C)Cc1ccc(cc1)C(C)C(=O)O")
    v.conc.setValue(0.0206)  # 4 Nachkommastellen: 0,99986·10⁻⁴ mol/L, lg ε unverändert
    v.analyse()
    assert v.exp_line() == "UV/Vis (MeCN): λmax (lg ε) = 254 (3.90), 310 nm (3.40)."
    assert "UV/Vis (MeCN)" in w.characterisation_text()
    v.write_pdf(tmp_path / "uv.pdf")
    assert (tmp_path / "uv.pdf").read_bytes().startswith(b"%PDF-")
    s = tmp_path / "a.aprog"
    session.save(w, s)
    w2 = MainWindow()
    assert session.load(w2, s) == []
    assert w2.views[3].exp_line() == v.exp_line()


def test_tauc_in_der_ansicht(tmp_path):
    from PySide6 import QtWidgets

    from aprogram import session
    from aprogram.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    x = np.arange(250, 800, 0.5)
    e = 1239.84 / x
    f = 2 * np.sqrt(np.clip(e - 2.5, 0, None)) / e
    r = 1 + f - np.sqrt(f * f + 2 * f)
    p = tmp_path / "drs.csv"
    p.write_text("\n".join(f"{a};{100 * b:.5f}" for a, b in zip(x, r)))
    w = MainWindow()
    v = w.views[3]
    v.open_path(p)
    v.km.setChecked(True)
    v.gap_mode.setCurrentIndex(1)
    assert v.tauc_res.eg == pytest.approx(2.5, abs=0.03) and "(automatisch)" in v.gap.text()
    v.tauc_region.setRegion((2.6, 2.9))
    v._tauc_from_region()
    assert v.exp_line().endswith("Eg(opt) = 2.50 eV (Tauc, direct).") and "diffuse reflectance" in v.exp_line()
    s = tmp_path / "a.aprog"
    session.save(w, s)
    w2 = MainWindow()
    session.load(w2, s)
    assert w2.views[3].exp_line() == v.exp_line() and "(automatisch)" not in w2.views[3].gap.text()


G_MM = [0, 0.02, 0.05, 0.1, 0.2, 0.4, 0.8, 1.5, 3.0]


def _titr(ka, h0_mm=0.05, y0=0.30, dmax=0.25, noise=0.0):
    rng = np.random.default_rng(1)
    g = np.array(G_MM) / 1000
    return list(y0 + dmax * core.bound_fraction(h0_mm / 1000, g, ka) + noise * rng.standard_normal(len(g)))


def test_bindungskonstante_1zu1():
    b = core.binding_1to1(0.05, G_MM, _titr(2.0e4))
    assert b.ka == pytest.approx(2.0e4, rel=1e-3) and b.dmax == pytest.approx(0.25, rel=1e-3)
    assert b.y0 == pytest.approx(0.30, abs=1e-5) and b.r2 > 0.9999
    assert core.binding_line(b) == "1:1 binding constant Ka = 2.0 × 10^4 M⁻¹ (lg Ka = 4.30)"
    noisy = core.binding_1to1(0.05, G_MM, _titr(5.0e3, noise=0.002))
    assert np.log10(noisy.ka) == pytest.approx(np.log10(5.0e3), abs=0.15)
    assert core.binding_1to1(0.05, G_MM[:3], _titr(2e4)[:3]) is None and core.binding_1to1(0, G_MM, _titr(2e4)) is None


def test_titrationsdialog(tmp_path):
    from PySide6 import QtWidgets

    from aprogram import session
    from aprogram.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    v = w.views[3]
    v.open_path(_csv(tmp_path, Y))
    v.titration_dialog()
    d = v._titr_dialog
    d.findChild(QtWidgets.QDoubleSpinBox).setValue(0.05)
    t = d.findChild(QtWidgets.QTableWidget)
    for r, (g, y) in enumerate(zip(G_MM, _titr(2.0e4))):
        t.setItem(r, 0, QtWidgets.QTableWidgetItem(f"{g}".replace(".", ",")))
        t.setItem(r, 1, QtWidgets.QTableWidgetItem(f"{y:.6f}"))
    assert v.exp_line().endswith("; 1:1 binding constant Ka = 2.0 × 10^4 M⁻¹ (lg Ka = 4.30).")
    s = tmp_path / "a.aprog"
    session.save(w, s)
    w2 = MainWindow()
    assert session.load(w2, s) == []
    assert w2.views[3].exp_line() == v.exp_line()
