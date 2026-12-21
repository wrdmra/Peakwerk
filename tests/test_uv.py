import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

from peakwerk.uv import core  # noqa: E402

X = np.arange(190, 700.5, 0.5)
# zwei Banden (254 nm A 0,8; 310 nm A 0,25) und die Lösungsmittelkante unter 200 nm
Y = (0.8 * np.exp(-((X - 254) / 12) ** 2) + 0.25 * np.exp(-((X - 310) / 15) ** 2)
     + 2.0 * np.exp(-(X - 190) / 4))


def _csv(tmp_path, y, x=X, name="uv.csv"):
    f = tmp_path / name
    f.write_text("nm;A\n" + "\n".join(f"{a:.1f};{b:.5f}".replace(".", ",") for a, b in zip(x, y)))
    return f


@pytest.mark.parametrize("concentration", [2.5e-5, 5e-5, 1e-4])
def test_epsilon_recovery(concentration):
    errors = []
    for seed in range(11, 16):
        y = 8000 * concentration * np.exp(-((X - 254) / 12) ** 2)
        y += np.random.default_rng(seed).normal(0, 0.0005, len(X))
        band, = core.bands(X, y)
        assert abs(band.nm - 254) <= 1
        errors.append(core.epsilon(band.a, concentration) / 8000 - 1)
    print(f"UV {concentration * 1e6:g} µM max |Δε| relativ = {max(map(abs, errors)):.3%}")
    assert all(abs(e) <= 0.01 for e in errors)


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

    from peakwerk import session
    from peakwerk.app import MainWindow
    from peakwerk.uv.view import UvView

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

    from peakwerk import session
    from peakwerk.app import MainWindow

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


def test_prozent_t_ueber_100_und_nir_in_nm(tmp_path):
    import numpy as np

    from peakwerk.uv import core
    f = tmp_path / "t.csv"
    x = np.arange(200, 701)
    f.write_text("".join(f"{a};{b}\n" for a, b in zip(x, 101.5 - 60 * np.exp(-((x - 350) / 30) ** 2))))
    assert core.load(f)[1].max() < 1
    x = np.arange(200, 3301, 5)
    f.write_text("".join(f"{a};0.1\n" for a in x))
    assert core.load(f)[0][[0, -1]].tolist() == [200, 3300]


def test_tauc_bereich_gilt_nur_fuer_sein_spektrum(tmp_path):
    from PySide6 import QtWidgets

    from peakwerk.uv.view import UvView
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    f = tmp_path / "a.csv"
    f.write_text("".join(f"{a};{0.5 + (a % 7) / 100}\n" for a in range(200, 701)))
    v = UvView()
    v.open_path(f)
    v._tauc_range = (1.0, 1.5)
    s = v.state()
    v.open_path(f)
    assert v._tauc_range is None
    v.restore(s, f)
    assert v._tauc_range == (1.0, 1.5)
