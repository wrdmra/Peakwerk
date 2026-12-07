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
