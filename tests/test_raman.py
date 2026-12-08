import numpy as np
import pytest

from aprogram.raman import core

X = np.arange(100, 3200, 1.0)


def _band(c, w, h=1.0):
    return h / (1 + ((X - c) / (w / 2)) ** 2)


def test_banden_basislinie_kohlenstoff(tmp_path):
    fl = 2 + 3e-4 * X + 1e-7 * (X - 1500) ** 2  # Fluoreszenzuntergrund
    y = fl + _band(1350, 40, 0.8) + _band(1582, 25, 1.0) + _band(2690, 50, 0.4)
    y += np.random.default_rng(0).normal(0, 0.005, len(X))
    p = tmp_path / "r.txt"
    p.write_text("Raman shift (cm-1)\tIntensity\n" + "\n".join(f"{a}\t{b:.5f}" for a, b in zip(X, y)))
    x, y2 = core.load(p)
    yc = y2 - core.baseline(x, y2)
    bs = core.bands(x, yc)
    assert [b.nu for b in bs] == pytest.approx([1350, 1582, 2690], abs=3)
    assert bs[1].rel == pytest.approx(1.0) and bs[0].rel == pytest.approx(0.8, abs=0.05)
    assert bs[1].fwhm == pytest.approx(25, abs=3)
    c = core.carbon(x, yc)
    assert c["ID/IG"] == pytest.approx(0.8, abs=0.05) and c["I2D/IG"] == pytest.approx(0.4, abs=0.05)
    assert core.exp_line(bs, 532, "solid") == f"Raman (λexc = 532 nm, solid): ν̃ = {bs[2].nu:.0f} (m), 1582 (vs), 1350 (vs) cm−1."
    assert "D-Bande" in core.assign(1350) and "C≡C" in core.assign(2120)
    assert core.carbon(x, _band(1000, 10) + 0 * X) is None


def test_ansicht_und_sitzung(tmp_path):
    from PySide6 import QtWidgets

    from aprogram import session
    from aprogram.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    p = tmp_path / "s8.csv"
    y = 1 + 1e-3 * X + _band(473, 8, 1.0) + _band(218, 8, 0.6) + _band(152, 8, 0.3)  # Schwefel (S8)
    p.write_text("\n".join(f"{a};{b:.5f}".replace(".", ",") for a, b in zip(X, y)))
    w = MainWindow()
    v = w.views[11]
    w.tabs.setCurrentWidget(v)
    w.open_path(p)  # CSV im Raman-Reiter → Raman
    assert v.path == p
    v.conditions.setText("solid")
    v.analyse()
    assert v.exp_line() == "Raman (λexc = 532 nm, solid): ν̃ = 473 (vs), 218 (s), 152 (m) cm−1."
    assert "S–S" in v.table.item(2, 5).text() and v.exp_line() in w.characterisation_text()
    s = tmp_path / "a.aprog"
    session.save(w, s)
    w2 = MainWindow()
    assert session.load(w2, s) == []
    assert w2.views[11].exp_line() == v.exp_line()
    v.ir_bands = lambda: [470.0, 900.0, 1200.0]  # sonst liefert der IR-Reiter die Peaks
    v.analyse()
    assert v.table.item(2, 4).text() == "470" and v.table.item(0, 4).text() == "–"
    assert "1 von 3 Raman-Banden auch im IR" in v.info.text()


def test_ir_vergleich_alternativverbot():
    bs = [core.Band(n, 1.0, None) for n in (3060, 1600, 1000, 600)]
    m, s = core.ir_compare(bs, [3100, 1480, 1035, 675, 400])
    assert m == [None, None, None, None] and "Inversionszentrum" in s
    m, s = core.ir_compare(bs, [3055, 1605, 1035, 675])
    assert m == [3055, 1605, None, None] and s.startswith("2 von 4") and "Inversionszentrum" not in s
    assert core.ir_compare(bs, []) == ([None] * 4, "")


def test_ir_peaks_aus_dem_ir_reiter():
    from PySide6 import QtWidgets

    from aprogram.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    ir = w.views[1]
    ir.paste_clipboard("\n".join(f"{400 + 2 * i},{1.0 if abs(400 + 2 * i - 1716) > 10 else 0.2}" for i in range(1800)))
    ir.analyse()
    assert any(abs(n - 1716) < 15 for n in w.views[11].ir_bands())
