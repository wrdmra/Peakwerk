import numpy as np
import pytest

from aprogram.pl import core

X = np.arange(300, 700, 0.5)


def _band(c, w, h=1.0):
    return h * np.exp(-0.5 * ((X - c) / (w / 2.3548)) ** 2)


def test_maxima_fwhm_stokes():
    y = _band(450, 60) + 0.5 * _band(560, 40) + 5 * _band(350, 3)  # Streulicht bei λex
    em = core.maxima(X, y, lo=360)
    assert [round(b.nm) for b in em] == [450, 560]
    assert core.fwhm(X, _band(450, 60), 450) == pytest.approx(60, abs=0.5)
    assert core.stokes(350, 450) == pytest.approx(6349, abs=1)


def test_quantenausbeute():
    # gleiche Absorption und gleiches Lösungsmittel: Φ skaliert mit der Fläche
    assert core.quantum_yield(2.0, 0.05, 1.333, 4.0, 0.05, 1.333, 0.546) == pytest.approx(0.273)
    # Brechungsindex-Korrektur EtOH gegen Wasser
    assert core.quantum_yield(1, 0.05, 1.361, 1, 0.05, 1.333, 0.5) == pytest.approx(0.5 * (1.361 / 1.333) ** 2)
    # Absorptanz: doppelte Extinktion ist nicht ganz doppelte Absorption
    assert core.quantum_yield(1, 0.1, 1.33, 1, 0.05, 1.33, 1.0) == pytest.approx((1 - 10 ** -0.05) / (1 - 10 ** -0.1))
    assert core.integral(X, _band(450, 60), 400, 500) == pytest.approx(
        60 / 2.3548 * np.sqrt(2 * np.pi) * 0.95, rel=0.01)


def test_zeile():
    em = core.maxima(X, _band(452, 60))
    assert core.exp_line(em, "MeCN", 350, core.stokes(350, 452), 0.452, "quinine sulfate") == (
        "Fluorescence (MeCN, λex = 350 nm): λem = 452 nm, Stokes shift 6448 cm⁻¹, ΦF = 0.45 (quinine sulfate)")
    assert core.exp_line([]) == ""
    assert core.exp_line(em, cie_xy=(0.153, 0.081)).endswith("CIE (x, y) = (0.15, 0.08)")


def test_cie():
    x = np.arange(380, 781, 1.0)
    assert core.cie(x, np.ones_like(x)) == pytest.approx((1 / 3, 1 / 3), abs=0.002)  # Gleichenergie-Weiß
    green = core.cie(x, np.exp(-0.5 * ((x - 520) / 1.5) ** 2))
    assert green == pytest.approx((0.0743, 0.8338), abs=0.02)  # Spektralfarbe 520 nm laut CIE-Tabelle
    assert core.srgb(0.3127, 0.3290) == "#ffffff" and core.srgb(0.64, 0.33) == "#ff0000"


def test_reiter_mit_uv_und_standard(tmp_path):
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtWidgets

    from aprogram import session
    from aprogram.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    (tmp_path / "abs.csv").write_text("\n".join(f"{a};{b:.5f}" for a, b in zip(X, 0.08 * _band(380, 50))))
    (tmp_path / "em.csv").write_text("\n".join(f"{a};{b:.3f}" for a, b in zip(X, 40 * _band(470, 60))))
    (tmp_path / "std.csv").write_text("\n".join(f"{a};{b:.3f}" for a, b in zip(X, 80 * _band(450, 60))))
    w = MainWindow()
    w.views[3].open_path(tmp_path / "abs.csv")
    v = w.views[7]
    w.tabs.setCurrentWidget(v)
    w.open_path(tmp_path / "em.csv")  # im Fluoreszenz-Reiter abgelegt
    assert [round(b.nm) for b in v.em] == [470] and v.y.max() == pytest.approx(40, abs=0.01)  # nicht als %T gelesen
    v.lam_ex.setValue(380)
    v.take_uv()
    assert v.lam_abs.value() == 380 and v.a.value() == pytest.approx(0.08, abs=1e-3)
    v.standard.setCurrentIndex(1)  # quinine sulfate in 0,5 M H2SO4, Φ = 0,546
    v.a_ref.setValue(0.08)
    v.set_reference(tmp_path / "std.csv")
    # halbe Fläche, gleiche Absorption: Φ = 0,546 · 0,5 · (1,344/1,346)²
    assert v.phi == pytest.approx(0.546 * 0.5 * (1.344 / 1.346) ** 2, rel=0.01)
    assert v.exp_line().startswith("Fluorescence (MeCN, λex = 380 nm): λem = 470 nm, Stokes shift 5039 cm⁻¹, ΦF = 0.27 (quinine sulfate), CIE (x, y) = (")
    assert v.exp_line() in w.characterisation_text()
    v.write_pdf(tmp_path / "f.pdf")
    session.save(w, tmp_path / "s.aprog")
    w2 = MainWindow()
    assert session.load(w2, tmp_path / "s.aprog") == []
    assert w2.views[7].state() == v.state() and w2.views[7].exp_line() == v.exp_line()


def test_anregung_gegen_absorption():
    ex = core.maxima(X, _band(350, 40) + 0.5 * _band(420, 30), 300)
    ab = core.maxima(X, _band(355, 40), 300)
    assert [(round(e), None if a is None else round(a)) for e, a in core.excitation_match(ex, ab)] == [(350, 355), (420, None)]
    assert "excitation maxima 350, 420 nm" in core.exp_line(core.maxima(X, _band(470, 60), 300), ex=ex)


def test_reiter_anregungsspektrum(tmp_path):
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtWidgets

    from aprogram import session
    from aprogram.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    (tmp_path / "abs.csv").write_text("\n".join(f"{a};{b:.5f}" for a, b in zip(X, 0.08 * _band(380, 50))))
    (tmp_path / "em.csv").write_text("\n".join(f"{a};{b:.3f}" for a, b in zip(X, 40 * _band(470, 60))))
    (tmp_path / "ex.csv").write_text("\n".join(f"{a};{b:.3f}" for a, b in zip(X, 10 * _band(382, 50))))
    w = MainWindow()
    w.views[3].open_path(tmp_path / "abs.csv")
    v = w.views[7]
    v.open_path(tmp_path / "em.csv")
    v.set_excitation(tmp_path / "ex.csv")
    assert [round(b.nm) for b in v.ex] == [382] and "Deckt sich" in v.ex_name.text()
    v.take_ex()
    assert v.lam_ex.value() == 382 and "excitation maxima 382 nm" in v.exp_line()
    session.save(w, tmp_path / "s.aprog")
    w2 = MainWindow()
    assert session.load(w2, tmp_path / "s.aprog") == []
    assert w2.views[7].exp_line() == v.exp_line()


def _lm_rows():
    rows = []
    for s in ("Toluol", "CH2Cl2", "MeCN", "DMSO"):
        st = 3000 + 10000 * core.orientation_polarizability(core.DIELECTRIC[s], core.REFRACTIVE[s])
        rows.append([s, 400.0, 1e7 / (25000 - st)])
    return rows


def test_lippert_mataga():
    assert core.orientation_polarizability(37.5, 1.344) == pytest.approx(0.305, abs=0.002)  # MeCN, Literatur 0,305
    lm = core.lippert_mataga(_lm_rows() + [["Unbekannt", 400, 500]], 5.0)
    assert lm.slope == pytest.approx(10000, rel=1e-6) and lm.icpt == pytest.approx(3000, abs=0.1)
    assert lm.dmu == pytest.approx(0.009965 * (1e4 * 125) ** 0.5) and lm.skipped == ["Unbekannt"]
    assert core.lm_line(lm) == "Lippert–Mataga: Δμ = 11.1 D (a = 5.0 Å, slope 10000 cm⁻¹, 4 solvents)"
    assert core.lippert_mataga(_lm_rows()[:2], 5.0) is None


def test_lippert_mataga_dialog(tmp_path):
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtWidgets

    from aprogram import session
    from aprogram.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    (tmp_path / "em.csv").write_text("\n".join(f"{a};{b:.3f}" for a, b in zip(X, 40 * _band(470, 60))))
    w = MainWindow()
    v = w.views[7]
    v.open_path(tmp_path / "em.csv")
    v.lippert_mataga_dialog()
    t = v._lm_dialog.findChild(QtWidgets.QTableWidget)
    for r, row in enumerate(_lm_rows()):
        for c, x in enumerate(row):
            t.setItem(r, c, QtWidgets.QTableWidgetItem(str(x).replace(".", ",") if c else x))
    assert "Δμ = 11.1 D" in v.exp_line() and "Δμ = 11.1 D" in w.characterisation_text()
    session.save(w, tmp_path / "s.aprog")
    w2 = MainWindow()
    assert session.load(w2, tmp_path / "s.aprog") == []
    assert w2.views[7].exp_line() == v.exp_line()
