import numpy as np
import pytest

from peakwerk.epr import core

NU = 9.43  # GHz


def _deriv(b, centers, w=0.3, amps=None):
    """Ableitung von Lorentz-Linien (Halbwertsbreite w) an den Feldpositionen ``centers``."""
    amps = amps or [1.0] * len(centers)
    return sum(-a * 2 * (b - c) / w ** 2 / (1 + ((b - c) / w) ** 2) ** 2 for a, c in zip(amps, centers))


def test_einzellinie_in_gauss(tmp_path):
    g = 2.0034
    bc = core.H_MUB * NU / g
    b = np.linspace(bc - 5, bc + 5, 2001)
    y = _deriv(b, [bc]) + np.random.default_rng(0).normal(0, 0.01, len(b))
    f = tmp_path / "epr.txt"
    f.write_text("Field [G]\tIntensity\n" + "\n".join(f"{10 * x:.3f}\t{v:.5f}" for x, v in zip(b, y)))
    b2, y2 = core.load(f)
    assert b2[0] == pytest.approx(b[0], abs=1e-3)
    ls = core.lines(b2, y2, NU)
    assert len(ls) == 1 and ls[0].g == pytest.approx(g, abs=2e-4)
    assert ls[0].dbpp == pytest.approx(2 * 0.3 / np.sqrt(3), abs=0.02)  # Lorentz: ΔBpp = 2Γ/√3
    assert core.exp_line(ls, NU, "CH2Cl2, 298 K") == f"EPR (X-band, 9.43 GHz, CH2Cl2, 298 K): g = {ls[0].g:.4f} (ΔBpp = {ls[0].dbpp:.2f} mT)"


def test_triplett_stickstoff():
    bc, a = core.H_MUB * NU / 2.0057, 1.57  # Nitroxid: 14N, I = 1 → drei gleich hohe Linien
    b = np.linspace(bc - 6, bc + 6, 3001)
    ls = core.lines(b, _deriv(b, [bc - a, bc, bc + a], w=0.15), NU)
    assert len(ls) == 3
    hf = core.hyperfine(ls, NU)
    assert hf.even and hf.spin == 1 and hf.a_mt == pytest.approx(1.57, abs=0.01)
    assert hf.g_iso == pytest.approx(2.0057, abs=2e-4) and hf.a_mhz == pytest.approx(1.57 * 28.0249 * 2.0057 / 2.00232, rel=1e-3)
    assert core.exp_line(ls, NU, hf=hf).endswith("A = 1.57 mT (44.1 MHz, 3 lines, I = 1)")
    one = core.double_integral(b, _deriv(b, [bc], 0.3))
    two = core.double_integral(b, 2 * _deriv(b, [bc], 0.3))
    assert two == pytest.approx(2 * one, rel=1e-6) and one > 0


def test_ansicht_und_sitzung(tmp_path):
    from PySide6 import QtWidgets

    from peakwerk import session
    from peakwerk.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    bc = core.H_MUB * NU / 2.0057
    b = np.linspace(bc - 6, bc + 6, 3001)
    f = tmp_path / "tempo.txt"
    f.write_text("\n".join(f"{x:.4f}\t{v:.5f}" for x, v in zip(b, _deriv(b, [bc - 1.57, bc, bc + 1.57], w=0.15))))
    w = MainWindow()
    v = w.views[10]
    v.open_path(f)
    v.nu.setValue(NU)
    v.conditions.setText("toluene, 298 K")
    v.analyse()
    assert v.exp_line().startswith("EPR (X-band, 9.43 GHz, toluene, 298 K): giso = 2.0057, A = 1.57 mT")
    assert v.exp_line() in w.characterisation_text()
    s = tmp_path / "a.aprog"
    session.save(w, s)
    w2 = MainWindow()
    assert session.load(w2, s) == []
    assert w2.views[10].exp_line() == v.exp_line()


def test_verrauschtes_triplett():
    bc = core.H_MUB * NU / 2.0057
    b = np.linspace(bc - 6, bc + 6, 3001)
    y = _deriv(b, [bc - 1.57, bc, bc + 1.57], w=0.15) + np.random.default_rng(2).normal(0, 0.2, len(b))  # S/N ≈ 40
    ls = core.lines(b, y, NU)
    assert len(ls) == 3 and core.hyperfine(ls, NU).g_iso == pytest.approx(2.0057, abs=3e-4)


@pytest.mark.parametrize("head, factor", [("Field [mT]\tIntensity", 1), ("Magnetic Field (G)\tI", 0.1),
                                          ("B [mT];Signal", 1), ("Field [T]\tI", 1000), ("Feld\tSignal", None)])
def test_load_feldeinheit_aus_kopf(tmp_path, head, factor):
    sep = ";" if ";" in head else "\t"
    f = tmp_path / "e.txt"
    vals = np.linspace(3300, 3400, 20) if factor is None or factor == 0.1 else np.linspace(330, 340, 20)
    if factor == 1000:
        vals = vals / 1000
    f.write_text(head + "\n" + "\n".join(f"{v:.6f}{sep}{i}" for i, v in enumerate(vals)))
    b, _ = core.load(f)
    assert b.min() == pytest.approx(330, rel=1e-4) and b.max() == pytest.approx(340, rel=1e-4)


def test_load_mt_ueber_1000_bei_q_band(tmp_path):
    f = tmp_path / "q.txt"  # 1200 mT: mit Einheit im Kopf kein Raten als Gauß
    f.write_text("Field [mT]\tI\n" + "\n".join(f"{v}\t{i}" for i, v in enumerate(np.linspace(1200, 1250, 10))))
    assert core.load(f)[0].min() == pytest.approx(1200)


def test_frequenz_der_vorigen_datei_wird_gemeldet(tmp_path, monkeypatch):
    from PySide6 import QtWidgets

    from peakwerk.epr.view import EprView
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = EprView()
    b = np.linspace(330, 340, 200)
    f = tmp_path / "e.txt"
    f.write_text("x")
    monkeypatch.setattr(core, "read", lambda p, *a: (b, np.sin(b), {"nu_ghz": 9.87}))
    v.open_path(f)
    assert v.nu.value() == 9.87 and "vorigen" not in v.name.text()
    monkeypatch.setattr(core, "read", lambda p, *a: (b, np.sin(b), {}))
    v.open_path(f)
    assert "vorigen Messung" in v.name.text()
