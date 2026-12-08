import numpy as np
import pytest

from aprogram.thermal import core

T = np.arange(25, 600.01, 0.5)


def _sigmoid(t, t0, w):
    return 1 / (1 + np.exp(-(t - t0) / w))


def test_tga_zwei_stufen(tmp_path):
    """Hydrat: 10 % Wasser bei ~120 °C, dann 60 % Zersetzung bei ~350 °C, 30 % Rückstand."""
    m = 12.0 * (1 - 0.10 * _sigmoid(T, 120, 6) - 0.60 * _sigmoid(T, 350, 10))
    m += np.random.default_rng(1).normal(0, 0.002, len(T))
    p = tmp_path / "tga.csv"
    p.write_text("Time/min;Temp./°C;Mass/mg\n" + "\n".join(f"{i * 0.05:.2f};{t:.2f};{y:.5f}".replace(".", ",")
                                                          for i, (t, y) in enumerate(zip(T, m))))
    t, y, kind = core.load(p)
    assert kind == "TGA" and t[0] == 25 and core.guess_kind(y) == "TGA"
    r = core.tga(t, y)
    assert [round(s.loss) for s in r.steps] == [10, 60]
    assert r.steps[0].dtg_peak == pytest.approx(120, abs=1) and r.steps[1].dtg_peak == pytest.approx(350, abs=1)
    assert 100 < r.steps[0].onset < 115 and r.residue == pytest.approx(30, abs=0.2)
    assert r.td5 == pytest.approx(120, abs=1)  # 5 % = halbe Wasserstufe
    line = core.tga_line(r)
    assert line.startswith("TGA (N2, 10 K/min): Td5% = 120 °C; mass loss 10.0% (onset 1") and "residue 30.0% at 600 °C" in line


def test_dsc_schmelzpeak_mit_enthalpie():
    """Gauß-Schmelzpeak bei 150 °C, endotherm nach unten, Fläche 1 W/g·K bei 10 K/min → 6 J/g; exotherm bei 300 °C."""
    sig = 4.0
    q = -np.exp(-0.5 * ((T - 150) / sig) ** 2) / (sig * np.sqrt(2 * np.pi)) * 1.0
    q += 0.5 * np.exp(-0.5 * ((T - 300) / 5) ** 2) / (5 * np.sqrt(2 * np.pi)) - 0.01
    assert core.guess_kind(q) == "DSC"
    ev = core.dsc(T, q, rate=10)
    assert [e.kind for e in ev] == ["endo", "exo"]
    e = ev[0]
    assert e.peak == pytest.approx(150, abs=0.3) and e.enthalpy == pytest.approx(6.0, rel=0.05)
    assert 140 < e.onset < 146  # Wendetangente: etwa Peak − 2σ
    assert ev[1].enthalpy == pytest.approx(3.0, rel=0.05)
    # gleiche Daten mit mW und 5 mg Einwaage
    assert core.dsc(T, q * 5, rate=10, mass_mg=5)[0].enthalpy == pytest.approx(6.0, rel=0.05)
    assert core.dsc_line(ev).startswith("DSC (10 K/min): endotherm onset 14")


def test_reiter_sitzung_charakterisierung(tmp_path):
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtWidgets

    from aprogram import session
    from aprogram.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    q = -np.exp(-0.5 * ((T - 150) / 4) ** 2) - 0.02
    p = tmp_path / "dsc.txt"
    p.write_text("Temperature (°C)\tHeat Flow (mW)\n" + "\n".join(f"{t}\t{y}" for t, y in zip(T, q)))
    w = MainWindow()
    v = w.views[5]
    w.tabs.setCurrentWidget(v)
    w.open_path(p)  # Textdatei im TGA/DSC-Reiter abgelegt → Thermoanalyse
    assert v.kind.currentText() == "DSC" and v.table.rowCount() == 1
    v.mass.setValue(5.0)
    assert v.exp_line().startswith("DSC (10 K/min): endotherm onset 14") and "J/g" in v.exp_line()
    assert w.characterisation_text().endswith(v.exp_line() + ".")
    w.sample = {"mp": "140-142"}
    assert w.crosscheck_text().startswith("[stimmt überein] DSC/Smp.: DSC-Onset 142.0 °C")
    v.write_pdf(tmp_path / "b.pdf")
    assert (tmp_path / "b.pdf").stat().st_size > 1000
    session.save(w, tmp_path / "s.aprog")
    w2 = MainWindow()
    assert session.load(w2, tmp_path / "s.aprog") == []
    assert w2.views[5].state() == v.state() and w2.views[5].exp_line() == v.exp_line()
