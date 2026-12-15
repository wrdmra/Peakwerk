import numpy as np
import pytest

from peakwerk.cv import core


def _cv(e0=0.45, dep=0.07, e_irr=1.1, cycles=2, n=600, lo=-0.2):
    """Simuliertes CV: reversibles Paar um e0 (Peaks e0 ± dep/2), irreversible Oxidation bei e_irr, kapazitiver
    Strom ±0,2 µA; Lauf −0,2 → 1,4 → −0,2 V."""
    up = np.linspace(lo, 1.4, n)
    down = up[::-1]
    g = lambda x, c, w: np.exp(-0.5 * ((x - c) / w) ** 2)  # noqa: E731
    i_up = 0.2 + 5 * g(up, e0 + dep / 2, 0.05) + 8 * g(up, e_irr, 0.06)
    i_dn = -0.2 - 5 * g(down, e0 - dep / 2, 0.05)
    e = np.concatenate([up, down] * cycles)
    i = np.concatenate([i_up, i_dn] * cycles) + np.random.default_rng(0).normal(0, 0.01, 2 * n * cycles)
    return e, i


def test_laden_in_messreihenfolge(tmp_path):
    e, i = _cv(cycles=1)
    p = tmp_path / "cv.txt"
    p.write_text("Time/s\tPotential/mV\tCurrent/µA\n" + "\n".join(f"{k}\t{1000 * a:.3f}\t{b:.5f}" for k, (a, b) in enumerate(zip(e, i))))
    e2, i2 = core.load(p)
    assert e2[0] == pytest.approx(-0.2) and e2[600] == pytest.approx(1.4, abs=0.01) and e2[-1] == pytest.approx(-0.2)
    assert len(core.sweeps(e2)) == 2


def test_paare_e_halb_homo():
    e, i = _cv()
    pk = core.peaks(e, i)
    cs = core.couples(pk)
    assert len(cs) == 2
    rev, irr = cs
    assert rev.e_half == pytest.approx(0.45, abs=0.005) and rev.dep_mv == pytest.approx(70, abs=6)
    assert rev.kind == "reversibel" and irr.epa == pytest.approx(1.1, abs=0.01) and irr.kind == "irreversibel"
    homo, lumo = core.frontier(pk, ref=0.45)  # Fc-Paar selbst als Bezug: Onset etwas unter 0,485 V
    assert -4.9 < homo < -4.7 and lumo is None  # Rückwelle des Fc-Paars ist keine Reduktion
    e2, i2 = _cv(e0=-1.5 + 0.45, e_irr=1.1, lo=-1.6)  # Reduktionspaar 1,5 V unter Fc (Fc bei 0,45 V)
    assert core.frontier(core.peaks(e2, i2), ref=0.45)[1] == pytest.approx(-(4.8 - 1.5 - 0.035 + 0.1), abs=0.1)
    line = core.exp_line(cs, ref=0.45, conditions="0.1 M nBu4NPF6, CH2Cl2")
    assert line.startswith("CV (0.1 M nBu4NPF6, CH2Cl2, 100 mV s⁻¹; vs Fc/Fc⁺): E1/2 = 0.00 V (ΔEp = ")
    assert line.endswith("Epa = 0.65 V (irrev.)")


def test_reiter_ferrocen_bezug_sitzung(tmp_path):
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtWidgets

    from peakwerk import session
    from peakwerk.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    e, i = _cv()
    p = tmp_path / "cv.csv"
    p.write_text("E (V);I (A)\n" + "\n".join(f"{a:.5f};{b * 1e-6:.4e}" for a, b in zip(e, i)))
    w = MainWindow()
    v = w.views[8]
    w.tabs.setCurrentWidget(v)
    w.open_path(p)  # CSV im CV-Reiter abgelegt
    assert v.cycle.maximum() == 2 and len(v.cs) == 2
    v.table.setCurrentCell(0, 0)
    v._pair_as_ref()
    assert v.ref.value() == pytest.approx(0.45, abs=0.005)
    assert v.table.item(0, 2).text() == "0.000" and "E_HOMO (Ox.-Onset): -4." in v.metrics.text()
    v.conditions.setText("0.1 M nBu4NPF6, CH2Cl2")
    v.analyse()
    assert v.exp_line() in w.characterisation_text()
    v.write_pdf(tmp_path / "c.pdf")
    session.save(w, tmp_path / "s.aprog")
    w2 = MainWindow()
    assert session.load(w2, tmp_path / "s.aprog") == []
    assert w2.views[8].state() == v.state() and w2.views[8].exp_line() == v.exp_line()
