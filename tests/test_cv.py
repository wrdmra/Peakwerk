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


def test_gamry_dta_echt():
    from pathlib import Path
    p = Path(__file__).parent / "data" / "cv" / "gamry_cv.dta"
    assert core.sniff(p)
    e, i = core.load(p)
    assert len(e) == 50 and e[0] == pytest.approx(0.49) and e[10] == pytest.approx(0.8979870)  # CURVE1 + CURVE2
    assert i[0] == pytest.approx(7.80498e-9) and i[10] == pytest.approx(6.57772e-7)


def test_gamry_andere_technik_und_epr(tmp_path):
    p = tmp_path / "eis.dta"
    p.write_text("EXPLAIN\nTAG\tEISPOT\n")
    assert not core.sniff(p)
    with pytest.raises(ValueError, match="nur CV und LSV"):
        core.load(p)
    epr = tmp_path / "epr.DTA"
    epr.write_bytes(bytes(range(256)))
    assert not core.sniff(epr)


def test_biologic_mpt_synthetisch(tmp_path):
    e, i = _cv(cycles=1, n=50)
    hdr = ["EC-Lab ASCII FILE", "Nb header lines : 5", "", "Cyclic Voltammetry",
           "mode\tox/red\tcycle number\tEwe/V\t<I>/mA"]
    p = tmp_path / "cv.mpt"
    body = "\n".join(f"2\t1\t0\t{a:.4f}\t{b:.5f}".replace(".", ",") for a, b in zip(e, i))
    p.write_bytes(("\n".join(hdr) + "\n" + body).encode("latin-1"))
    assert core.sniff(p)
    e2, i2 = core.load(p)
    assert len(e2) == 100 and e2[0] == pytest.approx(-0.2) and e2[49] == pytest.approx(1.4)
    assert i2[0] == pytest.approx(i[0] * 1e-3, abs=1e-8)  # mA -> A
    ca = tmp_path / "ca.mpt"
    ca.write_text(p.read_text("latin-1").replace("Cyclic Voltammetry", "Chronoamperometry / Chronocoulometry"), "latin-1")
    assert not core.sniff(ca)
    with pytest.raises(ValueError, match="Voltammetrie"):
        core.load(ca)


def test_ch_instruments_und_csv(tmp_path):
    e, i = _cv(cycles=1, n=50)
    p = tmp_path / "ch.txt"
    p.write_text("Feb. 5, 2020   10:15:32\nCyclic Voltammetry\nFile = ch.bin\nInit E (V) = -0.2\nHigh E (V) = 1.4\n"
                 "Scan Rate (V/s) = 0.1\nSensitivity (A/V) = 1e-006\n\nPotential/V, Current/A\n\n"
                 + "\n".join(f"{a:.4f}, {b * 1e-6:.4e}" for a, b in zip(e, i)))
    assert core.sniff(p)
    e2, i2 = core.load(p)
    assert len(e2) == 100 and e2[49] == pytest.approx(1.4) and i2[0] == pytest.approx(i[0] * 1e-6, rel=1e-3)
    csv = tmp_path / "x.txt"
    csv.write_text("Potential/V,Current/A\n" + "\n".join(f"{a:.3f},{b:.3e}" for a, b in zip(e, i)))
    assert not core.sniff(csv)


def test_leere_zellen_bom_und_nan(tmp_path):
    p = tmp_path / "l.csv"
    p.write_text("Note;Potential/V;Current/A\n" + "\n".join(f";{i / 100};{i}" for i in range(20))
                 + "\n;0.2;nan\n", encoding="utf-8-sig")
    e, i = core.load(p)
    assert len(e) == 20 and e[1] == 0.01 and i[19] == 19


def test_onset_bei_gerundeten_potentialen_und_kurze_rampe():
    e = np.round(np.r_[np.linspace(0, 1, 2000), np.linspace(1, 0, 2000)], 3)
    i = np.r_[np.exp(-((e[:2000] - 0.6) / 0.05) ** 2), -np.exp(-((e[2000:] - 0.5) / 0.05) ** 2)]
    assert all(np.isfinite(p.onset) for p in core.peaks(e, i))
    assert core.sweeps(np.r_[0, 1, 2, 3, 4, 5, 4, 3, 2, 1] * 0.1) == [slice(0, 10)]


def test_diffusion_einheit_bei_deutschem_spaltenkopf(tmp_path):
    from PySide6 import QtWidgets

    from peakwerk.cv.view import CvView
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    e = np.r_[np.linspace(0, 1, 200), np.linspace(1, 0, 200)]
    i = np.r_[np.exp(-((e[:200] - 0.6) / 0.05) ** 2), -np.exp(-((e[200:] - 0.5) / 0.05) ** 2)] * 10
    p = tmp_path / "g.csv"
    p.write_text("Potential/V;Strom (µA)\n" + "\n".join(f"{a};{b}" for a, b in zip(e, i)), encoding="utf-8")
    v = CvView()
    v.open_path(p)
    assert v._diffusion_rows()[0][0][1] < 2e-5 and app
