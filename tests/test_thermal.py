import numpy as np
import pytest

from peakwerk.thermal import core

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

    from peakwerk import session
    from peakwerk.app import MainWindow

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


def _program(parts, step=0.5, noise=0.0, seed=3):
    """Temperaturprogramm aus (Start, Ende) je Segment, Halten als (T, T, Dauer-Punkte); Zeit in min bei 10 K/min."""
    ts = []
    for a, b, *n in parts:
        ts.append(np.linspace(a, b, n[0] if n else int(abs(b - a) / step) + 1))
    t = np.concatenate(ts) + np.random.default_rng(seed).normal(0, noise, sum(len(x) for x in ts))
    return t, np.arange(len(t)) * step / 10


def _write(p, t, tm, extra=None):
    q = -np.exp(-0.5 * ((t - 150) / 4) ** 2) - 0.02
    head = "Time/min;Temp./°C;DSC/mW" + (";Segment" if extra is not None else "")
    p.write_text(head + "\n" + "\n".join(f"{a:.4f};{b:.3f};{c:.5f}" + (f";{int(e)}" if extra is not None else "")
                                        for a, b, c, e in zip(tm, t, q, extra if extra is not None else t)))
    return p


def test_segmente_heat_cool_heat(tmp_path):
    t, tm = _program([(25, 250), (250, 25), (25, 250)])
    p = _write(tmp_path / "hch.csv", t, tm)
    a, kind, segs = core.read(p)
    assert [s.kind for s in segs] == ["heizen", "kühlen", "heizen"] and kind == "DSC"
    assert segs[2].t_from == pytest.approx(25, abs=8) and segs[2].t_to == pytest.approx(250)
    assert all(s.rate == pytest.approx(10, rel=0.02) for s in segs)
    assert core.default_segment(segs) == 0
    n = len(t) // 3
    assert abs(len(core.load(p)[0]) - n) < 5 and abs(len(core.load(p, 2)[0]) - n) < 5  # erstes bzw. zweites Heizen
    t2, y2, _ = core.load(p, 1)
    assert t2[0] < t2[-1] and t2[-1] == pytest.approx(250, abs=8)  # Kühlen aufsteigend sortiert


def test_segmente_heat_isotherm_heat_und_rauschen(tmp_path):
    t, tm = _program([(25, 200), (200, 200, 200), (200, 300)], noise=0.05)
    p = _write(tmp_path / "hih.csv", t, tm)
    segs = core.read(p)[2]
    assert [s.kind for s in segs] == ["heizen", "isotherm", "heizen"]
    assert segs[1].t_from == pytest.approx(200, abs=0.5)
    # ohne Zeitspalte (nur Index) und mit Rauschzacke mitten im Heizen
    t[100:103] -= 3.0
    q = np.zeros(len(t))
    p2 = tmp_path / "ohne_zeit.txt"
    p2.write_text("Temperature (°C)\tHeat Flow (mW)\n" + "\n".join(f"{a}\t{b}" for a, b in zip(t, q)))
    assert [s.kind for s in core.read(p2)[2]] == ["heizen", "isotherm", "heizen"]


def test_segmente_spalte_und_einsegment(tmp_path):
    t, tm = _program([(25, 250), (250, 25)])
    seg = np.where(np.arange(len(t)) < len(t) // 2, 1, 2)
    segs = core.read(_write(tmp_path / "seg.csv", t, tm, seg))[2]
    assert [s.kind for s in segs] == ["heizen", "kühlen"]
    t1, tm1 = _program([(25, 250)])
    one = core.read(_write(tmp_path / "eins.csv", t1, tm1))[2]
    assert len(one) == 1 and one[0].kind == "heizen"


def test_segment_auswahl_gui_sitzung(tmp_path):
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtWidgets

    from peakwerk.thermal.view import ThermalView

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    t, tm = _program([(25, 250), (250, 25), (25, 250)])
    p = _write(tmp_path / "hch.csv", t, tm)
    v = ThermalView()
    v.open_path(p)
    assert v.segment.count() == 3 and v.segment.currentIndex() == 0
    v.segment.setCurrentIndex(2)
    assert v.state()["segment"] == 2 and v.table.rowCount() == 1
    v2 = ThermalView()
    v2.restore(v.state(), p)
    assert v2.segment.currentIndex() == 2 and v2.state() == v.state()
    t1, tm1 = _program([(25, 250)])
    v2.open_path(_write(tmp_path / "eins.csv", t1, tm1))
    assert v2.segment.count() == 1


def test_heizrate_zeit_in_sekunden(tmp_path):
    p = tmp_path / "s.csv"
    p.write_text("Time/s;Temp./°C;DSC/mW\n" + "\n".join(f"{3 * i};{25 + i / 2};0.1" for i in range(451)), encoding="utf-8")
    assert core.read(p)[2][0].rate == pytest.approx(10)


def test_isothermes_segment_leere_zellen_und_bom(tmp_path):
    p = tmp_path / "iso.csv"
    p.write_text("Comment;Temp;Mass %\n" + "\n".join(f";200;{100 - i / 10}" for i in range(100))
                 + "\n;200;NaN\n", encoding="utf-8-sig")
    t, m, kind = core.load(p)
    assert len(t) == 100 and m[0] == 100 and kind == "TGA"
    assert core.tga(t, m).steps == [] and core.tga(t, m).residue == pytest.approx(90.1)
    assert core.dsc(t, m) == []


def test_dsc_kein_scheinereignis_zwischen_zwei_peaks():
    """Die Rückkehr zur Grundlinie zwischen zwei Endothermen galt als Exotherm (bis 3,9 J/g)."""
    import numpy as np

    from peakwerk.thermal import core

    x = np.linspace(25, 300, 2751)
    peak = lambda m, s, a: a * np.exp(-((x - m) / s) ** 2)  # noqa: E731
    noise = np.random.default_rng(1).normal(0, 0.002, x.size)
    kinds = lambda y: [(e.kind, round(e.peak)) for e in core.dsc(x, y + noise, 10.0, 5.0)]  # noqa: E731
    assert kinds(-peak(120, 3, 2) - peak(180, 3, 1.5)) == [("endo", 120), ("endo", 180)]
    assert kinds(-peak(120, 6, 2) - peak(150, 6, 1.5)) == [("endo", 120), ("endo", 150)]
    assert kinds(peak(140, 5, 1) - peak(160, 5, 1.5)) == [("exo", 140), ("endo", 160)]  # Kaltkristallisation bleibt
    assert ("exo", 250) in kinds(-peak(120, 3, 2) + peak(250, 4, 0.4) - 0.006 * (x - 25))  # schräge Grundlinie
