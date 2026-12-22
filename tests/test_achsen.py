"""Achsenwahl (V8b): Umrechnungen an nachprüfbaren Werten, Plotkoordinaten, Auswertung unverändert, Sitzung."""

import math
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pytest
from PySide6 import QtWidgets

from peakwerk.chrom import core as chrom
from peakwerk.chrom.view import ChromView
from peakwerk.cv import core as cv
from peakwerk.cv.view import CvView
from peakwerk.decay import core as decay
from peakwerk.decay.view import DecayView
from peakwerk.epr import core as epr
from peakwerk.epr.view import EprView
from peakwerk.ms.view import MsView
from peakwerk.thermal import core as thermal
from peakwerk.thermal.view import ThermalView
from peakwerk.xrd import core as xrd
from peakwerk.xrd.view import XrdView

APP = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
CU = xrd.ANODES["Cu Kα"]


def table(v):
    t = v.table
    return [[t.item(r, c).text() if t.item(r, c) else "" for c in range(t.columnCount())] for r in range(t.rowCount())]


def save(path, header, *cols):
    np.savetxt(path, np.c_[cols], delimiter=",", header=header, comments="", encoding="utf-8")
    return path


def peak(x, x0, w):
    return np.exp(-4 * np.log(2) * ((x - x0) / w) ** 2)


def locked(combo):
    return {combo.itemData(i) for i in range(combo.count()) if not combo.model().item(i).isEnabled()}


def session(view_type, view, path):
    """Zustand in einen neuen Reiter laden; ohne die Achsenschlüssel (alte Sitzung) gilt die Vorgabe."""
    s = view.state()
    new = view_type()
    new.restore(s, path)
    assert (new.state()["x_axis"], new.state()["y_axis"], new.axes_by_user) == (s["x_axis"], s["y_axis"], s["axes_by_user"])
    old = view_type()
    old.restore({k: v for k, v in s.items() if k not in ("x_axis", "y_axis", "axes_by_user")}, path)
    assert old.axes_by_user is False
    return new, old


def test_xrd_si111():
    """Si (111), Cu Kα1: 2θ = 28,44° ⇔ d = 3,136 Å ⇔ Q = 2,004 Å⁻¹ (a = 5,4310 Å, d = a/√3)."""
    assert xrd.x_values(28.44, "d / Å", CU) == pytest.approx(5.4310 / np.sqrt(3), abs=1e-3)
    assert xrd.x_values(28.44, "Q / Å⁻¹", CU) == pytest.approx(2.004, abs=1e-3)
    for unit in ("2θ / °", "d / Å", "Q / Å⁻¹"):
        assert xrd.two_theta_from(xrd.x_values(28.44, unit, CU), unit, CU) == pytest.approx(28.44)
    assert xrd.y_values([-4.0, 100.0], "√Counts") == pytest.approx([-2.0, 10.0])
    assert xrd.y_values([0.0, 100.0], "logarithmisch") == pytest.approx([0.0, 2.0])


def test_xrd_reiter(tmp_path):
    tt = np.linspace(10, 60, 2501)
    path = save(tmp_path / "si.csv", "2theta,Intensity", tt, 20 + 1000 * peak(tt, 28.44, 0.2) + 600 * peak(tt, 47.30, 0.2))
    v = XrdView()
    v.open_path(path)
    v.set_reference(path)
    before = table(v), v.line_edit.text()
    for x in ("2theta", "d", "Q"):
        for y in ("int", "norm", "sqrt", "log"):
            v.set_axes(x, y)
            assert (table(v), v.line_edit.text()) == before
            xs, ys = v.curve.getData()
            assert xs[np.nanargmax(ys)] == pytest.approx(float(v._x(28.44)), abs=2e-3)
            label = v._items[0]
            assert label.pos().x() == pytest.approx(float(v._x(v.refl[0].two_theta)))
            sx, _ = v._items[-1].getData()
            assert sx.min() == pytest.approx(float(np.min(v._x(np.array([r.two_theta for r in v.ref])))))
            v._zoom(0)
            a, b = v.vb.viewRange()[0]
            assert a < float(v._x(v.refl[0].two_theta)) < b
    v.set_axes("Q")
    v.vb.setXRange(1.9, 2.1, padding=0)  # sichtbarer Bereich für die Peakanpassung, zurück in 2θ
    v.open_peakfit()
    lo, hi = v._peakfit._range()
    assert 26.9 < lo < 28.44 < hi < 29.9
    v.set_axes("d", "log")
    v.axes_by_user = True
    session(XrdView, v, path)


def test_thermal(tmp_path):
    assert thermal.mass_mg(50.0, 8.0) == 4.0
    assert thermal.heat_flow(10.0, 5.0, "W/g") == 2.0 and thermal.heat_flow(10.0, 5.0, "mW") == 10.0
    T = np.linspace(30, 300, 2000)
    q = -5 * peak(T, 150, 10)
    # DSC ohne Einheit: mit Einwaage mW, ohne W/g (mit „mW“ im Kopf siehe test_kopfzeile)
    path = save(tmp_path / "dsc.csv", "Temperature (°C),Time (s),DSC", T, (T - 30) * 6, q)  # 10 K/min
    v = ThermalView()
    v.open_path(path)
    assert v.y_axis.currentData() == "W/g" and locked(v.y_axis) == {"percent", "mg", "mW"}
    v.mass.setValue(5.0)
    assert locked(v.y_axis) == {"percent", "mg"}
    assert v.plot.getAxis("left").a == pytest.approx(0.2)
    assert "exo ↑" in v.plot.getAxis("left").labelText
    before = table(v)
    v.set_axes("K")
    assert v.plot.getAxis("bottom").b == pytest.approx(273.15)
    v.exo.setCurrentIndex(1)
    assert v.vb.yInverted() and "exo ↓" in v.plot.getAxis("left").labelText
    v.set_axes("time", "mW")
    assert table(v) == before
    xs, ys = v.curve.getData()
    assert xs[np.argmin(ys)] == pytest.approx(12.0, abs=0.1)  # 150 °C nach (150-30)/10 = 12 min
    lines = [i.value() for i in v._items if hasattr(i, "value")]
    assert lines[0] < 12.0 < lines[1]
    v._zoom(0)
    assert v.vb.viewRange()[0][0] < 12.0 < v.vb.viewRange()[0][1]
    v.set_axes("V", "percent")  # unbekannt bzw. gesperrt: ohne Wirkung
    assert (v.x_axis.currentData(), v.y_axis.currentData()) == ("time", "mW")
    session(ThermalView, v, path)
    tga = save(tmp_path / "tga.csv", "Temperature (°C),Mass (%)", T, 100 - 20 / (1 + np.exp(-(T - 200) / 5)))
    v.open_path(tga)
    assert v.x_axis.currentData() == "C" and v.y_axis.currentData() == "percent" and not v.vb.yInverted()
    v.set_axes(y="mg")
    assert v.plot.getAxis("left").a == pytest.approx(0.05)


def test_cv(tmp_path):
    assert cv.current_scale("µA", 1.0) == pytest.approx(1e6)
    assert cv.current_scale("mA cm⁻²", 1e-6, 0.5) == pytest.approx(2e-3)  # 1 µA auf 0,5 cm² = 0,002 mA/cm²
    assert cv.auto_unit(2e-5) == "µA" and cv.auto_unit(3e-3) == "mA" and cv.auto_unit(4e-10) == "nA"
    t = np.linspace(-0.2, 0.8, 201)
    e = np.r_[t, t[::-1]]
    i = np.r_[peak(t, 0.35, 0.1), -peak(t[::-1], 0.29, 0.1)] * 10
    path = save(tmp_path / "cv.csv", "Potential/V,Current/µA", e, i)
    assert cv.current_factor(path) == pytest.approx(1e-6)
    v = CvView()
    v.open_path(path)
    before = table(v), v.line_edit.text()
    left, bottom = v.plot.getAxis("left"), v.plot.getAxis("bottom")
    assert left.labelText == "I / µA" and left.a == pytest.approx(1.0) and locked(v.y_axis) == {"mA/cm2"}
    v.set_axes("mV", "mA")
    assert bottom.a == 1000 and left.a == pytest.approx(1e-3) and (table(v), v.line_edit.text()) == before
    v.convention.setCurrentIndex(1)
    assert v.vb.xInverted() and v.vb.yInverted() and left.a == pytest.approx(-1e-3)
    v.ref.setValue(0.1)
    assert bottom.b == pytest.approx(-100) and bottom.labelText == "E / mV vs. Fc/Fc⁺"
    v.area.setValue(0.5)
    v.set_axes(y="mA/cm2")
    assert left.a == pytest.approx(-2e-3)
    session(CvView, v, path)
    plain = save(tmp_path / "p.csv", "E,I", e, i)
    v.open_path(plain)
    assert locked(v.y_axis) == {"A", "mA", "uA", "nA", "mA/cm2"} and v.y_axis.currentData() == "auto"


def test_epr(tmp_path):
    """g = hν/(μB·B): h/μB = 71,4477 mT/GHz, also g(9,4 GHz; 335,39 mT) = 71,4477·9,4/335,39 = 2,0025."""
    assert epr.x_values(335.39, "g", 9.4) == pytest.approx(2.0025, abs=1e-4)
    for unit in ("mT", "G", "g"):
        assert epr.field_from(float(epr.x_values(335.0, unit, 9.4)), unit, 9.4) == pytest.approx(335.0)
    b = np.linspace(320, 350, 1500)
    path = save(tmp_path / "epr.csv", "Field (mT),Signal", b, -(b - 335) * np.exp(-((b - 335) / 1.0) ** 2))
    v = EprView()
    v.open_path(path)
    before = table(v), v.line_edit.text()
    for x in ("mT", "G", "g"):
        v.set_axes(x, "norm")
        assert (table(v), v.line_edit.text()) == before
        assert v._items[0].pos().x() == pytest.approx(float(v._x(v.ls[0].b)))
        xs, _ = v.curve.getData()
        first = {"mT": 320.0, "G": 3200.0, "g": 71.4477 * 9.4 / 320}[x]
        assert xs[0] == pytest.approx(first, rel=1e-5)
        a, c = v.vb.viewRange()[0]
        assert a < float(v._x(335.0)) < c and v.vb.xInverted() == (x == "g")
    session(EprView, v, path)


def test_decay(tmp_path):
    assert decay.time_scale("ns", "µs", 100) == (pytest.approx(1e-3), "µs")
    assert decay.time_scale("ns", "automatisch", 5e4)[1] == "µs"
    t = np.linspace(0, 100, 1000)
    path = save(tmp_path / "d.csv", "Time,Counts", t, 5 + 5000 * np.exp(-t / 12))
    v = DecayView()
    v.open_path(path)
    before = table(v), v.line_edit.text(), v.region.getRegion()
    v.set_axes("us", "norm")
    assert v.plot.getAxis("bottom").a == pytest.approx(1e-3)
    assert v.plot.getAxis("left").b == pytest.approx(-np.log10(v.y.max()))
    v.set_axes(y="lin")
    assert not v.plot.getAxis("left").logMode
    assert (table(v), v.line_edit.text(), v.region.getRegion()) == before
    session(DecayView, v, path)


def test_chrom(tmp_path):
    t = np.linspace(0, 10, 3000)
    path = save(tmp_path / "c.csv", "Time (min),Signal (mAU)", t, 250 * peak(t, 4.0, 0.2))
    assert chrom.signal_unit(path) == "mAU"
    v = ChromView()
    v.open_path(path)
    before = table(v), v.line_edit.text()
    assert v.plot.getAxis("left").labelText == "Signal / mAU"
    v.set_axes("s", "norm")
    assert v.plot.getAxis("bottom").a == 60 and v.plot.getAxis("left").a == pytest.approx(0.4, rel=1e-3)
    assert (table(v), v.line_edit.text()) == before
    v._zoom(0)
    assert v.vb.viewRange()[0][0] < 4.0 < v.vb.viewRange()[0][1]  # Plotkoordinate bleibt min
    session(ChromView, v, path)


def test_ms(tmp_path):
    x = np.linspace(100, 300, 4001)
    path = save(tmp_path / "m.csv", "mz,intensity", x, 8000 * peak(x, 200, 0.3))
    v = MsView()
    v.open_path(path)
    assert v.plot.getAxis("left").a == pytest.approx(100 / 8000)
    assert v.chrom.getAxis("bottom").a == pytest.approx(1 / 60)
    v.set_axes("s", "abs")
    assert v.plot.getAxis("left").a == 1 and v.chrom.getAxis("bottom").a == 1
    session(MsView, v, path)


def test_achse_ohne_alten_vorsatzfaktor():
    """Ein vorher gesetzter SI-Vorsatzfaktor (kleine Werte) darf die umgerechneten Zahlen nicht vervielfachen."""
    from peakwerk.plot import ClippedAxis

    ax = ClippedAxis("left")
    ax.setLabel("I")
    ax.setRange(0, 1e-5)
    ax.affine(1e6)
    assert ax.autoSIPrefixScale == 1.0


def test_achse_rundet_in_der_angezeigten_einheit():
    from peakwerk.plot import ClippedAxis

    ax = ClippedAxis("bottom")
    ax.affine(1.0, 273.15)
    spacing, values = ax.tickValues(0.0, 100.0, 500)[0]
    assert all(round(v + 273.15, 6) % spacing == pytest.approx(0, abs=1e-6) for v in values)
    assert ax.tickStrings(values[:1], 1.0, spacing)[0] == f"{values[0] + 273.15:.0f}"


def test_log_achse_ohne_ueberlappung(monkeypatch):
    from peakwerk.plot import ClippedAxis

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    ax = ClippedAxis("bottom")
    ax.setLogMode(True)
    ax.setRange(0.0, 3.0)
    values = [math.log10(m * 10 ** e) for e in range(3) for m in range(1, 10)]
    monkeypatch.setattr(ax, "width", lambda: 780)  # 260 px je Dekade
    assert [s for s in ax.logTickStrings(values, 1.0, None) if s] == ["1", "2", "5", "10", "20", "50", "100", "200", "500"]
    monkeypatch.setattr(ax, "width", lambda: 200)
    assert [s for s in ax.logTickStrings(values, 1.0, None) if s] == ["1", "10", "100"]
    monkeypatch.setattr(ax, "width", lambda: 3000)
    assert all(ax.logTickStrings(values, 1.0, None))
