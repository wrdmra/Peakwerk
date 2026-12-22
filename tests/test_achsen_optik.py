"""Achsen- und Darstellungswahl (DLS, UV/Vis, PL, CD, IR, Raman, Vergleich): Umrechnungen an Zahlenwerten,
Darstellung in jeder Achse, Auswertewerte unverändert, Sitzung alt und neu."""

import os
from types import SimpleNamespace
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pytest
from PySide6 import QtWidgets

from peakwerk.cd import core as cdc
from peakwerk.dls import core as dlsc
from peakwerk.ir import core as irc
from peakwerk.raman import core as ramanc
from peakwerk.uv import core as uvc

DATA = Path(__file__).parent / "data"


@pytest.fixture(scope="module", autouse=True)
def app():
    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


def _csv(path, x, y, head="x,y"):
    path.write_text(head + "\n" + "\n".join(f"{a:.8g},{b:.8g}" for a, b in zip(x, y)) + "\n", encoding="utf-8")
    return path


def _spectrum(tmp_path, name="s.csv", peak=500.0, height=1.0):
    x = np.arange(300.0, 801.0, 1.0)
    return _csv(tmp_path / name, x, height * np.exp(-((x - peak) / 30) ** 2) + 1e-4, "Wavelength (nm),Abs")


def test_umrechnungen():
    assert uvc.x_from_nm(500, "eV") == pytest.approx(2.47968, abs=1e-5)
    assert uvc.x_from_nm(500, "cm-1") == pytest.approx(20000)
    for unit in ("nm", "eV", "cm-1"):
        assert uvc.x_from_nm(uvc.x_from_nm(437.0, unit), unit) == pytest.approx(437.0)
    assert uvc.y_from_a(1.0, "T") == pytest.approx(10.0)
    assert -np.log10(uvc.y_from_a(0.37, "T") / 100) == pytest.approx(0.37)
    assert uvc.y_from_a(0.5, "eps", 5e-5, 1.0) == pytest.approx(10000)
    assert uvc.y_from_a(0.5, "norm", top=2.0) == pytest.approx(0.25)
    assert irc.x_from_cm(2000, "um") == pytest.approx(5.0)
    assert irc.x_from_cm(irc.x_from_cm(1710, "um"), "um") == pytest.approx(1710)
    assert ramanc.scattered_nm(1000, 532) == pytest.approx(561.8927, abs=1e-3)
    assert 1e7 / 532 - 1e7 / ramanc.scattered_nm(1000, 532) == pytest.approx(1000)
    mdeg = np.array([32.98])
    assert cdc.shown(mdeg, "mdeg", "delta_eps", 1e-4, 1.0) == pytest.approx(10.0)
    assert cdc.shown(mdeg, "mdeg", "theta", 1e-4, 1.0) == pytest.approx(32982.0)
    assert cdc.shown(np.array([10.0]), "Δε", "mdeg", 1e-4, 1.0) == pytest.approx(32.98)
    assert cdc.shown(mdeg, "mdeg", "delta_eps", 0.0, 1.0) is None
    assert cdc.shown(np.array([1e-3]), "ΔA", "mdeg", 0.0, 1.0) == pytest.approx(32.98)


@pytest.mark.parametrize("unit", ["eV", "cm-1"])
def test_jacobi_erhaelt_die_flaeche(unit):
    nm = np.linspace(400, 700, 3001)
    i = np.exp(-((nm - 520) / 25) ** 2)
    x, y = uvc.x_from_nm(nm, unit)[::-1], (i * uvc.jacobian(nm, unit))[::-1]
    assert np.trapezoid(y, x) == pytest.approx(np.trapezoid(i, nm), rel=1e-5)


def test_dls_klassen_und_summenkurve():
    d = 10 ** np.linspace(1, 3, 21)
    p = np.exp(-((np.log10(d) - 2.05) / 0.2) ** 2)
    lo, hi = dlsc.bins(d)
    assert np.allclose(hi - lo, 0.1) and np.allclose((lo + hi) / 2, np.log10(d)) and np.allclose(lo[1:], hi[:-1])
    lo_r, _ = dlsc.bins(d[::-1])
    assert np.allclose(lo_r, lo[::-1])  # Reihenfolge der Eingabe bleibt
    cx, cy = dlsc.cumulative(d, p)
    assert cy[0] == 0 and cy[-1] == pytest.approx(100)
    assert 10 ** np.interp(50, cy, cx) == pytest.approx(dlsc.stats(d, p).d50, rel=1e-6)


def test_uv_achsen(tmp_path):
    from peakwerk.uv.view import UvView

    v = UvView()
    v.open_path(_spectrum(tmp_path))
    line, rows = v.exp_line(), v.table.item(0, 0).text()
    v.set_axes(y="eps")  # ohne Konzentration gesperrt
    assert v.y_axis.currentData() == "A"
    v.set_axes(x="quatsch", y="int")
    assert (v.x_axis.currentData(), v.y_axis.currentData()) == ("nm", "A")
    for x in ("nm", "eV", "cm-1"):
        for y in ("A", "T", "norm"):
            v.set_axes(x, y)
            gx, gy = v.curve.getData()
            assert np.allclose(gx, uvc.x_from_nm(v.x, x)) and np.allclose(gy, uvc.y_from_a(v.y, y, top=v.y.max()))
            mark = v._marks[0].pos()
            assert mark.x() == pytest.approx(float(uvc.x_from_nm(500, x)))
            assert mark.y() == pytest.approx(float(uvc.y_from_a(v.bands[0].a, y, top=v.y.max())))
            (a, b), (lo, hi) = v.vb.viewRange()
            assert a < gx.min() * 1.001 and b > gx.max() * 0.999 and hi >= gy.max()
            v._zoom(0)
            (a, b), _ = v.vb.viewRange()
            assert a == pytest.approx(min(uvc.x_from_nm([460, 540], x))) and a < float(mark.x()) < b
            assert v.exp_line() == line and v.table.item(0, 0).text() == rows
    v.conc_m.setValue(50)
    v.set_axes("nm", "eps")
    assert v.curve.getData()[1].max() == pytest.approx(v.y.max() / 50e-6)
    v.set_axes("eV", "T")
    state = v.state()
    w = UvView()
    w.restore(state, v.path)
    assert (w.x_axis.currentData(), w.y_axis.currentData()) == ("eV", "T") and w.exp_line() == v.exp_line()
    for key in ("x_axis", "y_axis", "axes_by_user"):
        del state[key]
    w.restore(state, v.path)
    assert (w.x_axis.currentData(), w.y_axis.currentData(), w.axes_by_user) == ("nm", "A", False)
    assert np.allclose(w.curve.getData()[1], w.y)


def test_uv_peakanpassung_liegt_in_den_achsen(tmp_path):
    from peakwerk.peakfit_view import open_peakfit

    from peakwerk.uv.view import UvView

    v = UvView()
    v.open_path(_spectrum(tmp_path))
    v.set_axes("eV", "T")
    dlg = open_peakfit(v, v.x, v.y, [{"x0": 500.0, "height": 1.0, "width": 50.0}])
    v.vb.setXRange(2.0, 3.1, padding=0)  # 400–620 nm
    lo, hi = dlg._range()
    assert lo == pytest.approx(400, abs=1) and hi == pytest.approx(619, abs=1)
    dlg.fit()
    x, y = dlg.items[-1].getData()
    assert 2.0 <= x.min() and x.max() <= 3.11 and y.min() == pytest.approx(10, abs=0.5)
    v.set_axes("nm")
    assert not dlg.items  # alte Kurven in eV entfernt
    dlg.close()


def test_pl_achsen(tmp_path):
    from peakwerk.pl.view import PlView

    v = PlView()
    v.open_path(_spectrum(tmp_path, height=1000.0))
    assert v.y_axis.currentData() == "int" and np.allclose(v.curve.getData()[1], v.y)
    line = v.exp_line()
    v.set_axes("eV", "int")
    x, y = v.curve.getData()
    assert np.allclose(x, uvc.HC_EV_NM / v.x) and np.allclose(y, v.y * v.x ** 2 / uvc.HC_EV_NM)
    assert v._marks[0].pos().x() == pytest.approx(uvc.HC_EV_NM / 500) and v.exp_line() == line
    v.set_axes("cm-1", "norm")
    assert v.curve.getData()[1].max() == pytest.approx(1) and v.exp_line() == line
    v.set_axes("nm", "int")
    v.absorption = lambda: (v.x, v.y / 1000)  # Überlagerung erzwingt „normiert“
    v.analyse()
    assert v.curve.getData()[1].max() == pytest.approx(1) and v.axis_note.text()
    v.set_axes(y="int")
    assert v.curve.getData()[1].max() == pytest.approx(1)
    v.set_axes("eV")
    w = PlView()
    w.restore(v.state(), v.path)
    assert w.x_axis.currentData() == "eV"
    w.restore({k: s for k, s in v.state().items() if k not in ("x_axis", "y_axis")}, v.path)
    assert (w.x_axis.currentData(), w.y_axis.currentData()) == ("nm", "int") and w.exp_line() == line


def test_cd_achsen(tmp_path):
    from peakwerk.cd.view import CdView

    x = np.arange(200.0, 401.0)
    v = CdView()
    v.open_path(_csv(tmp_path / "cd.csv", x, 20 * np.exp(-((x - 260) / 12) ** 2)))
    assert np.allclose(v.curve.getData()[1], v.y)  # Vorgabe mdeg
    v.set_axes(y="theta")  # ohne Konzentration gesperrt
    assert v.y_axis.currentData() == "mdeg"
    v.conc.setValue(100)
    line = v.exp_line()
    v.set_axes(y="delta_eps")
    assert np.allclose(v.curve.getData()[1], v.y / 32980 / 1e-4)
    v.set_axes(y="theta")
    assert v.curve.getData()[1].max() == pytest.approx(20 / 32980 / 1e-4 * 3298.2)
    assert v._marks[0].pos().y() == pytest.approx(v.curve.getData()[1].max()) and v.exp_line() == line
    w = CdView()
    w.restore(v.state(), v.path)
    assert w.y_axis.currentData() == "theta"


def test_raman_achsen(tmp_path):
    from peakwerk.raman.view import RamanView

    x = np.arange(200.0, 2001.0, 2.0)
    v = RamanView()
    v.use_base.setChecked(False)
    v.open_path(_csv(tmp_path / "r.csv", x, 500 * np.exp(-((x - 1000) / 8) ** 2) + 1))
    line = v.exp_line()
    v.set_axes("nm", "norm")
    gx, gy = v.curve.getData()
    assert np.allclose(gx, ramanc.scattered_nm(v.x, 532)) and gy.max() == pytest.approx(1) and v.exp_line() == line
    assert v._marks[0].pos().x() == pytest.approx(561.8927, abs=1e-2)
    v._zoom(0)
    a, b = v.vb.viewRange()[0]
    assert a < 561.9 < b and b - a < 10
    state = v.state()
    v.laser.setCurrentText("")  # ohne Laserwellenlänge: zurück zur Verschiebung
    assert np.allclose(v.curve.getData()[0], v.x)
    w = RamanView()
    w.restore(state, v.path)
    assert w.x_axis.currentData() == "nm" and w.curve.getData()[0][0] == pytest.approx(ramanc.scattered_nm(200, 532))


def test_ir_achsen():
    from peakwerk.ir.view import IrView

    v = IrView()
    v.open_path(DATA / "ir" / "aceton.jdx")
    v.analyse()
    line, rows = v.exp_line(), v._rows()
    cm, a = v.measurement_absorbance()
    v.set_axes("um", "A")
    assert np.allclose(v.curve.getData()[0], 1e4 / cm) and not v.vb.xInverted()
    assert np.allclose(v.measurement_absorbance()[0], cm) and np.allclose(v.measurement_absorbance()[1], a)
    assert v.regions[3].getRegion() == pytest.approx((1e4 / 1820, 1e4 / 1650))
    lines = v._labels[-1].getData()[0]
    top = max(v.res["peaks"], key=lambda p: p["rel_int"])["cm-1"]
    assert np.isclose(lines, 1e4 / top).any()
    v._zoom_peak(0)
    lo, hi = v.vb.viewRange()[0]
    assert lo < 1e4 / float(v.peaks.item(0, 0).text()) < hi
    assert v.exp_line() == line and v._rows() == rows
    state = v.state()
    w = IrView()
    w.restore(state, v.path)
    assert (w.x_axis.currentData(), w.y_axis.currentData()) == ("um", "A")
    del state["x_axis"], state["y_axis"]
    state["trans"] = False  # alte Sitzung
    w = IrView()
    w.restore(state, v.path)
    assert (w.x_axis.currentData(), w.y_axis.currentData()) == ("cm-1", "A")


def test_dls_darstellung(tmp_path):
    from peakwerk.dls.view import DlsView

    d = 10 ** np.linspace(1, 3, 21)
    p = np.exp(-((np.log10(d) - 2.0) / 0.2) ** 2)
    v = DlsView()
    v.open_path(_csv(tmp_path / "dls.csv", d, p, "Size (d.nm),Intensity (Percent)"))
    line = v.exp_line()
    x0, x1, h = (np.asarray(v.bars.opts[k]) for k in ("x0", "x1", "height"))
    m = v.data.dist["intensity"] > 0
    assert np.allclose((x0 + x1) / 2, np.log10(v.data.d[m])) and np.allclose(x1 - x0, 0.09)
    assert np.allclose(h, v.data.dist["intensity"][m]) and v.bars.isVisible() == v.bars.isVisibleTo(None)
    assert v.curve.getData()[0] is None or not len(v.curve.getData()[0])
    v.mode.setCurrentIndex(v.mode.findData("curve"))
    v.cum.setChecked(True)
    assert np.allclose(v.curve.getData()[1], v.data.dist["intensity"]) and v.cum_curve.getData()[1][-1] == pytest.approx(100)
    assert v.exp_line() == line
    w = DlsView()
    w.restore(v.state(), v.path)
    assert w.mode.currentData() == "curve" and w.cum.isChecked()
    w.restore({k: s for k, s in v.state().items() if k not in ("view", "cum")}, v.path)
    assert w.mode.currentData() == "hist" and not w.cum.isChecked()


def test_vergleich_achsen(tmp_path):
    import pyqtgraph as pg

    from peakwerk.vergleich_view import CompareView

    dummy = SimpleNamespace(add_dialog=lambda: None)
    state = {"samples": [{"path": str(_spectrum(tmp_path, f"{n}.csv", peak)), "spectrum": "", "on": True,
                          "color": i, "name": n} for i, (n, peak) in enumerate((("a", 500), ("b", 520)))]}
    v = CompareView(dummy, "uv", state)
    table = v.table_data()
    v.set_axes("eV", "T")
    x, y = v.plot.listDataItems()[0].getData()
    assert x.max() == pytest.approx(uvc.HC_EV_NM / 300) and y.min() == pytest.approx(10, abs=0.1)
    assert not v.norm.isEnabled() and v.table_data() == table
    assert CompareView(dummy, "uv", state).x_axis.currentData() == "eV"

    d = 10 ** np.linspace(1, 3, 21)
    samples = []
    for i, mu in enumerate((1.8, 2.3)):
        p = _csv(tmp_path / f"d{i}.csv", d, np.exp(-((np.log10(d) - mu) / 0.2) ** 2),
                 "Size (d.nm),Intensity (Percent)")
        samples.append({"path": str(p), "spectrum": "", "on": True, "color": i, "name": f"p{i}"})
    v = CompareView(dummy, "dls", {"samples": samples, "basis": "intensity"})
    assert v.mode.currentData() == "curve" and len(v.plot.listDataItems()) == 2
    v.mode.setCurrentIndex(v.mode.findData("hist"))
    bars = [i for i in v.plot.getPlotItem().items if isinstance(i, pg.BarGraphItem)]
    assert len(bars) == 2 and len(v.legend.items) == 2
    assert len([i for i in v.plot.listDataItems() if isinstance(i, pg.PlotDataItem)]) == 2  # je eine Gauß-Kurve
    assert all(b.opts["brush"].alpha() < 255 for b in bars)
    v.offset.setValue(100)
    bars = [i for i in v.plot.getPlotItem().items if isinstance(i, pg.BarGraphItem)]
    assert bars[0].opts["y0"] == 0 and bars[1].opts["y0"] > 0
    assert v.state["view"] == "hist"


def _beispiel(tmp_path):
    """Anzahlverteilung mit 70 Klassen (0,4 nm bis 10 µm, wie beim Zetasizer), acht davon besetzt."""
    d = 0.4 * (10000 / 0.4) ** (np.arange(70) / 69)
    p, sd = np.zeros(70), np.zeros(70)
    ds = [5.615, 6.503, 7.531, 8.721, 10.1, 11.7, 13.54, 15.69]
    i = int(np.argmin(np.abs(d - ds[0])))
    d[i:i + 8] = ds
    p[i:i + 8] = [2.1, 12.2, 26.3, 29.0, 19.1, 8.3, 2.4, 0.4]
    sd[i:i + 8] = [3.7, 7.9, 3.0, 5.2, 5.8, 2.7, 0.7, 0.0]
    rows = ["Size\tMean\tStd Dev", "d.nm\tNumber %\t"] + [f"{a:.6g}\t{b}\t{c}" for a, b, c in zip(d, p, sd)]
    path = tmp_path / "n.txt"
    path.write_text("\n".join(rows), encoding="utf-8")
    return path, d, p


def test_dls_verteilungskurve(tmp_path):
    _, d, p = _beispiel(tmp_path)
    assert dlsc.stats(d, p).mean == pytest.approx(8.73, abs=0.005)
    g, why = dlsc.fit_distribution(d, p, "gauss")
    assert why == "" and (g.height, g.center, g.sigma, g.r2) == (
        pytest.approx(30.2, abs=0.05), pytest.approx(8.67, abs=0.005), pytest.approx(1.61, abs=0.005),
        pytest.approx(0.981, abs=0.0005))
    n, _ = dlsc.fit_distribution(d, p, "lognormal")
    assert (n.height, n.center, n.sigma, n.r2) == (
        pytest.approx(30.0, abs=0.05), pytest.approx(8.44, abs=0.005), pytest.approx(0.196, abs=0.0005),
        pytest.approx(0.997, abs=0.0005))
    two = p.copy()
    two[50:53] = [5, 12, 6]
    assert dlsc.fit_distribution(d, two)[0] is None and "Maxima" in dlsc.fit_distribution(d, two)[1]
    assert dlsc.fit_distribution(d, np.where(p > 25, p, 0))[0] is None
    assert dlsc.mean_text(8.7301) == "d = 8,73 nm"


def test_dls_reiter_vergleich_blatt_mit_kurve(tmp_path):
    import pyqtgraph as pg

    from peakwerk.dls.view import DlsView
    from peakwerk.vergleich_view import CompareView

    path, _, _ = _beispiel(tmp_path)
    v = DlsView()
    v.open_path(path)
    assert v.fitted.center == pytest.approx(8.67, abs=0.005) and len(v.fit_line.getData()[0]) > 100
    assert any(isinstance(i, pg.TextItem) and i.toPlainText() == "d = 8,73 nm" for i in v._marks)
    assert v.plot.getAxis("left").labelText == "Zahlenanteil / %"
    bottom, top = v.errors.opts["bottom"], v.errors.opts["top"]
    assert np.all(bottom <= v.errors.opts["y"]) and top.max() == pytest.approx(7.9 * 100 / 99.8) and bottom[0] == pytest.approx(2.1 * 100 / 99.8)
    v.err.setChecked(False)
    v.label.setChecked(False)
    v.fit.setCurrentIndex(v.fit.findData("lognormal"))
    assert v.fitted.center == pytest.approx(8.44, abs=0.005) and not len(v.errors.opts["x"])
    w = DlsView()
    w.restore(v.state(), v.path)
    assert (w.fit.currentData(), w.err.isChecked(), w.label.isChecked()) == ("lognormal", False, False)
    sample = {"path": str(path), "spectrum": "", "on": True, "color": 0, "name": "a"}
    c = CompareView(SimpleNamespace(add_dialog=lambda: None), "dls",
                    {"samples": [dict(sample)], "basis": "number", "view": "hist"})
    errors = lambda: [i for i in c.plot.getPlotItem().items if isinstance(i, pg.ErrorBarItem)]  # noqa: E731
    assert c.err.isChecked() and len(errors()) == 1
    c.samples.append({**sample, "name": "b", "color": 1})
    c.refresh()
    assert not c.err.isChecked() and not errors()


def test_achsenwechsel_zeigt_das_spektrum_ohne_alte_marken(tmp_path):
    from peakwerk.uv.view import UvView

    v = UvView()
    v.resize(1000, 700)
    v.show()
    v.open_path(_spectrum(tmp_path))
    for axis in ("eV", "cm-1", "nm", "eV"):
        v.set_axes(axis)
        x = v.curve.getData()[0]
        a, b = v.vb.viewRange()[0]
        assert b - a < 1.2 * (x.max() - x.min()), axis
