"""Dialog „Peakanpassung“ mit Stub-Kern (Schnittstelle wie peakwerk.peakfit)."""

import sys
import types

import numpy as np
import pyqtgraph as pg
import pytest
from PySide6 import QtWidgets

from peakwerk.peakfit_view import PeakFitDialog


@pytest.fixture
def stub(monkeypatch):
    calls = []

    def fit_peaks(x, y, peaks, shape="voigt", baseline="linear", bounds=None):
        calls.append((len(x), [dict(p) for p in peaks], shape, baseline))
        comps = [np.exp(-((x - p["x0"]) / p["width"]) ** 2) * p["height"] for p in peaks]
        r = types.SimpleNamespace(
            params=[{"x0": p["x0"], "height": p["height"], "fwhm": p["width"], "eta": 0.5, "area": 3.0} for p in peaks],
            errors=[{"x0": 0.01, "height": 0.02, "fwhm": 0.03, "eta": 0.1, "area": 0.05} for _ in peaks],
            curve=sum(comps) + 0.5, components=comps, baseline_curve=np.full_like(x, 0.5),
            chi2=1.5, r2=0.999, ok=True, message="")
        return r

    mod = types.ModuleType("peakwerk.peakfit")
    mod.fit_peaks = fit_peaks
    monkeypatch.setitem(sys.modules, "peakwerk.peakfit", mod)
    return calls


def _data():
    x = np.linspace(0, 100, 400)
    y = np.exp(-((x - 30) / 4) ** 2) + 0.7 * np.exp(-((x - 60) / 5) ** 2)
    return x, y, [{"x0": 30, "height": 1.0, "width": 4.0}, {"x0": 60, "height": 0.7, "width": 5.0},
                  {"x0": 95, "height": 0.1, "width": 2.0}]


def test_anpassen_tabelle_kurven_zwischenablage(stub):
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    plot = pg.PlotWidget()
    x, y, peaks = _data()
    plot.getPlotItem().getViewBox().setRange(xRange=(0, 80), padding=0)  # dritter Peak liegt außerhalb
    d = PeakFitDialog(plot, x, y, peaks)
    assert d.table.rowCount() == 3 and d.table.item(0, 4).text() == "–"
    d.shape.setCurrentIndex(1)  # Gauß
    d.baseline.setCurrentIndex(2)  # keine
    n0 = len(plot.getPlotItem().items)
    d.fit()
    n, start, shape, base = stub[0]
    assert len(start) == 2 and shape == "gauss" and base == "none" and n < len(x)
    assert d.table.rowCount() == 2 and "±" in d.table.item(0, 1).text()
    assert len(d.items) == 3 and len(plot.getPlotItem().items) == n0 + 3  # 2 Einzelpeaks + Gesamtkurve
    d.copy_text()
    t = QtWidgets.QApplication.clipboard().text()
    assert t.splitlines()[0].startswith("Linienform Gauß") and "R² = 0.99900" in t and t.count("\t") >= 8
    d.reject()
    assert not d.items and len(plot.getPlotItem().items) == n0


def test_uebernehmen_behaelt_kurven_und_fehler(stub, monkeypatch):
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    plot = pg.PlotWidget()
    x, y, peaks = _data()
    plot.getPlotItem().getViewBox().setRange(xRange=(0, 100), padding=0)
    d = PeakFitDialog(plot, x, y, peaks[:2], to_plot=lambda a: 100 - a)
    d.fit()
    d.accept()
    comp = np.exp(-((x[0] - 30) / 4) ** 2) + 0.7 * np.exp(-((x[0] - 60) / 5) ** 2)
    assert len(d.items) == 3 and d.items[-1].yData[0] == pytest.approx(100 - (comp + 0.5), abs=1e-9)
    d._clear_items()
    # Fehler des Kerns werden gemeldet statt die Oberfläche zu beenden
    sys.modules["peakwerk.peakfit"].fit_peaks = lambda *a, **k: (_ for _ in ()).throw(ValueError("kaputt"))
    d.fit()
    assert "kaputt" in d.info.text() and not d.items


def test_ansichten_haengen_ein(stub):
    from peakwerk.raman.view import RamanView
    from peakwerk.uv.view import UvView
    from peakwerk.xrd.view import XrdView

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    x = np.linspace(200, 1800, 1600)
    g = lambda c, w, h: h * np.exp(-((x - c) / w) ** 2)  # noqa: E731
    y = g(500, 8, 1) + g(1000, 10, 0.6) + 0.05

    r = RamanView()
    r.x, r.y = x, y
    r.use_base.setChecked(False)
    r.analyse()
    r.open_peakfit()
    assert r._peakfit.table.rowCount() == len(r.bs) >= 2
    r._peakfit.close()

    u = UvView()
    u.x, u.y = x, y
    u.lo.setValue(250)
    u.analyse()
    u.open_peakfit()
    assert u._peakfit.table.rowCount() == len(u.bands) >= 2

    xv = XrdView()
    xv.tt, xv.y = x / 20, y * 100
    xv.analyse()
    xv.open_peakfit()
    assert xv._peakfit.table.rowCount() == len(xv.refl) >= 2
    for v in (r, u, xv):
        assert any(b.text() == "Peakanpassung …" for b in v.findChildren(QtWidgets.QPushButton))
