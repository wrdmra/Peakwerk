"""Auswertedialoge: DOSY, Kalibriergerade, Arrhenius/Eyring."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
import numpy as np
from PySide6 import QtWidgets

from peakwerk import kinetics, tabledialog
from peakwerk.nmr import dosy


def _app():
    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


def test_dosy():
    _app()
    d = tabledialog.dosy_dialog()
    g = np.linspace(5, 95, 10)
    b = dosy.b_value(g / 100 * 0.5, 2e-3, 0.1)
    d.set_rows(list(zip(g, 1000 * np.exp(-1e-9 * b))))
    d.calculate()
    assert "10.000 ± 0.000" in d.result.text() and "Radius" in d.result.text()


def test_kalibrierung_mit_probe():
    _app()
    d = tabledialog.calibration_dialog()
    d.set_rows([(0, 0.01), (1, 0.06), (2, 0.11), (4, 0.21)])
    d.params["unknown"].setValue(0.085)
    d.calculate()
    t = d.result.text()
    assert "0.05" in t and "R² = 1.00000" in t and "c = 1.5" in t


def test_arrhenius_celsius_und_einfuegen():
    _app()
    d = tabledialog.arrhenius_dialog()
    t = np.array([280.0, 290.0, 300.0, 310.0])
    k = 1e10 * np.exp(-50e3 / (kinetics.R * t))
    QtWidgets.QApplication.clipboard().setText("T\tk\n" + "\n".join(f"{x - 273.15:.2f}\t{y:.6e}".replace(".", ",") for x, y in zip(t, k)))
    d.paste()
    assert len(d.values()) == 4
    d.calculate()
    assert "Eₐ = 50.0" in d.result.text() or "Eₐ = 49.9" in d.result.text()


def test_fehler_wird_angezeigt():
    _app()
    d = tabledialog.arrhenius_dialog()
    d.set_rows([(20, 1.0)])
    d.calculate()
    assert "Mindestens" in d.result.text() or "Weniger" in d.result.text()
