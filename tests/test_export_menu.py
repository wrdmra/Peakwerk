"""Menü „Exportieren als …“: Dateidialog, Zielordner-Schutz, Weitergabe an peakwerk.exporters (Stub in Schnittstellenform)."""
import sys
import types
from pathlib import Path

import numpy as np
import pytest
from PySide6 import QtWidgets

from peakwerk.app import MainWindow
from peakwerk.raman.view import RamanView

APP = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


def _stub(monkeypatch):
    calls = []
    m = types.ModuleType("peakwerk.exporters")
    m.write_jcamp_xy = lambda path, x, y, title, data_type, xunits, yunits, meta=None: (
        calls.append(("xy", Path(path), len(x), data_type, xunits)), Path(path).write_text("##TITLE=x\n"))
    m.write_jcamp_ms = lambda path, mz, intensity, title: calls.append(("ms", Path(path)))
    m.write_mzml = lambda path, mz, intensity, name: calls.append(("mzml", Path(path)))
    m.write_nmrml = lambda path, spec, **k: calls.append(("nmrml", Path(path)))
    monkeypatch.setitem(sys.modules, "peakwerk.exporters", m)
    import peakwerk
    monkeypatch.setattr(peakwerk, "exporters", m, raising=False)
    return calls


def _window_raman(tmp_path):
    src = tmp_path / "messdaten"
    src.mkdir()
    f = src / "probe.txt"
    x = np.linspace(200, 1800, 300)
    f.write_text("\n".join(f"{a:.2f}\t{np.exp(-((a - 1000) / 20) ** 2):.5f}" for a in x))
    w = MainWindow()
    w._show(RamanView).open_path(f)
    return w, src


@pytest.mark.slow
def test_raman_export_jcamp(tmp_path, monkeypatch):
    calls = _stub(monkeypatch)
    w, _ = _window_raman(tmp_path)
    out = tmp_path / "aus" / "r"
    out.parent.mkdir()
    monkeypatch.setattr(QtWidgets.QFileDialog, "getSaveFileName",
                        staticmethod(lambda *a, **k: (str(out), "JCAMP-DX (*.jdx *.dx)")))
    w.export_as()
    assert calls and calls[0][0] == "xy" and calls[0][1] == out.with_name("r.jdx")
    assert calls[0][2] == 300 and calls[0][3] == "RAMAN SPECTRUM"


@pytest.mark.slow
def test_kein_schreiben_in_messdatenordner(tmp_path, monkeypatch):
    calls = _stub(monkeypatch)
    w, src = _window_raman(tmp_path)
    warned = []
    monkeypatch.setattr(QtWidgets.QMessageBox, "warning", staticmethod(lambda *a, **k: warned.append(a[2])))
    monkeypatch.setattr(QtWidgets.QFileDialog, "getSaveFileName",
                        staticmethod(lambda *a, **k: (str(src / "r.jdx"), "")))
    w.export_as()
    assert not calls and warned and not (src / "r.jdx").exists()


@pytest.mark.slow
def test_abbruch_und_leere_ansicht(tmp_path, monkeypatch):
    calls = _stub(monkeypatch)
    w, _ = _window_raman(tmp_path)
    monkeypatch.setattr(QtWidgets.QFileDialog, "getSaveFileName", staticmethod(lambda *a, **k: ("", "")))
    w.export_as()
    assert not calls
    infos = []
    monkeypatch.setattr(QtWidgets.QMessageBox, "information", staticmethod(lambda *a, **k: infos.append(a[2])))
    w.tabs.setCurrentWidget(w._show(RamanView))
    w._show(RamanView).path = None
    w.export_as()
    assert infos and not calls


@pytest.mark.slow
def test_raman_export_mit_echtem_schreiber(tmp_path, monkeypatch):
    w, _ = _window_raman(tmp_path)
    out = tmp_path / "echt.jdx"
    monkeypatch.setattr(QtWidgets.QFileDialog, "getSaveFileName",
                        staticmethod(lambda *a, **k: (str(out), "JCAMP-DX (*.jdx *.dx)")))
    w.export_as()
    assert out.exists() and "##TITLE=" in out.read_text()
