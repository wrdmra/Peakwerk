import os
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from pathlib import Path
import re
import shutil
import numpy as np
import pytest
from PySide6 import QtWidgets
from peakwerk.nmr import dosy
from peakwerk import series
from peakwerk.uv import calibration

DATA = Path(__file__).parent / "data"

def synthetic_dosy(tmp_path):
    src = DATA / "ibuprofen_1h"
    p = tmp_path / "synthetic_dosy"
    (p / "pdata" / "1").mkdir(parents=True)
    shutil.copy(src / "pdata" / "1" / "procs", p / "pdata" / "1" / "procs")
    acq = (src / "acqus").read_text(errors="replace")
    gradients = np.linspace(.05, .5, 6)
    (p / "acqu2s").write_text(acq.replace("##$TD= 65536", f"##$TD= {len(gradients)}"))
    def replace(name, index, value, text):
        pattern = rf"(##\${name}= \(0\.\.31\)\n)([^#]+)"
        def fields(m):
            values = m[2].split()
            values[index] = str(value)
            return m[1] + " ".join(values) + "\n"
        return re.sub(pattern, fields, text)
    acq = replace("D", 20, .1, acq)
    acq = replace("P", 30, 2000, acq)
    acq = acq.replace("##END=", "##$GRADUNIT= <G/cm>\n##END=")
    (p / "acqus").write_text(acq)
    (p / "difflist").write_text("\n".join(f"{g*100:g}" for g in gradients))
    fid = np.fromfile(src / "fid", dtype=">i4").astype(float)
    expected = 1e-9
    signals = np.exp(-expected * dosy.b_value(gradients, .002, .1))
    np.concatenate([np.rint(fid * s) for s in signals]).astype(">i4").tofile(p / "ser")
    return p

def test_dosy_synthetisch(tmp_path):
    p = synthetic_dosy(tmp_path)
    assert dosy.is_dosy(p)
    s = dosy.load(p)
    peak = float(s.ppm[np.argmax(abs(s.y))]) if hasattr(s, "y") else float(s.ppm[np.argmax(abs(s.phased(s.series[0])))])
    rows, delta, big = dosy.spectrum_rows(s, peak)
    assert (delta, big) == pytest.approx((.002, .1))
    assert dosy.fit_diffusion(rows[:, 0], rows[:, 1], delta, big).d == pytest.approx(1e-9, rel=.02)
    with pytest.raises(ValueError):
        dosy.parameters(tmp_path)

def test_dosy_topspin_difflist_ohne_einheit_und_bipolar(tmp_path):
    """TopSpin: difflist ohne Einheit in G/cm; bei ledbpgp2s ist P30 = δ/2."""
    p = synthetic_dosy(tmp_path)
    acq = (p / "acqus").read_text(errors="replace").replace("##$GRADUNIT= <G/cm>\n", "")
    acq = re.sub(r"##\$PULPROG= <[^>]*>", "##$PULPROG= <ledbpgp2s>", acq)
    (p / "acqus").write_text(acq)
    g, delta, big = dosy.parameters(p)
    assert g == pytest.approx(np.linspace(.05, .5, 6))
    assert (delta, big) == pytest.approx((.004, .1))
    assert dosy.fit_diffusion([np.nan, *g], [1.0, *np.exp(-1e-9 * dosy.b_value(g, delta, big))], delta, big).d == pytest.approx(1e-9)


def test_uv_points():
    from peakwerk.uv.view import UvView
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    view = UvView()
    with pytest.raises(ValueError):
        view.add_calibration_point(1, 350, "µmol/L")
    for c in (1, 2, 3):
        view.x, view.y = np.array([300., 400.]), np.array([c*.2, c*.4])
        view.add_calibration_point(c, 350., "µmol/L")
    other = UvView()
    other.restore(view.state(), None)
    a = np.array(other.calibration_points)
    assert calibration.calibrate(a[:,0], a[:,1]).slope == pytest.approx(.3)
    assert other.calibration_nm == 350

def test_arrhenius_rows():
    from peakwerk import kinetics
    data = series.new()
    data["samples"] = [{"name":str(t), "files":{}, "temperature":t, "k":float(np.exp(20-50000/kinetics.R/t))} for t in (298, 310, 325)]
    rows = np.array(series.arrhenius_rows(data))
    assert kinetics.arrhenius(rows[:,0], rows[:,1]).ea_kj == pytest.approx(50)
    data["samples"][0]["temperature"] = None
    with pytest.raises(ValueError):
        series.arrhenius_rows(data)

def test_dialogs_and_session(tmp_path):
    from peakwerk.app import MainWindow
    from peakwerk import session, kinetics
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w._tool("dosy_dialog")
    dialog = w._tool_dialog
    dialog.import_measurements()
    assert "Kein DOSY" in dialog.result.text()
    p = synthetic_dosy(tmp_path)
    w.views[0].open_path(p)
    ds = w.views[0].ds
    assert ds is not None
    peak = float(ds.spec.ppm[np.argmax(abs(ds.spec.phased(ds.spec.series[0])))])
    ds.integrals = [[peak-.02, peak+.02, 1]]
    dialog.import_measurements()
    assert len(dialog.values()) == 6 and not dialog.params["percent"].isChecked()
    dialog.calculate()
    assert "D =" in dialog.result.text()
    uv = w.views[3]
    for c in (1, 2, 3):
        uv.x, uv.y = np.array([300., 400.]), np.array([c*.2, c*.4])
        uv.add_calibration_point(c, 350., "µmol/L")
    w._tool("calibration_dialog")
    assert len(w._tool_dialog.values()) == 3
    assert w._tool_dialog.state()["headers"] == ["c (µmol/L)", "A (350.0 nm)"]
    w._tool_dialog.calculate()
    assert "R²" in w._tool_dialog.result.text()
    w.series["samples"] = [{"name":str(t), "files":{}, "temperature":t, "k":float(np.exp(20-50000/kinetics.R/t))} for t in (298,310,325)]
    w._tool("arrhenius_dialog")
    w._tool_dialog.import_measurements()
    assert w._tool_dialog.params["kelvin"].isChecked() and len(w._tool_dialog.values()) == 3
    w._tool_dialog.calculate()
    assert "50.00" in w._tool_dialog.result.text()
    file = tmp_path / "measure.aprog"
    session.save(w,file)
    other = MainWindow()
    assert session.load(other,file) == []
    assert other.views[3].calibration_points == uv.calibration_points
    assert other.series["samples"] == w.series["samples"]
    assert dosy.is_dosy(other.views[0].ds.spec.path)
    w._saved = w._state()
    w.close()
    other._saved = other._state()
    other.close()
