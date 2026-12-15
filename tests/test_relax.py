import shutil
from pathlib import Path

import numpy as np
import pytest

from peakwerk.nmr import core, relax

DATA = Path(__file__).parent / "data"
T1_HIGH, T1_LOW = 0.8, 2.5  # Signale über bzw. unter der Trägerfrequenz (≈ 4.9 ppm)
VDLIST = ["10m", "50m", "0.1", "300m", "0.6s", "1", "2.5", "8"]
VCLIST = [2, 8, 20, 50, 100, 200, 400]  # Echos; D20 = 1 ms → t = 4 … 800 ms
T2_HIGH, T2_LOW = 0.15, 0.5


def make_t1_series(dest: Path, t2: bool = False) -> Path:
    """Bruker-Pseudo-2D (ser, acqu2s, vdlist) aus der echten Ibuprofen-FID: Inversion Recovery mit zwei T1;
    mit t2=True stattdessen CPMG (vclist, D20) mit zwei T2."""
    src = DATA / "ibuprofen_1h"
    exp = dest / "5"
    (exp / "pdata" / "1").mkdir(parents=True)
    shutil.copy(src / "pdata" / "1" / "procs", exp / "pdata" / "1" / "procs")
    for f in ("acqu", "acqus"):
        shutil.copy(src / f, exp / f)
    acqus = (src / "acqus").read_text(errors="replace")
    n = len(VCLIST if t2 else VDLIST)
    (exp / "acqu2s").write_text(acqus.replace("##$TD= 65536", f"##$TD= {n}"))
    if t2:  # CPMG: Schleifenliste, Echozeit 2·D20 mit D20 = 1 ms
        head, rest = acqus.split("##$D= (0..31)\n")
        d, tail = rest.split("\n", 1)
        d = d.split()
        d[20] = "0.001"
        (exp / "acqus").write_text(f"{head}##$D= (0..31)\n{' '.join(d)}\n{tail}")
        (exp / "vclist").write_text("\n".join(map(str, VCLIST)) + "\n")
    else:
        (exp / "vdlist").write_text("\n".join(VDLIST) + "\n")
    raw = np.fromfile(src / "fid", dtype=">i4").astype(float)  # BYTORDA = 1, DTYPA = 0
    c = raw[::2] + 1j * raw[1::2]
    f = np.fft.fft(c)
    high = np.fft.ifft(np.where(np.fft.fftfreq(len(c)) > 0, f, 0))
    low = c - high
    rows = []
    for v in relax.read_times(exp):
        if t2:
            row = 0.25 * (high * np.exp(-v / T2_HIGH) + low * np.exp(-v / T2_LOW))
        else:
            row = 0.25 * (high * (1 - 2 * np.exp(-v / T1_HIGH)) + low * (1 - 2 * np.exp(-v / T1_LOW)))
        inter = np.empty(2 * len(row))
        inter[::2], inter[1::2] = row.real, row.imag
        rows.append(np.rint(inter))
    np.concatenate(rows).astype(">i4").tofile(exp / "ser")  # erst hier: concatenate macht die Bytefolge nativ
    return exp


def test_vdlist_units(tmp_path):
    exp = make_t1_series(tmp_path)
    assert np.allclose(relax.read_vdlist(exp), [0.01, 0.05, 0.1, 0.3, 0.6, 1, 2.5, 8])


def test_fit_t1_exact():
    t = np.array([0.01, 0.1, 0.3, 1, 2, 5, 10])
    y = 3.0 * (1 - 2 * 0.95 * np.exp(-t / 1.7))
    assert np.allclose(relax.fit_t1(t, y), (1.7, 3.0, 0.95), rtol=1e-4)


def test_t1_series(tmp_path):
    exp = make_t1_series(tmp_path)
    assert relax.is_relaxation(exp) and not relax.is_relaxation(DATA / "ibuprofen_cosy")
    s = relax.load(exp)
    assert s.series.shape[0] == len(VDLIST) and s.delays.max() == 8
    core.reference_to_solvent(s)
    arom, ch3 = relax.t1_regions(s, [(7.05, 7.25), (0.85, 0.95)])
    assert arom.ints[0] < 0 < arom.ints[-1]  # invertiert, dann erholt
    # Aromaten (7.1 ppm) liegen über, CH3 (0.9 ppm) unter der Trägerfrequenz
    assert arom.t1 == pytest.approx(T1_HIGH, rel=0.05) and ch3.t1 == pytest.approx(T1_LOW, rel=0.05)


def test_t1_in_app(tmp_path):
    import os
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtWidgets
    from peakwerk.app import MainWindow
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    make_t1_series(tmp_path)
    w = MainWindow()
    w.open_path(tmp_path)
    v = w.views[0]
    assert len(v.sets) == 1 and v.ds.spec.series is not None  # als 1D, nicht als 2D geöffnet
    v._auto_integrals()
    v._t1()
    t = v._t1_dialog.findChild(QtWidgets.QTableWidget)
    assert t.rowCount() == len(v.ds.integrals)
    v._t1_dialog.close()
    w.session_path = tmp_path / "t1.aprog"
    assert w.save()
    w2 = MainWindow()
    w2.load(w.session_path)
    assert w2.views[0].sets[0].spec.series is not None
    app.processEvents()


def test_t2_series(tmp_path):
    exp = make_t1_series(tmp_path, t2=True)
    assert relax.is_relaxation(exp) and relax.kind(exp) == "T2"
    assert np.allclose(relax.read_times(exp), 0.002 * np.array(VCLIST))
    s = relax.load(exp)
    core.reference_to_solvent(s)
    arom, ch3 = relax.t1_regions(s, [(7.05, 7.25), (0.85, 0.95)])
    assert arom.t1 == pytest.approx(T2_HIGH, rel=0.05) and ch3.t1 == pytest.approx(T2_LOW, rel=0.05)
    assert relax.curve(arom, np.array([0.0]), "T2")[0] == 1.0


def test_t2_in_app(tmp_path):
    import os
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtWidgets
    from peakwerk.app import MainWindow
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    make_t1_series(tmp_path, t2=True)
    w = MainWindow()
    w.open_path(tmp_path)
    v = w.views[0]
    v._auto_integrals()
    v._t1()
    t = v._t1_dialog.findChild(QtWidgets.QTableWidget)
    assert t.columnCount() == 2 and t.horizontalHeaderItem(1).text() == "T2 (s)"
    v._t1_dialog.close()
    app.processEvents()
