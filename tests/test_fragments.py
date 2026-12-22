import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pathlib import Path  # noqa: E402

from PySide6 import QtWidgets  # noqa: E402

from peakwerk.app import MainWindow  # noqa: E402
from peakwerk.nmr import core  # noqa: E402
from peakwerk.nmr.core import Multiplet  # noqa: E402
from peakwerk.nmr.fragments import find_fragments  # noqa: E402

DATA = Path(__file__).parent / "data"


def _m(c, kind, js, nh, w=0.05):
    return Multiplet(c - w / 2, c + w / 2, c, kind, js, 0.0, nh)


def test_ibuprofen_fragments():
    s = core.load(DATA / "ibuprofen_1h")
    ms = core.auto_analyse(s)
    names = sorted(f.name for f in find_fragments(ms))
    assert names == ["CH3–CH", "Isobutyl", "para-disubstituierter Aromat"]


def test_synthetic_fragments():
    ms = [_m(4.1, "q", [7.1], 2), _m(1.25, "t", [7.1], 3), _m(2.9, "sept", [6.9], 1), _m(1.2, "d", [6.9], 6),
          _m(1.3, "s", [], 9), _m(3.8, "s", [], 3), _m(2.3, "s", [], 3), _m(7.3, "m", [], 5, 0.3),
          _m(5.9, "dd", [17.2, 10.5], 1), _m(9.8, "t", [1.5], 1), _m(11.5, "s", [], 1, 0.3)]
    names = {f.name for f in find_fragments(ms)}
    assert names == {"Ethyl", "Isopropyl", "tert-Butyl", "OCH3", "Acetyl/Ar-CH3", "Phenyl", "Vinyl", "Aldehyd",
                     "COOH"}
    # t 3H mit anderer Kopplung ist kein Ethyl
    assert not find_fragments([_m(4.1, "q", [7.1], 2), _m(1.25, "t", [6.0], 3)])


def test_gui_fragments():
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.views[0].open_path(DATA)
    v = w.views[0]
    v.list.setCurrentRow(1)
    v._auto()
    assert v.frag_table.rowCount() == 3
    v._frag_mark(v.frag_table.item(0, 0))
    assert v.ds.frag_hl


def test_broad_by_linewidth():
    import numpy as np
    ppm = np.linspace(12, -1, 65536)
    hz = ppm * 500
    lor = lambda c, w: 1 / (1 + ((hz - c * 500) / (w / 2)) ** 2)
    # breites OH bei 5.0 ppm (30 Hz) und ein weit aufgespaltenes, aber scharfes m bei 2.0 ppm (Linien 1 Hz)
    y = lor(5.0, 30) + sum(lor(2.0 + k * 0.016, 1.0) for k in range(-5, 6))
    s = core.Spectrum(path=DATA / "x", complex_data=y.astype(complex), ppm=ppm, nucleus="1H", mhz=500.0,
                      solvent=None, pulprog="", title="", from_fid=False)
    oh = Multiplet(4.9, 5.1, 5.0, "s", [], 0.0, 1)
    m = Multiplet(1.9, 2.1, 2.0, "m", [], 0.0, 1)
    assert [f.name for f in find_fragments([oh, m], s)] == ["OH/NH (breit)"]
    assert [f.name for f in find_fragments([oh, m])] == ["OH/NH (breit)"]  # ohne Spektrum: nur das breite s


def test_fragments_like_real_spectra():
    """Wie in echten Proben (Praktikumsdaten): CH2 als „m“ neben t, Phenyl in zwei Bereichen, Aromaten-m kein OH."""
    # 1-Phenylpropan-1-ol: Ar 2H + 3H, CH-O t, CH2 als m (mit OH darunter: 3H), CH3 t
    ms = [_m(7.27, "m", [], 2), _m(7.19, "m", [], 3, 0.1), _m(4.51, "t", [6.5], 1), _m(1.72, "m", [], 3, 0.25),
          _m(0.84, "t", [7.4], 3)]
    names = {f.name for f in find_fragments(ms)}
    assert names == {"Phenyl", "Ethyl"}
    # Diethylamin-Rest: NCH2 als m 4H, t 6H; dazu CH3–CH
    ms = [_m(3.70, "q", [6.7], 1), _m(2.45, "m", [], 4, 0.18), _m(1.25, "d", [6.7], 3), _m(0.90, "t", [7.1], 6)]
    assert sorted(f.name for f in find_fragments(ms)) == ["2 × Ethyl (z. B. NEt2)", "CH3–CH"]
    # ein Ethyl mit sauberem q wird nicht doppelt gemeldet
    ms = [_m(4.1, "q", [7.1], 2), _m(1.25, "t", [7.1], 3), _m(2.0, "m", [], 2)]
    assert [f.name for f in find_fragments(ms)] == ["Ethyl"]
    # CH3-t bei 0,70 ppm hängt nicht an einem O-CH2 bei 4,2 ppm (DADest2S)
    assert not find_fragments([_m(4.18, "m", [], 2, 0.13), _m(0.70, "t", [7.4], 3)])


def test_fragments_confirmed_by_cosy():
    """Liegt ein COSY der Probe vor, werden Kopplungspaare an den Kreuzpeaks geprüft."""
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.views[0].open_path(DATA)  # Ibuprofen: 1H, 13C, COSY, …
    v = w.views[0]
    v.list.setCurrentRow(next(i for i, d in enumerate(v.sets) if d.spec.path.name == "ibuprofen_1h"))
    v._auto()
    ev = {f.name.split(" ")[0]: f.evidence for f in v._fragments()}
    assert ev["CH3-CH"].endswith("COSY ✓") and ev["Isobutyl"].endswith("COSY ✓")
    assert "COSY" not in ev["1,4-disubstituiertes"]
    # ohne passenden Kreuzpeak
    from peakwerk.nmr.core2d import CrossPeak
    frags = [f for f in v._fragments() if f.name.startswith("CH3-CH")]
    frags = [type(f)(f.name, f.mult_indices, f.evidence.split(" · ")[0]) for f in frags]
    from peakwerk.nmr.fragments import cosy_check
    assert cosy_check(frags, v.ds.mults, [CrossPeak(7.2, 7.1, 1.0)])[0].evidence.endswith("kein Kreuzpeak")
    app.processEvents()
