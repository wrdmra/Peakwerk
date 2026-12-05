import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pathlib import Path  # noqa: E402

from PySide6 import QtWidgets  # noqa: E402

from aprogram.app import MainWindow  # noqa: E402
from aprogram.nmr import core  # noqa: E402
from aprogram.nmr.core import Multiplet  # noqa: E402
from aprogram.nmr.fragments import find_fragments  # noqa: E402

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
    w.open_path(DATA)
    v = w.views[0]
    v.list.setCurrentRow(1)
    v._auto()
    assert v.frag_table.rowCount() == 3
    v._frag_mark(v.frag_table.item(0, 0))
    assert v.ds.frag_hl
