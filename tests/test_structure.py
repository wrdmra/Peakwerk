import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pathlib import Path  # noqa: E402

from PySide6 import QtWidgets  # noqa: E402

from aprogram import chem, session  # noqa: E402
from aprogram.app import MainWindow  # noqa: E402
from aprogram.nmr import core, structure  # noqa: E402

DATA = Path(__file__).parent / "data"
IBU = "CC(C)Cc1ccc(cc1)C(C)C(=O)O"


def test_ibuprofen_1h():
    ms = core.auto_analyse(core.load(DATA / "ibuprofen_1h"))
    r = structure.match_h(chem.parse_smiles(IBU), ms)
    assert not r.extra
    assert all(x.ok for x in r.rows if not x.env.exchangeable)
    assert (r.h_expected, r.h_visible) == (18, 17) and abs(r.h_measured - 17) < 0.5


def test_ibuprofen_13c():
    s = core.load(DATA / "ibuprofen_13c")
    ppms = [p.ppm for p in core.drop_solvent(s, core.pick_peaks(s))]
    r = structure.match_c(chem.parse_smiles(IBU), ppms)
    assert len(r.rows) == 10 and all(x.ppm is not None for x in r.rows)
    # drop_solvent lässt die Linie bei 76,7 stehen (Referenz um 0,3 ppm verschoben): bleibt als übriges Signal
    assert [round(x) for x in r.extra] == [77]


def test_wrong_structure_flagged():
    ms = core.auto_analyse(core.load(DATA / "ibuprofen_1h"))
    r = structure.match_h(chem.parse_smiles("CCO"), ms)  # Ethanol passt nicht
    assert r.extra and not all(x.ok for x in r.rows)


def test_gui_and_session(tmp_path):
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.open_path(DATA)
    v = w.views[0]
    v.list.setCurrentRow(1)
    v._auto()
    v.smiles.setText(IBU)
    v._struct()
    assert v.struct_table.rowCount() == 8
    v.smiles.setText("C(C")
    v._struct()
    assert v.struct_table.rowCount() == 0 and "nicht lesbar" in v.struct_sum.text()
    v.smiles.setText(IBU)
    f = tmp_path / "a.aprog"
    session.save(w, f)
    w2 = MainWindow()
    session.load(w2, f)
    assert w2.views[0].smiles.text() == IBU
