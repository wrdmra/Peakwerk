import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pathlib import Path  # noqa: E402

from PySide6 import QtWidgets  # noqa: E402

from peakwerk.app import MainWindow  # noqa: E402
from peakwerk.nmr import core, library  # noqa: E402

DATA = Path(__file__).parent / "data"
ETHANOL = "Ethanol\n1H NMR (400 MHz, CDCl3) δ 3.72 (q, J = 7.0 Hz, 2H), 1.25 (t, J = 7.0 Hz, 3H)."


def test_ibuprofen_h_first_wrong_behind(tmp_path):
    lib = tmp_path / "lib.json"
    s = core.load(DATA / "ibuprofen_1h")
    ms = core.auto_analyse(s)
    library.add_entry(lib, "Ibuprofen", core.report(s, ms), "1H", s.solvent, "CC(C)Cc1ccc(cc1)C(C)C(=O)O")
    assert library.import_text(lib, ETHANOL + "\n\nohne Signale\nnur Text") == 1
    hits = library.search(lib, s)
    assert [h["name"] for h in hits] == ["Ibuprofen", "Ethanol"]
    assert hits[0]["verdict"] == "Verbindung bestätigt"
    assert hits[1]["verdict"] == "Passt nicht"


def test_13c_only_same_nucleus(tmp_path):
    lib = tmp_path / "lib.json"
    s = core.load(DATA / "ibuprofen_13c")
    library.add_entry(lib, "Ibuprofen", core.peak_report(s, core.pick_peaks(s)))
    library.add_entry(lib, "Ethanol 13C", "13C NMR (101 MHz, CDCl3) δ 58.0, 18.2.")
    library.add_entry(lib, "H-Eintrag", "1H NMR δ 7.21 (d, J = 8 Hz, 2H)")
    assert [e["nucleus"] for e in library.load_library(lib)] == ["13C", "13C", "1H"]
    hits = library.search(lib, s)
    assert [h["name"] for h in hits] == ["Ibuprofen", "Ethanol 13C"]
    assert hits[0]["verdict"].startswith(("Verbindung", "Wahr"))


def test_gui(tmp_path):
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.views[0].open_path(DATA)
    v = w.views[0]
    v.lib_path = tmp_path / "lib.json"
    v.list.setCurrentRow(1)
    v._auto()
    v.add_to_library("Ibuprofen")
    (tmp_path / "imp.txt").write_text(ETHANOL, encoding="utf-8")
    v.library_import(str(tmp_path / "imp.txt"))
    hits = v.library_search()
    assert hits[0]["name"] == "Ibuprofen" and hits[0]["verdict"] == "Verbindung bestätigt"
    v.load_entry(hits[0])
    assert v.lit_text.toPlainText().startswith("1H NMR") or "δ" in v.lit_text.toPlainText()
    assert v.verdict.text().count("bestätigt")
