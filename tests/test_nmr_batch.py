import csv
import os
from pathlib import Path

from peakwerk.nmr import batch

DATA = Path(__file__).parent / "data"


def test_stapel_ueber_testdaten(tmp_path):
    rows = list(batch.evaluate(DATA))
    by = {r[2]: r for r in rows}
    assert set(by) == {"1H", "13C"}  # COSY/HSQC (2D) fehlen
    assert by["1H"][7].startswith("¹H NMR (500 MHz, CDCl3) δ 7.22") and by["13C"][7].startswith("¹³C NMR")
    assert all(len(r) == len(batch.HEADERS) for r in rows)
    assert list(batch.evaluate(DATA, lambda i, n: False)) == []  # Abbruch


def test_menue_schreibt_csv(tmp_path):
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtWidgets

    from peakwerk.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    out = tmp_path / "a.csv"
    assert MainWindow().batch(DATA, out) == 2
    with open(out, encoding="utf-8-sig") as f:
        rows = list(csv.reader(f, delimiter=";"))
    assert rows[0] == batch.HEADERS and len(rows) == 3
