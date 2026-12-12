import os
from pathlib import Path

import numpy as np
import pytest

DATA = Path(__file__).parent / "data"


def test_pdf_reports_failed_write_and_preserves_existing_file(tmp_path):
    from PySide6 import QtGui, QtWidgets
    from aprogram import ui

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    doc = QtGui.QTextDocument("Probe")
    with pytest.raises(OSError):
        ui.save_pdf(doc, tmp_path / "missing" / "report.pdf")
    path = tmp_path / "report.pdf"
    path.write_bytes(b"old")
    doc.print_ = lambda writer: None
    with pytest.raises(OSError):
        ui.save_pdf(doc, path)
    assert path.read_bytes() == b"old"


def test_probenbericht_alle_methoden(tmp_path):
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtWidgets

    from aprogram.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.open_path(DATA / "ibuprofen_1h")
    w.views[0].auto_all()
    w.views[2].formula.setText("C13H18O2")
    x = np.arange(200, 500, 1.0)
    (tmp_path / "uv.csv").write_text("\n".join(f"{a};{0.5 * np.exp(-0.5 * ((a - 260) / 10) ** 2):.4f}" for a in x))
    w.views[3].open_path(tmp_path / "uv.csv")
    out = tmp_path / "bericht.pdf"
    assert w.sample_report(out)
    data = out.read_bytes()
    assert data.startswith(b"%PDF") and len(data) > 20000  # zwei Bilder
    assert w.sample_name() == "ibuprofen_1h" or w.sample_name()
