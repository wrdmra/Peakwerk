import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pathlib import Path  # noqa: E402

from PySide6 import QtWidgets  # noqa: E402

from aprogram import characterisation  # noqa: E402
from aprogram.app import MainWindow  # noqa: E402

DATA = Path(__file__).parent / "data"


def test_paragraph():
    assert characterisation.paragraph([]) == ""
    assert characterisation.paragraph(["1H NMR δ 1.0 (s, 3H)."], "", "HRMS (ESI): m/z 1.") == \
        "1H NMR δ 1.0 (s, 3H); HRMS (ESI): m/z 1."


def test_charakterisierung_ibuprofen(tmp_path):
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.open_path(DATA)
    v = w.views[0]
    v.lib_path = tmp_path / "lib.json"
    v.list.setCurrentRow(next(i for i, d in enumerate(v.sets) if d.spec.nucleus == "1H" and hasattr(d, "mults")))
    v.auto_all()
    ms = w.views[2]
    ms.formula.setText("C13H18O2")
    ms.found.setText("229.1201")
    text = w.characterisation_text()
    i1, i13, ims = text.index("¹H NMR"), text.index("¹³C NMR"), text.index("HRMS (ESI)")
    assert i1 < i13 < ims and text.endswith(".") and "180.7" in text
    assert text.count("¹H NMR") == 1
    ms.write_pdf(tmp_path / "ms.pdf")
    assert (tmp_path / "ms.pdf").read_bytes().startswith(b"%PDF-")
