"""IR-Strukturabgleich: Säure-Spektrum gegen SMILES (ohne Bildschirm)."""
import math
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from PySide6 import QtWidgets  # noqa: E402

from peakwerk import session  # noqa: E402
from peakwerk.app import MainWindow  # noqa: E402
from peakwerk.ir import structure  # noqa: E402
from peakwerk.ir.view import IrView  # noqa: E402


def _acid():
    """Transmission: breite O–H-Bande 2500–3300, C=O 1710, C–O 1250."""
    out = []
    for i in range(1800):
        x = 400 + 2 * i
        t = 1 - 0.6 * math.exp(-((x - 2900) / 280) ** 2) - 0.8 * math.exp(-((x - 1710) / 15) ** 2) \
            - 0.5 * math.exp(-((x - 1250) / 20) ** 2)
        out.append(f"{x},{t:.4f}")
    return "\n".join(out)


@pytest.fixture
def view():
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = IrView()
    v.paste_clipboard(_acid())
    v.analyse()
    return v


def test_expected_groups():
    assert structure.expected("CC(=O)O")["C=O"] == "Säure"
    assert set(structure.expected("CCO")) == {"O–H", "C–O"}
    assert structure.expected("CC(=O)N")["C=O"] == "Amid" and "N–H" in structure.expected("CC(=O)N")
    assert set(structure.expected("c1ccccc1C#N")) == {"Aromat", "C≡N"}
    assert "NO2" in structure.expected("c1ccccc1[N+](=O)[O-]")
    with pytest.raises(ValueError):
        structure.expected("xyz")


def test_saeure_passt_ethanol_nicht(view):
    view.smiles.setText("CC(=O)O")
    view._struct()
    st = {r[0]: r[2] for r in view.struct_rows}
    assert st["C=O"] == "erwartet + gefunden" and st["O–H"] == "erwartet + gefunden"
    assert not any(s == "unerwartet" for s in st.values())
    view.smiles.setText("CCO")
    view._struct()
    st = {r[0]: r[2] for r in view.struct_rows}
    assert st["C=O"] == "unerwartet" and "C=O unerwartet" in view.struct_msg.text()


def test_session_und_pdf(view, tmp_path):
    view.smiles.setText("CCO")
    view._struct()
    pdf = tmp_path / "r.pdf"
    view.write_pdf(pdf)
    assert pdf.read_bytes().startswith(b"%PDF-") and len(pdf.read_bytes()) > 20_000
    w = MainWindow()
    w.views[1].smiles.setText("CC(=O)O")
    f = tmp_path / "a.aprog"
    session.save(w, f)
    w2 = MainWindow()
    session.load(w2, f)
    assert w2.views[1].smiles.text() == "CC(=O)O"
