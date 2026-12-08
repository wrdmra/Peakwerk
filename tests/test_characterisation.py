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


def test_elementaranalyse_im_ms_reiter(tmp_path):
    from aprogram import session

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    ms = w.views[2]
    ms.formula.setText("C13H18O2")
    ms.ea["C"].setText("75,52")  # Dezimalkomma
    ms.ea["H"].setText("8.91")
    ms.calc_ea()
    assert "-0.17" in ms.ea_result.text() and "#1e8449" in ms.ea_result.text()
    assert w.characterisation_text().endswith("Anal. calcd for C13H18O2: C 75.69, H 8.80. Found: C 75.52, H 8.91.")
    ms.solvate.setText("0.5 H2O")
    ms.calc_ea()
    assert "#c0392b" in ms.ea_result.text()  # C weicht mit Solvat um > 0,4 ab
    f = tmp_path / "a.aprog"
    session.save(w, f)
    w2 = MainWindow()
    session.load(w2, f)
    assert w2.views[2].ea_line() == ms.ea_line() and "·0.5 H2O" in ms.ea_line()


def test_probe_kopf(tmp_path):
    from aprogram import session

    assert characterisation.sample_line(175, 206.28, 1.0, "colourless solid", "75-77", "0,30", "PE/EtOAc 4:1") == \
        "Yield: 85% (175 mg, 0.85 mmol); colourless solid; mp 75–77 °C; Rf = 0.30 (PE/EtOAc 4:1)"
    assert characterisation.sample_line(175, None) == ""  # ohne Molmasse keine Ausbeute
    rot = characterisation.rotation_line("+0,123", "1.0", "1", "CHCl3", "20")
    assert rot == "[α]D²⁰ = +12.3 (c 1.00, CHCl3)"
    assert characterisation.rotation_line("-0.050", "0.5", "0.5") == "[α]D²⁰ = -20.0 (c 0.50)"
    assert characterisation.rotation_line("", "1") == "" and characterisation.rotation_line("0.1", "0") == ""
    assert characterisation.sample_line(rotation=rot) == rot
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.views[0].smiles.setText("CC(C)Cc1ccc(cc1)C(C)C(=O)O")  # Molmasse aus dem NMR-SMILES
    w.sample = {"mass": 175.0, "theo": 1.0, "appearance": "colourless solid"}
    assert w.characterisation_text().startswith("Yield: 85% (175 mg, 0.85 mmol); colourless solid.")
    w.characterisation()  # Fenster baut sich auf
    assert "Yield: 85%" in w._char_dialog.findChild(QtWidgets.QPlainTextEdit).toPlainText()
    f = tmp_path / "a.aprog"
    session.save(w, f)
    w2 = MainWindow()
    session.load(w2, f)
    assert w2.sample["appearance"] == "colourless solid"
