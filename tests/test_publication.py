"""Gemeinsamer Inhalt, Messauswahl und unabhängige Publikationsdateien."""
from pathlib import Path
import shutil
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import numpy as np
import pytest
from PySide6 import QtCore as C, QtGui as G, QtWidgets as W

from peakwerk import publication as pub
from peakwerk import publication_export as output
from peakwerk import session
from peakwerk.app import MainWindow
from peakwerk.nmr import core
from peakwerk.publication_view import PublicationDialog

DATA = Path(__file__).parent / "data"


def test_publication_formats_and_selection(tmp_path):
    W.QApplication.instance() or W.QApplication([])
    w = MainWindow()
    w.open_path(shutil.copytree(DATA / "ibuprofen_1h", tmp_path / "other" / "foreign"))
    for name in ("ibuprofen_1h", "ibuprofen_13c", "ibuprofen_cosy"):
        w.open_path(DATA / name)
    nmr = w.views[0]
    for ds in nmr.sets:
        if hasattr(ds, "mults"):
            if ds.spec.nucleus == "1H":
                ds.mults = core.auto_analyse(ds.spec)
            else:
                ds.peaks = core.pick_peaks(ds.spec)
    previous = nmr.list.currentRow()
    d = PublicationDialog(w)
    assert len(d.sections) == 3 and all(s.source != "foreign" for s in d.sections)
    d.title.setText("Probe <1> & α")
    d.procedure.setPlainText("Test 80% #1_2 $ {A} ~ ^ \\input{test}")
    assert "¹H NMR" in d.preview.toPlainText() and "¹³C NMR" in d.preview.toPlainText()
    assert "IR nicht enthalten" in d.warnings.toPlainText()
    target = tmp_path / "Paket"
    output.export(target, d.content, "English")
    assert nmr.list.currentRow() == previous
    base = target / "Supporting-Information"
    assert base.with_suffix(".pdf").read_bytes().startswith(b"%PDF")
    with ZipFile(base.with_suffix(".docx")) as z:
        assert not z.testzip()
        for name in z.namelist():
            if name.endswith((".xml", ".rels")):
                ET.fromstring(z.read(name))
        text = "".join(ET.fromstring(z.read("word/document.xml")).itertext())
        assert d.title.text() in text and d.procedure.toPlainText() in text
        assert "Prüfhinweise" not in text and "IR nicht enthalten" not in text
        for i in range(1, 4):
            assert text.count(f"Figure S{i}.") == 2
            assert z.read(f"word/media/Fig-S{i}.png") == (target / f"Fig-S{i}.png").read_bytes()
    tex = base.with_suffix(".tex").read_text(encoding="utf-8")
    assert r"80\% \#1\_2" in tex and r"\input{test}" not in tex
    assert tex.count(r"\includegraphics") == 3
    assert (target / "Experimental.txt").read_text(encoding="utf-8") == d.preview.toPlainText()
    assert G.QImage(str(target / "Fig-S3.png")).height() == 2040
    with pytest.raises(FileExistsError):
        output.export(target, d.content, "English")
    d.listing.item(0).setCheckState(C.Qt.CheckState.Unchecked)
    assert "¹H NMR" not in d.preview.toPlainText() and len(d.content[2]) == 2
    assert "Figure S1. ¹³C" in d.content[2][0][0]
    d.close()


def test_language_profiles_and_session(tmp_path):
    W.QApplication.instance() or W.QApplication([])
    w = MainWindow()
    assert not PublicationDialog(w).write.isEnabled()
    w.views[2].formula.setText("C3H6O")
    w.views[2].found.setText("81.0311")
    w.sample = {"mass": 58, "theo": 1.0, "mp": "25-27"}
    w.open_path(DATA / "ir" / "aceton.jdx")
    w.views[1].analyse()
    d = PublicationDialog(w)
    d.procedure.setPlainText("Text aus der Probe")
    d.title.setText("Aceton")
    assert "found 81.0311" in d.preview.toPlainText()
    d.language.setCurrentText("Deutsch")
    d.profile.setCurrentText("Wiley")
    assert all(x in d.preview.toPlainText() for x in ["Ausbeute", "Schmp.", "gef. 81.0311", "1738"])
    assert "Abbildung S1" in d.content[2][0][0]
    d.listing.item(0).setCheckState(C.Qt.CheckState.Unchecked)
    assert "Ausbeute" not in d.preview.toPlainText()
    path = tmp_path / "probe.aprog"
    session.save(w, path)
    d.close()
    w.publication = {}
    assert not session.load(w, path)
    loaded = PublicationDialog(w)
    assert loaded.language.currentText() == "Deutsch" and loaded.title.text() == "Aceton"
    assert loaded.procedure.toPlainText() == "Text aus der Probe"
    assert loaded.profile.currentText() == "Wiley"
    assert len({pub.format_line("¹H NMR (500 MHz) δ 1.2", "English", p) for p in ("ACS", "RSC", "Wiley")}) == 3


def test_failed_export_no_partial_results(tmp_path, monkeypatch):
    W.QApplication.instance() or W.QApplication([])
    target = tmp_path / "failed"
    monkeypatch.setattr(output, "_docx", lambda *args: (_ for _ in ()).throw(OSError("voll")))
    with pytest.raises(OSError, match="voll"):
        output.export(target, ("A", [("B", "C")], []), "English")
    assert not target.exists() and not list(tmp_path.iterdir())


def test_unanalysed_and_invalid_data():
    W.QApplication.instance() or W.QApplication([])
    w = MainWindow()
    w.open_path(DATA / "ir" / "aceton.jdx")
    w.views[2].formula.setText("C3H6O")
    w.views[2].found.setText("nan")
    d = PublicationDialog(w)
    assert "IR nicht ausgewertet" in d.warnings.toPlainText()
    assert "m/z fehlt" in d.warnings.toPlainText()
    assert not d.preview.toPlainText()
    with pytest.raises(ValueError):
        pub.image(pub.Trace(np.array([1., 2.]), np.array([1., np.nan]), "nm", "A"))
