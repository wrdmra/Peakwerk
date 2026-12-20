"""Englische Oberfläche: Mechanik (fertig) und Vollständigkeit der Tabelle (Vorgabe für Copilot)."""
import os
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
import pytest
from PySide6 import QtGui, QtWidgets

from peakwerk import i18n

STRINGS = [s for s in (Path(__file__).parent.parent / "docs/copilot/strings_de.txt").read_text(encoding="utf-8").splitlines() if s]


@pytest.fixture(autouse=True)
def _reset():
    yield
    i18n.set_language("de")


def test_tr_und_baum(monkeypatch):
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    monkeypatch.setattr("peakwerk.i18n_en.EN", {"Speichern": "Save", "Datei": "File", "Reiter": "Tab"})
    w = QtWidgets.QWidget()
    lay = QtWidgets.QVBoxLayout(w)
    b = QtWidgets.QPushButton("Speichern")
    k = QtWidgets.QPushButton("Unbekannt")
    tabs = QtWidgets.QTabWidget()
    tabs.addTab(QtWidgets.QWidget(), "Reiter")
    for x in (b, k, tabs):
        lay.addWidget(x)
    act = QtGui.QAction("Datei", w)
    w.addAction(act)
    assert i18n.tr("Speichern") == "Speichern"  # Sprache de
    i18n.translate_tree(w)
    assert b.text() == "Speichern"
    i18n.set_language("en")
    assert i18n.tr("Speichern") == "Save" and i18n.tr("Unbekannt") == "Unbekannt"
    i18n.translate_tree(w)
    assert b.text() == "Save" and k.text() == "Unbekannt" and tabs.tabText(0) == "Tab" and act.text() == "File"


def test_tabelle_deckt_alle_texte_ab():
    from peakwerk.i18n_en import EN

    assert len(STRINGS) > 300
    missing = [s for s in STRINGS if s not in EN]
    assert not missing, f"{len(missing)} fehlen, z. B. {missing[:5]}"
    assert all(isinstance(v, str) and v.strip() for v in EN.values())


def test_uebersetzungen_behalten_platzhalter_und_ellipsen():
    from peakwerk.i18n_en import EN

    for de, en in EN.items():
        assert de.rstrip().endswith("…") == en.rstrip().endswith("…"), (de, en)  # „…“ bei Dialogen bleibt erhalten
        assert ("&" in de) == ("&" in en), (de, en)


def test_f_strings_haben_vorlagen():
    """tr(f"…") übersetzt nur über eine Vorlage mit {0}, {1} … in i18n_en; sonst bleibt der Text (samt eingesetztem
    deutschem Inhalt) im Englischen stehen. Rein neutrale Texte ohne deutschen Inhalt sind ausgenommen."""
    import ast
    import re
    from peakwerk.i18n_en import EN

    neutral = {"{0}   δ (ppm)", "B = {0} mT, g = {1}", "{0} ({1}–{2} cm⁻¹)", "Cursor: F2 {0} ppm · F1 {1} ppm"}
    keys = {re.sub(r"\{\d+\}", "{}", k) for k in EN}
    missing = []
    for f in (Path(__file__).parent.parent / "peakwerk").rglob("*.py"):
        if "vendor" in f.parts:
            continue
        for node in ast.walk(ast.parse(f.read_text(encoding="utf-8"))):
            if isinstance(node, ast.Call) and getattr(node.func, "id", getattr(node.func, "attr", "")) in ("tr", "translate") \
                    and node.args and isinstance(node.args[0], ast.JoinedStr):
                parts = [v.value if isinstance(v, ast.Constant) else None for v in node.args[0].values]
                skel = "".join("{}" if p is None else p for p in parts)
                k = iter(range(99))
                numbered = "".join("{%d}" % next(k) if p is None else p for p in parts)
                if skel not in keys and numbered not in neutral and re.search(r"[^\W\d_]", skel.replace("{}", "")):
                    missing.append(f"{f.name}:{node.lineno} {numbered!r}")
    assert not missing, missing


def test_qt_eigene_knoepfe_deutsch():
    from peakwerk.app import install_qt_translation
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    translator = install_qt_translation(app)
    try:
        assert translator is not None
        box = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Close)
        assert box.button(QtWidgets.QDialogButtonBox.StandardButton.Close).text().replace("&", "") == "Schließen"
    finally:
        if translator is not None:
            app.removeTranslator(translator)
