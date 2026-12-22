"""Befehlssuche (Strg+F): Treffer ohne GUI und Einträge aus dem echten Menü."""

import pytest
from PySide6 import QtCore, QtGui, QtWidgets

from peakwerk import cmdsearch, i18n
from peakwerk.cmdsearch import Entry, search


def labels(hits):
    return [e.label for e in hits]


def test_umlaute_reihenfolge_teilwort_und_englisch():
    items = [Entry("Auswertung öffnen …", "", ("Auswertung öffnen …", "Open session …")),
             Entry("Rechner …", "Werkzeuge", ("Rechner …", "Calculator …"), ("Werkzeuge", "Tools")),
             Entry("Massenspektrum öffnen …", "Spektrum öffnen", ("Massenspektrum öffnen …",))]
    for q in ("öffnen auswertung", "OEFFNEN Ausw", "offnen ausw", "session open"):
        assert labels(search(items, q)) == ["Auswertung öffnen …"], q
    assert labels(search(items, "calc")) == ["Rechner …"]
    assert labels(search(items, "tools")) == ["Rechner …"]  # Pfad zählt
    assert labels(search(items, "spektrum")) == ["Massenspektrum öffnen …"]
    assert search(items, "gibtsnicht") == []
    assert labels(search(items, "")) == labels(items)


def test_rang_wortanfang_und_name_vor_pfad():
    items = [Entry("Stapel auswerten", "Bericht", ("Stapel auswerten",), ("Bericht",)),
             Entry("Probenbericht", "", ("Probenbericht",)),
             Entry("Bericht als PDF", "", ("Bericht als PDF",))]
    assert labels(search(items, "bericht")) == ["Bericht als PDF", "Probenbericht", "Stapel auswerten"]


@pytest.fixture(params=["de", "en"])
def window(request, tmp_path):
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk import app as main

    s = main.settings()
    old = s.value("language", "de")
    s.setValue("language", request.param)
    w = main.MainWindow()
    try:
        yield w
    finally:
        w.close()
        w.deleteLater()
        s.setValue("language", old)
        i18n.set_language(old)


@pytest.mark.slow
def test_eintraege_aus_dem_menue(window):
    from peakwerk import cmdsearch_view as view

    items = view.entries(window, window.search_action)
    english = i18n.LANG == "en"

    def first(q):
        return search(items, q)[0]

    # jeder ausführbare Menübefehl ist dabei, deutsch wie englisch auffindbar
    calc = first("rechner")
    assert first("calculator").label == calc.label and calc.path == ("Tools" if english else "Werkzeuge")
    assert calc.keys == ("Ctrl+Shift+R" if english else "Strg+Umschalt+R")
    assert first("jcamp 1d").path == ("Export" if english else "Exportieren")
    assert not [e for e in items if e.label.startswith(("Befehl suchen", "Search commands"))]
    assert first("hrms").path == ("Method" if english else "Methode")
    assert first("massenspektrum mass spectrum").path.startswith(("Spektrum öffnen", "Open spectrum", "Methode", "Method"))
    search(items, "raman")[0]
    next(e for e in search(items, "raman") if e.path in ("Methode", "Method")).run()
    assert window.tabs.currentWidget().__class__.__name__ == "RamanView"

    dlg = view.CommandSearch(window, items)
    dlg.edit.setText("kurzhilfe")
    QtWidgets.QApplication.sendEvent(dlg.edit, QtGui.QKeyEvent(
        QtCore.QEvent.Type.KeyPress, QtCore.Qt.Key.Key_Down, QtCore.Qt.KeyboardModifier.NoModifier))
    dlg.edit.setText("")
    QtWidgets.QApplication.sendEvent(dlg.edit, QtGui.QKeyEvent(
        QtCore.QEvent.Type.KeyPress, QtCore.Qt.Key.Key_Down, QtCore.Qt.KeyboardModifier.NoModifier))
    assert dlg.list.indexOfTopLevelItem(dlg.list.currentItem()) == 1
    dlg.entries = [cmdsearch.Entry("aus", "", ("aus",), enabled=False)]
    dlg._fill("aus")
    dlg._run()
    assert dlg.chosen is None  # deaktiviert: nicht ausführbar


def test_marked():
    from peakwerk.marks import MARKS, marked

    assert marked("passt", "ok") == "√ passt" and marked("—", None) == "—"
    assert len(set(MARKS.values())) == 4  # vier unterscheidbare Zeichen
