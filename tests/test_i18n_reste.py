"""Prüft die englischen Laufzeitanzeigen an Messbeispielen."""
import os
import re
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
from PySide6 import QtWidgets
from peakwerk import i18n, ui

DATA = Path(__file__).parent / "data"
GERMAN = re.compile(r"[äöüÄÖÜß]|\b(?:Auswertung|Fehler|Speichern|Laden|Hinweise|Ergebnis|Punkte|Banden|Reflexe|Laufmittel|Messung)\b")


def texts(root):
    for w in [root, *root.findChildren(QtWidgets.QWidget)]:
        if not w.isVisibleTo(root):
            continue
        yield w.toolTip()
        if isinstance(w, (QtWidgets.QAbstractButton, QtWidgets.QLabel)):
            yield w.text()
        elif isinstance(w, QtWidgets.QComboBox):
            yield from (w.itemText(i) for i in range(w.count()))
        elif isinstance(w, QtWidgets.QTableWidget):
            yield from (w.horizontalHeaderItem(i).text() for i in range(w.columnCount()) if w.horizontalHeaderItem(i))
            yield from (w.item(r, c).text() for r in range(w.rowCount()) for c in range(w.columnCount()) if w.item(r, c))
        elif isinstance(w, QtWidgets.QLineEdit):
            yield w.placeholderText()


def test_englische_oberflaeche(tmp_path):
    from peakwerk.app import MainWindow
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    old = ui.settings().value("language", "de")
    ui.settings().setValue("language", "en")
    w = MainWindow()
    try:
        # Für Methoden ohne Messdatei in tests/data werden eindeutige synthetische CSVs verwendet.
        x = np.linspace(200, 700, 501)
        y = np.exp(-((x - 350) / 30) ** 2)
        def csv(name, header, a, b):
            path = tmp_path / (name + ".csv")
            np.savetxt(path, np.column_stack((a, b)), delimiter=",", header=header, comments="")
            return path
        files = {
            0: DATA / "ibuprofen_1h", 1: DATA / "ir/aceton.jdx",
            2: DATA / "ms/ethylbenzene_ei.jdx", 3: csv("uv", "nm,A", x, y),
            4: csv("chrom", "Time/min,Signal", x / 100, y),
            5: csv("thermal", "Temp./°C,Mass/mg", x, 10 - 4 / (1 + np.exp(-(x-350)/10))),
            6: DATA / "xrd/XRD-918-16_10.xrdml", 7: csv("pl", "nm,Intensity", x, y),
            8: DATA / "cv/gamry_cv.dta", 9: csv("decay", "Time (ns),Counts", x / 100, 1000*np.exp(-x/100)),
            10: DATA / "epr/130406SB_CaWO4_Er_CW_5K_20.DSC",
            11: csv("raman", "cm-1,Intensity", x*4, y),
            12: csv("cd", "nm,mdeg", x, y), 13: DATA / "cif/test.cif",
            14: csv("dls", "Size Classes (d.nm),Intensity (Percent)", x, y*100),
        }
        from peakwerk.hilfe import HELP_EN, HILFE, hilfe_text
        assert set(HELP_EN) == set(HILFE)
        remaining = []
        for i, view in enumerate(w.views):
            if i in files:
                view.open_path(files[i])
                assert getattr(view, "path", None) or i == 0, (i, files[i])
            if i == 1:
                view.analyse()
            w.tabs.setCurrentIndex(i)
            assert hilfe_text(view) == HELP_EN[type(view).__name__]
            for s in texts(view):
                if s and GERMAN.search(s) and not re.search(r"Ševčík|Gauß|Ångström", s):
                    remaining.append((view.title, s))
        assert not remaining, "\n".join(f"{name}: {text}" for name, text in remaining)
    finally:
        w._saved = w._state()
        w.close()
        ui.settings().setValue("language", old)
        i18n.set_language("de")


def test_englische_auswahlliste_interner_schluessel():
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    i18n.set_language("en")
    try:
        combo = i18n.KeyComboBox()
        combo.addItems(["Kieselgel", "Aluminiumoxid"])
        combo.setCurrentText("Aluminiumoxid")
        assert combo.currentText() == "Aluminiumoxid"
        assert combo.currentData() == "Aluminiumoxid"
        assert combo.itemText(1) == "Alumina"
    finally:
        i18n.set_language("de")
