"""Hauptfenster. Neue Analysemethoden: Widget mit ``title`` und ``open_path`` schreiben und in MODULES eintragen."""

from __future__ import annotations

import os
import sys
from pathlib import Path

from PySide6 import QtCore, QtGui, QtWidgets

from . import __version__
from .ir.view import IrView
from .nmr.view import NmrView

MODULES = [NmrView, IrView]
IR_SUFFIXES = {".csv", ".txt", ".dpt", ".jdx", ".dx", ".jcamp"}


class MainWindow(QtWidgets.QMainWindow):
    def __init__(self) -> None:
        super().__init__()
        self.setWindowTitle(f"aprogram {__version__} – Spektrenauswertung")
        self.resize(1500, 900)
        self.setAcceptDrops(True)
        self.tabs = QtWidgets.QTabWidget()
        self.views = [cls() for cls in MODULES]
        for v in self.views:
            self.tabs.addTab(v, v.title)
        self.setCentralWidget(self.tabs)
        m = self.menuBar().addMenu("&Datei")
        m.addAction("NMR öffnen …", lambda: self._show(NmrView).open_dialog(), QtGui.QKeySequence.StandardKey.Open)
        m.addAction("IR öffnen …", lambda: self._show(IrView).open_dialog())
        m.addSeparator()
        m.addAction("Beenden", self.close, QtGui.QKeySequence.StandardKey.Quit)
        h = self.menuBar().addMenu("&Hilfe")
        h.addAction("Bedienung", self._help)
        self.statusBar().showMessage("Bruker-Ordner oder IR-Datei hierher ziehen oder über Datei öffnen.")

    def _show(self, cls):
        v = next(v for v in self.views if isinstance(v, cls))
        self.tabs.setCurrentWidget(v)
        return v

    def open_path(self, p: Path) -> None:
        if p.is_file() and p.suffix.lower() in IR_SUFFIXES:
            self._show(IrView).open_path(p)
        else:
            self._show(NmrView).open_path(p if p.is_dir() else p.parent)

    def dragEnterEvent(self, e):  # noqa: N802
        if e.mimeData().hasUrls():
            e.acceptProposedAction()

    def dropEvent(self, e):  # noqa: N802
        for u in e.mimeData().urls():
            self.open_path(Path(u.toLocalFile()))

    def _help(self) -> None:
        QtWidgets.QMessageBox.information(self, "Bedienung", (
            "Spektrum:\n"
            "• Zoom: Fenster mit der linken Maustaste aufziehen\n"
            "• Doppelklick: ganzes Spektrum\n"
            "• Mausrad: Intensität, Strg + Mausrad: Zoom in x\n\n"
            "NMR-Werkzeuge (Leiste über dem Spektrum):\n"
            "• Integral / Multiplett: Bereich ziehen\n"
            "• Referenz: auf Peak klicken, Sollwert eingeben\n"
            "• Literatur: Daten einfügen und abgleichen\n\n"
            "Plot exportieren: Rechtsklick ins Spektrum → Export."))


def main() -> None:
    app = QtWidgets.QApplication(sys.argv)
    w = MainWindow()
    w.show()
    for arg in sys.argv[1:]:
        w.open_path(Path(arg))
    if os.environ.get("APROGRAM_SMOKE"):  # Build-Prüfung: Fenster öffnen, Daten laden, beenden
        ok = bool(w.views[0].sets) or len(sys.argv) == 1
        QtCore.QTimer.singleShot(1500, lambda: app.exit(0 if ok else 1))
    sys.exit(app.exec())
