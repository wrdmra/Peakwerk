"""Englische Oberfläche: ``tr`` schlägt deutsche Texte in ``i18n_en.EN`` nach, ``translate_tree`` übersetzt ein fertig gebautes Fenster."""

from __future__ import annotations

from PySide6 import QtGui, QtWidgets

LANG = "de"


def set_language(code: str) -> None:
    global LANG
    LANG = "en" if code == "en" else "de"


def tr(text: str) -> str:
    """Englischer Text, wenn die Sprache „en“ ist und eine Übersetzung vorliegt, sonst der Text selbst."""
    if LANG != "en":
        return text
    from .i18n_en import EN

    return EN.get(text, text)


def translate_tree(root: QtWidgets.QWidget) -> None:
    """Übersetzt Knöpfe, Beschriftungen, Gruppentitel, Reiter, Fenstertitel und Menüeinträge unterhalb von ``root``.
    # shortcut: nur Texte, die beim Aufruf schon feststehen; zur Laufzeit gesetzte Texte (Ergebnisse, Hinweise) bleiben deutsch."""
    if LANG != "en":
        return
    for w in [root, *root.findChildren(QtWidgets.QWidget)]:
        if isinstance(w, (QtWidgets.QAbstractButton, QtWidgets.QLabel)):
            w.setText(tr(w.text()))
        elif isinstance(w, QtWidgets.QGroupBox):
            w.setTitle(tr(w.title()))
        elif isinstance(w, QtWidgets.QTabWidget):
            for i in range(w.count()):
                w.setTabText(i, tr(w.tabText(i)))
        if w.windowTitle():
            w.setWindowTitle(tr(w.windowTitle()))
        if w.toolTip():
            w.setToolTip(tr(w.toolTip()))
    for a in root.findChildren(QtGui.QAction):
        a.setText(tr(a.text()))
