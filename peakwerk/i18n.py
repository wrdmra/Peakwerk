"""Englische Oberfläche mit getrennten internen Schlüsseln und Anzeigetexten."""
from __future__ import annotations

import re
from functools import lru_cache

from PySide6 import QtCore, QtGui, QtWidgets

LANG = "de"


def set_language(code: str) -> None:
    global LANG
    LANG = "en" if code == "en" else "de"
    _templates.cache_clear()


@lru_cache(maxsize=1)
def _templates():
    from .i18n_en import EN

    patterns = []
    for source, target in EN.items():
        fields = re.findall(r"\{(\d+)\}", source)
        if not fields:
            continue
        chunks = re.split(r"\{\d+\}", source)
        if not any(chunks):
            continue
        pattern = re.compile("(.*?)".join(re.escape(c) for c in chunks), re.DOTALL)
        patterns.append((pattern, fields, target))
    return patterns


def tr(text: str) -> str:
    if LANG != "en" or not isinstance(text, str) or not text:
        return text
    from .i18n_en import EN

    if text in EN:
        return EN[text]
    for pattern, fields, target in _templates():
        match = pattern.fullmatch(text)
        if match:
            values = dict(zip(fields, match.groups()))
            return re.sub(r"\{(\d+)\}", lambda m: tr(values[m.group(1)]), target)
    return text


def translated_items(items):
    return [tr(item) for item in items]


class KeyComboBox(QtWidgets.QComboBox):
    """Anzeige übersetzen, den ursprünglichen Wert unabhängig davon verfügbar halten."""

    KEY_ROLE = QtCore.Qt.ItemDataRole.UserRole + 1

    def addItem(self, text, userData=None):
        index = self.count()
        super().addItem(tr(text), text if userData is None else userData)
        self.setItemData(index, text, self.KEY_ROLE)

    def addItems(self, texts):
        for text in texts:
            self.addItem(text)

    def currentText(self):
        index = self.currentIndex()
        displayed = super().currentText()
        if index < 0 or (self.isEditable() and displayed != self.itemText(index)):
            return displayed
        key = self.itemData(index, self.KEY_ROLE)
        return key if key is not None else displayed

    def setCurrentText(self, text):
        index = self.findData(text, self.KEY_ROLE)
        if index >= 0:
            self.setCurrentIndex(index)
            if self.isEditable():
                self.setEditText(self.itemText(index))
            return
        super().setCurrentText(text if self.isEditable() else tr(text))


def translate_tree(root: QtWidgets.QWidget) -> None:
    """Übersetze bereits vorhandene Anzeigeelemente eines Fensters."""
    if LANG != "en":
        return
    for w in [root, *root.findChildren(QtWidgets.QWidget)]:
        if isinstance(w, (QtWidgets.QAbstractButton, QtWidgets.QLabel)):
            w.setText(tr(w.text()))
        elif isinstance(w, QtWidgets.QMenu):
            w.setTitle(tr(w.title()))
        elif isinstance(w, QtWidgets.QGroupBox):
            w.setTitle(tr(w.title()))
        elif isinstance(w, QtWidgets.QTabWidget):
            for i in range(w.count()):
                w.setTabText(i, tr(w.tabText(i)))
        elif isinstance(w, QtWidgets.QTableWidget):
            for i in range(w.columnCount()):
                if item := w.horizontalHeaderItem(i):
                    item.setText(tr(item.text()))
        elif isinstance(w, QtWidgets.QListWidget):
            for i in range(w.count()):
                w.item(i).setText(tr(w.item(i).text()))
                w.item(i).setToolTip(tr(w.item(i).toolTip()))
        elif isinstance(w, QtWidgets.QLineEdit):
            w.setPlaceholderText(tr(w.placeholderText()))
        elif isinstance(w, QtWidgets.QAbstractSpinBox):
            w.setSpecialValueText(tr(w.specialValueText()))
            if hasattr(w, "suffix"):
                w.setSuffix(tr(w.suffix()))
        if w.windowTitle():
            w.setWindowTitle(tr(w.windowTitle()))
        if w.toolTip():
            w.setToolTip(tr(w.toolTip()))
    for a in root.findChildren(QtGui.QAction):
        a.setText(tr(a.text()))
        a.setToolTip(tr(a.toolTip()))
