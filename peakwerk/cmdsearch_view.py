"""Befehlssuche: Eingabefeld mit Trefferliste über Menübefehle, Methoden und zuletzt geöffnete Dateien."""

from __future__ import annotations

from PySide6 import QtCore, QtGui, QtWidgets

from . import cmdsearch, i18n, style
from .i18n import tr
from .i18n_en import EN

Key = QtCore.Qt.Key


def _both(text: str, reverse: dict[str, str]) -> tuple[str, ...]:
    """Angezeigter Text plus die andere Sprache (im englischen Betrieb steht im Menü nur noch Englisch)."""
    other = reverse.get(text) if i18n.LANG == "en" else EN.get(text)
    return (text, other) if other and other != text else (text,)


def _keys(seq: QtGui.QKeySequence) -> str:
    s = seq.toString(QtGui.QKeySequence.SequenceFormat.PortableText)
    return s if i18n.LANG == "en" else s.replace("Ctrl", "Strg").replace("Shift", "Umschalt")


def entries(win, skip=None) -> list[cmdsearch.Entry]:
    """Aus dem echten Menü und der Seitenleiste des Hauptfensters; ``skip`` ist die Suche selbst."""
    reverse = {v: k for k, v in EN.items()}
    out: list[cmdsearch.Entry] = []

    def walk(menu: QtWidgets.QMenu, path: tuple[str, ...], enabled: bool) -> None:
        for a in menu.actions():
            if a.isSeparator() or not a.isVisible() or a is skip:
                continue
            on = enabled and a.isEnabled()
            if sub := a.menu():
                walk(sub, (*path, a.text()), on)
                continue
            label = a.text().replace("&&", "&")
            if a.isCheckable() and a.isChecked():
                label += "  √"
            out.append(cmdsearch.Entry(label, " › ".join(path), _both(a.text(), reverse),
                                       tuple(n for p in path for n in _both(p, reverse)),
                                       _keys(a.shortcut()), on, a.trigger))

    walk(win.menu, (), True)
    group, number = "", 0
    for row in range(win.nav.count()):
        it = win.nav.item(row)
        view = it.data(QtCore.Qt.ItemDataRole.UserRole)
        if view < 0:
            group = it.text()
            continue
        number += 1
        sub = win._subtitles.get(view, "")
        out.append(cmdsearch.Entry(
            it.text(), tr("Methode"), _both(it.text(), reverse),
            (*_both(sub, reverse), "Methode Reiter wechseln", "method tab switch", group),
            _keys(QtGui.QKeySequence(f"Ctrl+{number}")) if number <= 9 else "", True,
            lambda it=it: (win.nav.setCurrentItem(it), win._leave_start())))
    out.append(cmdsearch.Entry(tr("Startseite"), "", ("Startseite", "Start page"), (), _keys(
        QtGui.QKeySequence("Ctrl+0")), True, win.show_start))
    return out


class CommandSearch(QtWidgets.QDialog):
    def __init__(self, win, items: list[cmdsearch.Entry]) -> None:
        super().__init__(win)
        self.setWindowTitle(tr("Befehl suchen"))
        self.resize(640, 440)
        self.entries, self.hits, self.chosen = items, [], None
        self.edit = QtWidgets.QLineEdit(placeholderText=tr("Befehl, Methode oder Datei eintippen …"))
        self.list = QtWidgets.QTreeWidget()
        self.list.setColumnCount(3)
        self.list.setHeaderHidden(True)
        self.list.setRootIsDecorated(False)
        self.list.setUniformRowHeights(True)
        self.list.setTextElideMode(QtCore.Qt.TextElideMode.ElideMiddle)  # lange Dateipfade
        head = self.list.header()
        head.setStretchLastSection(False)
        head.setSectionResizeMode(0, QtWidgets.QHeaderView.ResizeMode.Stretch)
        head.setSectionResizeMode(1, QtWidgets.QHeaderView.ResizeMode.ResizeToContents)
        head.setSectionResizeMode(2, QtWidgets.QHeaderView.ResizeMode.ResizeToContents)
        lay = QtWidgets.QVBoxLayout(self)
        lay.addWidget(self.edit)
        lay.addWidget(self.list, 1)
        self.edit.textChanged.connect(self._fill)
        self.edit.returnPressed.connect(self._run)
        self.list.itemClicked.connect(lambda *_: self._run())
        self.list.itemActivated.connect(lambda *_: self._run())
        self.edit.installEventFilter(self)
        self._fill("")
        self.edit.setFocus()

    def _fill(self, text: str) -> None:
        self.hits = cmdsearch.search(self.entries, text)
        self.list.clear()
        for e in self.hits:
            row = QtWidgets.QTreeWidgetItem([e.label, e.path, e.keys])
            row.setToolTip(0, e.label)
            for c in range(3):
                if not e.enabled or c:
                    row.setForeground(c, QtGui.QColor(style.MUTED if e.enabled else "#b0b0b0"))
            if not e.enabled:
                row.setToolTip(0, tr("Zurzeit nicht ausführbar"))
            self.list.addTopLevelItem(row)
        if self.hits:
            self.list.setCurrentItem(self.list.topLevelItem(0))

    def eventFilter(self, obj, event) -> bool:
        if obj is self.edit and event.type() == QtCore.QEvent.Type.KeyPress and event.key() in (
                Key.Key_Up, Key.Key_Down, Key.Key_PageUp, Key.Key_PageDown):
            QtWidgets.QApplication.sendEvent(self.list, event)
            return True
        return super().eventFilter(obj, event)

    def _run(self) -> None:
        """Nur vormerken: ausgeführt wird erst nach dem Schließen, damit kein Dialog im Dialog entsteht."""
        i = self.list.indexOfTopLevelItem(self.list.currentItem())
        if self.chosen is None and 0 <= i < len(self.hits) and self.hits[i].enabled:
            self.chosen = self.hits[i]
            self.accept()
