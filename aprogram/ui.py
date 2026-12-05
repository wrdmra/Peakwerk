"""Kleine Bausteine der Oberfläche: aufklappbare Abschnitte des Inspektors, Zeilen, Hinweise, Ablagefläche."""

from __future__ import annotations

from PySide6 import QtCore, QtWidgets


class Section(QtWidgets.QWidget):
    """Abschnitt im Inspektor: Überschrift zum Auf- und Zuklappen, darunter der Inhalt."""

    def __init__(self, title: str, body: QtWidgets.QWidget | QtWidgets.QLayout, open_: bool = True) -> None:
        super().__init__()
        self.head = QtWidgets.QToolButton(text=title.replace("&", "&&"), checkable=True, checked=open_)
        self.head.setObjectName("sectionHead")
        self.head.setToolButtonStyle(QtCore.Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self.head.setSizePolicy(QtWidgets.QSizePolicy.Policy.Expanding, QtWidgets.QSizePolicy.Policy.Fixed)
        if isinstance(body, QtWidgets.QLayout):
            w = QtWidgets.QWidget()
            w.setLayout(body)
            body = w
        self.body = body
        body.layout().setContentsMargins(0, 2, 0, 10)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(0)
        lay.addWidget(self.head)
        lay.addWidget(body)
        self.head.toggled.connect(self._toggle)
        self._toggle(open_)

    def _toggle(self, on: bool) -> None:
        self.head.setArrowType(QtCore.Qt.ArrowType.DownArrow if on else QtCore.Qt.ArrowType.RightArrow)
        self.body.setVisible(on)


def inspector(*sections: QtWidgets.QWidget, width: int = 300) -> QtWidgets.QScrollArea:
    """Schmale rechte Spalte: Abschnitte untereinander, bei Bedarf scrollbar."""
    inner = QtWidgets.QWidget()
    inner.setObjectName("inspector")
    lay = QtWidgets.QVBoxLayout(inner)
    lay.setContentsMargins(12, 8, 12, 8)
    lay.setSpacing(4)
    for s in sections:
        lay.addWidget(s)
    lay.addStretch(1)
    area = QtWidgets.QScrollArea()
    area.setObjectName("inspectorArea")
    area.setWidget(inner)
    area.setWidgetResizable(True)
    area.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
    # feste Breite: aufklappende Abschnitte dürfen die Spalte nicht verbreitern; Zahlenfelder und Listen
    # teilen sich den Platz, statt mit ihrer Wunschbreite (größter Wert) herauszuragen
    for w in inner.findChildren(QtWidgets.QAbstractSpinBox) + inner.findChildren(QtWidgets.QComboBox):
        w.setMinimumWidth(48)
        w.setSizePolicy(QtWidgets.QSizePolicy.Policy.Ignored, w.sizePolicy().verticalPolicy())
    area.setFixedWidth(width)
    return area


def row(*items, stretch_last: bool = False) -> QtWidgets.QHBoxLayout:
    """Waagrechte Zeile; Strings werden zu Beschriftungen."""
    lay = QtWidgets.QHBoxLayout()
    lay.setContentsMargins(0, 0, 0, 0)
    for i, it in enumerate(items):
        if isinstance(it, str):
            it = QtWidgets.QLabel(it)
        if isinstance(it, QtWidgets.QLayout):
            lay.addLayout(it)
        else:
            lay.addWidget(it, 1 if stretch_last and i == len(items) - 1 else 0)
    if not stretch_last:
        lay.addStretch(1)
    return lay


def column(*items, margins: tuple[int, int, int, int] = (0, 0, 0, 0)) -> QtWidgets.QWidget:
    """Senkrechte Seite (für Reiter): Widgets und Layouts untereinander."""
    w = QtWidgets.QWidget()
    lay = QtWidgets.QVBoxLayout(w)
    lay.setContentsMargins(*margins)
    for it in items:
        if isinstance(it, str):
            it = muted(it)
        if isinstance(it, QtWidgets.QLayout):
            lay.addLayout(it)
        else:
            lay.addWidget(it)
    return w


def muted(text: str) -> QtWidgets.QLabel:
    """Leiser Hinweistext."""
    lab = QtWidgets.QLabel(text)
    lab.setObjectName("muted")
    lab.setWordWrap(True)
    return lab


def button(text: str, fn, tip: str = "", primary: bool = False) -> QtWidgets.QPushButton:
    b = QtWidgets.QPushButton(text)
    b.clicked.connect(lambda _=False: fn())
    if tip:
        b.setToolTip(tip)
    if primary:
        b.setProperty("primary", True)
    return b


def drop_hint(text: str, open_fn) -> QtWidgets.QWidget:
    """Leere Liste: große Ablagefläche mit Hinweis und Öffnen-Knopf."""
    w = QtWidgets.QFrame()
    w.setObjectName("dropHint")
    lay = QtWidgets.QVBoxLayout(w)
    lay.addStretch(1)
    t = QtWidgets.QLabel(text)
    t.setObjectName("dropTitle")
    t.setWordWrap(True)
    t.setAlignment(QtCore.Qt.AlignmentFlag.AlignCenter)
    lay.addWidget(t)
    sub = muted("oder")
    sub.setAlignment(QtCore.Qt.AlignmentFlag.AlignCenter)
    lay.addWidget(sub)
    lay.addWidget(button("Ordner wählen …", open_fn), 0, QtCore.Qt.AlignmentFlag.AlignHCenter)
    lay.addStretch(2)
    return w
