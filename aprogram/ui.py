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


def inspector(*sections: QtWidgets.QWidget, width: int = 310) -> QtWidgets.QScrollArea:
    """Schmale rechte Spalte: Abschnitte untereinander, bei Bedarf scrollbar."""
    inner = QtWidgets.QWidget()
    inner.setObjectName("inspector")
    lay = QtWidgets.QVBoxLayout(inner)
    lay.setContentsMargins(16, 10, 16, 12)
    lay.setSpacing(6)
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


def write_pdf(path, plot, body: str, title: str) -> None:
    """A4-PDF: Überschrift, Datum, Bild des Plots, danach ``body`` (HTML)."""
    write_report(path, title, "", [("", plot, body)])


def write_report(path, title: str, intro: str, sections: list[tuple[str, object, str]]) -> None:
    """A4-PDF aus Abschnitten (Überschrift, Plot oder None, HTML): Kopf mit Datum, ``intro`` (HTML), dann je
    Abschnitt Überschrift, Bild des Plots und Text."""
    import datetime
    import html

    import pyqtgraph.exporters as ex
    from PySide6 import QtGui

    doc = QtGui.QTextDocument()
    parts = [f"<h2>{html.escape(title)}</h2><p>Erstellt {datetime.datetime.now():%d.%m.%Y %H:%M} mit aprogram</p>",
             intro]
    for k, (head, plot, body) in enumerate(sections):
        img = ""
        if plot is not None:
            e = ex.ImageExporter(plot.getPlotItem())
            e.parameters()["width"] = 1800
            doc.addResource(QtGui.QTextDocument.ResourceType.ImageResource, QtCore.QUrl(f"plot{k}.png"),
                            e.export(toBytes=True))
            img = f"<p><img src='plot{k}.png' width='1000'></p>"
        # ab dem zweiten Abschnitt neue Seite: sonst steht die Überschrift unten, das Bild auf der nächsten Seite
        brk = " style='page-break-before: always'" if k else ""
        parts.append((f"<h3{brk}>{html.escape(head)}</h3>" if head else "") + img + body)
    doc.setHtml("".join(parts))
    w = QtGui.QPdfWriter(str(path))
    w.setPageSize(QtGui.QPageSize(QtGui.QPageSize.PageSizeId.A4))
    w.setResolution(150)
    w.setPageMargins(QtCore.QMarginsF(15, 15, 15, 15), QtGui.QPageLayout.Unit.Millimeter)
    doc.setPageSize(QtCore.QSizeF(w.width(), w.height()))
    doc.print_(w)


def html_table(t: QtWidgets.QTableWidget, n: int = 1000) -> str:
    """Tabelle als HTML (höchstens ``n`` Zeilen) für PDF-Berichte."""
    import html

    th = "".join(f"<th align='left'>{html.escape(t.horizontalHeaderItem(c).text())}</th>" for c in range(t.columnCount()))
    tr = "".join("<tr>" + "".join(f"<td>{html.escape(t.item(r, c).text() if t.item(r, c) else '')}</td>"
                                  for c in range(t.columnCount())) + "</tr>" for r in range(min(n, t.rowCount())))
    return f"<table border='1' cellspacing='0' cellpadding='3' width='100%'><tr>{th}</tr>{tr}</table>"


def badge_icon(text: str, bg: str, fg: str, size: int = 22) -> "QtGui.QIcon":
    """Kleines Kürzel-Symbol (abgerundetes Quadrat in Pastellfarbe) für die Seitenleiste; doppelte Auflösung für HiDPI."""
    from PySide6 import QtGui

    pm = QtGui.QPixmap(2 * size, 2 * size)
    pm.fill(QtCore.Qt.GlobalColor.transparent)
    p = QtGui.QPainter(pm)
    p.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing)
    p.setPen(QtCore.Qt.PenStyle.NoPen)
    p.setBrush(QtGui.QColor(bg))
    p.drawRoundedRect(QtCore.QRectF(0, 0, 2 * size, 2 * size), 12, 12)
    f = QtGui.QFont(["Segoe UI Variable Text", "Segoe UI"])
    f.setPixelSize(int(2 * size * (0.5 if len(text) < 3 else 0.4)))
    f.setWeight(QtGui.QFont.Weight.DemiBold)
    p.setFont(f)
    p.setPen(QtGui.QColor(fg))
    p.drawText(pm.rect(), QtCore.Qt.AlignmentFlag.AlignCenter, text)
    p.end()
    pm.setDevicePixelRatio(2)
    return QtGui.QIcon(pm)
