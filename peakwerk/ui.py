"""Kleine Bausteine der Oberfläche: aufklappbare Abschnitte des Inspektors, Zeilen, Hinweise, Ablagefläche."""

from __future__ import annotations

import datetime
from .i18n import tr, KeyComboBox
from . import marks

from PySide6 import QtCore, QtGui, QtWidgets


def settings() -> QtCore.QSettings:
    """Einstellungen (zuletzt geöffnet, Ordner, Seitenleisten). Format über QSettings.setDefaultFormat: im Programm
    die Registry, in den Tests eine Datei im Testordner (tests/conftest.py), damit Tests nichts Echtes ändern."""
    return QtCore.QSettings(QtCore.QSettings.defaultFormat(), QtCore.QSettings.Scope.UserScope, "peakwerk", "peakwerk")


_workers = 0  # laufende Hintergrundfäden (nur vom Oberflächen-Thread gezählt)


def when_finished(alive, then=None) -> None:
    """Vor dem Start jedes Hintergrundfadens aufrufen: solange ``alive()`` gilt, ruht die zyklische
    Speicherbereinigung, danach folgt ``then()`` im Oberflächen-Thread. Liefe sie im Faden, gäbe sie Qt-Objekte
    außerhalb des Oberflächen-Threads frei und das Programm bliebe stehen."""
    import gc

    global _workers

    def poll() -> None:
        global _workers
        if alive():
            return
        timer.stop()
        timer.deleteLater()
        _workers -= 1
        if not _workers:
            gc.enable()
        if then is not None:
            then()

    timer = QtCore.QTimer(QtCore.QCoreApplication.instance())
    timer.timeout.connect(poll)
    _workers += 1
    gc.disable()
    timer.start(20)


def background(owner: QtCore.QObject, work, done) -> None:
    """``work()`` in einem Thread, ``done(Ergebnis oder Ausnahme)`` danach im Oberflächen-Thread. Ist ``owner``
    inzwischen geschlossen und gelöscht, verfällt das Ergebnis still (nichts wird mehr geschrieben)."""
    import threading

    from shiboken6 import isValid

    result = []

    def run() -> None:
        try:
            result.append(work())
        except Exception as e:  # noqa: BLE001 – geht als Ergebnis an done
            result.append(e)

    def finish() -> None:
        if result and isValid(owner):
            done(result[0])
        _ = work  # hier festgehalten, damit nie der Faden die letzte Referenz auf ein Widget fallen lässt

    thread = threading.Thread(target=run, daemon=True)
    when_finished(thread.is_alive, finish)
    thread.start()


def axis_combo(view, items: dict, slot, tip: str = "") -> QtWidgets.QComboBox:
    """Auswahl einer Achsengröße bzw. -einheit: ``currentData()`` ist der Schlüssel aus ``items`` (Schlüssel →
    Beschriftung). Stellt der Nutzer selbst um, gilt ``view.axes_by_user``."""
    w = QtWidgets.QComboBox()
    for key, label in items.items():
        w.addItem(tr(label), key)
    # lange Einträge dürfen die Seitenleiste nicht verbreitern; die aufgeklappte Liste zeigt sie ganz
    w.setSizeAdjustPolicy(w.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
    w.setMinimumContentsLength(8)
    w.setToolTip(tr(tip))
    w.currentIndexChanged.connect(lambda _: slot())
    w.activated.connect(lambda _: set_by_user(view, True))
    return w


def set_by_user(view, by_user: bool) -> None:
    view.axes_by_user = by_user
    if button := getattr(view, "auto_axes_button", None):
        button.setVisible(by_user)


def auto_button(view) -> QtWidgets.QPushButton:
    """„Achsen automatisch“: nimmt die eigene Wahl zurück; dann gelten wieder Datei bzw. Vorgabe. Nur sichtbar, wenn
    selbst gewählt wurde."""
    def reset():
        set_by_user(view, False)
        _apply_axes(view)

    view.auto_axes_button = w = button("Achsen automatisch", reset,
                                       "Achsen wieder nach der Kopfzeile der Datei bzw. der Vorgabe wählen")
    w.setVisible(view.axes_by_user)
    return w


def _apply_axes(view) -> None:
    for name, key in zip(("x_axis", "y_axis"), getattr(view, "file_axes_keys", (None, None))):
        combo = getattr(view, name, None)
        if combo is None:
            continue
        free = [i for i in range(combo.count()) if combo.model().item(i).isEnabled()]
        i = -1 if key is None else combo.findData(key)
        combo.setCurrentIndex(i if i in free else free[0])


def file_axes(view, x: str | None = None, y: str | None = None) -> None:
    """Nach dem Öffnen: Achsen passend zur Datei (None = Vorgabe), solange der Nutzer nicht selbst gewählt hat."""
    view.file_axes_keys = (x, y)
    if button := getattr(view, "auto_axes_button", None):
        button.setVisible(view.axes_by_user)
    if not view.axes_by_user:
        _apply_axes(view)


def head_note(path, spalten=None) -> str:
    """Zeile für die Dateikarte: was aus der Kopfzeile erkannt wurde; "" ohne (erkannten) Kopf."""
    from . import tabelle

    if tabelle.lookup(path):
        return ""
    found = [s.label for s in (tabelle.kopf(path) if spalten is None else spalten) if s.q]
    if not found:
        return ""
    return "<br>" + tr("Kopfzeile: {a}").format(a=breakable(", ".join(found[:3]).replace("<", "&lt;")))


def set_available(combo, reasons: dict) -> None:
    """Einträge mit Grund in ``reasons`` (Schlüssel → Text) sind gesperrt, der Tooltip nennt den Grund. War einer
    davon gewählt, gilt wieder die Vorgabe (erster freier Eintrag)."""
    for i in range(combo.count()):
        why = reasons.get(combo.itemData(i))
        combo.model().item(i).setEnabled(not why)
        combo.setItemData(i, tr(why) if why else None, QtCore.Qt.ItemDataRole.ToolTipRole)
    if not combo.model().item(combo.currentIndex()).isEnabled():
        combo.blockSignals(True)
        combo.setCurrentIndex(next(i for i in range(combo.count()) if combo.model().item(i).isEnabled()))
        combo.blockSignals(False)


def select_axes(view, x: str | None = None, y: str | None = None) -> None:
    """Größen über den Schlüssel wählen; None, unbekannte und gesperrte Schlüssel bleiben ohne Wirkung."""
    for name, key in (("x_axis", x), ("y_axis", y)):
        combo = getattr(view, name, None)
        i = -1 if combo is None or key is None else combo.findData(key)
        if i >= 0 and combo.model().item(i).isEnabled():
            combo.setCurrentIndex(i)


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


def column_note(path) -> str:
    """Zusatz für die Dateikarte, wenn eine Textdatei mehr Zahlenspalten hat, als gelesen werden; sonst ''."""
    from .ms.core import column_count

    n = column_count(path)
    return "" if n <= 2 else "<br>" + tr("Achtung: {n} Zahlenspalten in der Datei, gelesen wurden nur die ersten "
                                        "beiden.").format(n=n)


def measurement_label(entry: tuple) -> str:
    """Zeile des Auswahldialogs aus (Name, x von, x bis, Punkte, Einheit)."""
    name, x0, x1, n, unit = entry
    if x0 is None:
        return f"{name}  ·  " + tr("nicht lesbar")
    return f"{name}  ·  {x0:.6g}–{x1:.6g} {unit}  ·  " + tr("{n} Punkte").format(n=n)


def choose_measurement(view, path, entries: list[tuple], current: str = "", method: str = "") -> str | None:
    """Auswahl bei mehreren Messungen in einer Datei: Name der zu öffnenden oder ``None`` (abgebrochen oder an
    „Proben vergleichen“ gegeben; das nur mit ``method`` aus ``vergleich.METHODS``)."""
    d = QtWidgets.QDialog(view, windowTitle=tr("Messung wählen"))
    d.setObjectName("measurementDialog")
    lst = QtWidgets.QListWidget()
    for e in entries:
        it = QtWidgets.QListWidgetItem(measurement_label(e))
        it.setData(QtCore.Qt.ItemDataRole.UserRole, e[0])
        lst.addItem(it)
    lst.setCurrentRow(next((i for i, e in enumerate(entries) if e[0] == current), 0))
    buttons = QtWidgets.QDialogButtonBox()
    role = QtWidgets.QDialogButtonBox.ButtonRole
    buttons.addButton(tr("Öffnen"), role.AcceptRole).setDefault(True)
    lst.itemDoubleClicked.connect(lambda _: d.accept())
    window = view.window()
    if method and hasattr(window, "compare"):
        lst.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.ExtendedSelection)
        buttons.addButton(tr("In „Proben vergleichen“"), role.ActionRole).clicked.connect(lambda: d.done(2))
    buttons.addButton(tr("Abbrechen"), role.RejectRole)
    buttons.accepted.connect(d.accept)
    buttons.rejected.connect(d.reject)
    lay = QtWidgets.QVBoxLayout(d)
    head = QtWidgets.QLabel(tr("{a}: {n} Messungen in der Datei").format(a=breakable(path.name), n=len(entries)))
    head.setWordWrap(True)
    lay.addWidget(head)
    lay.addWidget(lst)
    lay.addWidget(buttons)
    d.resize(520, 320)
    result = d.exec()
    d.deleteLater()
    if result == 2:  # mehrere in den Vergleich; ohne Markierung die aktuelle Zeile
        items = lst.selectedItems() or [lst.currentItem()]
        window.compare(method, [path], [it.data(QtCore.Qt.ItemDataRole.UserRole) for it in items])
    return lst.currentItem().data(QtCore.Qt.ItemDataRole.UserRole) if result == 1 else None


def measurement_button(view, core, method: str = "") -> QtWidgets.QPushButton:
    """„Messung wählen …“ im Inspektor; ``view`` hat ``path``, ``spectrum`` und ``open_path(path, name)``."""
    def again() -> None:
        name = choose_measurement(view, view.path, core.measurements(view.path), view.spectrum, method)
        if name is not None:
            view.open_path(view.path, name)

    b = button("Messung wählen …", again, "Die Datei enthält mehrere Messungen")
    b.setVisible(False)
    return b


def measurement_note(entries: list[tuple], name: str) -> str:
    """Zusatz für die Dateikarte: welche Messung gezeigt wird und wie viele übergangen sind; "" bei nur einer."""
    if not entries:
        return ""
    names = [e[0] for e in entries]
    shown = name if name in names else names[0]
    return "<br>" + tr("Messung „{a}“ von {m} in der Datei, nicht ausgewertet: {n}.").format(
        a=breakable(shown.replace("<", "&lt;")), m=len(names), n=len(names) - 1)


def breakable(text: str) -> str:
    """Dateinamen in der Seitenleiste umbrechbar machen: Nullbreiten-Leerzeichen nach _ - . / (Qt bricht sonst
    nur an Leerzeichen um, ein langes Wort würde die Spalte verbreitern)."""
    for c in "_-./":
        text = text.replace(c, c + "\u200b")
    return text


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
    # umbrechende Label (Ergebniszeilen mit langen Formeln): Wunschbreite statt Wortbreite, nie breiter als die Spalte
    for lb in inner.findChildren(QtWidgets.QLabel):
        if lb.wordWrap():
            lb.setSizePolicy(QtWidgets.QSizePolicy.Policy.Ignored, lb.sizePolicy().verticalPolicy())
    area.setFixedWidth(width)
    return area


PLOT_SHARE = 0.65  # Anteil des Spektrums an der Höhe, in allen Reitern gleich


def share_plot(s: QtWidgets.QSplitter) -> None:
    """Senkrechte Teilung: oben das Spektrum mit PLOT_SHARE der Höhe, die übrigen sichtbaren Teile (Tabellen,
    Zusatzplots) teilen sich den Rest; beim Vergrößern des Fensters im selben Verhältnis."""
    shown = [k for k in range(1, s.count()) if not s.widget(k).isHidden()]
    rest = (1 - PLOT_SHARE) / max(len(shown), 1)
    share = [PLOT_SHARE] + [rest if k in shown else 0 for k in range(1, s.count())]
    s.setSizes([round(1000 * x) for x in share])
    for k, x in enumerate(share):
        s.setStretchFactor(k, round(100 * x))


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


def choice(options, tip: str = "") -> KeyComboBox:
    """Auswahlliste aus (Schlüssel, Beschriftung); ``currentData()`` liefert den Schlüssel."""
    c = KeyComboBox()
    for key, text in options:
        c.addItem(text, key)
    if tip:
        c.setToolTip(tr(tip))
    return c


def pick(combo: QtWidgets.QComboBox, key: str) -> None:
    """Eintrag mit Schlüssel ``key`` wählen (Sitzung laden), ohne Signal; unbekannt → der erste (Vorgabe)."""
    combo.blockSignals(True)
    combo.setCurrentIndex(max(0, combo.findData(key)))
    combo.blockSignals(False)


def muted(text: str) -> QtWidgets.QLabel:
    """Leiser Hinweistext."""
    lab = QtWidgets.QLabel(text)
    lab.setObjectName("muted")
    lab.setWordWrap(True)
    return lab


class Hint(QtWidgets.QLabel):
    """Hinweiszeile unter der Tabelle: leise, umbrechend, ohne Text unsichtbar (keine Lücke im Layout)."""

    def __init__(self) -> None:
        super().__init__()
        self.setObjectName("muted")
        self.setWordWrap(True)
        self.hide()

    def setText(self, text: str) -> None:
        super().setText(text)
        self.setVisible(bool(text))


def button(text: str, fn, tip: str = "", primary: bool = False) -> QtWidgets.QPushButton:
    b = QtWidgets.QPushButton(text)
    b.clicked.connect(lambda _=False: fn())
    if tip:
        b.setToolTip(tr(tip))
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


def created() -> str:
    """Datumszeile im Berichtskopf, in der Sprache der Oberfläche."""
    now = datetime.datetime.now()
    return tr(f"Erstellt {now:%d.%m.%Y %H:%M} mit Peakwerk")


def write_pdf(path, plot, body: str, title: str) -> None:
    """A4-PDF: Überschrift, Datum, Bild des Plots, danach ``body`` (HTML)."""
    write_report(path, title, "", [("", plot, body)])


def write_report(path, title: str, intro: str, sections: list[tuple[str, object, str]]) -> None:
    """A4-PDF aus Abschnitten (Überschrift, Plot oder None, HTML): Kopf mit Datum, ``intro`` (HTML), dann je
    Abschnitt Überschrift, Bild des Plots und Text."""
    import html

    import re

    from . import abbildung

    # Titel und Zwischenüberschriften des Probenberichts kommen deutsch aus dem Hauptfenster
    intro = re.sub(r"<h3>(.*?)</h3>", lambda m: f"<h3>{tr(m[1])}</h3>", intro)
    doc = QtGui.QTextDocument()
    parts = [f"<h2>{html.escape(tr(title))}</h2><p>{html.escape(created())}</p>",
             intro]
    for k, (head, plot, body) in enumerate(sections):
        img = ""
        if plot is not None:
            if isinstance(plot, QtGui.QImage):  # fertiges Bild (Strukturbild)
                data = plot
            else:
                data = abbildung.bild(plot.getPlotItem(), 170)
            doc.addResource(QtGui.QTextDocument.ResourceType.ImageResource, QtCore.QUrl(f"plot{k}.png"), data)
            img = f"<p><img src='plot{k}.png' width='1000'></p>"
        # ab dem zweiten Abschnitt neue Seite: sonst steht die Überschrift unten, das Bild auf der nächsten Seite
        brk = " style='page-break-before: always'" if k else ""
        parts.append((f"<h3{brk}>{html.escape(tr(head))}</h3>" if head else "") + img + body)
    doc.setHtml("".join(parts))
    save_pdf(doc, path)


def save_pdf(doc: QtGui.QTextDocument, path) -> None:
    """Erst nach erfolgreichem PDF-Export die bisherige Datei ersetzen."""
    out = QtCore.QSaveFile(str(path))
    if not out.open(QtCore.QIODevice.OpenModeFlag.WriteOnly):
        raise OSError(f"{path}: {out.errorString()}")
    w = QtGui.QPdfWriter(out)
    w.setPageSize(QtGui.QPageSize(QtGui.QPageSize.PageSizeId.A4))
    w.setResolution(150)
    w.setPageMargins(QtCore.QMarginsF(15, 15, 15, 15), QtGui.QPageLayout.Unit.Millimeter)
    # Selbst zeichnen statt doc.print_: nur so speichert Qt Diagramme verlustfrei statt als JPEG (unscharfe Linien)
    from . import reporthead
    from .reporthead_view import PdfHead
    template = reporthead.active()
    head = PdfHead(template, w.width(), w.height()) if reporthead.lines(template) or reporthead.footer(template, 1, 1) or template.logo_path else None
    height = w.height() - (head.top + head.bottom if head else 0)
    doc.setPageSize(QtCore.QSizeF(w.width(), height))
    painter = QtGui.QPainter(w)
    painter.setRenderHint(QtGui.QPainter.RenderHint.LosslessImageRendering)
    ctx = QtGui.QAbstractTextDocumentLayout.PaintContext()
    ctx.palette.setColor(QtGui.QPalette.ColorRole.Text, QtGui.QColor("black"))  # wie print_, auch im dunklen Modus
    for page in range(doc.pageCount()):
        if page:
            w.newPage()
        if head:
            head.draw(painter, page + 1, doc.pageCount())
        top = page * height
        painter.save()
        painter.translate(0, (head.top if head else 0) - top)
        ctx.clip = QtCore.QRectF(0, top, w.width(), height)
        painter.setClipRect(ctx.clip)
        doc.documentLayout().draw(painter, ctx)
        painter.restore()
    painter.end()
    del w
    if not out.pos() or not out.commit():
        raise OSError(f"{path}: {out.errorString()}")


def html_table(t: QtWidgets.QTableWidget, n: int = 1000) -> str:
    """Tabelle als HTML (höchstens ``n`` Zeilen) für PDF-Berichte."""
    import html

    th = "".join(f"<th align='left'>{html.escape(tr(t.horizontalHeaderItem(c).text()))}</th>" for c in range(t.columnCount()))
    body = "".join("<tr>" + "".join(f"<td>{html.escape(tr(t.item(r, c).text() if t.item(r, c) else ''))}</td>"
                                  for c in range(t.columnCount())) + "</tr>" for r in range(min(n, t.rowCount())))
    return f"<table border='1' cellspacing='0' cellpadding='3' width='100%'><tr>{th}</tr>{body}</table>"


def badge_icon(text: str, bg: str, fg: str, size: int = 22) -> "QtGui.QIcon":
    """Kleines Kürzel-Symbol (abgerundetes Quadrat in Pastellfarbe) für die Seitenleiste; doppelte Auflösung für HiDPI."""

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


def exp_text() -> QtWidgets.QLabel:
    """Text der Experimentalzeile: bricht um, lässt sich markieren (``text()``/``setText()`` wie ein Eingabefeld)."""
    lab = QtWidgets.QLabel()
    lab.setObjectName("expText")
    lab.setWordWrap(True)
    lab.setTextFormat(QtCore.Qt.TextFormat.PlainText)
    lab.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
    lab.setMinimumWidth(200)
    return lab


def exp_card(text: QtWidgets.QLabel, copy_fn, *extra: QtWidgets.QWidget, title: str = "Experimentalteil") -> QtWidgets.QFrame:
    """Karte mit kleiner Überschrift, Kopieren-Knopf (und weiteren Knöpfen) und dem Text darunter."""
    card = QtWidgets.QFrame()
    card.setObjectName("expCard")
    head = QtWidgets.QLabel(tr(title).upper())
    head.setObjectName("cardTitle")
    copy = button("Kopieren", lambda: QtWidgets.QApplication.clipboard().setText(copy_fn()), "In die Zwischenablage")
    for b in (copy, *extra):
        if isinstance(b, QtWidgets.QPushButton):
            b.setProperty("ghost", True)
    lay = QtWidgets.QVBoxLayout(card)
    lay.setContentsMargins(14, 8, 8, 12)
    lay.setSpacing(2)
    top = QtWidgets.QHBoxLayout()
    top.addWidget(head)
    top.addStretch(1)
    for b in (*extra, copy):
        top.addWidget(b)
    lay.addLayout(top)
    lay.addWidget(text)
    return card


class Metrics(QtWidgets.QWidget):
    """Kennzahlen als Kacheln nebeneinander: kleine Beschriftung, darunter der Wert (optional mit Farbpunkt)."""

    def __init__(self) -> None:
        super().__init__()
        self.lay = QtWidgets.QHBoxLayout(self)
        self.lay.setContentsMargins(0, 0, 0, 0)
        self.lay.setSpacing(8)
        self.hide()

    def set(self, items: list[tuple[str, str] | tuple[str, str, str]]) -> None:
        """``items``: (Beschriftung, Wert) oder (Beschriftung, Wert, Farbe des Punkts)."""
        self.items = list(items)
        while self.lay.count():
            it = self.lay.takeAt(0)
            if it.widget():
                it.widget().deleteLater()
        for item in items:
            tile = QtWidgets.QFrame()
            tile.setObjectName("metric")
            v = QtWidgets.QVBoxLayout(tile)
            v.setContentsMargins(12, 8, 12, 8)
            v.setSpacing(1)
            cap = QtWidgets.QLabel(tr(item[0]))
            cap.setObjectName("metricLabel")
            val = QtWidgets.QLabel(tr(item[1]))
            val.setObjectName("metricValue")
            v.addWidget(cap)
            if len(item) > 2:
                kind = marks.BY_COLOR.get(item[2])  # Befundfarbe: Zeichen im Punkt (sonst z. B. Emissionsfarbe)
                dot = QtWidgets.QLabel(marks.MARKS[kind] if kind else "")
                dot.setFixedSize(14, 14)
                dot.setAlignment(QtCore.Qt.AlignmentFlag.AlignCenter)
                dot.setStyleSheet(f"background: {item[2]}; border-radius: 7px; border: 1px solid rgba(0,0,0,0.12);"
                                  "color: white; font-size: 8pt; font-weight: bold;")
                r = row(dot, val)
                r.setSpacing(6)
                v.addLayout(r)
            else:
                v.addWidget(val)
            self.lay.addWidget(tile)
        self.lay.addStretch(1)
        self.setVisible(bool(items))

    def text(self) -> str:
        """Kacheln als eine Zeile, z. B. für PDF-Berichte."""
        return "; ".join(f"{tr(i[0])}: {tr(i[1])}" for i in getattr(self, "items", []))


# ------------------------------------------------------------ Tabellen kopieren und nach Excel


def table_content(t: QtWidgets.QTableView, selection: bool = True) -> tuple[list[str] | None, list[list[str]], bool]:
    """(Kopfzeile, Zeilen, nur_bearbeitbar) der sichtbaren Zellen; mit ``selection`` nur die Auswahl, falls es eine
    gibt. ``nur_bearbeitbar``: alle erfassten Zellen lassen sich ändern (Eingabetabelle)."""
    m = t.model()
    rows = [r for r in range(m.rowCount()) if not t.isRowHidden(r)]
    cols = [c for c in range(m.columnCount()) if not t.isColumnHidden(c)]
    chosen = {(i.row(), i.column()) for i in t.selectedIndexes()} if selection else set()
    if chosen:
        rows = [r for r in rows if any((r, c) in chosen for c in cols)]
        cols = [c for c in cols if any((r, c) in chosen for r in rows)]

    def text(r: int, c: int) -> str:
        if chosen and (r, c) not in chosen:
            return ""
        index = m.index(r, c)
        if (w := t.indexWidget(index)) is not None:
            get = getattr(w, "currentText", None) or getattr(w, "text", None)
            return get() if get else ""
        value = index.data()
        return "" if value is None else str(value)

    def title(i: int, side) -> str:
        value = m.headerData(i, side)
        return "" if value is None else str(value)

    editable = (t.editTriggers() != QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers
                and all(m.flags(m.index(r, c)) & QtCore.Qt.ItemFlag.ItemIsEditable for r in rows for c in cols))
    head = None if t.horizontalHeader().isHidden() else [title(c, QtCore.Qt.Orientation.Horizontal) for c in cols]
    body = [[text(r, c) for c in cols] for r in rows]
    # beschriftete Zeilenköpfe (Matrizen) gehören dazu, bloße Zeilennummern nicht
    vertical = getattr(t, "verticalHeaderItem", None)
    if not t.verticalHeader().isHidden() and vertical and any(vertical(r) for r in rows):
        body = [[title(r, QtCore.Qt.Orientation.Vertical), *row_] for r, row_ in zip(rows, body)]
        head = ["", *head] if head is not None else None
    return head, body, editable


def table_mime(head: list[str] | None, rows: list[list[str]], decimal: str) -> QtCore.QMimeData:
    """HTML (Word, Excel) und TSV. Zahlen mit ``decimal`` und echtem Minus; alles andere ist als Text
    gekennzeichnet, damit Excel weder Formeln noch Datumswerte daraus macht."""
    import html

    from . import xlsx

    def cell(v: str) -> tuple[str, str]:
        z = xlsx.zahl(v)
        if z is None or ("," in v and decimal != ","):  # „1,234“ läse ein Excel mit Dezimalpunkt als 1234
            return v, "\\@"
        return z[0].replace(".", decimal), xlsx.zahlformat(z[1], z[2]).replace(".", "\\.")

    def plain(v: str, fmt: str) -> str:
        v = " ".join(v.split("\t")).replace("\r", " ").replace("\n", " ")
        return "'" + v if fmt == "\\@" and v.startswith(("=", "+", "-", "@")) else v

    cells = [[cell(v) for v in r] for r in rows]
    heads = [(v, "\\@") for v in head] if head is not None else None
    lines = ([heads] if heads else []) + cells
    out = []
    for i, r in enumerate(lines):
        tag = "th" if heads and not i else "td"
        out.append("<tr>" + "".join(
            f"<{tag} align='left' style='mso-number-format:\"{f}\"'>{html.escape(v).replace(chr(10), '<br>')}</{tag}>"
            for v, f in r) + "</tr>")
    mime = QtCore.QMimeData()
    mime.setHtml("<html><head><meta charset='utf-8'></head><body><table border='1' cellspacing='0' cellpadding='3' "
                 f"style='border-collapse:collapse'>{''.join(out)}</table></body></html>")
    mime.setText("\n".join("\t".join(plain(v, f) for v, f in r) for r in lines))
    return mime


def copy_table(t: QtWidgets.QTableView, selection: bool = True, split: bool = False) -> None:
    head, rows, editable = table_content(t, selection)
    if not rows and not head:
        return
    selected = selection and bool(t.selectedIndexes())
    clipboard = QtWidgets.QApplication.clipboard()
    if selected and (editable or (len(rows) == 1 and len(rows[0]) == 1)):
        clipboard.setText("\n".join("\t".join(r) for r in rows))  # einzelne Zelle, Eingabeblock: nur die Werte
        return
    if split:
        from . import xlsx

        head, rows = xlsx.split_pm(head, rows)
    clipboard.setMimeData(table_mime(head, rows, QtCore.QLocale.system().decimalPoint()))


def table_menu(t: QtWidgets.QTableView) -> QtWidgets.QMenu:
    menu = QtWidgets.QMenu(t)
    menu.setAttribute(QtCore.Qt.WidgetAttribute.WA_DeleteOnClose)
    menu.addAction(tr("Tabelle kopieren"), lambda: copy_table(t, False))
    if t.selectedIndexes():
        menu.addAction(tr("Auswahl kopieren"), lambda: copy_table(t))
    if any("±" in v for r in table_content(t, False)[1] for v in r):
        menu.addAction(tr("Tabelle kopieren (± in eigenen Spalten)"), lambda: copy_table(t, False, True))
    return menu


def table_event(obj, e) -> bool:
    """Strg+C und Rechtsklick in jeder Tabelle; True, wenn erledigt. Beim Bearbeiten einer Zelle gehen beide an das
    Eingabefeld. Aufruf aus dem Ereignisfilter des Hauptfensters: ein eigener Filter an der Anwendung überlebte das
    Fenster und bekam beim Abbau halb zerstörte Objekte (Absturz 0xc0000374)."""
    kind = e.type()
    if kind in (QtCore.QEvent.Type.KeyPress, QtCore.QEvent.Type.ShortcutOverride):
        if isinstance(obj, QtWidgets.QTableWidget) and e.matches(QtGui.QKeySequence.StandardKey.Copy):
            if kind == QtCore.QEvent.Type.KeyPress:
                copy_table(obj)
            e.accept()
            return True
    elif kind == QtCore.QEvent.Type.ContextMenu and isinstance(obj, QtWidgets.QWidget):
        t = obj.parent()
        if (isinstance(t, QtWidgets.QTableWidget) and obj is t.viewport()
                and t.contextMenuPolicy() == QtCore.Qt.ContextMenuPolicy.DefaultContextMenu and t.rowCount()):
            table_menu(t).popup(e.globalPos())
            return True
    return False


def tab_sheets(view: QtWidgets.QWidget) -> list[tuple[str, list[str], list[list]]]:
    """Excel-Blätter eines Reiters: Kennwerte (Kacheln), seine Tabellen und die gezeichneten Kurven."""
    import pyqtgraph as pg

    from . import xlsx

    sheets = []
    metrics = [[tr(i[0]), tr(i[1])] for w in view.findChildren(Metrics) if not w.isHidden()
               for i in getattr(w, "items", [])]
    if metrics:
        sheets.append((tr("Kennwerte"), [tr("Größe"), tr("Wert")], metrics))
    tables = [t for t in view.findChildren(QtWidgets.QTableWidget) if not t.isHidden() and t.rowCount()]
    for i, t in enumerate(tables, 1):
        head, rows, _ = table_content(t, False)
        head, rows = xlsx.split_pm(head or [], rows)
        sheets.append((f"{tr('Tabelle')} {i}", head, rows))
    curves = []
    for graphics in view.findChildren(pg.GraphicsView):
        if graphics.isHidden():
            continue
        for plot in (i for i in graphics.scene().items() if isinstance(i, pg.PlotItem)):
            titles = []
            for side, fallback in (("bottom", "x"), ("left", "y")):
                axis = plot.getAxis(side)
                unit = f" / {axis.labelUnits}" if axis.labelUnits else ""
                titles.append((axis.labelText or fallback) + unit)
            for item in plot.listDataItems():
                # shortcut: gezeichnete Werte (mit Versatz/Skalierung der Darstellung), Rohdaten je Methode
                # erst, wenn jemand sie braucht
                x, y = item.getOriginalDataset() if isinstance(item, pg.PlotDataItem) else (None, None)
                if x is not None and len(x) > 1:
                    curves.append((item.name() or f"{tr('Kurve')} {len(curves) + 1}", *titles, x, y))
    if curves:
        sheets.append((tr("Kurven"), *xlsx.kurvenblatt(curves)))
    return sheets


def save_xlsx(parent: QtWidgets.QWidget, sheets, name: str = "") -> None:
    """Speicherdialog und Schreiben; Fehler als Meldung."""
    from pathlib import Path

    from . import xlsx

    start = settings().value("export_dir", "") or settings().value("last_dir", "")
    f, _ = QtWidgets.QFileDialog.getSaveFileName(parent, tr("Excel-Datei speichern"),
                                                 str(Path(start) / name) if name else start, "Excel (*.xlsx)")
    if not f:
        return
    try:
        xlsx.write(f if f.lower().endswith(".xlsx") else f + ".xlsx", sheets)
    except (OSError, ValueError) as e:
        QtWidgets.QMessageBox.warning(parent, tr("Exportieren"), tr(str(e)))
