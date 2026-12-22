"""Abbildungen für die Arbeit: Diagramme in Millimeter- und Punktmaßen als SVG, PDF oder PNG ausgeben.

Der Plot am Bildschirm wird dafür kurz umgestellt (Größe, Schrift, Stifte, Farben) und danach vollständig
zurückgesetzt. Gezeichnet wird in Einheiten von etwa 1/96 Zoll. Qt rundet Schriftgrößen auf ganze Pixel; die
Einheit wird deshalb so gewählt, dass die gewünschte Punktgröße genau auf ganze Pixel fällt."""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from html import escape

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtSvg, QtWidgets

# Die Achsen zeichnen über QPicture, das sich an die dpi des Ausgabegeräts anpasst: beim Zeichnen immer 96
GERAET_DPI = 96
# Okabe-Ito (farbfehlsichtig sicher), ohne das blasse Gelb
OKABE_ITO = ("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#000000")
GRAU = ("#000000", "#6a6a6a", "#3c3c3c", "#909090")
LINIEN = (QtCore.Qt.PenStyle.SolidLine, QtCore.Qt.PenStyle.DashLine, QtCore.Qt.PenStyle.DotLine,
          QtCore.Qt.PenStyle.DashDotLine)


@dataclass
class Stil:
    breite: float = 85.0  # mm, ganze Abbildung
    hoehe: float = 60.0  # mm, ganze Abbildung
    schrift: str = "Arial"
    pt: float = 8.0
    linie: float = 0.75  # pt
    dpi: int = 600  # nur PNG
    farben: str = "bildschirm"  # "bildschirm" | "sicher" | "grau"
    legende: bool = True
    marken: bool = True  # Beschriftungen im Bild (Peakzahlen, D10/D50/D90 …)
    spalten: int = 1
    buchstaben: bool = True
    gemeinsam_x: bool = False

    @property
    def px(self) -> int:
        """Schrifthöhe in Zeicheneinheiten."""
        return max(1, round(self.pt * 96 / 72))

    @property
    def einheit(self) -> float:
        """Zeicheneinheiten je Zoll."""
        return 72 * self.px / self.pt

    def schriftart(self) -> QtGui.QFont:
        f = QtGui.QFont(self.schrift)
        f.setPixelSize(self.px)
        return f


def teile(item) -> list:
    """Alle Grafikelemente unter ``item`` (einschließlich)."""
    out = [item]
    for c in item.childItems():
        out += teile(c)
    return out


def plots(item) -> list:
    return [i for i in teile(item) if isinstance(i, pg.PlotItem)]


def anzeige(achse, v: float) -> float:
    """Plotkoordinate → Zahl an der Achse (Einheitenwahl, log)."""
    if achse.logMode:
        v = 10 ** v
    return getattr(achse, "a", 1.0) * v + getattr(achse, "b", 0.0)


def koordinate(achse, w: float) -> float:
    import math

    v = (w - getattr(achse, "b", 0.0)) / getattr(achse, "a", 1.0)
    if achse.logMode:
        if v <= 0:
            raise ValueError("log-Achse: Grenzen müssen größer als 0 sein")
        v = math.log10(v)
    return v


class _Umbau:
    """Merkt sich jede Änderung und nimmt sie in umgekehrter Reihenfolge zurück."""

    def __init__(self) -> None:
        self.zurueck: list = []

    def setze(self, setter, alt, neu) -> None:
        self.zurueck.append(lambda: setter(alt))
        setter(neu)

    def alles_zurueck(self) -> None:
        while self.zurueck:
            self.zurueck.pop()()


def _farbkarte(stil: Stil):
    """Liefert für jede Ausgangsfarbe eine feste Ersatzfarbe samt Linienart (gleiche Farbe bleibt gleich)."""
    karte: dict[int, int] = {}

    def f(c: QtGui.QColor):
        if stil.farben == "bildschirm" or stil.farben == "sicher" and c.hsvSaturationF() < 0.15:
            return c, None  # graue Hilfslinien bleiben grau
        k = karte.setdefault(c.rgb(), len(karte))
        palette = OKABE_ITO if stil.farben == "sicher" else GRAU
        neu = QtGui.QColor(palette[k % len(palette)])
        neu.setAlpha(c.alpha())
        return neu, LINIEN[k % len(LINIEN)] if stil.farben == "grau" else None

    return f


def _stift(alt, stil: Stil, farbe, faktor: float = 1.0, linienart: bool = True):
    """Kopie von ``alt`` mit Linienbreite ``stil.linie`` (kosmetisch: Breite in Zeicheneinheiten)."""
    if alt is None:
        return None
    p = QtGui.QPen(pg.mkPen(alt))
    if p.style() == QtCore.Qt.PenStyle.NoPen:
        return p
    c, art = farbe(p.color())
    p.setColor(c)
    if linienart and art is not None and p.style() == QtCore.Qt.PenStyle.SolidLine:
        p.setStyle(art)
    p.setWidthF(stil.linie * stil.einheit / 72 * faktor)
    p.setCosmetic(True)
    return p


def _pinsel(alt, farbe):
    if alt is None:
        return None
    b = QtGui.QBrush(pg.mkBrush(alt))
    b.setColor(farbe(b.color())[0])
    return b


def _achse(u: _Umbau, a, stil: Stil, k: float) -> None:
    """``k``: Geräteeinheiten je Zeicheneinheit (kosmetische Stifte zählen in Geräteeinheiten)."""
    font = stil.schriftart()
    stil_alt = {k: list(v) if isinstance(v, list) else v for k, v in a.style.items()}  # Listen ändert setStyle in place
    breite = (a.textWidth, a.textHeight)

    def zurueck():
        a.style.update(stil_alt)
        a.textWidth, a.textHeight = breite
        a._adjustSize()
        a.picture = None
        a.update()

    u.zurueck.append(zurueck)
    css, html = dict(a.labelStyle), a.label.toHtml()

    def label():  # zuletzt: setPen schreibt die Beschriftung neu, ursprünglich hatte sie oft noch die alte Farbe
        a.labelStyle = css
        a.label.setHtml(html)
        a.resizeEvent()

    u.zurueck.insert(len(u.zurueck) - 1, label)
    a.setStyle(tickFont=font, tickTextOffset=3, tickLength=-4, autoExpandTextSpace=True, autoReduceTextSpace=True)
    if a.orientation in ("bottom", "top"):  # die letzte Zahl darf in den rechten Rand ragen statt zu entfallen
        a.setStyle(hideOverlappingLabels=int(stil.px * 1.6))
    for name, setter in (("_pen", a.setPen), ("_textPen", a.setTextPen)):
        alt = getattr(a, name)
        neu = pg.mkPen("#000000", width=stil.linie * stil.einheit / 72 * k)
        u.setze(setter, alt, neu)
    a.labelStyle = {**css, "color": "#000000", "font-size": f"{stil.px}px", "font-family": stil.schrift}
    a._updateLabel()


def _umbauen(u: _Umbau, root, stil: Stil, farbe, k: float) -> None:
    """Schrift, Stifte, Farben aller Elemente unter ``root`` auf den Abbildungsstil stellen."""
    s = stil
    for it in teile(root):
        eltern = it.parentItem()
        if isinstance(eltern, pg.PlotDataItem):
            continue  # Kurve und Symbole setzt das PlotDataItem
        if isinstance(it, pg.AxisItem):
            _achse(u, it, stil, k)
        elif isinstance(it, pg.PlotDataItem):
            o = it.opts
            if o.get("pen") is not None:
                u.setze(it.setPen, o["pen"], _stift(o["pen"], s, farbe, k))
            if o.get("symbol") is not None:
                for name, setter in (("symbolPen", it.setSymbolPen), ("symbolBrush", it.setSymbolBrush)):
                    alt = o.get(name)
                    if alt is not None:
                        neu = _stift(alt, s, farbe, k) if name == "symbolPen" else _pinsel(alt, farbe)
                        u.setze(setter, alt, neu)
            if o.get("fillBrush") is not None:
                u.setze(it.setFillBrush, o["fillBrush"], _pinsel(o["fillBrush"], farbe))
        elif isinstance(it, pg.FillBetweenItem):
            u.setze(it.setBrush, it.brush(), _pinsel(it.brush(), farbe))
        elif isinstance(it, pg.BarGraphItem):
            alt = {n: it.opts.get(n) for n in ("pen", "brush", "pens", "brushes")}
            rand = farbe
            if alt["brush"] is not None and stil.farben != "bildschirm":
                # Umriss gehört zur Füllung, nicht in eine zweite Palettenfarbe
                rand = lambda c, f=_pinsel(alt["brush"], farbe).color().darker(150): (f, None)
            neu = {"pen": _stift(alt["pen"], s, rand, k), "brush": _pinsel(alt["brush"], farbe),
                   "pens": None if alt["pens"] is None else [_stift(p, s, farbe, k) for p in alt["pens"]],
                   "brushes": None if alt["brushes"] is None else [_pinsel(b, farbe) for b in alt["brushes"]]}
            u.setze(lambda v, it=it: it.setOpts(**v), alt, neu)
        elif isinstance(it, pg.ErrorBarItem):
            alt = it.opts.get("pen")
            neu = _stift(alt if alt is not None else "k", s, farbe, k, linienart=False)
            u.setze(lambda v, it=it: it.setData(pen=v), alt, neu)
        elif isinstance(it, pg.InfiniteLine):
            u.setze(it.setPen, it.pen, _stift(it.pen, s, farbe, k))
        elif isinstance(it, (pg.PlotCurveItem, pg.ScatterPlotItem)):
            for name, setter in (("pen", it.setPen), ("brush", getattr(it, "setBrush", None))):
                alt = it.opts.get(name)
                if alt is not None and setter is not None:
                    u.setze(setter, alt, _stift(alt, s, farbe, k) if name == "pen" else _pinsel(alt, farbe))
        elif isinstance(it, pg.TextItem):
            alt = it.textItem.font()
            neu = QtGui.QFont(alt)
            neu.setFamily(stil.schrift)
            neu.setPixelSize(stil.px)

            def schrift(f, it=it):
                it.textItem.setFont(f)
                it.updateTextPos()

            u.setze(schrift, alt, neu)
            if not stil.marken:
                u.setze(it.setVisible, it.isVisible(), False)
        elif isinstance(it, pg.LegendItem):
            u.setze(it.setVisible, it.isVisible(), it.isVisible() and stil.legende)
            # sonst bliebe die Legende beim Vergrößern (PNG, PDF) in Bildschirmpixeln
            fest = QtWidgets.QGraphicsItem.GraphicsItemFlag.ItemIgnoresTransformations
            u.setze(lambda an, it=it: it.setFlag(fest, an), bool(it.flags() & fest), False)
            for _probe, lab in it.items:
                alt_opts, text = dict(lab.opts), lab.text

                def legende(o, lab=lab, text=text):
                    lab.opts = dict(o)
                    lab.setText(text)

                u.setze(legende, alt_opts, {**alt_opts, "size": f"{stil.px}px", "family": stil.schrift,
                                            "color": "#000000"})
            u.zurueck.insert(0, it.updateSize)  # zuletzt: Größe wieder aus der alten Schrift
            it.updateSize()
        elif isinstance(it, pg.LabelItem) and isinstance(eltern, pg.PlotItem) and it is eltern.titleLabel:
            alt_opts, text = dict(it.opts), it.text

            def titel(o, it=it, text=text):
                it.opts = dict(o)
                it.setText(text)

            u.setze(titel, alt_opts, {**alt_opts, "size": f"{stil.px}px", "family": stil.schrift, "color": "#000000"})


def _fest(u: _Umbau, root, w: float, h: float, stil: Stil, farbe, k: float, bereich: dict, nur_unten: bool,
          statistik: dict) -> None:
    """``root`` auf w × h Einheiten bringen, Sichtbereich halten bzw. setzen, Stil anwenden."""
    pls = plots(root)
    ansichten = [p.getViewBox() for p in pls]
    soll = []
    for p, vb in zip(pls, ansichten):
        (x0, x1), (y0, y1) = vb.viewRange()
        for name, achse in (("x", "bottom"), ("y", "left")):
            if bereich.get(name):
                a, b = sorted(koordinate(p.getAxis(achse), v) for v in bereich[name])
                if name == "x":
                    x0, x1 = a, b
                else:
                    y0, y1 = a, b
        soll.append(((x0, x1), (y0, y1)))
    zustaende = [vb.getState(copy=True) for vb in ansichten]
    for it in teile(root):
        if isinstance(it, pg.LegendItem):  # zuletzt zurück, nach der Größe
            u.zurueck.append(lambda it=it, p=QtCore.QPointF(it.pos()): it.setPos(p))
    geom = QtCore.QRectF(root.geometry())

    def zurueck():
        root.setGeometry(geom)
        _layout(root)
        for vb, z in zip(ansichten, zustaende):
            # setRange meldet die Änderung (Marken, Abbildungsmatrix), setState allein nicht
            vb.setRange(xRange=z["viewRange"][0], yRange=z["viewRange"][1], padding=0, disableAutoRange=False)
            vb.setState(z)
            vb.updateMatrix()
        root.scene().prepareForPaint()

    u.zurueck.append(zurueck)
    for vb in ansichten:
        vb.disableAutoRange()
    if nur_unten:  # gemeinsame x-Achse: obere Teilbilder ohne x-Beschriftung
        for p in pls:
            a = p.getAxis("bottom")
            u.setze(lambda v, a=a: a.setStyle(showValues=v), a.style["showValues"], False)
            u.setze(a.showLabel, a.label.isVisible(), False)
    for p in pls:  # oben und rechts Platz für die äußersten Achsenzahlen
        alt = p.layout.getContentsMargins()
        links = 2.0 if p.getAxis("left").isVisible() else stil.px * 1.6  # ohne y-Achse fehlt ihr Platz
        u.setze(lambda m, p=p: p.layout.setContentsMargins(*m), alt, (links, stil.px * 0.7, stil.px * 1.6, 2.0))
    root.setGeometry(QtCore.QRectF(0, 0, w, h))
    _layout(root)
    _umbauen(u, root, stil, farbe, k)
    _layout(root)
    for vb, (x, y) in zip(ansichten, soll):
        vb.setRange(xRange=x, yRange=y, padding=0, disableAutoRange=True)
    # zweimal zeichnen: Achsenbreiten ergeben sich erst aus den gezeichneten Zahlen
    for _ in range(2):
        probe = QtGui.QImage(max(int(w), 1), max(int(h), 1), QtGui.QImage.Format.Format_ARGB32)
        _malen(root, probe, w, h)
        _layout(root)
    _titel_nah(u, root, stil)
    if not bereich.get("y"):
        for _ in range(3):  # Peakbeschriftungen haben feste Größe: bei kleinem Bild mehr Luft oben und unten
            for vb in ansichten:
                _luft(vb)
    statistik["ausgeblendet"] = statistik.get("ausgeblendet", 0) + _marken_waehlen(u, root)
    for it in teile(root):
        if isinstance(it, pg.LegendItem) and it.isVisible():
            it.updateSize()
            _legende_legen(it, root, w, h, statistik)


def _titel_nah(u: _Umbau, root, stil: Stil) -> None:
    """x-Achsentitel etwa 0,3 Schrifthöhen unter die Zahlen (pyqtgraph lässt gut eine Zeile Luft)."""
    probe = QtGui.QImage(8, 8, QtGui.QImage.Format.Format_ARGB32)
    for a in (p.getAxis("bottom") for p in plots(root)):
        if not (a.isVisible() and a.label.isVisible() and a.style["showValues"]):
            continue
        painter = QtGui.QPainter(probe)
        try:
            specs = a.generateDrawSpecs(painter)
        finally:
            painter.end()
        if not specs or not specs[2]:
            continue
        unten = max(r.bottom() for r, _f, _t in specs[2])
        # Lage in AxisItem.resizeEvent: Höhe − Titelhöhe + 5; im Titel liegen 4 Einheiten Rand über der Schrift
        hoehe = unten + 0.15 * stil.px - 9 + a.label.boundingRect().height()
        u.setze(a.setHeight, a.fixedHeight, math.ceil(hoehe))
    _layout(root)


def _marken_waehlen(u: _Umbau, root) -> int:
    """Überlappende Marken ausblenden (stärkster Peak bleibt), Linienbeschriftungen versetzen. Anzahl ausgeblendet."""
    weg = 0
    for vb in (p.getViewBox() for p in plots(root)):
        werte = [c.getData()[1] for c in teile(vb) if isinstance(c, pg.PlotDataItem)]
        werte = max((v for v in werte if v is not None and len(v)), key=len, default=None)
        basis = float(np.nanmedian(werte)) if werte is not None else 0.0
        marken = [i for i, _ in _marken(vb)]
        linien = [i for i in marken if isinstance(i, pg.InfLineLabel)]
        punkte = sorted((i for i in marken if i not in linien), key=lambda i: -abs(i.pos().y() - basis))
        belegt: list[QtCore.QRectF] = []

        def rechteck(i):
            return i.mapRectToItem(vb, i.boundingRect()).adjusted(3, 3, -3, -3)  # ohne Textrand

        def frei(r):
            return not any(r.intersects(o) for o in belegt)

        for i in [*punkte, *linien]:
            r = rechteck(i)
            if not frei(r) and i in linien:
                alt = i.orthoPos
                schritt = (r.height() + 1) / max(vb.height(), 1)
                for p in (alt + v * n * schritt for n in range(1, 8) for v in (-1, 1)):
                    if 0.02 <= p <= 0.98:
                        i.setPosition(p)
                        if frei(rechteck(i)):
                            break
                else:
                    i.setPosition(alt)
                r = rechteck(i)
                u.zurueck.append(lambda i=i, alt=alt: i.setPosition(alt))
            if frei(r):
                belegt.append(r)
            else:
                u.setze(i.setVisible, True, False)
                weg += 1
    return weg


def _dunkel(root, w: float, h: float) -> np.ndarray:
    """Wie stark jedes Pixel des Teilbilds bedruckt ist (0 = weiß)."""
    bild = QtGui.QImage(max(int(w), 1), max(int(h), 1), QtGui.QImage.Format.Format_RGB32)
    bild.fill(QtGui.QColor("white"))
    _malen(root, bild, w, h)
    grau = bild.convertToFormat(QtGui.QImage.Format.Format_Grayscale8)
    a = np.frombuffer(grau.constBits(), np.uint8).reshape(grau.height(), grau.bytesPerLine())
    return 255 - a[:, :grau.width()].astype(np.int16)


ECKEN = ("oben rechts", "oben links", "oben mittig", "unten rechts", "unten links")


def _in_ecke(flaeche: QtCore.QRectF, bw: float, bh: float, ecke: str) -> QtCore.QRectF:
    rand = 3.0
    x = (flaeche.right() - bw - rand if "rechts" in ecke else
         flaeche.left() + rand if "links" in ecke else flaeche.center().x() - bw / 2)
    y = flaeche.top() + rand if "oben" in ecke else flaeche.bottom() - bh - rand
    return QtCore.QRectF(x, y, bw, bh)


def _bedeckt(dunkel: np.ndarray, r: QtCore.QRectF) -> float:
    """Anteil der bedruckten Pixel unter ``r``."""
    teil = dunkel[max(int(r.top()), 0):max(int(r.bottom()) + 1, 0), max(int(r.left()), 0):max(int(r.right()) + 1, 0)]
    return float((teil > 25).mean()) if teil.size else 1.0


FREI = 0.002  # bis zu diesem Anteil gilt eine Stelle als frei


def _legende_legen(legende, root, w: float, h: float, statistik: dict) -> None:
    vb = legende.parentItem()
    if not isinstance(vb, pg.ViewBox):
        return
    jetzt = legende.mapRectToItem(root, legende.boundingRect())
    legende.setVisible(False)
    try:
        dunkel = _dunkel(root, w, h)
    finally:
        legende.setVisible(True)
    flaeche = vb.mapRectToItem(root, vb.boundingRect())
    if _bedeckt(dunkel, jetzt) <= FREI and flaeche.contains(jetzt):
        return
    anteil, _n, ziel = min((_bedeckt(dunkel, r), n, r) for n, r in
                           enumerate(_in_ecke(flaeche, jetzt.width(), jetzt.height(), e) for e in ECKEN))
    legende.setPos(vb.mapFromItem(root, ziel.topLeft()))
    if anteil > FREI:
        statistik.setdefault("verdeckt", []).append("Legende")


def abgeschnitten(root, w: float, h: float) -> list[str]:
    """Achsentitel und -zahlen, die über das Teilbild hinausragen (nur sinnvoll im umgebauten Zustand)."""
    bild = QtCore.QRectF(0, 0, w, h).adjusted(-1, -1, 1, 1)
    probe = QtGui.QImage(8, 8, QtGui.QImage.Format.Format_ARGB32)
    painter = QtGui.QPainter(probe)
    out = []
    try:
        for a in (i for i in teile(root) if isinstance(i, pg.AxisItem) and i.isVisible()):
            if a.label.isVisible():
                r = a.label.mapRectToItem(root, a.label.boundingRect().adjusted(4, 4, -4, -4))  # Textrand weg
                if not bild.contains(r):
                    out.append(a.label.toPlainText().strip())
            specs = a.generateDrawSpecs(painter) if a.style["showValues"] else None
            for rect, _flags, text in (specs[2] if specs else []):
                if not bild.contains(a.mapRectToItem(root, rect)):
                    out.append(text)
    finally:
        painter.end()
    for p in plots(root):
        vb = p.getViewBox()
        for i, r in _marken(vb):
            if r.top() < -3 or r.bottom() > vb.height() + 3:  # 4 Einheiten Textrand sind keine Schrift
                out.append(i.textItem.toPlainText().strip())
    return out


def _marken(vb):
    """Beschriftungen am Datenpunkt im sichtbaren x-Bereich mit ihrem Rechteck in Koordinaten der ViewBox."""
    (x0, x1), _ = vb.viewRange()
    for i in teile(vb):  # nicht addedItems: Marken mit ignoreBounds fehlen dort
        if not (isinstance(i, pg.TextItem) and i.isVisible()):
            continue
        if isinstance(i, pg.InfLineLabel):  # pos() liegt an der Linie, nicht in Datenkoordinaten
            if i.line.angle % 180 != 90 or x0 <= i.line.value() <= x1:
                yield i, i.mapRectToItem(vb, i.boundingRect())
        elif x0 <= i.pos().x() <= x1:
            yield i, i.mapRectToItem(vb, i.boundingRect())


def _luft(vb) -> None:
    hoch = vb.height()
    rechtecke = [r for i, r in _marken(vb) if not isinstance(i, pg.InfLineLabel)]
    if not rechtecke or hoch <= 0:
        return
    oben = min(max(0.0, -min(r.top() for r in rechtecke)), hoch * 0.3)
    unten = min(max(0.0, max(r.bottom() for r in rechtecke) - hoch), hoch * 0.3)
    if oben < 0.5 and unten < 0.5:
        return
    y0, y1 = vb.viewRange()[1]
    je = (y1 - y0) / hoch
    if vb.yInverted():
        oben, unten = unten, oben
    vb.setYRange(y0 - unten * je, y1 + oben * je, padding=0)
    vb.updateMatrix()


def _layout(root) -> None:
    for p in plots(root):
        p.layout.invalidate()
        p.layout.activate()
        p.getViewBox().updateMatrix()
    root.scene().prepareForPaint()


def _malen(root, device, w: float, h: float, painter: QtGui.QPainter | None = None,
           ziel: QtCore.QPointF | None = None, k: float = 1.0) -> None:
    eigen = painter is None
    if eigen:
        painter = QtGui.QPainter(device)
    teil = [i for i in teile(root) if hasattr(i, "setExportMode")]
    try:
        opts = {"antialias": True, "background": QtGui.QColor("white"), "painter": painter, "resolutionScale": k}
        for i in teil:
            i.setExportMode(True, opts)
        painter.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing)
        z = ziel or QtCore.QPointF()
        root.scene().render(painter, QtCore.QRectF(z.x(), z.y(), w, h),
                            root.mapRectToScene(QtCore.QRectF(0, 0, w, h)), QtCore.Qt.AspectRatioMode.IgnoreAspectRatio)
    finally:
        for i in teil:
            i.setExportMode(False)
        if eigen:
            painter.end()


def _svg_teil(root, w: float, nr: int) -> str:
    """Ein Teilbild als inneres ``<svg>``-Fragment (ohne Kopf), IDs je Teilbild eindeutig."""
    import importlib

    mod = importlib.import_module("pyqtgraph.exporters.SVGExporter")
    orig = mod.correctCoordinates

    def ohne_z(node, *a):
        # pyqtgraph rechnet nur Pfade in Bildkoordinaten um: Rechtecke (Balken) sonst mit riesigem Rand
        for q in list(node.getElementsByTagName("rect")):
            x, y, bw, bh = (float(q.getAttribute(n)) for n in ("x", "y", "width", "height"))
            p = node.ownerDocument.createElement("path")
            p.setAttribute("vector-effect", "non-scaling-stroke")
            p.setAttribute("d", f"M{x},{y} L{x + bw},{y} L{x + bw},{y + bh} L{x},{y + bh} L{x},{y}")
            q.parentNode.replaceChild(p, q)
        # und es scheitert am Schlusszeichen „Z“, das neuere Qt-Versionen in Ausschnittpfade schreiben
        for p in node.getElementsByTagName("path"):
            p.setAttribute("d", p.getAttribute("d").replace(" Z", ""))
        return orig(node, *a)

    mod.correctCoordinates = ohne_z
    try:
        xml = mod.SVGExporter(root).export(toBytes=True)
    finally:
        mod.correctCoordinates = orig
    xml = xml.decode() if isinstance(xml, bytes) else xml
    innen = xml[xml.index(">", xml.index("<svg")) + 1:xml.rindex("</svg>")]
    innen = innen.replace('vector-effect="non-scaling-stroke"', "")  # Koordinaten sind schon absolut
    innen = re.sub(r"<(title|desc)>.*?</\1>", "", innen, flags=re.S)
    innen = re.sub(r'id="([^"]+)"', rf'id="t{nr}_\1"', innen)
    return re.sub(r"url\(#([^)]+)\)", rf"url(#t{nr}_\1)", innen)


@dataclass
class Struktur:
    svg: str  # Strukturformel als SVG (mol.core.svg)
    breite: float = 25.0  # mm
    ecke: str = "automatisch"  # oder eine aus ECKEN

    def lage(self, dunkel: np.ndarray, flaeche: QtCore.QRectF, mm: float) -> tuple[QtCore.QRectF, float]:
        """Rechteck in der Zeichenfläche und Anteil bedruckter Pixel darunter. „automatisch“ nimmt die freieste
        Ecke und verkleinert, wenn keine frei ist."""
        gr = QtSvg.QSvgRenderer(QtCore.QByteArray(self.svg.encode())).defaultSize()
        auto = self.ecke == "automatisch"
        bestes = None
        for faktor in (1.0, 0.8, 0.65, 0.5) if auto else (1.0,):
            bw = self.breite * faktor * mm
            if faktor < 1 and self.breite * faktor < 10:  # kleiner nicht lesbar
                break
            bh = bw * gr.height() / max(gr.width(), 1)
            for n, ecke in enumerate(ECKEN if auto else (self.ecke,)):
                r = _in_ecke(flaeche, bw, bh, ecke)
                anteil = _bedeckt(dunkel, r)
                if anteil <= FREI:
                    return r, anteil
                if bestes is None or anteil < bestes[1]:
                    bestes = (r, anteil)
        return bestes


def buchstabe(i: int) -> str:
    return f"({chr(ord('a') + i)})"


def anordnung(n: int, stil: Stil, w: float, h: float) -> list[tuple[float, float, float, float]]:
    """(x, y, Breite, Höhe der ganzen Zelle) je Teilbild in Zeicheneinheiten."""
    s = max(1, min(stil.spalten, n))
    z = (n + s - 1) // s
    luecke = 2 * stil.einheit / 25.4
    bw, bh = (w - (s - 1) * luecke) / s, (h - (z - 1) * luecke) / z
    return [((i % s) * (bw + luecke), (i // s) * (bh + luecke), bw, bh) for i in range(n)]


def rendern(items: list, stil: Stil, fmt: str, bereich: dict | None = None,
            struktur: Struktur | None = None, meldungen: list | None = None, statistik: dict | None = None) -> bytes:
    """``items``: PlotItem(s) oder GraphicsLayout(s); ``fmt``: "svg", "pdf" oder "png". ``bereich`` {"x"/"y": (von, bis)}
    in Achsenzahlen gilt für das erste Teilbild (x bei gemeinsamer Achse für alle). ``meldungen`` sammelt
    Beschriftungen, die nicht ins Bild passen, ``statistik`` die Zahl ausgeblendeter Marken („ausgeblendet“) und
    was Daten verdeckt („verdeckt“)."""
    if not items:
        raise ValueError("Keine Teilbilder")
    if stil.breite <= 0 or stil.hoehe <= 0 or stil.pt <= 0:
        raise ValueError("Breite, Höhe und Schriftgröße müssen größer als 0 sein")
    mm = stil.einheit / 25.4
    w, h = stil.breite * mm, stil.hoehe * mm
    farbe = _farbkarte(stil)
    n = len(items)
    zellen = anordnung(n, stil, w, h)
    kopf = stil.px * 1.4 if n > 1 and stil.buchstaben else 0.0
    spalten = max(1, min(stil.spalten, n))
    k = {"png": stil.dpi, "pdf": GERAET_DPI}.get(fmt, stil.einheit) / stil.einheit
    bereich = bereich or {}
    statistik = {} if statistik is None else statistik
    ort_struktur = None
    erster_x = None
    if stil.gemeinsam_x:
        pl = plots(items[0])
        if pl:
            erster_x = bereich.get("x") or tuple(anzeige(pl[0].getAxis("bottom"), v)
                                                  for v in pl[0].getViewBox().viewRange()[0])

    out = painter = bild = puffer = None
    teile_svg: list[str] = []
    try:
        if fmt == "png":
            bild = QtGui.QImage(round(stil.breite / 25.4 * stil.dpi), round(stil.hoehe / 25.4 * stil.dpi),
                                QtGui.QImage.Format.Format_RGB32)
            if bild.isNull():
                raise ValueError("Bild zu groß – Auflösung oder Maße verkleinern")
            bild.fill(QtGui.QColor("white"))
            bild.setDotsPerMeterX(round(GERAET_DPI / 0.0254))
            bild.setDotsPerMeterY(round(GERAET_DPI / 0.0254))
            painter = QtGui.QPainter(bild)
            painter.scale(bild.width() / w, bild.height() / h)
        elif fmt == "pdf":
            puffer = QtCore.QBuffer()
            puffer.open(QtCore.QIODevice.OpenModeFlag.WriteOnly)
            out = QtGui.QPdfWriter(puffer)
            out.setResolution(GERAET_DPI)
            out.setPageSize(QtGui.QPageSize(QtCore.QSizeF(stil.breite, stil.hoehe), QtGui.QPageSize.Unit.Millimeter,
                                            "", QtGui.QPageSize.SizeMatchPolicy.ExactMatch))
            out.setPageMargins(QtCore.QMarginsF(0, 0, 0, 0))
            painter = QtGui.QPainter(out)
            painter.scale(k, k)
        elif fmt != "svg":
            raise ValueError(f"Unbekanntes Format: {fmt}")

        for i, (item, (x, y, bw, bh)) in enumerate(zip(items, zellen)):
            u = _Umbau()
            oben = y + kopf
            unterstes = i + spalten >= n
            br = dict(bereich) if i == 0 else {}
            if erster_x:
                br["x"] = erster_x
            try:
                _fest(u, item, bw, bh - kopf, stil, farbe, k, br, bool(stil.gemeinsam_x and not unterstes),
                      statistik)
                if struktur is not None and i == 0 and plots(item):
                    vb = plots(item)[0].getViewBox()
                    ort_struktur, anteil = struktur.lage(_dunkel(item, bw, bh - kopf),
                                                         vb.mapRectToItem(item, vb.boundingRect()), mm)
                    if anteil > FREI:
                        statistik.setdefault("verdeckt", []).append("Strukturformel")
                if meldungen is not None:
                    meldungen += abgeschnitten(item, bw, bh - kopf)
                if fmt == "svg":
                    teile_svg.append(f'<g transform="translate({x:.3f},{oben:.3f})">{_svg_teil(item, bw, i)}</g>')
                else:
                    _malen(item, None, bw, bh - kopf, painter, QtCore.QPointF(x, oben), k)
            finally:
                u.alles_zurueck()
            if kopf:
                if fmt == "svg":
                    teile_svg.append(f'<text x="{x:.3f}" y="{y + stil.px:.3f}" font-family="{escape(stil.schrift)}" '
                                     f'font-size="{stil.px}" font-weight="bold">{buchstabe(i)}</text>')
                else:
                    f = stil.schriftart()
                    f.setBold(True)
                    painter.setFont(f)
                    painter.setPen(QtGui.QColor("black"))
                    painter.drawText(QtCore.QPointF(x, y + stil.px), buchstabe(i))
        if struktur is not None and ort_struktur is not None:
            x, y, _bw, _bh = zellen[0]
            r = ort_struktur.translated(x, y + kopf)
            if fmt == "svg":
                innen = struktur.svg[struktur.svg.index("<svg"):]
                kopfzeile = innen[:innen.index(">") + 1]
                vb = re.search(r"viewBox=['\"]([^'\"]+)['\"]", kopfzeile)
                gr = QtSvg.QSvgRenderer(QtCore.QByteArray(struktur.svg.encode())).defaultSize()
                x0, y0, vw, _vh = map(float, vb[1].split()) if vb else (0, 0, gr.width(), gr.height())
                raeume = " ".join(m for m in re.findall(r"xmlns:\w+=['\"][^'\"]*['\"]", kopfzeile)
                                  if not m.startswith("xmlns:xlink"))
                inhalt = innen[len(kopfzeile):innen.rindex("</svg>")]
                # als Gruppe statt als inneres <svg>: das zeigt nicht jedes Programm
                teile_svg.append(f'<g {raeume} transform="translate({r.x():.3f},{r.y():.3f}) scale({r.width() / vw:.6f}) '
                                 f'translate({-x0},{-y0})">{inhalt}</g>')
            else:
                QtSvg.QSvgRenderer(QtCore.QByteArray(struktur.svg.encode())).render(painter, r)
    finally:
        if painter is not None:
            painter.end()

    if fmt == "svg":
        return (f'<?xml version="1.0" encoding="utf-8"?>\n<svg xmlns="http://www.w3.org/2000/svg" '
                f'xmlns:xlink="http://www.w3.org/1999/xlink" width="{stil.breite:.3f}mm" height="{stil.hoehe:.3f}mm" '
                f'viewBox="0 0 {w:.3f} {h:.3f}">\n<rect width="100%" height="100%" fill="white"/>\n'
                + "\n".join(teile_svg) + "\n</svg>\n").encode("utf-8")
    if fmt == "pdf":
        del out
        return bytes(puffer.data())
    bild.setDotsPerMeterX(round(stil.dpi / 0.0254))
    bild.setDotsPerMeterY(round(stil.dpi / 0.0254))
    puffer = QtCore.QBuffer()
    puffer.open(QtCore.QIODevice.OpenModeFlag.WriteOnly)
    bild.save(puffer, "PNG")
    return bytes(puffer.data())


def format_von(pfad) -> str:
    e = str(pfad).lower().rsplit(".", 1)[-1]
    return e if e in ("svg", "pdf", "png") else "png"


def speichern(items: list, pfad, stil: Stil, **kw) -> None:
    daten = rendern(items, stil, format_von(pfad), **kw)
    out = QtCore.QSaveFile(str(pfad))
    if not out.open(QtCore.QIODevice.OpenModeFlag.WriteOnly) or out.write(daten) != len(daten) or not out.commit():
        raise OSError(f"{pfad}: {out.errorString()}")


def mimedaten(png: bytes) -> QtCore.QMimeData:
    """Bild für die Zwischenablage: DIB (mit biXPelsPerMeter, von Qt) und die PNG-Bytes selbst (mit pHYs); beide
    tragen die Auflösung, damit die eingestellte Breite in mm erhalten bleibt."""
    mime = QtCore.QMimeData()
    mime.setImageData(QtGui.QImage.fromData(png, "PNG"))
    # Windows-Format „PNG“, das Office liest
    mime.setData('application/x-qt-windows-mime;value="PNG"', QtCore.QByteArray(png))
    return mime


def kopieren(items: list, stil: Stil, **kw) -> None:
    QtWidgets.QApplication.clipboard().setMimeData(mimedaten(rendern(items, stil, "png", **kw)))


def bild(item, breite: float, hoehe: float | None = None, dpi: int = 450) -> QtGui.QImage:
    """Diagramm für Berichte: ``breite`` mm; ``hoehe`` sonst im Seitenverhältnis des Bildschirms."""
    if hoehe is None:
        g = item.geometry()
        hoehe = breite * min(max(g.height() / g.width(), 0.25), 1.0) if g.width() > 0 else breite * 0.6
    daten = rendern([item], Stil(breite=breite, hoehe=hoehe, dpi=dpi), "png")
    return QtGui.QImage.fromData(daten, "PNG")
