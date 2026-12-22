"""W1: Abbildungen in Millimetern und Punkten – an den geschriebenen Dateien nachgemessen."""

import os
import re
import zlib
from pathlib import Path
from xml.dom import minidom

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
if os.path.isdir("C:/Windows/Fonts"):
    os.environ.setdefault("QT_QPA_FONTDIR", "C:/Windows/Fonts")  # offscreen hat sonst keine Schriften

import numpy as np
import pyqtgraph as pg
import pytest
from PySide6 import QtCore, QtGui, QtWidgets

from peakwerk import abbildung as ab
from peakwerk import abbildung_view
from peakwerk.plot import make_plot

DATA = Path(__file__).parent / "data"
X = np.linspace(0.3, 9.7, 400)
Y = np.exp(-(X - 3) ** 2 * 4) + 0.4 * np.exp(-(X - 7) ** 2 * 8)


@pytest.fixture(scope="module", autouse=True)
def app():
    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


@pytest.fixture
def plot(app):
    w, _vb = make_plot("δ / ppm")
    w.plot(X, Y, pen=pg.mkPen("#182b40"), name="s")
    w.resize(900, 500)
    w.show()
    app.processEvents()
    yield w
    w.close()


def _zahlen(d):
    return [tuple(map(float, p)) for p in re.findall(r"[ML]?(-?[\d.e+-]+),(-?[\d.e+-]+)", d)]


@pytest.mark.parametrize("breite", [85.0, 170.0, 160.0, 123.4])
@pytest.mark.parametrize("pt", [7.0, 8.0, 9.5])
def test_masse_und_schrift_in_svg_und_pdf(plot, breite, pt):
    stil = ab.Stil(breite=breite, hoehe=55, pt=pt)
    doc = minidom.parseString(ab.rendern([plot.getPlotItem()], stil, "svg"))
    wurzel = doc.documentElement
    assert wurzel.getAttribute("width").endswith("mm")
    assert abs(float(wurzel.getAttribute("width")[:-2]) - breite) <= 0.5
    mm_je_einheit = breite / float(wurzel.getAttribute("viewBox").split()[2])
    texte = [t for t in doc.getElementsByTagName("text") if t.firstChild and t.firstChild.nodeValue.strip()]
    assert len(texte) > 3
    for t in texte:
        assert abs(float(t.getAttribute("font-size")) * mm_je_einheit / 25.4 * 72 - pt) <= 0.2

    pdf = ab.rendern([plot.getPlotItem()], stil, "pdf")
    kasten = [float(v) for v in re.search(rb"/MediaBox \[([^\]]*)\]", pdf)[1].split()]
    assert abs(kasten[2] * 25.4 / 72 - breite) <= 0.5 and abs(kasten[3] * 25.4 / 72 - 55) <= 0.5
    groessen = []
    for strom in re.findall(rb"stream\r?\n(.*?)endstream", pdf, re.S):
        try:
            t = zlib.decompress(strom)
        except zlib.error:
            continue
        for faktor, tf in re.findall(rb"\n([\d.]+) 0 0 [\d.]+ \S+ \S+ cm\n(?:(?!cm\n).)*?/F\d+ ([\d.]+) Tf", t, re.S):
            groessen.append(float(faktor) * float(tf) * 72 / 96)  # Seite: 96 Geräteeinheiten je Zoll
    assert groessen and all(abs(g - pt) <= 0.2 for g in groessen), groessen


def test_png_aufloesung_und_groesse(plot):
    bild = QtGui.QImage.fromData(ab.rendern([plot.getPlotItem()], ab.Stil(breite=85, hoehe=60, dpi=300), "png"))
    assert (bild.width(), bild.height()) == (1004, 709)
    assert abs(bild.dotsPerMeterX() * 0.0254 - 300) < 0.5


def test_kurvenwerte_im_svg_gleich_messwerten(plot):
    svg = ab.rendern([plot.getPlotItem()], ab.Stil(), "svg", bereich={"x": (0, 10), "y": (0, 2)})
    doc = minidom.parseString(svg)
    rahmen = next(p for p in doc.getElementsByTagName("clipPath"))
    eck = np.array(_zahlen(rahmen.getElementsByTagName("path")[0].getAttribute("d")))
    (l, o), (r, u) = eck.min(0), eck.max(0) - 0.5  # Ausschnitt ist rechts und unten 0,5 größer als die Zeichenfläche
    kurve = max((p.getAttribute("d") for p in doc.getElementsByTagName("path")
                 if p.getAttribute("d").count("L") > 100), key=len)
    pts = np.array(_zahlen(kurve))
    x = 10 - (pts[:, 0] - l) / (r - l) * 10  # NMR-Achse: hohe Werte links
    y = (u - pts[:, 1]) / (u - o) * 2
    reihe = np.argsort(x)
    x, y = x[reihe], y[reihe]
    assert abs(x[0] - X[0]) < 0.02 and abs(x[-1] - X[-1]) < 0.02
    np.testing.assert_allclose(y, np.interp(x, X, Y), atol=0.01)


def test_bildschirm_bleibt_auch_nach_fehler(app, plot, monkeypatch):
    plot.addItem(pg.TextItem("Peak"))
    plot.addLegend().addItem(plot.getPlotItem().listDataItems()[0], "s")
    app.processEvents()

    def stand():
        pi = plot.getPlotItem()
        a = pi.getAxis("bottom")
        return (plot.grab().toImage(), pi.geometry(), pi.getViewBox().viewRange(), pi.listDataItems()[0].opts["pen"],
                a.pen(), a.label.toHtml())

    vorher = stand()
    for fmt in ("png", "svg", "pdf"):
        ab.rendern([pi := plot.getPlotItem()], ab.Stil(farben="grau", linie=2), fmt, bereich={"x": (1, 2)})
    assert stand() == vorher

    def kaputt(*a, **k):
        raise RuntimeError("Zeichnen fehlgeschlagen")

    monkeypatch.setattr(ab, "abgeschnitten", kaputt)
    with pytest.raises(RuntimeError):
        ab.rendern([pi], ab.Stil(), "png", meldungen=[])
    assert stand() == vorher


def test_teilbilder_buchstaben_struktur_und_farben(plot):
    from peakwerk.mol import core

    svg = core.svg(core.parse_local("CCO", "smiles"), 420, 320)
    roh = ab.rendern([plot.getPlotItem()] * 3, ab.Stil(breite=170, hoehe=110, spalten=2, farben="sicher",
                                                       gemeinsam_x=True), "svg", struktur=ab.Struktur(svg, 20))
    text = roh.decode()
    minidom.parseString(roh)
    assert all(f">({b})</text>" in text for b in "abc")
    assert ab.OKABE_ITO[0].lower() in text.lower()
    ids = re.findall(r'id="([^"]+)"', text)
    assert len(ids) == len(set(ids))


def _csv(pfad, x, y, kopf):
    pfad.write_text(kopf + "\n" + "\n".join(f"{a:.8g},{b:.8g}" for a, b in zip(x, y)) + "\n", encoding="utf-8")
    return pfad


@pytest.mark.slow
def test_jeder_methodenreiter_einspaltig_ohne_abschnitt(app, tmp_path):
    from peakwerk.app import MainWindow

    g = lambda x, c, s: np.exp(-((x - c) / s) ** 2)  # noqa: E731
    wl, rs, t = np.linspace(200, 800, 601), np.linspace(100, 3200, 1500), np.linspace(0, 100, 500)
    d, m, c = np.logspace(0, 3, 60), np.linspace(25, 800, 800), np.linspace(0, 20, 1200)
    dateien = {
        "NmrView": DATA / "ibuprofen_1h", "IrView": DATA / "ir" / "aceton.jdx",
        "MsView": DATA / "ms" / "ethylbenzene_ei.jdx", "EprView": DATA / "epr" / "130406SB_CaWO4_Er_CW_5K_20.DSC",
        "CvView": DATA / "cv" / "gamry_cv.dta", "XrdView": DATA / "xrd" / "TwoTheta_scan_powder.rasx",
        "UvView": _csv(tmp_path / "uv.csv", wl, g(wl, 350, 30), "Wavelength (nm),Abs"),
        "PlView": _csv(tmp_path / "pl.csv", wl, 8000 * g(wl, 480, 35), "Wavelength (nm),Intensity"),
        "CdView": _csv(tmp_path / "cd.csv", wl, 12 * g(wl, 300, 20) - 8 * g(wl, 400, 30), "Wavelength (nm),CD [mdeg]"),
        "RamanView": _csv(tmp_path / "ra.csv", rs, 500 * g(rs, 1590, 20) + 50, "Raman shift (cm-1),Intensity"),
        "DlsView": _csv(tmp_path / "dls.csv", d, 20 * g(np.log10(d), 2, 0.15), "Size (d.nm),Intensity (%)"),
        "DecayView": _csv(tmp_path / "dec.csv", t, 10000 * np.exp(-t / 12) + 5, "time (ns),counts"),
        "ChromView": _csv(tmp_path / "chr.csv", c, 1000 * g(c, 7, .15) + 2, "time (min),signal (mAU)"),
        "ThermalView": _csv(tmp_path / "tga.csv", m, 100 - 40 / (1 + np.exp(-(m - 350) / 20)),
                            "Temperature (C),Mass (%)"),
    }
    w = MainWindow()
    w.resize(1400, 900)
    w.show()
    for v in w.views:
        datei = dateien.get(type(v).__name__)
        if datei is None:
            continue
        w.tabs.setCurrentWidget(v)
        v.open_path(datei)
        app.processEvents()
        assert abbildung_view._hat_daten(v.plot.getPlotItem()), type(v).__name__
        meldungen: list = []
        ab.rendern([v.plot.getPlotItem()], ab.Stil(breite=85, hoehe=60), "png", meldungen=meldungen)
        assert not meldungen, (type(v).__name__, meldungen)
    # 2D-NMR: GraphicsLayout statt einzelnes Diagramm
    nmr = w.views[0]
    w.tabs.setCurrentWidget(nmr)
    nmr.open_path(DATA / "ibuprofen_cosy")
    app.processEvents()
    assert nmr.center.currentIndex() == 1
    meldungen = []
    assert ab.rendern([nmr.panel2d.center.ci], ab.Stil(), "png", meldungen=meldungen)
    assert not meldungen
    quellen, _ = abbildung_view.reiter_plots(w)
    assert len(quellen) >= 12
    w._confirm_changes = lambda *a: True  # sonst wartet closeEvent auf die Speichern-Frage
    w.close()


def test_dialog_enter_speichert_und_merkt_stil(app, plot, tmp_path, monkeypatch):
    from PySide6.QtTest import QTest

    ziel = tmp_path / "bild.pdf"
    monkeypatch.setattr(QtWidgets.QFileDialog, "getSaveFileName", lambda *a, **k: (str(ziel), "PDF (*.pdf)"))
    d = abbildung_view.AbbildungDialog(plot.getPlotItem(), "NMR")
    d.pt.setValue(9)
    d.breite.setValue(170)
    assert d.hoehe.value() == pytest.approx(119)
    d.vorschau_zeichnen()
    assert not d.vorschau.pixmap().isNull()
    d.show()
    QTest.keyClick(d, QtCore.Qt.Key.Key_Return)
    assert ziel.read_bytes().startswith(b"%PDF") and d.gespeichert == str(ziel)
    zweiter = abbildung_view.AbbildungDialog(plot.getPlotItem(), "NMR")
    assert (zweiter.pt.value(), zweiter.breite.value()) == (9, 170)
    zweiter.stilname.setCurrentText("Arbeit")
    zweiter._stil_speichern()
    zweiter.pt.setValue(12)
    zweiter._stil_laden("Arbeit")
    assert zweiter.pt.value() == 9
    zweiter.grenzen["x"][0].setText("abc")
    zweiter.vorschau_zeichnen()
    assert zweiter.meldung.text()
    from peakwerk import ui

    for k in ("abbildung/letzter", "abbildung/stile", "abbildung/format"):
        ui.settings().remove(k)


def test_ueberlappende_marken_werden_ausgeblendet(app, plot):
    pi = plot.getPlotItem()
    marken = []
    for x, y in ((3.0, 1.0), (3.02, 0.97), (7.0, 0.4)):
        t = pg.TextItem(f"{x:.2f}", anchor=(0.5, 1))
        pi.addItem(t, ignoreBounds=True)
        t.setPos(x, y)
        marken.append(t)
    linien = [pg.InfiniteLine(v, angle=90, label=n, labelOpts={"position": 0.9}) for v, n in ((5.0, "D10"), (5.05, "D50"))]
    for li in linien:
        pi.addItem(li)
    app.processEvents()
    orte = [li.label.orthoPos for li in linien]
    zahlen, texte = {}, []
    svg = ab.rendern([pi], ab.Stil(), "svg", statistik=zahlen).decode()
    texte = [t.firstChild.nodeValue.strip() for t in minidom.parseString(svg).getElementsByTagName("text") if t.firstChild]
    assert zahlen["ausgeblendet"] == 1
    assert "3.00" in texte and "3.02" not in texte and "7.00" in texte  # stärkster Peak bleibt
    assert "D10" in texte and "D50" in texte  # versetzt statt ausgeblendet
    assert all(t.isVisible() for t in marken) and [li.label.orthoPos for li in linien] == orte
    ohne = ab.rendern([pi], ab.Stil(marken=False), "svg").decode()
    assert ">3.00<" not in ohne and ">D10<" not in ohne and marken[0].isVisible()


def test_struktur_und_legende_weichen_der_kurve_aus(app, plot):
    from peakwerk.mol import core

    pi = plot.getPlotItem()
    legende = pi.addLegend(offset=(5, 5))
    legende.addItem(pi.listDataItems()[0], "Probe")
    pi.listDataItems()[0].setData(X, np.exp(-(X - 9) ** 2))  # großer Peak links (x-Achse gespiegelt)
    app.processEvents()
    svg = core.svg(core.parse_local("CCO", "smiles"), 420, 320)
    flaeche = QtCore.QRectF(0, 0, 300, 200)
    dunkel = np.zeros((200, 300), np.int16)
    dunkel[:, 150:] = 200  # rechte Hälfte belegt
    r, anteil = ab.Struktur(svg, 20).lage(dunkel, flaeche, 96 / 25.4)
    assert anteil == 0 and r.right() <= 150
    voll, anteil = ab.Struktur(svg, 20).lage(np.full((200, 300), 200), flaeche, 96 / 25.4)
    assert anteil > 0.9
    zahlen: dict = {}
    vorher = legende.pos()
    ab.rendern([pi], ab.Stil(), "png", statistik=zahlen, struktur=ab.Struktur(svg, 20))
    assert not zahlen.get("verdeckt") and legende.pos() == vorher


@pytest.mark.parametrize("farben", ["sicher", "grau"])
def test_streuband_und_fehlerbalken_folgen_der_kurve(app, plot, farben):
    pi = plot.getPlotItem()
    farbe = QtGui.QColor("#9b2c2c")
    hell = QtGui.QColor(farbe)
    hell.setAlpha(55)
    pi.clear()
    pi.plot(X, Y + 0.5, pen=pg.mkPen(farbe))
    band = pg.FillBetweenItem(pg.PlotDataItem(X, Y + 0.4), pg.PlotDataItem(X, Y + 0.6), brush=hell)
    pi.addItem(band)
    pi.addItem(pg.ErrorBarItem(x=X[::50], y=Y[::50], top=np.full(8, 0.1), bottom=np.full(8, 0.1), pen=pg.mkPen(farbe)))
    svg = ab.rendern([pi], ab.Stil(farben=farben), "svg").decode().lower()
    assert "#9b2c2c" not in svg
    ersatz = (ab.OKABE_ITO if farben == "sicher" else ab.GRAU)[0].lower()
    assert f'fill="{ersatz}" fill-opacity="0.21' in svg  # Band wie die Mittelkurve, weiter durchscheinend
    assert svg.count(f'stroke="{ersatz}"') >= 2  # Kurve und Fehlerbalken
    assert band.brush().color() == hell


def test_rechtsklick_export_oeffnet_unseren_dialog(app, plot, monkeypatch):
    offen = []
    monkeypatch.setattr(abbildung_view, "exportieren", lambda eltern, item, *a: offen.append(item))
    szene = plot.scene()
    szene.contextMenuItem = plot.getPlotItem().getViewBox()
    szene.contextMenu[0].trigger()
    assert offen == [plot.getPlotItem()]


def test_achsenzahlen_ohne_vorsatz(app):
    w, _vb = make_plot("E / V")
    w.setLabel("bottom", "E / V")  # setLabel setzt die Vorsatzbereiche von pyqtgraph zurück
    w.plot(np.linspace(0.5, 0.9, 10), np.arange(10))
    w.show()
    app.processEvents()
    assert "x0.001" not in w.getAxis("bottom").label.toPlainText()
    w.close()


@pytest.mark.parametrize("gespiegelt", [False, True])
def test_letzte_achsenzahl_am_rand(plot, gespiegelt):
    """Endet der Bereich genau an einer Zahl, ragt sie in den Rand, statt zu entfallen."""
    item = plot.getPlotItem()
    item.getViewBox().invertX(gespiegelt)
    item.setLogMode(x=True, y=False)
    plot.plot(np.logspace(0, 3, 50), np.ones(50), name="d")
    item.getViewBox().setXRange(0, 3, padding=0)
    meldungen = []
    doc = minidom.parseString(ab.rendern([item], ab.Stil(breite=85, hoehe=60), "svg", meldungen=meldungen))
    texte = [t.firstChild.nodeValue.strip() for t in doc.getElementsByTagName("text") if t.firstChild]
    assert "1000" in texte and not meldungen
