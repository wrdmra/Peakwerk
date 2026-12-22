"""X2: Bild und Tabellen in die Zwischenablage, Excel-Export."""

import os
import struct
import zipfile
from xml.etree import ElementTree

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PySide6 import QtCore, QtGui, QtWidgets
from PySide6.QtTest import QTest

from peakwerk import abbildung, tabelle, ui, xlsx
from peakwerk.plot import make_plot

app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def table(head, rows, editable=False):
    t = QtWidgets.QTableWidget(len(rows), len(head))
    t.setHorizontalHeaderLabels(head)
    if not editable:
        t.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
    for r, row in enumerate(rows):
        for c, v in enumerate(row):
            t.setItem(r, c, QtWidgets.QTableWidgetItem(v))
    return t


def test_zahlen_und_text():
    assert xlsx.zahl("−1,50") == ("-1.50", 2, False)
    assert xlsx.zahl("1.2e-5") == ("1.2e-5", 1, True)
    for text in ("–", "007", "7732-18-5", "1-2", "C6H6", "=1+1", "2.14.0", "1234567890123456", "1, 2"):
        assert xlsx.zahl(text) is None, text


def test_pm_teilen():
    head, rows = xlsx.split_pm(["Probe", "d / nm"], [["A", "3,1 ± 0,3 (n = 3)"], ["B", "–"]])
    assert head == ["Probe", "d / nm", "± d / nm", "n (d / nm)"]
    assert rows == [["A", "3,1", "0,3", "3"], ["B", "–", "", ""]]


def test_html_und_tsv_fuer_deutsches_excel():
    mime = ui.table_mime(["Stoff", "Wert"], [["=1+1", "−2.50"], ["7732-18-5", "1-2"]], ",")
    assert mime.text() == "Stoff\tWert\n'=1+1\t-2,50\n7732-18-5\t1-2"
    html = mime.html()
    assert "mso-number-format:\"0\\.00\"'>-2,50" in html and "mso-number-format:\"\\@\"'>1-2" in html
    # Excel mit Dezimalpunkt: „1,234“ bliebe sonst nicht 1,234
    assert "1,234" in ui.table_mime(None, [["1,234"]], ".").text()


def test_strg_c_und_menue_in_jeder_tabelle():
    from peakwerk.app import MainWindow

    window = MainWindow()  # sein Ereignisfilter gilt auch für Tabellen in Dialogen
    t = table(["a", "b"], [["1", "x"], ["2", "y"]])
    clipboard = app.clipboard()
    QTest.keyClick(t, QtCore.Qt.Key.Key_C, QtCore.Qt.KeyboardModifier.ControlModifier)
    QTest.keyRelease(t, QtCore.Qt.Key.Key_Control)
    assert clipboard.text().split("\n") == ["a\tb", "1\tx", "2\ty"] and "<table" in clipboard.mimeData().html()
    t.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
    t.selectRow(1)
    ui.copy_table(t)
    assert clipboard.text() == "a\tb\n2\ty"
    assert [a.text() for a in ui.table_menu(t).actions()] == ["Tabelle kopieren", "Auswahl kopieren"]
    event = QtGui.QContextMenuEvent(QtGui.QContextMenuEvent.Reason.Mouse, QtCore.QPoint(5, 5), QtCore.QPoint(5, 5))
    assert app.sendEvent(t.viewport(), event) and t.findChildren(QtWidgets.QMenu)
    window.close()


def test_eingabetabelle_kopiert_wie_bisher():
    t = table(["V / mL", "A"], [["1.0", "0.2"]], editable=True)
    t.selectAll()
    ui.copy_table(t)
    assert app.clipboard().text() == "1.0\t0.2" and not app.clipboard().mimeData().hasHtml()


def test_xlsx_zuruecklesen(tmp_path):
    path = tmp_path / "a.xlsx"
    y = [0.1234567890123, -1e-9]
    xlsx.write(path, [("Kennwerte", ["Probe", "Wert / nm"], [["=HYPERLINK(1)", "3.10"], ["007 <&>", "−2,5"]]),
                      ("Kurven", *xlsx.kurvenblatt([("s", "x", "y", [1, 2, 3], y)]))])
    with zipfile.ZipFile(path) as z:
        parts = {n: ElementTree.fromstring(z.read(n)) for n in z.namelist()}  # alles wohlgeformt
    assert not [c for p in parts.values() for c in p.iter(f"{NS}f")]  # nirgends eine Formel
    cells = {c.get("r"): c for c in parts["xl/worksheets/sheet1.xml"].iter(f"{NS}c")}
    assert cells["A2"].get("t") == "inlineStr" and cells["A2"].get("s") == "2"
    assert cells["B2"].findtext(f"{NS}v") == "3.10" and cells["B2"].get("t") is None
    assert cells["B3"].findtext(f"{NS}v") == "-2.5" and cells["A1"].get("s") == "1"
    curves = [float(v.text) for v in parts["xl/worksheets/sheet2.xml"].iter(f"{NS}v")]
    assert 0.1234567890123 in curves and -1e-9 in curves
    lines = tabelle._xlsx(path).splitlines()
    assert "=HYPERLINK(1)" in lines[1] and "007 <&>" in lines[2]


def test_bild_traegt_aufloesung():
    plot = make_plot("x")[0]
    plot.plot([0, 1], [0, 1])
    png = abbildung.rendern([plot.getPlotItem()], abbildung.Stil(breite=80, hoehe=50, dpi=300), "png")
    mime = abbildung.mimedaten(png)
    image = QtGui.QImage(mime.imageData())
    assert image.width() / image.dotsPerMeterX() * 1000 == pytest.approx(80, abs=0.1)
    raw = bytes(mime.data('application/x-qt-windows-mime;value="PNG"'))
    at = raw.index(b"pHYs") + 4
    assert struct.unpack(">IIB", raw[at:at + 9]) == (round(300 / 0.0254), round(300 / 0.0254), 1)


def test_diagramm_menue_deutsch_mit_bild_kopieren():
    plot = make_plot("x")[0]
    plot.plot([0, 1], [0, 1])
    vb = plot.getPlotItem().getViewBox()
    event = type("E", (), {"acceptedItem": vb})()
    menu = vb.scene().addParentContextMenus(vb, vb.getMenu(event), event)
    shown = [a.text() for a in menu.actions() if a.isVisible() and a.text()]
    assert {"Alles zeigen", "X-Achse", "Y-Achse", "Abbildung exportieren …", "Bild kopieren"} <= set(shown)
    assert not {"Mouse Mode", "Plot Options", "View All", "Export..."} & set(shown)
    next(a for a in menu.actions() if a.text() == "Bild kopieren").trigger()
    assert not app.clipboard().image().isNull()


def test_reiter_als_excel(tmp_path):
    view = QtWidgets.QWidget()
    layout = QtWidgets.QVBoxLayout(view)
    metrics, plot = ui.Metrics(), make_plot("δ")[0]
    metrics.set([("Maximum", "450 nm")])
    plot.plot([1.0, 2.0], [3.0, 4.0], name="Probe")
    for w in (metrics, table(["d"], [["3.1 ± 0.3"]]), plot):
        layout.addWidget(w)
    names = [s[0] for s in ui.tab_sheets(view)]
    assert names == ["Kennwerte", "Tabelle 1", "Kurven"]
    xlsx.write(tmp_path / "b.xlsx", ui.tab_sheets(view))


def test_vergleich_und_blatt_als_excel(tmp_path):
    from test_vergleich import _uv

    from peakwerk.app import MainWindow
    from peakwerk.blatt_view import SheetDialog

    window = MainWindow()
    window._ask_temp = lambda: "keep"
    window.compare("uv", [_uv(tmp_path / "u1.csv", 400), _uv(tmp_path / "u2.csv", 420)])
    view = window._vergleich_dialog.view("uv")
    sheets = view.excel_sheets()
    assert [s[0] for s in sheets] == ["Kennwerte", "Kurvendaten"]
    assert len(sheets[1][1]) == 4 and sheets[1][2][0][0] == view.curves[0][1][0]
    xlsx.write(tmp_path / "v.xlsx", sheets)
    sheet = SheetDialog(window)
    sheet.state["tem"] = {"d": [3.0, 3.5]}
    assert sheet.excel_sheets()[-1] == ("Einzelwerte", ["Kerndurchmesser / nm"], [[3.0], [3.5]])
