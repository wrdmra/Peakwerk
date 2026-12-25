"""Anzeigeeinstellungen je Methode: dauerhaft gespeichert, NMR-Schalter, Gruppennamen, Mausrad in der Signaltabelle."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pathlib import Path  # noqa: E402

import pyqtgraph as pg  # noqa: E402
from PySide6 import QtCore, QtGui, QtWidgets  # noqa: E402

from peakwerk import display, ui  # noqa: E402
from peakwerk.nmr.view import HL_C, MULT_C  # noqa: E402

DATA = Path(__file__).parent / "data"


def _app():
    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


def _reset(method):
    ui.settings().remove(f"anzeige/{method}")


def test_einstellungen_dauerhaft_und_ungueltiges_faellt_zurueck():
    _app()
    _reset("ir")
    assert display.get("ir") == {"line": "#1254b1", "width": 1.3, "grid": False, "labels": True}
    dialog = display.DisplayDialog("ir")
    dialog.fields["width"].setValue(2.5)
    dialog.fields["grid"].setChecked(True)
    dialog.accept()
    assert display.get("ir")["width"] == 2.5 and display.get("ir")["grid"]
    ui.settings().setValue("anzeige/ir/line", "keine Farbe")
    assert display.get("ir")["line"] == "#1254b1"
    _reset("ir")


def test_allgemein_auf_ir_angewandt():
    from peakwerk.ir.view import IrView

    _app()
    _reset("ir")
    view = IrView()
    display.save("ir", {"line": "#ff0000", "width": 2.0, "grid": False, "labels": False})
    display.apply(view)
    pen = view.curve.opts["pen"]
    assert pen.color().name() == "#ff0000" and pen.widthF() == 2.0
    label = pg.TextItem("1715")
    view.plot.addItem(label)  # später beim Neuzeichnen hinzugekommene Werte bleiben verborgen
    assert not label.isVisible()
    _reset("ir")
    display.apply(view)
    assert label.isVisible()


def _nmr():
    from peakwerk.app import MainWindow

    _app()
    _reset("nmr")
    w = MainWindow()
    w.views[0].open_path(DATA)
    v = w.views[0]
    v.list.setCurrentRow(1)  # 1H Ibuprofen
    v.smiles.setText("CC(C)Cc1ccc(cc1)C(C)C(=O)O")
    v.evaluate()
    return w, v


def _texts(v):
    return [it.toPlainText() for it in v._ann if isinstance(it, pg.TextItem)]


def test_nmr_schalter_und_gruppennamen_im_ganzen_spektrum(monkeypatch):
    # feste Textbreite: mit der Schrift anderer Tests passen die Namen sonst manchmal direkt an die Signale
    monkeypatch.setattr("peakwerk.nmr.view.text_px", lambda t: 8 * max(map(len, t.split("\n"))))
    w, v = _nmr()
    v.vb.autoRange()
    v._annotate()
    full = _texts(v)
    assert {"Isobutyl", "para-Benzol"} <= set(full)  # ganzes Spektrum: Namen der Gruppen
    # Name über seinen eigenen Signalen: Isobutyl (2.45, 1.85 | 0.90) wird von CH3–CH (1.50) unterbrochen
    pos = {}
    for it in v._ann:
        if isinstance(it, pg.TextItem) and it.toPlainText() in ("Isobutyl", "CH3-CH"):
            pos.setdefault(it.toPlainText(), []).append(it.pos().x())
    assert len(pos["Isobutyl"]) == 2 and len(pos["CH3-CH"]) == 2
    assert min(pos["Isobutyl"]) < min(pos["CH3-CH"]) < max(pos["Isobutyl"]) < max(pos["CH3-CH"])
    for it in v._ann:  # keine schrägen Linien von „δ Typ“ zur Klammer quer durch die Namenszeile
        if isinstance(it, pg.PlotCurveItem) and it.opts["pen"].color().name() in (MULT_C, HL_C):
            x, y = it.getData()
            conn = it.opts["connect"]
            assert not any(conn[i] and x[i] != x[i + 1] and y[i] != y[i + 1] for i in range(len(x) - 1))

    def numbers(texts):
        return [t for t in texts if t.replace(".", "", 1).isdigit()]

    assert numbers(full)  # Integralwerte
    v.apply_display({**display.get("nmr"), "peaks": False, "int_values": False, "int_curves": False,
                     "int_color": "#000000"})
    v._annotate()
    assert not numbers(_texts(v))  # keine Integral- und Peakwerte
    curves = [it for it in v._ann if isinstance(it, pg.PlotCurveItem) and it.opts["pen"].color().name() == "#000000"]
    assert not curves and v._strips()[1] == 6
    v.apply_display({**display.get("nmr"), "mults": False})
    v._annotate()
    assert any("Isobutyl" in t for t in _texts(v)) and not any(t.endswith((" d", " t", " m")) for t in _texts(v))
    w.hide()


def test_mausrad_verkleinert_spektrum_und_holt_es_zurueck():
    w, v = _nmr()
    w.resize(1200, 900)
    w.show()
    _app().processEvents()
    v.vsplit.setSizes([600, 250])
    before = v.vsplit.sizes()[0]

    def wheel(dy):
        vp = v.sig_table.viewport()
        pos = QtCore.QPointF(10, 10)
        ev = QtGui.QWheelEvent(pos, vp.mapToGlobal(pos), QtCore.QPoint(), QtCore.QPoint(0, dy),
                               QtCore.Qt.MouseButton.NoButton, QtCore.Qt.KeyboardModifier.NoModifier,
                               QtCore.Qt.ScrollPhase.NoScrollPhase, False)
        QtWidgets.QApplication.sendEvent(vp, ev)

    def settle():  # Gleiten zu Ende laufen lassen
        v._glide.setCurrentTime(v._glide.duration())
        _app().processEvents()

    wheel(-12)  # Touchpad: kleiner Schritt, kein Sprung
    settle()
    assert before - v.vsplit.sizes()[0] == 8
    assert len(v.curve.curve._drawn[3]["xData"]) < len(v.ds.spec.ppm) / 3  # sonst ruckelt das Verkleinern
    wheel(-120)
    assert v._glide.state() == QtCore.QAbstractAnimation.State.Running and v.vsplit.sizes()[0] > before - 88
    for _ in range(9):  # schnelle Rasten während des Gleitens: Ziel wandert weiter
        wheel(-120)
    settle()
    small = v.vsplit.sizes()[0]
    assert small == v.SPEC_MIN < before and v._ann  # danach wieder beschriftet
    assert v.curve.opts["pen"].widthF() == display.get("nmr")["width"]  # beim Gleiten 1 px, danach wie eingestellt
    for _ in range(10):
        wheel(120)
    settle()
    assert v.vsplit.sizes()[0] == before
    w.hide()
