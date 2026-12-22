"""V2: Molekül, Spektrum und Tabelle wählen gemeinsam aus; Bildexport; gemessene Werte."""
import os
import re

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
from PySide6 import QtCore, QtGui, QtWidgets  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtTest import QTest  # noqa: E402

from peakwerk.mol import core  # noqa: E402
from peakwerk.mol.spectra_view import _PALE, SpectraPanel, uncertain  # noqa: E402


def _panel(smiles: str, size=(900, 800)):
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    panel = SpectraPanel()
    panel.resize(*size)
    panel.show()
    panel.set_molecule(core.parse_local(smiles, "smiles"))
    app.processEvents()
    return panel


def _rows(page) -> set[int]:
    return {i.row() for i in page.table.selectionModel().selectedRows()}


def _highlighted(page) -> set[int]:
    return set(page.marked)


def _click(widget, point) -> None:
    QTest.mouseClick(widget, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, point)


def _label_point(page, atom: int) -> QtCore.QPoint:
    left, top, right, bottom = page.structure.boxes[atom]
    return page.structure.widget_point((left + right) / 2, (top + bottom) / 2).toPoint()


def _plot_point(page, ppm: float) -> QtCore.QPoint:
    scene = page.vb.mapViewToScene(QtCore.QPointF(ppm, 0.3))
    return page.plot.mapFromScene(scene)


def test_zahl_signal_tabelle_und_zurueck():
    panel = _panel("CCOC(C)=O")
    for key in ("1H", "13C"):
        panel.tabs.setCurrentWidget(panel.pages[key])
        QtWidgets.QApplication.processEvents()
        page, sigs = panel.pages[key], panel.signals[key]
        for i, s in enumerate(sigs):
            for atom in s.atoms:
                _click(page.structure, _label_point(page, atom))  # Zahl → Signal → Zeile
                assert i in page.selected and _rows(page) == page.selected and page.marks
                assert set(s.atoms) <= _highlighted(page)
            panel.select(key, set())
            page.table.selectRow(i)  # Tabelle → Atome und Spektrum
            assert page.selected == {i} and _highlighted(page) == set(s.atoms)
            assert {round(m.value(), 3) for m in page.marks} == {round(p, 3) for p, _ in (s.lines or [(s.delta, 1)])}
            panel.select(key, set())
            page.vb.setXRange(s.delta - 0.5, s.delta + 0.5, padding=0)
            _click(page.plot.viewport(), _plot_point(page, (s.lines or [(s.delta, 1)])[0][0]))  # Spektrum → Atome
            assert i in page.selected and i in _rows(page), (key, i)
            assert set(s.atoms) <= _highlighted(page)
            page.vb.autoRange()
    panel.close()


def test_leer_und_esc_heben_auf_zoom_bleibt():
    panel = _panel("CCO")
    page = panel.pages["1H"]
    _click(page.structure, _label_point(page, 0))
    assert page.selected
    _click(page.structure, QtCore.QPoint(2, 2))
    assert not page.selected and not _rows(page) and not page.marks and not _highlighted(page)
    panel.select("1H", {0})
    lo, hi = sorted(page.vb.viewRange()[0])
    _click(page.plot.viewport(), _plot_point(page, lo + 0.45 * (hi - lo)))  # zwischen den Signalen
    assert not page.selected
    panel.select("1H", {0})
    page.structure.setFocus()
    assert page.structure.atom_at(QtCore.QPointF(2, 2)) is None
    QTest.keyClick(page.structure, Qt.Key.Key_Escape)
    assert not page.selected
    # Ziehen im Spektrum zoomt und wählt nicht
    before = page.vb.viewRange()[0]
    view = page.plot.viewport()
    a, b = _plot_point(page, lo + 0.2 * (hi - lo)), _plot_point(page, lo + 0.6 * (hi - lo))
    QTest.mousePress(view, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, a)
    move = QtGui.QMouseEvent(QtCore.QEvent.Type.MouseMove, QtCore.QPointF(b), QtCore.QPointF(view.mapToGlobal(b)),
                             Qt.MouseButton.NoButton, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier)
    QtWidgets.QApplication.sendEvent(view, move)
    QTest.mouseRelease(view, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, b)
    assert page.vb.viewRange()[0] != before and not page.selected
    panel.close()


def test_gleichwertige_atome():
    for smiles in ("c1ccccc1", "Cc1ccc(C)cc1"):
        panel = _panel(smiles)
        for key in ("1H", "13C"):
            page = panel.pages[key]
            panel.tabs.setCurrentWidget(page)
            QtWidgets.QApplication.processEvents()
            for i, s in enumerate(panel.signals[key]):
                _click(page.structure, _label_point(page, s.atoms[-1]))
                assert page.selected == {i} and _highlighted(page) == set(s.atoms)
        assert max(len(s.atoms) for s in panel.signals["13C"]) == (6 if smiles == "c1ccccc1" else 4)
        panel.close()


def test_ch2_zwei_signale_ein_atom():
    panel = _panel("C=Cc1ccccc1")
    page, sigs = panel.pages["1H"], panel.signals["1H"]
    pair = {i for i, s in enumerate(sigs) if s.atoms == (0,)}
    assert len(pair) == 2
    _click(page.structure, _label_point(page, 0))
    assert page.selected == pair and _rows(page) == pair and _highlighted(page) == {0}
    page.table.selectRow(min(pair))
    assert page.selected == {min(pair)} and _highlighted(page) == {0}
    panel.close()


def test_klicktreffer_bei_anderer_groesse_passt_zum_bild():
    for size in ((500, 700), (1500, 900)):
        panel = _panel("CCOC(C)=O", size)
        page = panel.pages["13C"]
        panel.tabs.setCurrentWidget(page)
        QtWidgets.QApplication.processEvents()
        image = page.structure.grab().toImage()
        ratio = image.devicePixelRatio()
        for atom in page.structure.boxes:
            point = _label_point(page, atom)
            assert page.structure.atom_at(QtCore.QPointF(point)) == atom
            left, top, right, bottom = page.structure.boxes[atom]
            a = page.structure.widget_point(left, top) * ratio
            b = page.structure.widget_point(right, bottom) * ratio
            dark = [1 for x in range(int(a.x()), int(b.x()) + 1) for y in range(int(a.y()), int(b.y()) + 1)
                    if image.pixelColor(x, y).blue() > image.pixelColor(x, y).red() + 30]
            assert dark, (size, atom)  # dort steht wirklich die blaue Zahl
        panel.close()


def test_unsicher_blass_und_lesbar():
    def luminance(hex_color):
        c = QtGui.QColor(hex_color)
        lin = [v / 12.92 if v <= 0.04045 else ((v + 0.055) / 1.055) ** 2.4 for v in (c.redF(), c.greenF(), c.blueF())]
        return 0.2126 * lin[0] + 0.7152 * lin[1] + 0.0722 * lin[2]

    assert 1.05 / (luminance(_PALE) + 0.05) >= 3.0
    panel = _panel("CCO")
    page = panel.pages["1H"]
    fills = dict(re.findall(r"<text class='label-(\d+)' [^>]*fill='([^']*)'", page.annotation_svg))
    for s in panel.signals["1H"]:
        for atom in s.atoms:
            assert (fills[str(atom)] == _PALE) == uncertain(s, "1H")
    assert uncertain(next(s for s in panel.signals["1H"] if s.sd is None), "1H")  # OH
    assert len(set(fills.values())) == 2
    assert "OH" in page.structure.tips[2] and "Quelle" in page.structure.tips[2]
    panel.close()


def test_export_ohne_hervorhebung(tmp_path):
    panel = _panel("CCO")
    page = panel.pages["1H"]
    clean, image = page.annotation_svg, page.image()
    panel.select("1H", {0})
    assert page.save_image(tmp_path / "a.svg") and page.save_image(tmp_path / "a.png")
    assert (tmp_path / "a.svg").read_text(encoding="utf-8") == clean
    assert "#fff4c2" not in clean
    png = QtGui.QImage(str(tmp_path / "a.png"))
    assert png.width() / png.dotsPerMeterX() == __import__("pytest").approx(0.12, rel=0.001)
    assert png.dotsPerMeterX() * 0.0254 >= 300
    assert page.image() == image and png.pixelColor(0, 0).name() == "#ffffff"
    page.copy_button.click()
    assert QtWidgets.QApplication.clipboard().image().size() == image.size()
    panel.close()


def test_gemessene_werte():
    panel = _panel("CCOC(C)=O")
    page = panel.pages["13C"]
    assert not page.source.isEnabled() and "Messung" in page.source.toolTip()
    x = np.linspace(0, 200, 20001)
    y = sum(np.exp(-((x - c) / 0.05) ** 2) for c in (170.9, 60.2, 14.1))  # das vierte C fehlt in der Messung
    panel.overlay(x, y, "13C")
    assert page.source.isEnabled()
    predicted = page.annotation_svg
    page.source.setCurrentIndex(1)
    shown = re.findall(r"<text class='label-\d+'[^>]*>([^<]*)</text>", page.annotation_svg)
    assert sorted(shown) == ["14,1", "170,9", "60,2"] and _PALE not in page.annotation_svg
    missing = next(s for s, c in zip(panel.signals["13C"], panel.compared["13C"]) if c["peak"] is None)
    assert not set(missing.atoms) & set(page.structure.boxes)
    panel.tabs.setCurrentWidget(page)
    QtWidgets.QApplication.processEvents()
    _click(page.structure, _label_point(page, next(iter(page.structure.boxes))))
    assert page.selected and {round(m.value(), 1) for m in page.marks} & {170.9, 60.2, 14.1}  # auch am Messpeak
    page.source.setCurrentIndex(0)
    assert page.annotation_svg == predicted
    panel.set_molecule(core.parse_local("CCO", "smiles"))
    assert not page.source.isEnabled() and page.source.currentIndex() == 0
    panel.close()


def test_grosse_molekuele_bekommen_mehr_hoehe():
    from PySide6.QtWidgets import QApplication

    from peakwerk.mol import core
    from peakwerk.mol.spectra_view import SpectraPanel

    QApplication.instance() or QApplication([])
    panel = SpectraPanel()
    heights = []
    for smi in ("CCO", "OC1Cc2c(O)cc(O)cc2OC1c1ccc(O)c(O)c1"):
        panel.set_molecule(core.resolve(smi)[0])
        heights.append(panel.pages["1H"].structure.maximumHeight())
    assert heights[0] == 200 < heights[1] <= 280
