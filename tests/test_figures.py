from pathlib import Path
import json

import numpy as np
import pytest
from PySide6 import QtCore, QtGui, QtTest, QtWidgets
from scipy.special import chdtr

from peakwerk.cif.view import CifView

CIF = Path(__file__).parent / "data" / "cif" / "sucrose.cif"


@pytest.fixture
def view():
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = CifView()
    v.resize(1150, 780)
    v.show()
    v.open_path(CIF)
    v.show_h.setChecked(False)
    v.label_mode.setCurrentText("Heteroatome")
    app.processEvents()
    yield v
    v.close()


def test_probability_and_caption(view):
    p = view.plot
    for prob in (30, 50, 70, 90):
        view.style.setCurrentText(f"Ellipsoide ({prob} %)")
        assert chdtr(3, p.factor**2) == pytest.approx(prob / 100)
        assert f"{prob} %" in view.figure_caption()
        assert "ausgeblendet" in view.figure_caption()
        assert p._pick_r[0] == pytest.approx(max(.2, p.factor * np.sqrt(np.linalg.eigvalsh(p.s.u[0])[-1])))
    view.style.setCurrentText("Stäbe")
    assert "%" not in view.figure_caption()


def test_figure_session(view, monkeypatch):
    p = view.plot
    label = p._labels[0]
    pos = p.mapFromScene(label.scenePos()) + label.boundingRect().center().toPoint()
    target = pos + QtCore.QPoint(25, 16)
    QtTest.QTest.mousePress(p.viewport(), QtCore.Qt.MouseButton.LeftButton, pos=pos)
    QtTest.QTest.mouseMove(p.viewport(), target)
    QtTest.QTest.mouseRelease(p.viewport(), QtCore.Qt.MouseButton.LeftButton, pos=target)
    assert p.offsets
    p.selection = list(p._bonds[0])
    monkeypatch.setattr(QtWidgets.QInputDialog, "getItem", lambda *args: ("Ausgewählte Atome", True))
    monkeypatch.setattr(QtWidgets.QColorDialog, "getColor", lambda *args: QtGui.QColor("#113355"))
    monkeypatch.setattr(QtWidgets.QInputDialog, "getInt", lambda *args: (180, True))
    view._choose_color()
    view._choose_bond()
    assert p.atom_color(p.selection[0]) == "#113355"
    assert p.widths[p.bond_key(*p.selection)] == 1.8
    view.bond_width.setValue(120)
    p._rotate(25, 35)
    state = json.loads(json.dumps(view.state()))
    view._reset_figure()
    assert not p.colors and not p.offsets and not p.widths
    view.restore(state, CIF)
    assert p.offsets == state["offsets"] and p.colors == state["colors"] and p.widths == state["widths"]
    assert np.allclose(p.rot, state["rotation"]) and p.bond_scale == 1.2
    view.open_path(CIF)
    assert not p.offsets and not p.colors and not p.widths


def test_picture_formats(view, tmp_path):
    p = view.plot
    for suffix in ("pdf", "svg", "png"):
        path = tmp_path / ("figure." + suffix)
        p.export(str(path), scale=2)
        assert path.stat().st_size > 1000
        if suffix == "pdf":
            assert path.read_bytes().startswith(b"%PDF")
    img = QtGui.QImage(str(path))
    assert img.width() == 2 * p.viewport().width() and img.pixelColor(0, 0).alpha() == 0
    p.export(str(path), scale=1, transparent=False)
    assert QtGui.QImage(str(path)).pixelColor(0, 0).alpha() == 255
    data = path.read_bytes()
    with pytest.raises(ValueError):
        p.export(str(path), scale=100)
    assert path.read_bytes() == data
    with pytest.raises(OSError):
        p.export(str(tmp_path / "missing" / "figure.svg"))
