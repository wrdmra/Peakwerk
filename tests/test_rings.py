from pathlib import Path

import numpy as np
import pytest
from PySide6 import QtCore, QtWidgets

from peakwerk.cif import core, rings
from peakwerk.cif.view import CifView

RES = Path(__file__).parent / "data" / "cif" / "benzol.res"


def test_planes():
    x = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]], float)
    a = rings.plane(x)
    assert a.rms == 0
    assert rings.angle(a, rings.plane(x[::-1] + 8)) == pytest.approx(0)
    assert rings.angle(a, rings.plane(x[:, [0, 2, 1]])) == pytest.approx(90)
    x[:, 2] = x[:, 1]
    assert rings.angle(a, rings.plane(x)) == pytest.approx(45)
    with pytest.raises(ValueError):
        rings.plane(np.ones((3, 3)))


def test_sucrose_nonplanar_rings():
    d, lps = core.read(RES.with_name("sucrose.cif"))
    s = core.structure(d, lps)
    rs = list(rings.find(s))
    assert sorted(len(ids) for ids, _ in rs) == [5, 6]
    assert all(p.rms > 0.1 for _, p in rs)
    assert not list(rings.contacts(s, rs, lps))


def test_fused_rings():
    s = core.structure(*core.read(RES))
    assert [len(ids) for ids, _ in rings.find(s)] == [6]
    s.bonds = [(0, 1), (1, 2), (2, 6), (6, 8), (8, 7), (7, 0), (0, 6)]
    assert [len(ids) for ids, _ in rings.find(s)] == [4, 4]
    s.part[0], s.part[6] = 1, 2
    assert not list(rings.find(s))


def test_offset_stack_and_exclusions():
    s = core.structure(*core.read(RES))
    rs = list(rings.find(s))
    assert not list(rings.contacts(s, rs, []))
    s.cell_m[:, 2] = [1, 0, 3.5]
    hits = list(rings.contacts(s, rs, []))
    assert len(hits) == 2
    assert {c.symmetry for c in hits} == {"x,y,z-1", "x,y,z+1"}
    for c in hits:
        assert c.height == pytest.approx(3.5) and c.offset == pytest.approx(1)
        assert c.tilt == pytest.approx(0) and c.distance == pytest.approx(np.hypot(1, 3.5))
    s.cell_m[:, 2] = [3, 0, 3.5]
    assert not list(rings.contacts(s, rs, []))
    s.cell_m[:, 2] = [0, 0, 3.5]
    s.xyz[0, 2] = 1
    assert not list(rings.contacts(s, list(rings.find(s)), []))


def test_tilted_pair():
    s = core.structure(*core.read(RES))
    ids, a = next(rings.find(s))
    s.cell_m = np.eye(3) * 20
    for deg in (20, 45):
        x = np.radians(deg)
        rotation = np.array([[1, 0, 0], [0, np.cos(x), -np.sin(x)], [0, np.sin(x), np.cos(x)]])
        partner = s.xyz[ids] @ rotation.T + [0, 0, 3.6]
        s.xyz = np.vstack((s.xyz[:12], partner))
        s.part = np.zeros(18, int)
        s.elements = ["C"] * 18
        rs = [(ids, a), (list(range(12, 18)), rings.plane(partner))]
        hits = list(rings.contacts(s, rs, []))
        if deg == 20:
            assert len(hits) == 1 and hits[0].tilt == pytest.approx(deg)
        else:
            assert not hits


def test_ring_view(tmp_path):
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = CifView()
    path = tmp_path / "stack.res"
    path.write_text(RES.read_text().replace("10.0000 90.000", "3.5000 90.000"))
    v.open_path(path)
    assert v.ring_table.rowCount() == 0
    v.grow.setChecked(True)
    assert v.ring_table.rowCount() == 1 and v.contact_table.rowCount() == 2
    v.ring_table.cellDoubleClicked.emit(0, 0)
    assert len(v.plot.selection) == 6 and len(v.plot.centers.data) == 1
    v._plane(False)
    v.plot.selection = v.ring_list[0][0][:3]
    v._plane(True)
    assert "0.00°" in v.plot.detail
    v.contact_table.cellDoubleClicked.emit(0, 0)
    v.plot._rotate(25, 30)
    assert len(v.plot.centers.data) == 2 and "3.500 Å" in v.plot.caption.toPlainText()
    v.keep_measure()
    assert "Versatz" in v.measures()[0]
    v.plot.export(str(tmp_path / "stack.svg"))
    assert "3.500" in (tmp_path / "stack.svg").read_text(encoding="utf-8")
    v.write_pdf(tmp_path / "rings.pdf")
    assert (tmp_path / "rings.pdf").stat().st_size > 1000

    def choose_carbon():
        dlg = app.activeModalWidget()
        dlg.findChild(QtWidgets.QComboBox).setCurrentText("C")
        dlg.accept()

    QtCore.QTimer.singleShot(0, choose_carbon)
    v._filter_atoms()
    assert len(v.plot._atoms) == 6 and not v.plot.focus
    state = v.state()
    v.restore(state, path)
    assert len(v.plot._atoms) == 6 and v.measures() == state["measures"]
    v._reset_visibility()
    assert len(v.plot._atoms) == 12
    v.plot.atom_filter = ("", 0.1, 0.)
    v._options()
    assert not len(v.plot._atoms)
    v.open_path(RES)
    assert not v.measures() and v.plot.atom_filter is None and not v.plane_a
    v.close()
