from pathlib import Path

import numpy as np
import pytest
from PySide6 import QtWidgets

from aprogram.cif import contacts, core
from aprogram.cif.view import CifView

DATA = Path(__file__).parent / "data" / "cif"


def model(elements, xyz, bonds):
    n = len(elements)
    return core.Structure([f"{el}{i}" for i, el in enumerate(elements)], elements, np.array(xyz, float),
                          np.ones(n, bool), bonds, np.eye(3) * 10, np.tile(np.eye(3), (n, 1, 1)),
                          np.zeros(n, bool), np.zeros(n, int))


def test_short_and_directional_contacts():
    s = model(["C", "Br", "O"], [[0, 0, 0], [1.9, 0, 0], [5, 0, 0]], [(0, 1)])
    hit, = contacts.analyze(s)[0]
    assert hit.kind == "Halogenbrücke" and hit.angle == 180 and hit.distance == pytest.approx(3.1)
    s.xyz[2] = [1.9, 3.1, 0]
    hit, = contacts.analyze(s)[0]
    assert hit.kind == "Kurzkontakt"
    s.part[:] = [1, 1, 2]
    assert contacts.analyze(s) == ([], [])
    s.part[:] = 0
    s.bonds.append((0, 2))
    assert contacts.analyze(s) == ([], [])


def test_ch_pi_contact():
    phi = np.arange(6) * np.pi / 3
    ring = [[1.4*np.cos(a), 1.4*np.sin(a), 0] for a in phi]
    s = model(["C"]*7 + ["H"], ring + [[0, 0, 3.8], [0, 0, 2.8]],
              [(i, (i+1) % 6) for i in range(6)] + [(6, 7)])
    hit, = [c for c in contacts.analyze(s)[0] if c.ring]
    assert hit.kind == "C–H···π" and hit.angle == 180 and hit.distance == pytest.approx(2.8)
    s.xyz[6] = [1, 0, 2.8]
    assert not any(c.ring for c in contacts.analyze(s)[0])


def test_supercell_symmetry_and_network():
    d, lps = core.read(DATA / "sucrose.cif")
    unit = core.pack(core.structure(d, lps), lps)
    s = contacts.repeat(unit, (2, 2, 2))
    assert len(s.labels) == 720 and s.asym.sum() == 45 and len(s.bonds) == 8 * len(unit.bonds)
    assert np.allclose(s.xyz[-90:] - s.xyz[:90], s.cell_m @ np.ones(3))
    assert s.symmetry(630) == "x+1,y+1,z+1"
    for i, (m, t) in enumerate(s.operations):
        source = s.labels.index(s.labels[i].rstrip("'"))
        assert np.allclose(s.xyz[i], s.cell_m @ (m @ np.linalg.solve(s.cell_m, s.xyz[source]) + t))
    hits, groups = contacts.analyze(s)
    assert len(groups) == 1 and len(groups[0]) == 16
    assert sum(c.network == 1 for c in hits) == 37
    assert all(c.angle >= 120 for c in hits if c.network)
    with pytest.raises(ValueError):
        contacts.repeat(s, (2, 2, 2))
    with pytest.raises(ValueError):
        contacts.repeat(unit, (1, 0, 1))


def test_bonds_across_cell_boundary():
    s = model(["C", "C"], [[0.7, 0, 0], [9.3, 0, 0]], [])
    s.periodic = True
    assert contacts.repeat(s, (2, 1, 1)).bonds == [(1, 2)]


def test_packing_view(tmp_path):
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = CifView()
    path = DATA / "sucrose.cif"
    v.open_path(path)
    v.packing.setChecked(True)
    v.show_cell.setChecked(True)
    v.repeats[0].setValue(2)
    assert len(v.plot.s.labels) == 180 and len(v.plot.cell_item.xData) == 40
    assert v.network.count() > 1
    v.network.setCurrentIndex(1)
    assert len(v.plot.net_edges) == sum(c.network == 1 for c in v.neighbors)
    row = next(i for i, c in enumerate(v.neighbors) if c.network == 1)
    v.neighbor_table.cellDoubleClicked.emit(row, 0)
    assert "H-Brücke" in v.plot.detail and len(v.plot.selection) == 3
    v.keep_measure()
    v.write_pdf(tmp_path / "contacts.pdf")
    assert (tmp_path / "contacts.pdf").stat().st_size > 1000
    state = v.state()
    v.restore(state, path)
    assert v.network.currentIndex() == 1
    assert v.plot.counts == (2, 1, 1) and v.measures() == state["measures"]
    v.restore(dict(state, repeats=[-1, 999, 2]), path)
    assert v.plot.counts == (1, 1, 1)
    v.packing.setChecked(False)
    assert len(v.plot.s.labels) == 45 and len(v.plot.hb_item.xData) == 14
    v.close()
