from pathlib import Path

import gemmi
import numpy as np
import pytest

from peakwerk.cif import core, maps

RES = Path(__file__).parent / "data" / "cif" / "benzol.res"
FCF = """data_example
loop_
_refln_index_h
_refln_index_k
_refln_index_l
_refln_F_squared_meas
_refln_F_calc
_refln_phase_calc
"""


def test_fourier_phase_friedel_and_ccp4(tmp_path):
    d, loops = core.read(RES)
    loops[0]["_space_group_symop_operation_xyz"] = ["x,y,z"]
    path = tmp_path / "test.fcf"
    path.write_text(FCF + "1 0 0 8 2 90\n-1 0 0 10 2 -90\n")
    data = maps.load(path, d, loops)
    assert len(data.indices) == 1
    for diff, amplitude in ((True, 1), (False, 3)):
        grid = data.grid(diff)
        x = np.arange(grid.nu) / grid.nu
        expected = 2 * amplitude * np.sin(2*np.pi*x) / 1000
        np.testing.assert_allclose(grid.array[:, 0, 0], expected, atol=1e-8)
        out = tmp_path / "map.ccp4"
        maps.write_grid(grid, out)
        restored = gemmi.read_ccp4_map(str(out)).grid
        np.testing.assert_allclose(restored.array, grid.array)
        assert restored.unit_cell.volume == pytest.approx(1000)


def test_cif_table_with_hkl_extension(tmp_path):
    path = tmp_path / "cod.hkl"
    path.write_text("# provenance\n\n" + FCF + "_refln_observed_status\n1 0 0 9 2 0 o\n2 0 0 16 3 0 x\n")
    data = maps.load(path, *core.read(RES), True)
    assert data.source == "FCF-Phasen"
    assert data.fo.tolist() == [3.0]


def test_list4_model_phases(tmp_path):
    d, loops = core.read(RES)
    path = tmp_path / "test.fcf"
    path.write_text(FCF.split("_refln_F_calc")[0] + "_refln_F_squared_calc\n1 0 0 9 4\n")
    data = maps.load(path, d, loops, True)
    assert data.fc[0] == pytest.approx(2)
    assert data.grid(True).array[0, 0, 0] == pytest.approx(.002)
    assert "Modell" in data.source


def test_hkl_fixed_width_scale_absences_and_end(tmp_path):
    path = tmp_path / "test.hkl"
    path.write_text("   1   0   012345.67    1.00\n0 1 0 9 1\n1 1 0 25 1\n0 0 0 0 0\ntrailer\n")
    d, loops = core.read(RES.with_name("sucrose.cif"))
    data = maps.load(path, d, loops)
    assert len(data.indices) == 2  # 010 in P 21
    assert np.dot(data.fo, data.fo-data.fc) == pytest.approx(0, abs=1e-6)
    assert np.isfinite(data.grid(False).array).all()


@pytest.mark.parametrize("name, text", [
    ("bad.hkl", "0 0 0 0 0"), ("bad.hkl", "bad"), ("bad.hkl", "999 0 0 25 2"),
    ("bad.fcf", FCF.replace("loop_", "_cell_length_a 20\nloop_") + "1 0 0 9 2 0"),
    ("bad.fcf", "data_a\n_cell_length_a 10"),
])
def test_bad_input(tmp_path, name, text):
    path = tmp_path / name
    path.write_text(text)
    with pytest.raises(ValueError):
        maps.load(path, *core.read(RES), True)


def test_view_and_session(tmp_path):
    from peakwerk.cif.view import CifView, QtWidgets

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    view = CifView()
    path = tmp_path / "test.fcf"
    path.write_text(FCF + "1 0 0 9 2 0")
    view.open_path(RES)
    view.open_path(path)
    panel = view.maps
    assert panel.image.image[0, 0] == pytest.approx(.002)
    panel.mode.setCurrentIndex(1)
    panel.axis.setCurrentIndex(0)
    panel.slider.setValue(16)
    state = view.state()
    view.open_path(RES.with_name("sucrose.cif"))
    assert panel.grid is None and not panel.export.isEnabled()
    view.restore(state, RES)
    app.processEvents()
    np.testing.assert_allclose(panel.image.image, -.006, atol=1e-8)
    path.write_text("no data")
    view.open_path(path)
    assert panel.grid is None and panel.image.image is None
    view.close()


def test_job_uses_separate_files(tmp_path):
    from peakwerk.cif.map_view import prepare_job

    source, hkl = tmp_path / "x.res", tmp_path / "x.hkl"
    source.write_bytes(RES.read_bytes())
    hkl.write_text("1 0 0 4 1")
    folder = prepare_job(source, hkl)
    assert (folder / "struktur.ins").read_bytes() == source.read_bytes()
    assert (folder / "struktur.hkl").read_bytes() == hkl.read_bytes()
    assert prepare_job(source, hkl) != folder
    source.write_text("+external.ins")
    with pytest.raises(ValueError):
        prepare_job(source, hkl)


def test_density_and_section_on_analytic_map(tmp_path):
    """Abnahme 1.9.0: bekannte Karte prüft Vorzeichen und Lage."""
    d, loops = core.read(RES)
    loops[0]["_space_group_symop_operation_xyz"] = ["x,y,z"]
    path = tmp_path / "test.fcf"
    path.write_text(FCF + "1 0 0 8 2 90\n-1 0 0 10 2 -90\n")
    grid = maps.load(path, d, loops).grid(True)  # 2 sin(2πx)/1000
    assert maps.density(grid, [.25, .3, .7]) == pytest.approx(.002, rel=1e-3)
    assert maps.density(grid, [.75, 0, 0]) == pytest.approx(-.002, rel=1e-3)
    assert maps.density(grid, [1.25, 0, 0]) == pytest.approx(.002, rel=1e-3)  # periodisch
    n = grid.array.shape[0]
    assert maps.section_index(grid, [.25, 0, 0], 0) == n // 4
    assert maps.section_index(grid, [-.0001, 0, 0], 0) == 0


def test_neighbours_oblique_cell_symmetry_and_boundary():
    """Abnahme 1.9.0: schiefwinklige Zelle, Nachbarn über die Zellgrenze und über Symmetrie."""
    a, b, c, beta = 10.0, 12.0, 8.0, 110.0
    cell_m = core.to_cartesian((a, b, c, 90, beta, 90))
    lps = [{"_atom_site_label": ["C1", "O1"], "_atom_site_type_symbol": ["C", "O"],
            "_atom_site_fract_x": ["0.95", "0.2"], "_atom_site_fract_y": ["0.25", "0.2"],
            "_atom_site_fract_z": ["0", "0.2"]},
           {"_space_group_symop_operation_xyz": ["x,y,z", "-x,-y,-z"]}]
    near = dict(maps.neighbours([.05, .25, 0], lps, cell_m))  # Inversionsbild liegt 0,5 b entfernt
    assert near["C1"] == pytest.approx(.1 * a)  # über die Zellgrenze x = 1
    assert maps.neighbours([.8, .8, .8], lps, cell_m)[0] == ("O1", pytest.approx(0, abs=1e-9))  # Bild −x,−y,−z
    expected = np.sqrt((.1 * a) ** 2 + (.1 * c) ** 2 + 2 * .01 * a * c * np.cos(np.radians(beta)))
    lps[0]["_atom_site_fract_x"][0], lps[0]["_atom_site_fract_y"][0], lps[0]["_atom_site_fract_z"][0] = "0.1", "0", "0.1"
    assert dict(maps.neighbours([0, 0, 0], lps, cell_m))["C1"] == pytest.approx(expected)  # Bild bei −x,−y,−z gleich weit
    assert maps.neighbours([.5, .5, .5], lps, cell_m, limit=.5) == []


def test_q_peak_opens_map_section(tmp_path):
    """1.9.0: Klick auf einen Q-Peak öffnet den Kartenschnitt und nennt Dichte und Nachbarn."""
    from peakwerk.cif.view import CifView, QtWidgets

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    view = CifView()
    view.open_path(RES)
    view._select_peak(0, 0)  # ohne Reflexe: nur Markierung im Modell
    assert view.tabs.currentWidget() is view.plot and view.plot.peak_index == 0
    path = tmp_path / "test.fcf"
    path.write_text(FCF + "1 0 0 9 2 0\n0 1 0 16 3 0\n0 0 1 4 1 0\n")
    view.maps.load(path)
    view.maps.axis.setCurrentIndex(0)
    view._select_peak(0, 0)
    m = view.maps
    assert view.tabs.currentWidget() is m and view.plot.peak_index == 0
    assert m.slider.value() == maps.section_index(m.grid, [.3, .3, .3], 0)
    x, y = m.marker.getData()
    assert list(x) == pytest.approx([.3]) and list(y) == pytest.approx([.3])
    text = m.point.text()
    assert text.startswith("Q1 · x 0.3000") and "ρ = " in text and "Fo − Fc" in text
    assert ("Nächste Atome: " in text) or ("Kein Atom" in text)
    m.slider.setValue((m.slider.value() + 3) % (m.slider.maximum() + 1))
    assert len(m.marker.getData()[0]) == 0  # anderer Schnitt: keine Markierung
    m.mode.setCurrentIndex(1)
    assert "(Fo," in m.point.text()
    view.close()


def test_click_in_map_describes_point(tmp_path):
    """1.9.0: Klick in die Karte nennt Koordinaten, Dichte und Nachbarn der Stelle."""
    from types import SimpleNamespace

    from peakwerk.cif.view import CifView, QtCore, QtWidgets

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    view = CifView()
    view.open_path(RES)
    path = tmp_path / "test.fcf"
    path.write_text(FCF + "1 0 0 9 2 0\n0 1 0 16 3 0\n0 0 1 4 1 0\n")
    m = view.maps
    m.load(path)
    m.axis.setCurrentIndex(2)
    m.slider.setValue(0)
    scene = m.plot.getViewBox().mapViewToScene(QtCore.QPointF(.139, 1.0))  # C1 bei (0.139, 0, 0), v = 1 ≡ 0
    m._clicked(SimpleNamespace(button=lambda: QtCore.Qt.MouseButton.LeftButton, scenePos=lambda: scene))
    f = m.marked[1]
    assert f == pytest.approx([.139, 0, 0], abs=1e-6)
    text = m.point.text()
    assert text.startswith("Punkt · x 0.1390") and f"ρ = {maps.density(m.grid, f):.3f}" in text
    assert "Nächste Atome: C1 0.00 Å" in text
    assert list(m.marker.getData()[0]) == pytest.approx([.139])
    m._clicked(SimpleNamespace(button=lambda: QtCore.Qt.MouseButton.RightButton, scenePos=lambda: scene))
    assert m.marked[1] is f  # rechte Taste wählt nichts
    view.close()


def test_positive_and_negative_contours(tmp_path):
    """1.9.0: positive und negative Konturen getrennt in Vielfachen von σ."""
    from peakwerk.cif.view import CifView, QtWidgets

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    view = CifView()
    view.open_path(RES)
    view.lps[0]["_space_group_symop_operation_xyz"] = ["x,y,z"]  # wie die analytische Karte oben
    path = tmp_path / "test.fcf"
    path.write_text(FCF + "1 0 0 8 2 90\n-1 0 0 10 2 -90\n")  # 2 sin(2πx)/1000
    m = view.maps
    m.load(path)
    m.axis.setCurrentIndex(2)
    sigma = maps.sigma(m.grid)
    assert sigma == pytest.approx(.002 / np.sqrt(2), rel=1e-3)
    pos, neg = m.contours
    plus, minus = m.levels_sigma
    plus.setValue(1)
    minus.setValue(1.2)
    assert pos.level == pytest.approx(sigma) and neg.level == pytest.approx(-1.2 * sigma)

    def xs(item):
        item.generatePath()
        mapped = item.transform().map(item.path)
        return sorted({round(mapped.elementAt(i).x, 3) for i in range(mapped.elementCount())})
    # sin(2πx) = 1/√2 bei x = 1/8 und 3/8; = −1,2/√2 bei x = 0,5 + asin(0,8485)/2π und 1 − …
    assert xs(pos) == pytest.approx([.125, .375], abs=.01)
    a = np.arcsin(1.2 / np.sqrt(2)) / (2 * np.pi)
    assert xs(neg) == pytest.approx([.5 + a, 1 - a], abs=.01)
    minus.setValue(0)
    assert neg.path is None or neg.data is None  # 0 = aus
    state = view.state()
    assert state["map_contours"] == [1, 0]
    plus.setValue(4)
    view.restore(state, RES)
    assert [b.value() for b in m.levels_sigma] == [1, 0]
    view.close()


def test_map_extrema_on_analytic_map(tmp_path):
    d, loops = core.read(RES)
    loops[0]["_space_group_symop_operation_xyz"] = ["x,y,z"]
    path = tmp_path / "test.fcf"
    path.write_text(FCF + "1 0 0 8 2 90\n-1 0 0 10 2 -90\n")
    found = maps.extrema(maps.load(path, d, loops).grid(True), count=3)
    assert [n for n, _, _ in found] == ["M+1", "M+2", "M+3", "M−1", "M−2", "M−3"]
    assert all(f[0] == pytest.approx(.25) and rho == pytest.approx(.002, rel=1e-3) for n, f, rho in found[:3])
    assert all(f[0] == pytest.approx(.75) and rho == pytest.approx(-.002, rel=1e-3) for n, f, rho in found[3:])


def test_extrema_merge_symmetry_equivalents():
    """Extrema, die nur über die Raumgruppe (hier P-1) auseinander hervorgehen, erscheinen einmal."""
    grid = gemmi.FloatGrid(20, 20, 20)
    grid.set_unit_cell(gemmi.UnitCell(10, 10, 10, 90, 90, 90))
    grid.spacegroup = gemmi.SpaceGroup("P -1")
    a = grid.array
    a[4, 6, 2] = a[-4, -6, -2] = 3  # (0,2 0,3 0,1) und Inversionsbild
    a[10, 10, 15] = 2
    found = maps.extrema(grid, count=5)
    assert [(n, rho) for n, _, rho in found] == [("M+1", 3), ("M+2", 2)]
    grid.spacegroup = gemmi.SpaceGroup("P 1")
    assert len(maps.extrema(grid, count=5)) == 3


def test_res_peaks_and_map_extrema_marked_and_image_export(tmp_path):
    """1.9.0: RES-Peaks und Kartenextrema getrennt, Bild mit Quelle, Phasen, Skalierung und Kartenart."""
    from peakwerk.cif.view import CifView, QtGui, QtWidgets

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    view = CifView()
    view.open_path(RES)
    path = tmp_path / "test.fcf"
    path.write_text(FCF + "1 0 0 9 2 0\n0 1 0 16 3 0\n0 0 1 4 1 0\n")
    m = view.maps
    m.load(path)
    assert m.extrema_table.rowCount() == len(m.extrema) > 0
    name, f, rho = m.extrema[0]
    assert m.extrema_table.item(0, 0).text() == name and m.extrema_table.item(0, 4).text() == f"{rho:.3f}"
    m.extrema_table.cellDoubleClicked.emit(0, 0)
    assert m.marked[0] == name and m.point.text().startswith(name)
    assert f"{f[0]:.4f}" in m.point.text()
    m.axis.setCurrentIndex(2)
    m.slider.setValue(maps.section_index(m.grid, [.3, .3, .3], 2))
    assert list(m.q_item.getData()[0]) == pytest.approx([.3])  # Q1 aus der RES-Datei als Raute
    m.slider.setValue((m.slider.value() + 5) % (m.slider.maximum() + 1))
    assert len(m.q_item.getData()[0]) == 0
    shown = [e for e in m.extrema if maps.section_index(m.grid, e[1], 2) == m.slider.value()]
    assert len(m.ext_item.getData()[0]) == len(shown)
    out = tmp_path / "schnitt.png"
    assert m.save_image(out)
    img = QtGui.QImage(str(out))
    text = img.text("Description")
    assert not img.isNull() and img.height() > m.plot.grab().height()
    for part in ("benzol.res + test.fcf", "FCF-Phasen", "Fo − Fc-Karte", "Schnitt z = ", "Konturen +3 σ / −3 σ", "Rauten: Q-Peaks"):
        assert part in text
    m.mode.setCurrentIndex(1)
    assert "Fo-Karte" in m.caption()
    view.close()


def test_isosurface_on_analytic_map(tmp_path):
    """1.9.0: Isofläche der bekannten Karte liegt bei sin(2πx) = Schwelle, Vorzeichen getrennt."""
    d, loops = core.read(RES)
    loops[0]["_space_group_symop_operation_xyz"] = ["x,y,z"]
    path = tmp_path / "test.fcf"
    path.write_text(FCF + "1 0 0 8 2 90\n-1 0 0 10 2 -90\n")
    grid = maps.load(path, d, loops).grid(True)  # 2 sin(2πx)/1000
    verts, faces = maps.isosurface(grid, .002 / np.sqrt(2))
    assert len(faces) and faces.max() < len(verts)
    assert np.allclose(np.sort(np.unique(np.round(verts[:, 0], 2))), [.13, .37], atol=.01)  # 1/8 und 3/8
    assert verts[:, 1:].min() >= 0 and verts[:, 1:].max() == pytest.approx(1)  # ganze Zelle, periodisch
    neg, _ = maps.isosurface(grid, -.002 / np.sqrt(2))
    assert np.allclose(np.unique(np.round(neg[:, 0], 2)), [.63, .87], atol=.01)
    assert len(maps.isosurface(grid, 1)[1]) == 0


def test_isosurfaces_in_structure_view(tmp_path):
    """1.9.0: Isoflächen bei ±σ in der Strukturansicht, Deckkraft einstellbar, mit Sitzung gespeichert."""
    from peakwerk.cif.view import CifView, QtWidgets

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    view = CifView()
    view.open_path(RES)
    view.lps[0]["_space_group_symop_operation_xyz"] = ["x,y,z"]
    path = tmp_path / "test.fcf"
    path.write_text(FCF + "1 0 0 8 2 90\n-1 0 0 10 2 -90\n")
    m, plot = view.maps, view.plot
    m.load(path)
    assert plot.surfaces == [] and all(it.path().isEmpty() for it in plot.surface_items)
    m.levels_sigma[0].setValue(1)
    m.levels_sigma[1].setValue(1)
    m.iso.setChecked(True)
    assert [c for _, _, c in plot.surfaces] == ["#1256ab", "#b21e48"]
    xyz, faces, _ = plot.surfaces[0]
    frac = np.linalg.solve(plot.s.cell_m, xyz.T).T
    assert np.allclose(np.unique(np.round(frac[:, 0] % 1, 2)), [.13, .37], atol=.01)  # positive Fläche bei sin = 1/√2
    atoms = np.linalg.solve(plot.s.cell_m, plot.s.xyz[plot._vis].T).T
    # Flächen sind Ebenen x = konst.: in y und z reichen sie über das ganze Molekül, auch unter 0
    assert (frac[:, 1:].min(axis=0) < 0).all() and (frac[:, 1:].max(axis=0) >= atoms[:, 1:].max(axis=0)).all()
    plot.box.setRange(xRange=(0, .1), yRange=(0, .1), padding=0)
    plot.fit()
    shown = plot.box.viewRect()
    for xyz_k, _, _ in plot.surfaces:  # Einpassen zeigt die Flächen ganz
        q = ((xyz_k - plot._project()[1]) @ plot.rot.T)[:, :2]
        assert shown.left() <= q[:, 0].min() and q[:, 0].max() <= shown.right()
    assert not plot.surface_items[0].path().isEmpty() and not plot.surface_items[1].path().isEmpty()
    m.opacity.setValue(60)
    assert plot.surface_items[0].brush().color().alphaF() == pytest.approx(.6, abs=.01)
    before = plot.surface_items[0].path().boundingRect()
    plot._rotate(40, 25)
    assert plot.surface_items[0].path().boundingRect() != before  # dreht mit
    m.levels_sigma[1].setValue(0)
    assert len(plot.surfaces) == 1 and plot.surface_items[1].path().isEmpty()
    state = view.state()
    assert state["map_iso"] == [True, 60]
    m.iso.setChecked(False)
    assert plot.surfaces == [] and plot.surface_items[0].path().isEmpty()
    view.restore(state, RES)
    assert m.iso.isChecked() and m.opacity.value() == 60
    view.close()
