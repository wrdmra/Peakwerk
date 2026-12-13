from pathlib import Path

import gemmi
import numpy as np
import pytest

from aprogram.cif import core, maps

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
    from aprogram.cif.view import CifView, QtWidgets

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
    from aprogram.cif.map_view import prepare_job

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
