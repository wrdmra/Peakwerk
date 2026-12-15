from pathlib import Path

import numpy as np

from peakwerk.cif import checks, core


DATA = Path(__file__).parent / "data" / "cif"


def test_peaks_are_separate_and_sorted(tmp_path):
    path = tmp_path / "example.ins"
    text = (DATA / "benzol.res").read_text()
    path.write_text(text + "\nREM Q5 1 1 2 3 11 0.05 2\nQ2 1 0 0 0 11 .05 -0.3\n"
                    "Q3 1 0 0 0 11 .05 nan\nQ4 1 0 0 0 11 .05 1.2 ! peak\n")
    d, loops = core.read(path)
    assert loops[-1]["_peakwerk_peak_label"] == ["Q4", "Q1", "Q2"]
    assert loops[-1]["_peakwerk_peak_height"][-1] == "-0.3"
    s = core.structure(d, loops)
    base = core.structure(d, loops[:-1])
    assert not any(label.startswith("Q") for label in s.labels)
    assert s.labels == base.labels and s.bonds == base.bonds


def test_disorder_compares_sites_within_assembly():
    lp = {"_atom_site_label": ["C1A", "C1B", "C2A", "C2B", "O1A", "O1B", "N1"],
          "_atom_site_disorder_group": ["1", "2"] * 3 + ["."],
          "_atom_site_disorder_assembly": ["A"] * 5 + ["B", "."],
          "_atom_site_occupancy": [".6", ".4", ".6", ".3", ".3", ".4", "1.1"]}
    rows = list(checks.disorder([lp]))
    assert len(rows) == 2
    assert rows[0][1:3] == ("N1", 2)
    assert rows[1][1].startswith("C2")


def test_symmetry_conflicts_and_equivalent_duplicates():
    d, loops = core.read(DATA / "benzol.res")
    assert not list(checks.symmetry(d, loops))
    d["_space_group_it_number"] = "1"
    loops[0]["_space_group_symop_operation_xyz"] = ["-x,-y,-z", "1-x,-y,-z", "bad"]
    rows = list(checks.symmetry(d, loops))
    assert {"Identität fehlt", "Duplikate", "bad"} <= {r[1] for r in rows}
    assert any(r[0] == "Raumgruppe" and r[2] == 2 for r in rows)


def test_geometry_and_hidden_ellipsoids():
    d, loops = core.read(DATA / "benzol.res")
    s = core.structure(d, loops)
    an = core._loop(loops, "_atom_site_aniso_label")
    if not an:
        an = {"_atom_site_aniso_label": [], **{"_atom_site_aniso_u_" + k: [] for k in core.ANISO}}
        loops.append(an)
    an["_atom_site_aniso_label"].append("C9B")
    for k, value in zip(core.ANISO, [0.1, 0.01, 0.01, 0, 0, 0]):
        an["_atom_site_aniso_u_" + k].append(str(value))
    rows = checks.report(d, loops, s, [("C1", "C2", 1.0)], [("C1", "C2", "C3", 60)])
    assert rows[0][:3] == ("Ellipsoid", "C9B", 2)
    assert {"Bindung", "Winkel"} <= {row[0] for row in rows}


def test_peak_selection_and_pdf(tmp_path):
    from peakwerk.cif.view import CifView, QtWidgets

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    view = CifView()
    view.open_path(DATA / "benzol.res")
    view.peak_table.cellDoubleClicked.emit(0, 0)
    app.processEvents()
    plot = view.plot
    assert plot.peak_label.isVisible()
    _, centre = plot._project()
    expected = (plot.s.cell_m @ np.full(3, .3) - centre) @ plot.rot.T
    np.testing.assert_allclose(np.ravel(plot.peak_item.getData()), expected[:2])
    path = tmp_path / "report.pdf"
    view.write_pdf(path)
    assert path.read_bytes().startswith(b"%PDF")
    view.open_path(DATA / "sucrose.cif")
    assert not plot.peak_item.isVisible() and not plot.peak_label.isVisible()
    assert view.peak_table.rowCount() == 0
    view.close()
