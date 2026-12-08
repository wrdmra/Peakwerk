from pathlib import Path

import pytest

from aprogram.cif import core

CIF = Path(__file__).parent / "data" / "cif" / "test.cif"


def test_lesen_absatz_pruefung(tmp_path):
    d = core.load(CIF)
    assert d["_cell_length_a"] == "10.1234(4)" and d["_refine_ls_r_factor_gt"] == "0.0412"  # Wert in Folgezeile
    assert core.formula(d) == "C20H24N2O2" and core.number("98.765(2)") == pytest.approx(98.765)
    assert dict(core.table(d))["Raumgruppe"] == "P 21/c" and dict(core.table(d))["Strahlung"] == "Mo Kα"
    p = core.paragraph(d)
    assert p == ("Crystal data for C20H24N2O2 (M = 324.41 g/mol): monoclinic, space group P21/c (no. 14), "
                 "a = 10.1234(4) Å, b = 8.5678(3) Å, c = 19.8765(8) Å, β = 98.765(2)°, V = 1703.88(11) Å3, Z = 4, "
                 "T = 100(2) K, μ(MoKα) = 0.083 mm−1, Dcalc = 1.265 g/cm3, 23456 reflections measured, 3901 unique "
                 "(Rint = 0.0345). Final R1 = 0.0412 (I > 2σ(I)), wR2 = 0.1023 (all data), GooF = 1.045. CCDC 2345678.")
    assert core.paragraph(d, "1").startswith("Crystal data for 1 (C20H24N2O2, M = 324.41 g/mol): monoclinic")
    assert core.checks(d) == []
    bad = dict(d, _refine_ls_r_factor_gt="0.152", _refine_ls_abs_structure_flack="0.6(1)")
    del bad["_database_code_depnum_ccdc_archive"]
    assert len(core.checks(bad)) == 3
    f = tmp_path / "x.cif"
    f.write_text("data_x\n_chemical_formula_sum 'C H4'\n")
    with pytest.raises(ValueError):
        core.load(f)


def test_ansicht_formel_bericht_sitzung(tmp_path):
    from PySide6 import QtWidgets

    from aprogram import session
    from aprogram.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.open_path(CIF)  # .cif landet immer im CIF-Reiter
    v = w.views[13]
    assert w.tabs.currentWidget() is v and v.path == CIF
    v.label.setText("3a")
    v.analyse()
    assert v.exp_line().startswith("Crystal data for 3a (C20H24N2O2, M = 324.41 g/mol)")
    w.views[2].formula.setText("C20H24N2O2")
    v.analyse()
    assert "stimmt" in v.info.text()
    w.views[2].formula.setText("C19H22N2O2")
    v.analyse()
    assert "zusätzlich CH2" in v.info.text()
    w.views[2].formula.setText("C10H12NO")
    v.analyse()
    assert "2 × erwartete Formel" in v.info.text()
    assert w.sample_report(tmp_path / "bericht.pdf")
    assert (tmp_path / "bericht.pdf").read_bytes().startswith(b"%PDF-")
    s = tmp_path / "a.aprog"
    session.save(w, s)
    w2 = MainWindow()
    assert session.load(w2, s) == []
    assert w2.views[13].exp_line() == v.exp_line()
