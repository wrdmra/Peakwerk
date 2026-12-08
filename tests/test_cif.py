from pathlib import Path

import numpy as np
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


NACL = """data_nacl
_cell_length_a 5.6402
_cell_length_b 5.6402
_cell_length_c 5.6402
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
loop_
_symmetry_equiv_pos_as_xyz
'x, y, z'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Na1 Na 0 0 0
Na2 Na 0.5 0.5 0
Na3 Na 0.5 0 0.5
Na4 Na 0 0.5 0.5
Cl1 Cl 0.5 0 0
Cl2 Cl 0 0.5 0
Cl3 Cl 0 0 0.5
Cl4 Cl 0.5 0.5 0.5
"""


def test_pulverdiagramm_nacl_ausloeschungen():
    d = core.parse(NACL)
    r = core.powder(d, core.loops(NACL), 1.540598, 50)
    tt = [round(x[0], 2) for x in r]
    assert tt[:3] == pytest.approx([27.37, 31.71, 45.45], abs=0.02)  # 111, 200, 220; 100 und 110 fehlen
    assert sorted(r[0][3], reverse=True) == [1, 1, 1] and max(r, key=lambda x: x[2])[3] == (2, 0, 0)
    assert r[0][2] < 20  # 111 schwach: F = 4(fCl − fNa)


def test_pulverdiagramm_p21c_symmetrie():
    text = CIF.read_text()
    lps = core.loops(text)
    assert len(core.symops(lps)) == 4 and len(core.atoms(lps)) == 2
    r = core.powder(core.parse(text), lps, 1.540598, 40, min_rel=0.0)
    hkls = {tuple(abs(x) for x in h) for *_, h in r}
    assert all(not (h == 0 and l == 0 and k % 2) for h, k, l in hkls)  # 0k0: k ungerade fehlt (2₁)
    assert all(not (k == 0 and l % 2) for h, k, l in hkls)  # h0l: l ungerade fehlt (c-Gleitspiegel)
    assert any(h == 0 and l == 0 and k == 2 for h, k, l in hkls)


def test_cif_als_pxrd_referenz(tmp_path):
    from PySide6 import QtWidgets

    from aprogram.app import MainWindow
    from aprogram.xrd import core as xrd

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    nacl = tmp_path / "nacl.cif"
    nacl.write_text(NACL)
    tt = np.arange(10, 60, 0.02)
    y = 50 + sum(h * np.exp(-0.5 * ((tt - c) / 0.05) ** 2) for c, h in ((31.71, 1000), (45.45, 600), (27.37, 80), (56.47, 150)))
    meas = tmp_path / "nacl.xy"
    meas.write_text("\n".join(f"{a:.3f} {b:.2f}" for a, b in zip(tt, y)))
    w = MainWindow()
    w.open_path(meas)
    w.open_path(nacl)
    w.views[13].to_pxrd(nacl)
    v = w.views[6]
    assert w.tabs.currentWidget() is v and "berechnet" in v.ref_name.text()
    assert [round(r.two_theta, 1) for r in v.ref][:3] == [27.4, 31.7, 45.4]
    assert all(m.found is not None for m in v.matches)  # alle starken Referenzreflexe gefunden
    v.anode.setCurrentText("Mo Kα")  # λ ändert sich: Referenz wird neu berechnet
    assert v.ref[0].two_theta == pytest.approx(np.degrees(2 * np.arcsin(xrd.ANODES["Mo Kα"] * np.sqrt(3) / 2 / 5.6402)), abs=0.01)
