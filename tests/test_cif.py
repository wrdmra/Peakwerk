from pathlib import Path

import numpy as np
import pytest

from peakwerk.cif import core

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
    bad = dict(d, _refine_ls_r_factor_gt="0.152", _refine_ls_abs_structure_flack="0.8(1)")
    del bad["_database_code_depnum_ccdc_archive"]
    assert core.checks(bad) == ["keine CCDC-Nummer eingetragen"]  # R1 und Flack bewertet die Ampel
    lv = {name: lv for name, _v, lv, _h in core.quality(bad, None)}
    assert lv["R1 (I > 2σ)"] == 2 and lv["Flack-Parameter"] == 1  # RFACG01 B (>0,15), STRVA01 C (>0,7)
    f = tmp_path / "x.cif"
    f.write_text("data_x\n_chemical_formula_sum 'C H4'\n")
    with pytest.raises(ValueError):
        core.load(f)


def test_ansicht_formel_bericht_sitzung(tmp_path):
    from PySide6 import QtWidgets

    from peakwerk import session
    from peakwerk.app import MainWindow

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


def test_zero_occupancy():
    d = core.parse(NACL)
    lps = core.loops(NACL)
    sites = lps[-1]
    sites["_atom_site_occupancy"] = ["?", ".", "1", "1", "0", "0.0", "0.00(1)", "0"]
    sites["_atom_site_u_iso_or_equiv"] = ["0", "?", ".", "0.02"] * 2
    atoms = core.atoms(lps)
    assert [a[2] for a in atoms] == [1] * 4 + [0] * 4
    assert [a[3] for a in atoms[:4]] == [0, 0.02, 0.02, 0.02]
    assert core.structure(d, lps, minor=True).labels == ["Na1", "Na2", "Na3", "Na4"]
    ref = [{k: v[:4] for k, v in sites.items()}]
    assert core.powder(d, lps, 1.54) == core.powder(d, ref, 1.54)
    sites["_atom_site_occupancy"] = ["0"] * 8
    assert core.structure(d, lps) is None and core.powder(d, lps, 1.54) == []


@pytest.mark.parametrize("tag", ["_space_group_IT_number 14", "_symmetry_Int_Tables_number 14",
                                 "_space_group_name_h-m_alt 'P 21/c'", "_symmetry_space_group_name_H-M 'P 21/c'",
                                 "_space_group_name_Hall '-P 2ybc'"])
def test_missing_symmetry_loop(tmp_path, tag):
    text = CIF.read_text()
    path = tmp_path / "short.cif"
    path.write_text(text[:text.index("_space_group_IT_number")] + tag + "\n" + text[text.index("_cell_length_a"):])
    d, lps = core.read(path)
    assert len(core.symops(lps)) == 4 and "abgeleitet" in d["symmetry_note"]
    assert len(core.pack(core.structure(d, lps), lps).labels) == 8
    expected = core.powder(*core.read(CIF), 1.540598, 40)
    actual = core.powder(d, lps, 1.540598, 40)
    assert np.array([r[:3] for r in actual]) == pytest.approx(np.array([r[:3] for r in expected]), abs=1e-7)


def test_reference_settings_roundtrip():
    import gemmi

    for i in range(1, 231):
        lps = core.loops(f"data_t\n_cell_length_a 10\n_space_group_IT_number {i}")
        ops = core.symops(lps)
        ref = gemmi.get_spacegroup_reference_setting(i).operations()
        assert len(ops) == len(ref)
        for (rotation, shift), op in zip(ops, ref):
            assert np.allclose(rotation, np.array(op.rot) / op.DEN), i
            assert np.allclose(shift, np.array(op.tran) / op.DEN), i


def test_symmetry_precedence_and_errors():
    header = "data_test\n_cell_length_a 10\n"
    assert len(core.symops(core.loops(NACL.replace("loop_", "_space_group_IT_number 225\nloop_", 1)))) == 1
    assert len(core.symops(core.loops(header + "_space_group_IT_number 225"))) == 192
    for setting, count in (("R 3:H", 9), ("R 3:R", 3)):
        assert len(core.symops(core.loops(header + f"_space_group_name_h-m_alt '{setting}'"))) == count
    d = core.parse(header)
    assert not core.loops(header, d) and "Identität" in d["symmetry_note"]
    missing = header + "_space_group_IT_number 14\nloop_\n_space_group_symop_operation_xyz\n?\n"
    assert len(core.symops(core.loops(missing))) == 4
    with pytest.raises(ValueError, match="Unvollständige"):
        core.loops(missing + "'x,y,z'\n")
    with pytest.raises(ValueError, match="unbekannt"):
        core.loops(header + "_space_group_name_h-m_alt 'unbekannt'")
    with pytest.raises(ValueError, match="widersprechen"):
        core.loops(header + "_space_group_IT_number 14\n_space_group_name_h-m_alt 'P 1'")


def test_periodic_salt_growth_stops_at_one_cell():
    text = NACL.split("loop_")[0] + "_space_group_IT_number 225\nloop_" + NACL.split("loop_")[-1].split("Na2")[0]
    text += "Cl1 Cl 0.5 0.5 0.5\n"
    d, lps = core.parse(text), core.loops(text)
    s = core.structure(d, lps)
    assert s.periodic and len(s.labels) == 8
    assert s.elements.count("Na") == s.elements.count("Cl") == 4
    assert len(s.bonds) == 12 and core.pack(s, lps) is s
    assert len(core.structure(d, lps, grow=False).labels) == 2
    assert [round(t, 2) for t, *_ in core.powder(d, lps, 1.540598, 50)][:3] == pytest.approx(
        [27.37, 31.71, 45.45], abs=0.02)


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

    from peakwerk.app import MainWindow
    from peakwerk.xrd import core as xrd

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
    short = tmp_path / "short.cif"
    short.write_text(NACL.replace("loop_\n_symmetry_equiv_pos_as_xyz\n'x, y, z'", "_space_group_IT_number 1"))
    w.open_path(short)
    assert "abgeleitet" in w.views[13].info.text()
    v.set_reference(short)
    assert "abgeleitet" in v.ref_name.text()


RES = Path(__file__).parent / "data" / "cif" / "benzol.res"


def test_shelx_res_lesen():
    d, lps = core.read(RES)
    assert core.formula(d) == "C6H6" and d["_symmetry_space_group_name_h-m"] == "P-1"
    assert (d["_refine_ls_r_factor_gt"], d["_refine_ls_wr_factor_ref"], d["_refine_ls_goodness_of_fit_ref"]) == \
        ("0.0389", "0.0987", "1.032")  # aus den REM-Zeilen nach HKLF
    assert lps[1]["_atom_site_label"] == ["C1", "C2", "C3", "H1", "H2", "H3"]  # Q-Peak nicht als Atom
    assert float(lps[1]["_atom_site_fract_z"][0]) == 0.0 and float(lps[1]["_atom_site_occupancy"][0]) == 1.0
    assert float(lps[1]["_atom_site_u_iso_or_equiv"][0]) == pytest.approx(0.02)  # Ueq aus der Folgezeile
    assert core.paragraph(d).startswith("Crystal data for C6H6") and "R1 = 0.0389" in core.paragraph(d)
    # freie Variablen: 21 → fv(2), −21 → 1 − fv(2), 10,5 → fest 0,5
    assert [core._fv(v, [1.2, 0.75]) for v in (21.0, -21.0, 10.5, 9.5, 0.123)] == pytest.approx([0.75, 0.25, 0.5, -0.5, 0.123])


def test_shelx_symmetrie_und_zentrierung():
    text = ("TITL x in C2/c\nCELL 0.71073 10 11 12 90 100 90\nZERR 8 0 0 0 0 0 0\nLATT 7\nSYMM -X, Y, 0.5-Z\n"
            "SFAC C\nUNIT 8\nC1 1 0.1 0.2 0.3 11.0 0.02\nEND\n")
    d, lps = core.shelx(text)
    ops = core.symops(lps)
    assert len(ops) == 8  # 2 Operationen × Inversion × C-Zentrierung
    pos = {tuple(np.round((m @ np.array([0.1, 0.2, 0.3]) + t) % 1, 4)) for m, t in ops}
    assert (0.6, 0.7, 0.3) in pos and (0.9, 0.2, 0.2) in pos and len(pos) == 8
    assert d["_cell_volume"] == f"{10 * 11 * 12 * np.sin(np.radians(100)):.1f}"


def test_struktur_vervollstaendigen_und_geometrie():
    s = core.structure(*core.read(RES))
    assert len(s.labels) == 12 and s.asym.sum() == 6 and "C1'" in s.labels  # Ring über das Inversionszentrum
    bonds, angles = core.geometry(s)
    assert len(bonds) == 4 and all(d == pytest.approx(1.39, abs=1e-4) for *_, d in bonds)
    assert len(angles) == 3 and all(a == pytest.approx(120, abs=0.01) for *_, a in angles)
    half = core.structure(*core.read(RES), grow=False)
    assert len(half.labels) == 6 and len(core.geometry(half)[0]) == 2
    assert core.structure({}, []) is None


def test_res_in_der_ansicht(tmp_path):
    from PySide6 import QtWidgets

    from peakwerk import session
    from peakwerk.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.open_path(RES)  # .res landet im Kristall-Reiter
    v = w.views[13]
    # Start wie Olex2: asymmetrische Einheit, Ellipsoide, keine Namen, Legende der Elemente
    assert w.tabs.currentWidget() is v and v.bond_table.rowCount() == 2 and len(v.plot._ells) == 6
    assert not v.plot._labels and "<b>C</b>" in v.plot.legend.text() and "<b>H</b>" in v.plot.legend.text()
    assert sum(r is not None for r in v.plot._rims) == 3  # Hauptachsen-Ringe nur für anisotrope Atome
    v.style.setCurrentText("Kugeln und Stäbe")
    v.grow.setChecked(True)
    assert v.bond_table.rowCount() == 4 and v.angle_table.rowCount() == 3
    assert len(v.plot.atom_item.data) == 12
    v.show_h.setChecked(False)
    assert len(v.plot.atom_item.data) == 6
    v.grow.setChecked(False)
    assert v.bond_table.rowCount() == 2
    v.plot._rotate(40, -25)  # Ziehen dreht, die Matrix bleibt eine Drehung
    assert np.allclose(v.plot.rot @ v.plot.rot.T, np.eye(3)) and np.linalg.det(v.plot.rot) == pytest.approx(1)
    v.write_pdf(tmp_path / "k.pdf")
    assert (tmp_path / "k.pdf").read_bytes().startswith(b"%PDF-")
    session.save(w, tmp_path / "s.aprog")
    w2 = MainWindow()
    assert session.load(w2, tmp_path / "s.aprog") == []
    v2 = w2.views[13]
    assert v2.exp_line() == v.exp_line() and not v2.grow.isChecked() and v2.bond_table.rowCount() == 2
    w.views[6].set_reference(RES)  # .res auch als PXRD-Referenz
    assert "berechnet" in w.views[6].ref_name.text() and w.views[6].ref


SUCROSE = Path(__file__).parent / "data" / "cif" / "sucrose.cif"


def test_ellipsoide_monoklin_ueq_und_symmetrie():
    d, lps = core.read(SUCROSE)
    s = core.structure(d, lps)
    assert s.aniso.sum() == 23 and not s.aniso[s.labels.index("H23")]
    # Ueq = Spur(U_cart)/3 muss den Ueq-Wert der CIF treffen (prüft U_c = M·N·U·N·Mᵀ bei β = 103°)
    ueq = dict(zip(lps[1]["_atom_site_label"], lps[1]["_atom_site_u_iso_or_equiv"]))
    for i in np.flatnonzero(s.aniso):
        assert np.trace(s.u[i]) / 3 == pytest.approx(core.number(ueq[s.labels[i]]), abs=6e-4)
    assert core.u_cart(np.diag([0.01, 0.02, 0.03]), core.to_cartesian((5, 6, 7, 90, 90, 90))) == \
        pytest.approx(np.diag([0.01, 0.02, 0.03]))  # orthogonal: unverändert
    _, lres = core.read(RES)  # SHELX-Reihenfolge U11 U22 U33 U23 U13 U12
    assert np.diag(core.adps(lres)["C1"]) == pytest.approx([0.02, 0.021, 0.019])
    s2 = core.structure(*core.read(RES))  # symmetrieerzeugtes Atom: U mitgedreht (Inversion → gleich)
    assert s2.u[s2.labels.index("C1'")] == pytest.approx(s2.u[s2.labels.index("C1")])


def test_wasserstoffbruecken_saccharose():
    d, lps = core.read(SUCROSE)
    hb = core.hbonds(core.structure(d, lps), lps)
    assert len(hb) == 7 and all(b.d[0] == "O" == b.a[0] and b.h[0] == "H" for b in hb)
    b = next(b for b in hb if b.h == "H24")
    assert (b.a, b.sym) == ("O21", "x-1,y,z") and b.d_da == pytest.approx(2.725, abs=1e-3) and b.angle > 165
    assert any(b.sym == "" for b in hb)  # Brücke innerhalb der asymmetrischen Einheit
    assert core.hbonds(core.structure(*core.read(RES)), core.read(RES)[1]) == []  # Benzol: keine


def test_ellipsoide_und_bruecken_in_der_ansicht(tmp_path):
    from PySide6 import QtWidgets

    from peakwerk import session
    from peakwerk.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.open_path(SUCROSE)
    v = w.views[13]
    assert v.hb_table.rowCount() == 7 and len(v.plot.hb_item.xData) == 14
    v.style.setCurrentText("Ellipsoide (50 %)")
    assert len(v.plot._ells) == 45 and len(v.plot.atom_item.data) == 0
    v.plot._rotate(30, 10)
    assert len(v.plot._ells) == 45  # beim Drehen ersetzt, nicht angehäuft
    v.show_hb.setChecked(False)
    assert v.plot.hb_item.xData is None or len(v.plot.hb_item.xData) == 0
    session.save(w, tmp_path / "s.aprog")
    w2 = MainWindow()
    assert session.load(w2, tmp_path / "s.aprog") == []
    assert w2.views[13].style.currentIndex() == 0 and not w2.views[13].show_hb.isChecked()


def test_dichte_torsionen_packung():
    d, lps = core.read(SUCROSE)
    assert core.density(d) == pytest.approx(1.584, abs=5e-4)  # CIF: 1.584
    assert core.density(core.load(CIF)) == pytest.approx(1.265, abs=5e-4)
    assert "Dcalc" in " ".join(core.checks(dict(core.load(CIF), _cell_formula_units_z="2")))  # falsches Z fällt auf
    assert dict(core.table(d))["ρ berechnet / g cm⁻³"] == "1.584"
    # IUPAC-Vorzeichen: Blick entlang B→C, A nach D im Uhrzeigersinn = positiv
    x = [np.array(v, float) for v in ([1, 0, 0], [0, 0, 0], [0, 0, 1], [0, 1, 1])]
    assert core.torsion(*x) == pytest.approx(90) and core.torsion(*x[::-1]) == pytest.approx(90)
    s = core.structure(*core.read(RES))
    tor = core.torsions(s)
    assert tor and all(abs(t) < 0.01 or abs(abs(t) - 180) < 0.01 for *_, t in tor)  # ebener Ring
    s = core.structure(d, lps)
    p = core.pack(s, lps)
    assert len(p.labels) == 90 and p.asym.sum() == 45  # P2₁: zwei Moleküle in der Zelle
    assert np.allclose(p.xyz[:45], s.xyz) and len(p.bonds) == 2 * len(s.bonds)
    c = (p.xyz[45:] @ np.linalg.inv(p.cell_m).T).mean(axis=0)
    assert np.all((c >= 0) & (c < 1))
    assert len(core.pack(*(lambda dd, ll: (core.structure(dd, ll), ll))(*core.read(RES))).labels) == 12  # P-1, Z = 1


def test_packung_und_torsionen_in_der_ansicht():
    from PySide6 import QtWidgets

    from peakwerk.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.open_path(SUCROSE)
    v = w.views[13]
    # Schweratom-Torsionen (ohne ³J) plus ergänzte H–C–C–H-Zeilen (mit ³J)
    heavy = sum(1 for r in range(v.tors_table.rowCount()) if not v.tors_table.item(r, 5).text())
    assert heavy == len(core.torsions(v.struct)) > 0
    v.packing.setChecked(True)
    assert len(v.plot.s.labels) == 90 and len(v.struct.labels) == 45 and v.bond_table.rowCount() > 0
    assert v.state()["packing"]


def test_fehlordnung_hauptlage_und_keine_bindung_zwischen_lagen():
    text = ("TITL x in P1\nCELL 0.71073 10 10 10 90 90 90\nZERR 1 0 0 0 0 0 0\nLATT -1\nSFAC C\nUNIT 3\n"
            "FVAR 1.0 0.3\nC1 1 0.10 0.10 0.10 11.0 0.02\nPART 1\nC2 1 0.25 0.10 0.10 21.0 0.02\n"
            "PART 2\nC3 1 0.24 0.12 0.10 -21.0 0.02\nPART 0\nEND\n")
    d, lps = core.shelx(text)
    assert lps[1]["_atom_site_disorder_group"] == ["0", "1", "2"]
    s = core.structure(d, lps)  # PART 1 hat 30 %, PART 2 70 % → nur C3
    assert s.labels == ["C1", "C3"] and list(s.part) == [0, 2] and s.bonds == [(0, 1)]
    s = core.structure(d, lps, minor=True)
    assert s.labels == ["C1", "C2", "C3"] and (1, 2) not in s.bonds and {(0, 1), (0, 2)} <= set(s.bonds)
    assert core.major(0.5, 1) and not core.major(0.5, 2) and core.major(0.2, 0)


def test_vervollstaendigen_ueber_die_zellgrenze():
    # Dreiring um die dreizählige Achse bei x = y = 1: die Bilder brauchen eine Verschiebung um +2 Zellen
    text = ("TITL x in P3\nCELL 0.71073 5 5 5 90 90 120\nZERR 3 0 0 0 0 0 0\nLATT -1\nSYMM -Y, X-Y, Z\n"
            "SYMM -X+Y, -X, Z\nSFAC C\nUNIT 3\nC1 1 1.18 1.0 0.0 11.0 0.02\nEND\n")
    s = core.structure(*core.shelx(text))
    assert len(s.labels) == 3 and len(s.bonds) == 3
    assert all(np.linalg.norm(s.xyz[i] - s.xyz[j]) == pytest.approx(0.9 * np.sqrt(3), abs=1e-3) for i, j in s.bonds)


def test_beschriftung_und_molekuelauswahl_in_der_ansicht():
    from PySide6 import QtWidgets

    from peakwerk.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.open_path(SUCROSE)
    v = w.views[13]
    assert not v.show_cell.isChecked() and not v.plot.cell_item.xData  # Zelle anfangs aus
    assert not v.plot._labels  # wie Olex2 zunächst ohne Namen
    v.label_mode.setCurrentText("automatisch")
    assert len(v.plot._labels) == 23  # automatisch: ≤ 30 Nicht-H-Atome → alle
    v.label_mode.setCurrentText("Heteroatome")
    assert len(v.plot._labels) == 11 and all(v.plot.s.elements[i] == "O" for i in v.plot._label_atoms)
    v.label_mode.setCurrentText("keine")
    assert not v.plot._labels
    v.packing.setChecked(True)
    assert v.fragment.count() == 3 and v.fragment.itemText(1) == "1: C12H22O11"
    v.fragment.setCurrentIndex(2)  # nur das zweite Molekül der Zelle
    assert v.plot._vis.sum() == 45 and not v.plot._vis[:45].any()
    v.label_mode.setCurrentText("alle")
    assert not v.plot._labels  # beschriftet wird nur die (ausgeblendete) asymmetrische Einheit
    assert v.state()["labels"] == "alle"


def test_atominfo_messen_und_stile():
    """Überfahren zeigt Lage, Besetzung, Ueq und Bindungen; Klicks messen; alle Stile zeichnen."""
    from PySide6 import QtCore, QtWidgets

    from peakwerk.app import MainWindow
    from peakwerk.cif.view import StructurePlot

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    s = core.structure(*core.read(SUCROSE))
    info = core.atom_info(s, 0)
    assert info[0] == "O10 (O)" and info[1] == "x, y, z = 0.3684, 0.5393, 0.3774" and "Ueq = 0.0233" in info[3]
    assert core.measure(s, [0, 1]).endswith("Å") and core.measure(s, [0, 1, 2]).endswith("°")
    ring = core.structure(*core.read(RES))
    assert "Ebene durch" in core.measure(ring, list(range(5)))
    w = MainWindow()
    w.open_path(SUCROSE)
    v = w.views[13]
    pl = v.plot
    for st in StructurePlot.STYLES:
        v.style.setCurrentText(st)
        pos = pl.box.mapViewToScene(QtCore.QPointF(pl._p[0, 0], pl._p[0, 1]))
        assert pl.atom_at(pos) is not None
    v.style.setCurrentIndex(0)  # in Kalotten überdecken sich Nachbarn
    pl._clicked(pl.box.mapViewToScene(QtCore.QPointF(pl._p[0, 0], pl._p[0, 1])))
    j = next(b if a == pl.selection[0] else a for a, b in s.bonds if pl.selection[0] in (a, b))
    pl._clicked(pl.box.mapViewToScene(QtCore.QPointF(pl._p[j, 0], pl._p[j, 1])))
    assert len(pl.selection) == 2 and "Å" in pl.measure_label.text()
    pl._clicked(pl.box.mapViewToScene(QtCore.QPointF(1e4, 1e4)))
    assert not pl.selection


def test_namen_ueberlappen_nicht():
    """Namen werden ohne Kasten so verteilt, dass sich keine zwei überdecken (Saccharose, alle Namen)."""
    from PySide6 import QtWidgets

    from peakwerk.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.resize(1200, 800)
    w.show()
    w.open_path(SUCROSE)
    v = w.views[13]
    v.label_mode.setCurrentText("alle")
    QtWidgets.QApplication.processEvents()
    from PySide6 import QtCore

    r = [QtCore.QRectF(QtCore.QPointF(v.plot.mapFromScene(t.scenePos())), QtCore.QSizeF(*t.size)) for t in v.plot._labels]
    assert len(r) == 23
    assert not [(a, b) for a in range(len(r)) for b in range(a) if r[a].intersects(r[b])]
    v.label_mode.setCurrentText("keine")  # ohne Namen auch keine Hinweislinien
    QtWidgets.QApplication.processEvents()
    assert v.plot.leader_item.xData is None or not len(v.plot.leader_item.xData)


def test_bindung_unter_der_maus_und_ringgrenze():
    """Die Mitte einer Bindung trifft genau diese Bindung; über RIM_MAX sichtbaren Atomen keine Hauptachsen-Ringe."""
    from PySide6 import QtCore, QtWidgets

    from peakwerk.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.open_path(SUCROSE)
    pl = w.views[13].plot
    i, j = pl._bonds[0]
    mid = (pl._p[i, :2] + pl._p[j, :2]) / 2
    assert pl.bond_at(pl.box.mapViewToScene(QtCore.QPointF(*mid))) in ((i, j), (j, i))
    assert pl.bond_at(pl.box.mapViewToScene(QtCore.QPointF(1e4, 1e4))) is None
    assert any(r is not None for r in pl._rims)
    pl.RIM_MAX = 10
    pl.redraw()
    assert all(r is None for r in pl._rims)


def test_polyeder_messliste_und_bildexport(tmp_path):
    """Polyeder um Metalle (NaCl-artige Testzelle hat keine → leer bei Saccharose), Messung merken, Export."""
    from PySide6 import QtCore, QtGui, QtWidgets

    from peakwerk.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.resize(1000, 700)
    w.show()
    w.open_path(SUCROSE)
    v = w.views[13]
    v.show_poly.setChecked(True)
    assert v.plot._polys == []  # Saccharose: kein Metall
    pl = v.plot
    i, j = pl._bonds[0]
    for k in (i, j):
        pl._clicked(pl.box.mapViewToScene(QtCore.QPointF(pl._p[k, 0], pl._p[k, 1])))
    v.keep_measure()
    v.keep_measure()  # doppelt nicht
    assert v.measure_table.rowCount() == 1 and "Å" in v.measures()[0]
    assert v.state()["measures"] == v.measures()
    png, svg = tmp_path / "s.png", tmp_path / "s.svg"
    pl.export(str(png))
    pl.export(str(svg))
    im = QtGui.QImage(str(png))
    assert im.width() == 3 * pl.viewport().width() and im.pixelColor(0, im.height() - 1).alpha() == 0  # durchsichtig
    assert svg.stat().st_size > 1000


def test_polyeder_um_metall():
    """Ni mit vier O (Tetraeder) ergibt ein Polyeder aus vier Dreiecken; H und Metall-Metall zählen nicht."""
    from PySide6 import QtWidgets

    from peakwerk.cif.view import StructurePlot

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    xyz = np.array([[0, 0, 0], [1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) * [1, 1, 1]
    xyz[1:] *= 1.9 / np.sqrt(3)
    n = len(xyz)
    s = core.Structure(["Ni1", "O1", "O2", "O3", "O4"], ["Ni", "O", "O", "O", "O"], xyz, np.ones(n, bool),
                       [(0, k) for k in range(1, n)], np.eye(3) * 10, np.array([0.02 * np.eye(3)] * n),
                       np.zeros(n, bool), np.zeros(n, int))
    pl = StructurePlot()
    pl.show_poly = True
    pl.set_structure(s)
    assert len(pl._polys) == 1 and len(pl._polys[0][1]) == 4
    assert not pl._polys[0][0].path().isEmpty()


def test_standardabweichungen_aus_der_cif():
    """_geom-Schleifen: Abstand, Winkel, Torsion erscheinen mit esd, wenn der berechnete Wert passt; Kopien (')
    zählen wie ihr Original; ein unpassender Wert (andere Symmetrie) bleibt ohne esd."""
    lps = [{"_geom_bond_atom_site_label_1": ["C1", "C1"], "_geom_bond_atom_site_label_2": ["O1", "C2"],
            "_geom_bond_distance": ["1.4300(15)", "1.520(2)"]},
           {"_geom_angle_atom_site_label_1": ["O1"], "_geom_angle_atom_site_label_2": ["C1"],
            "_geom_angle_atom_site_label_3": ["C2"], "_geom_angle": ["109.47(12)"]}]
    esd = core.geom_esd(lps)
    assert esd[("O1", "C1")] == "1.4300(15)" and esd[("C2", "C1", "O1")] == "109.47(12)"
    assert core.with_esd(esd, ["C1", "O1'"], 1.430, 0.01) == "1.4300(15)"
    assert core.with_esd(esd, ["C1", "C2"], 2.10, 0.01) is None
    xyz = np.array([[0, 0, 0], [1.43, 0, 0], [-0.5067, 1.4331, 0]])
    s = core.Structure(["C1", "O1", "C2"], ["C", "O", "C"], xyz, np.ones(3, bool), [(0, 1), (0, 2)], np.eye(3),
                       np.array([0.02 * np.eye(3)] * 3), np.zeros(3, bool), np.zeros(3, int))
    assert core.measure(s, [0, 1], esd).endswith("1.4300(15) Å")
    assert "109.47(12)°" in core.measure(s, [1, 0, 2], esd)
    assert core.measure(s, [0, 1]).endswith("1.430 Å")  # ohne CIF-Werte wie bisher


def test_polyeder_automatisch_nur_bei_metallen(tmp_path):
    """Struktur mit Metall: Polyeder an; ohne Metall: aus; aus einer Sitzung: wie gespeichert."""
    from PySide6 import QtWidgets

    from peakwerk.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    v = w.views[13]
    f = tmp_path / "ni.res"
    f.write_text("TITL t\nCELL 0.71 10 10 10 90 90 90\nZERR 1 0 0 0 0 0 0\nLATT -1\nSFAC NI O\nUNIT 1 4\n"
                 "NI1 1 0 0 0 11 0.02\nO1 2 0.11 0.11 0.11 11 0.02\nO2 2 0.11 -0.11 -0.11 11 0.02\n"
                 "O3 2 -0.11 0.11 -0.11 11 0.02\nO4 2 -0.11 -0.11 0.11 11 0.02\nHKLF 4\nEND\n")
    v.open_path(f)
    assert v.show_poly.isChecked() and len(v.plot._polys) == 1
    v.open_path(SUCROSE)
    assert not v.show_poly.isChecked()
    st = v.state() | {"poly": True}
    v.restore(st, SUCROSE)
    assert v.show_poly.isChecked()


def test_blick_entlang_der_achsen():
    """a, b, c zeigen nach dem Knopf genau in den Bildschirm; die Drehung bleibt eine echte Drehung."""
    from PySide6 import QtWidgets

    from peakwerk.cif.view import StructurePlot

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    s = core.structure(*core.read(SUCROSE))
    pl = StructurePlot()
    pl.set_structure(s)
    for k in range(3):
        pl.view_along(k)
        ax = pl.rot @ s.cell_m[:, k]
        assert np.allclose(ax[:2], 0, atol=1e-9) and ax[2] > 0
        assert np.isclose(np.linalg.det(pl.rot), 1) and np.allclose(pl.rot @ pl.rot.T, np.eye(3))


def test_kurzpruefung_mit_ampel():
    """Saccharose: alles grün; schlechte Werte werden gelb bzw. rot, fehlende H im Modell fallen auf."""
    d, lps = core.read(SUCROSE)
    s = core.structure(d, lps)
    q = {name: (value, lv) for name, value, lv, _h in core.quality(d, s)}
    assert q["R1 (I > 2σ)"] == ("0.0280", 0) and all(lv == 0 for _v, lv in q.values())
    bad = dict(d, _refine_ls_r_factor_gt="0.16", _refine_ls_goodness_of_fit_ref="2.5")
    nh = core.Structure(["C1"], ["C"], np.zeros((1, 3)), np.ones(1, bool), [], np.eye(3),
                        np.array([0.02 * np.eye(3)]), np.ones(1, bool), np.zeros(1, int))
    q = {name: lv for name, _v, lv, _h in core.quality(bad, nh)}
    assert q["R1 (I > 2σ)"] == 2 and q["GooF"] == 1 and q["H-Atome"] == 1  # RFACG01 B, GOODF01 C


def test_kurzpruefung_stufen_a_b_c():
    """Je Test Stufen A/B/C mit Wert knapp darunter und darüber; die Kennung steht im Hinweis."""
    base = {"_chemical_formula_sum": "C12 H22 O11", "_diffrn_radiation_wavelength": "0.71073",
            "_space_group_name_h-m_alt": "P -1"}

    def q(**kw):
        d = dict(base, **{"_" + k.replace("__", "/"): str(v) for k, v in kw.items()})
        return {n: (lv, h) for n, _v, lv, h in core.quality(d, None)}

    def stufen(name, key, grenzen, unter=False):
        """Wert knapp vor jeder Grenze: grün, knapp dahinter: C gelb, B rot, A rot."""
        e = 1e-3
        sg = -1 if unter else 1
        for (lim, buchst, lv) in zip(grenzen, "CBA", (1, 2, 2)):
            lvl, h = q(**{key: lim + sg * e})[name]
            assert (lvl, h[h.index("(") + 1]) == (lv, buchst), (name, lim, h)
        assert q(**{key: grenzen[0] - sg * e})[name][0] == 0

    stufen("R1 (I > 2σ)", "refine_ls_r_factor_gt", (0.10, 0.15, 0.20))
    assert q(refine_ls_r_factor_gt=0.12)["R1 (I > 2σ)"][1].startswith("RFACG01 (C)")
    stufen("wR2 (alle Daten)", "refine_ls_wr_factor_ref", (0.25, 0.35, 0.45))
    stufen("Rint", "diffrn_reflns_av_r_equivalents", (0.10, 0.15, 0.20))
    assert q(diffrn_reflns_av_r_equivalents=-0.01)["Rint"][1].startswith("RINTA01 (A)")
    stufen("GooF", "refine_ls_goodness_of_fit_ref", (2.0, 4.0, 6.0))
    stufen("GooF", "refine_ls_goodness_of_fit_ref", (0.8, 0.6, 0.4), unter=True)
    assert q(refine_ls_goodness_of_fit_ref=1.35)["GooF"][0] == 0
    stufen("max. shift/s.u.", "refine_ls_shift__su_max", (0.05, 0.10, 0.20))
    # sin θ/λ = 0,59 / 0,575 / 0,55 bei Mo-Kα: θ = 24,8° / 24,1° / 23,0°
    th = [float(np.degrees(np.arcsin(s * 0.71073))) for s in (0.59, 0.575, 0.55)]
    for key, (lim, b) in zip(th, (("C", 1), ("B", 2), ("A", 2))):
        lvl, h = q(diffrn_reflns_theta_max=key - 0.01)["sin θmax/λ"]
        assert (lvl, h[h.index("(") + 1]) == (b, lim)
    assert q(diffrn_reflns_theta_max=th[0] + 0.01)["sin θmax/λ"][0] == 0
    # REFNR01: nur bei kleinem Datensatz (S < 0,59 oder Reflexe/total < 0,95); P -1 zentrosymmetrisch: 10 / 8 / 6
    klein = dict(diffrn_reflns_theta_max=20, refine_ls_number_parameters=10)
    for n, lv, buchst in ((100, 0, None), (99, 1, "C"), (79, 2, "B"), (59, 2, "A")):
        lvl, h = q(refine_ls_number_reflns=n, **klein)["Reflexe/Parameter"]
        assert lvl == lv and (buchst is None or h.startswith(f"REFNR01 ({buchst})")), (n, h)
    assert q(refine_ls_number_reflns=50, refine_ls_number_parameters=10, diffrn_reflns_theta_max=30)["sin θmax/λ"][0] == 0
    assert "Reflexe/Parameter" not in q(refine_ls_number_reflns=50, refine_ls_number_parameters=10, diffrn_reflns_theta_max=30)
    # nicht-zentrosymmetrisch, Z ≤ 18: 8 / 6 / 4
    d = {**base, "_space_group_name_h-m_alt": "P 21", "_refine_ls_number_parameters": "10", "_diffrn_reflns_theta_max": "20"}
    assert core.quality(dict(d, _refine_ls_number_reflns="79"), None)[-1][2:] == (1, "REFNR01 (C): unter 8 ist das Verhältnis klein (nicht-zentrosymmetrisch, Z ≤ 18)")
    # Z(O) = 8: DTEST = 0,8 → C ab 0,6, B ab 0,8, A ab 1,6 e/Å3; Δρmin symmetrisch
    stufen("Restelektronendichte", "refine_diff_density_max", (0.6, 0.8, 1.6))
    assert q(refine_diff_density_min=-0.61)["Restelektronendichte"][1].startswith("DIFMN02 (C)")
    assert q(refine_diff_density_min=-1.61)["Restelektronendichte"][1].startswith("DIFMN02 (A)")
    assert q(refine_diff_density_max=0.1, refine_diff_density_min=0.2)["Restelektronendichte"][1].startswith("DIFMN01 (A)")
    assert q(refine_ls_abs_structure_flack="0.7(1)")["Flack-Parameter"][0] == 0
    assert q(refine_ls_abs_structure_flack="0.71(1)")["Flack-Parameter"][1].startswith("STRVA01 (C)")
    assert q(refine_ls_abs_structure_flack="0.05(29)")["Flack-Parameter"][0] == 0
    assert q(refine_ls_abs_structure_flack="0.05(30)")["Flack-Parameter"][1].startswith("Eigenregel (C)")


def test_klammerwerte_und_fmt_su():
    assert core.su("1.523(3)") == pytest.approx(0.003) and core.su("10(2)") == 2 and core.su("1.5") == 0
    assert core.fmt_su(1.5234, 0.0030) == "1.523(3)"
    assert core.fmt_su(1.5234, 0.0012) == "1.5234(12)"  # erste Stelle 1 → zwei Stellen (IUCr-Regel 19)
    assert core.fmt_su(109.47, 0.19) == "109.47(19)" and core.fmt_su(109.47, 0.27) == "109.5(3)" and core.fmt_su(90.0, 0.3438) == "90.0(3)"


def test_su_fehlerfortpflanzung_von_hand():
    """Würfelzelle a = 10 Å, Atome mit s.u. 0,0003 je Koordinate, ohne Zell-s.u.
    Abstand entlang x: σ = 10·√2·0,0003 = 0,0042 Å; rechter Winkel: 4 gleiche Beiträge zu 0,003 rad → 0,34°."""
    d = {"_cell_length_a": "10", "_cell_length_b": "10", "_cell_length_c": "10", "_cell_angle_alpha": "90",
         "_cell_angle_beta": "90", "_cell_angle_gamma": "90"}
    lps = [{"_atom_site_label": ["C1", "C2", "C3"], "_atom_site_fract_x": ["0.1000(3)", "0.2000(3)", "0.1000(3)"],
            "_atom_site_fract_y": ["0.0000(3)", "0.0000(3)", "0.1000(3)"], "_atom_site_fract_z": ["0.0000(3)"] * 3}]
    xyz = np.array([[1.0, 0, 0], [2.0, 0, 0], [1.0, 1.0, 0]])
    s = core.Structure(["C1", "C2", "C3"], ["C"] * 3, xyz, np.ones(3, bool), [(0, 1), (0, 2)], 10 * np.eye(3),
                       np.array([0.02 * np.eye(3)] * 3), np.zeros(3, bool), np.zeros(3, int))
    bonds, angles = core.geometry_text(s, d, lps, {})
    assert bonds[0] == ("C1", "C2", "1.000(4)") and bonds[1][2] == "1.000(4)"
    assert angles[0][3] == "90.0(3)"
    # reitende H ohne s.u. → keine Angabe
    lps[0]["_atom_site_fract_x"][1] = "0.2000"
    lps[0]["_atom_site_fract_y"][1] = "0.0000"
    lps[0]["_atom_site_fract_z"][1] = "0.0000"
    assert core.geometry_text(s, d, lps, {})[0][0][2] == "1.000(3)"  # nur C1 trägt noch 3·√(0,0003²)·10 = 0,003


def test_geometrie_su_aus_geom_schleife_und_berechnet():
    """COD 2242624 (SHELXL, CC0): _geom-Werte werden übernommen; berechnete s.u. liegen im Faktor 3 darum."""
    d, lps = core.read(Path(__file__).parent / "data" / "cif" / "2242624.cif")
    s = core.structure(d, lps)
    esd, sig = core.geom_esd(lps), core._coord_su(lps)
    bonds, angles = core.geometry_text(s, d, lps, esd)
    assert ("Fe", "N1", "1.707(10)") in bonds and ("N1", "N2", "1.298(8)") in bonds
    assert ("Fe", "N1", "N2", "129.4(9)") in angles
    n = 0
    for i, j, x in core._geometry_idx(s)[0]:
        if (t := core.with_esd(esd, [s.labels[i], s.labels[j]], x, 0.01)) and (c := core._calc_su(s, d, sig, [i, j])):
            assert 1 / 3 < core.su(t) / c < 3
            n += 1
    assert n >= 2
    # ohne _geom-Schleifen: berechnet, Format Wert(s.u.)
    ohne = core.geometry_text(s, d, lps, {})[0]
    assert ohne[0][2].startswith("1.7") and "(" in ohne[0][2]


def test_formfaktor_cromer_mann():
    f = core._f0(np.array([6.0, 17.0]), np.array([0.0, 0.25, 0.5]))
    assert f[0] == pytest.approx([6, 17], abs=0.05)  # f0(s=0) = Σaᵢ + c ≈ Z
    assert np.all(np.diff(f, axis=0) < 0)  # fällt mit s
    assert f[1, 0] == pytest.approx(1.69, abs=0.05)  # C bei sinθ/λ = 0,5 (s² = 0,25): ITC Vol. C ≈ 1,69


def test_pulverdiagramm_nacl_intensitaeten():
    # Soll: ICDD 05-0628, NaCl, Cu-Kα (111: 13, 200: 100, 220: 55, 222: 15); neutrale Atome, U = 0,02 Å² → grob ±10 %
    r = {h: i for _t, _d, i, h in core.powder(core.parse(NACL), core.loops(NACL), 1.540598, 60)}
    assert r[(2, 0, 0)] == pytest.approx(100)
    assert r[(2, 2, 0)] == pytest.approx(55, rel=0.1)
    assert 5 < r[(1, 1, 1)] < 15 and 12 < r[(2, 2, 2)] < 19


@pytest.mark.parametrize("kation, z", [("Na", 11), ("Pb", 82)])
def test_pulverdiagramm_anomale_dispersion_handrechnung(kation, z):
    # NaCl-Typ: F(111) = 4(fA − fCl), F(200) = 4(fA + fCl); Flächenhäufigkeit 8 bzw. 6; bei Pb ist f′ + i·f″ groß
    import gemmi

    text = NACL.replace("Na", kation)
    r = core.powder(core.parse(text), core.loops(text), 1.540598, 40, min_rel=0.0)
    got = {tuple(sorted(map(abs, h))): (t, d, i) for t, d, i, h in r}
    hand = {}
    for hkl, mult, sign in (((1, 1, 1), 8, -1), ((0, 0, 2), 6, 1)):
        t, d, _i = got[hkl]
        s2 = 1 / (4 * d * d)
        fa, fb = (core._f0(np.array([float(n)]), np.array([s2]))[0, 0] + complex(*gemmi.cromer_liberman(n, 12398.42 / 1.540598))
                  for n in (z, 17))
        th = np.radians(t / 2)
        lp = (1 + np.cos(2 * th) ** 2) / (np.sin(th) ** 2 * np.cos(th))
        hand[hkl] = abs(4 * (fa + sign * fb)) ** 2 * np.exp(-16 * np.pi ** 2 * 0.02 * s2) * mult * lp
    assert got[(1, 1, 1)][2] / got[(0, 0, 2)][2] == pytest.approx(hand[(1, 1, 1)] / hand[(0, 0, 2)], rel=1e-4)


def test_alte_restdichte_peaks_aus_aprogram_lesbar():
    # Exporte vor 2.1.0 schrieben _aprogram_peak_*; sie sollen nach der Umbenennung weiter erscheinen
    text = "data_x\n_cell_length_a 5\nloop_\n_aprogram_peak_label\n_aprogram_peak_height\nQ1 0.5\nQ2 0.3\n"
    lp = core._loop(core.loops(text), "_peakwerk_peak_label")
    assert lp["_peakwerk_peak_label"] == ["Q1", "Q2"] and lp["_peakwerk_peak_height"] == ["0.5", "0.3"]


STRICH = """data_x
_cell_length_a 10.000(1)
_cell_length_b 10
_cell_length_c 10
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
loop_
_symmetry_equiv_pos_as_xyz
x,y,z
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
C1 C 0.1000(1) 0.1 0.1
C2 C 0.2500(1) 0.1 0.1

C1' ? 0.5000(9) 0.5 0.5
C2' C 0.6500(9) 0.5 0.5
D1 D 0.8 0.8 0.8
H9 H ? ? ?
loop_
_geom_bond_atom_site_label_1
_geom_bond_atom_site_label_2
_geom_bond_distance
C1' C2' 1.5000(7)
"""


def test_strichnamen_leerzeilen_und_fehlende_koordinaten():
    d = core.parse(STRICH)
    lps = core.loops(STRICH, d)
    s = core.structure(d, lps, False)
    assert s.labels == ["C1", "C2", "C1'", "C2'", "D1"]  # Leerzeile beendet nichts, H ohne Lage entfällt
    assert s.elements[-1] == "H"
    assert [b[2] for b in core.geometry_text(s, d, lps)[0]] == ["1.5000(14)", "1.5000(7)"]
    assert core.measure(s, [2, 3], core.geom_esd(lps)) == "C1'–C2'  1.5000(7) Å"


def test_shelx_mehrzeilige_fvar(tmp_path):
    text = """CELL 0.71073 10 10 10 90 90 90
SFAC C
FVAR 0.5 0.7
FVAR 0.3
C1 1 0.1 0.2 0.3 21.0 0.05
C2 1 0.3 0.2 0.3 31.0 0.05
HKLF 4
"""
    (tmp_path / "f.res").write_text(text)
    sites = core._sites(core.read(tmp_path / "f.res")[1])
    assert [x[3] for x in sites] == pytest.approx([0.7, 0.3])
