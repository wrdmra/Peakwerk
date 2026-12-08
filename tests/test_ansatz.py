import pytest

from aprogram.ansatz import core


def test_molmasse_aus_zahl_formel_smiles():
    assert core.molar_mass("206,3") == 206.3
    assert core.molar_mass("C13H18O2") == pytest.approx(206.28, abs=0.01)
    assert core.molar_mass("CC(C)Cc1ccc(cc1)C(C)C(=O)O") == pytest.approx(206.28, abs=0.01)
    assert core.molar_mass("") is None and core.molar_mass("kein stoff ###") is None


def test_ansatz_mit_einwaage_fluessigkeit_und_loesung():
    rows = [core.Reagent("Ibuprofen", "C13H18O2", 1.0, mass_mg=206.28),
            core.Reagent("Ethanol", "C2H6O", 2.0, density=0.789),
            core.Reagent("n-BuLi", "C4H9Li", 1.5, conc=2.5),
            core.Reagent("K2CO3", "K2CO3", 2.0, purity=98)]
    ref, a = core.compute(rows, ref_mmol=5)  # die Einwaage hat Vorrang
    assert ref == pytest.approx(1.0, rel=1e-4)
    assert a[1].mass_mg == pytest.approx(92.14, abs=0.05) and a[1].volume_ml == pytest.approx(0.1168, abs=1e-3)
    assert a[2].mass_mg is None and a[2].volume_ml == pytest.approx(0.6, rel=1e-4)
    assert a[3].mass_mg == pytest.approx(2 * 138.205 / 0.98, abs=0.1)
    line = core.exp_line(rows, a)
    assert line.startswith("Ibuprofen (206 mg, 1.00 mmol, 1.0 equiv), Ethanol (92 mg, 0.12 mL, 2.00 mmol, 2.0 equiv)")
    assert line.endswith(" and K2CO3 (282 mg, 2.00 mmol, 2.0 equiv)") and "n-BuLi (2.5 M, 0.60 mL, 1.50 mmol" in line
    assert core.theoretical_yield_mg(ref, "C13H18O2") == pytest.approx(206.28, abs=0.05)


def test_ohne_einwaage_gilt_die_bezugsstoffmenge():
    ref, a = core.compute([core.Reagent("A", "100", 1.2)], ref_mmol=0.5)
    assert ref == 0.5 and a[0].mmol == pytest.approx(0.6) and a[0].mass_mg == pytest.approx(60)


def test_reiter_sitzung_und_charakterisierung(tmp_path):
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtWidgets

    from aprogram import session
    from aprogram.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    a = w.views[5]
    a.set_rows([core.Reagent("Ibuprofen", "C13H18O2", 1.0, mass_mg=412.56), core.Reagent("EtOH", "C2H6O", 3, density=0.789)])
    a.product.setText("C15H22O2")
    a.compute()
    assert a.ref == pytest.approx(2.0, rel=1e-4) and "6.00 mmol, 3.0 equiv" in a.line_edit.toPlainText()
    assert "theoretische Ausbeute 468.7 mg" in a.info.text()
    a.table.item(1, 2).setText("1,5")  # Bearbeiten in der Zelle rechnet neu
    assert a.amounts[1].mmol == pytest.approx(3.0, rel=1e-4)
    w.sample = {"mass": 234.3}
    assert w.characterisation_text().startswith("Yield: 50% (234.3 mg, 1.00 mmol)")
    session.save(w, tmp_path / "s.aprog")
    w2 = MainWindow()
    session.load(w2, tmp_path / "s.aprog")
    assert w2.views[5].state() == a.state()


def test_formeln_mit_klammern_metallen_kristallwasser():
    assert core.molar_mass("C6H7BO2") == pytest.approx(121.93, abs=0.01)
    assert core.molar_mass("Pd(P(C6H5)3)4") == pytest.approx(1155.59, abs=0.05)
    assert core.molar_mass("CuSO4·5H2O") == pytest.approx(249.69, abs=0.02)
    assert core.molar_mass("[Cu(NH3)4]SO4") == pytest.approx(227.74, abs=0.02)
    assert core.molar_mass("C4H9Li") == pytest.approx(64.06, abs=0.01)
    assert core.molar_mass("Pd(PPh3)4") == pytest.approx(1155.59, abs=0.05)
    assert core.molar_mass("Et3N") == pytest.approx(101.19, abs=0.01)
    assert core.molar_mass("Pd(OAc)2") == pytest.approx(224.51, abs=0.02)
    for bad in ("C6H5)", "(C6H5", "Xx2"):
        assert core.molar_mass(bad) is None, bad
    rows = [core.Reagent("Kat", "100", 0.05)]
    assert "0.05 equiv" in core.exp_line(rows, core.compute(rows, 1)[1])
