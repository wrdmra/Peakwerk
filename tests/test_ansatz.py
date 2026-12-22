"""Ansatzrechner: Erwartungswerte von Hand (Atommassen C 12.011, H 1.008, O 15.999, S 32.067, Cl 35.453)."""
import os
import re

import pytest

from peakwerk import ansatz
from peakwerk.ansatz import Row

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")


def rows():
    return [Row(name="Benzoic acid", formula="C7H6O2", smiles="OC(=O)c1ccccc1", given="g", value=1.22),
            Row(role="Reagenz", name="SOCl2", formula="SOCl2", given="eq", value=1.5, density=1.64),
            Row(role="Katalysator", name="DMF", formula="C3H7NO", given="molpct", value=5),
            Row(role="Lösungsmittel", name="toluene", given="ziel", value=0.5),
            Row(role="Produkt", name="Benzoyl chloride", formula="C7H5ClO", smiles="O=C(Cl)c1ccccc1", given="g",
                value=1.2)]


def test_formelmasse():
    assert ansatz.formula_mass("C7H6O2") == pytest.approx(122.123, abs=0.005)
    assert ansatz.formula_mass("CuSO4·5H2O") == pytest.approx(249.68, abs=0.02)
    assert ansatz.formula_mass("Pd(P(C6H5)3)4") == pytest.approx(1155.57, abs=0.05)
    assert ansatz.formula_mass("Cs2CO3") == pytest.approx(325.82, abs=0.02)
    for bad in ("", "Ac2O", "TsCl", "CuSO4.5H2O", "Xy3", "(CH3", "benzene"):
        with pytest.raises(ValueError):
            ansatz.formula_mass(bad)


def test_mengen_ausbeute_konzentration():
    res = ansatz.calculate(rows(), 0)
    n = 1220 / 122.123
    a, b, cat, solv, prod = res.rows
    assert res.n_ref == pytest.approx(n, rel=1e-4) and res.limiting == [0]
    assert b.n == pytest.approx(1.5 * n, rel=1e-4)
    assert b.mass == pytest.approx(1.5 * n * 118.972, rel=1e-4)
    assert b.volume == pytest.approx(b.mass / 1640)
    assert cat.n == pytest.approx(0.05 * n, rel=1e-4)
    assert solv.volume == pytest.approx(n / 0.5, rel=1e-4) and res.conc == pytest.approx(0.5)
    assert prod.theo_mass == pytest.approx(n * 140.566, rel=1e-4)
    assert prod.yield_pct == pytest.approx(100 * 1200 / (n * 140.566), rel=1e-4)
    assert not res.warnings


def test_koeffizienten_loesung_gehalt_fehler():
    items = [Row(formula="H2O", given="n", value=10, nu=2),
             Row(role="Reagenz", formula="O2", given="n", value=6),
             Row(role="Produkt", formula="H2O2", given="n", value=6, nu=1)]
    res = ansatz.calculate(items, 0)
    assert res.limiting == [0] and res.xi == 5 and res.rows[2].theo_n == 5
    assert res.rows[2].yield_pct == pytest.approx(120) and "über 100" in res.warnings[0]
    # Lösung 2.5 mol/L und technisches Reagenz mit 70 %
    items = [Row(formula="C7H6O2", given="n", value=10),
             Row(role="Reagenz", name="nBuLi", given="eq", value=1.1, conc=2.5),
             Row(role="Reagenz", formula="C7H5ClO3", given="eq", value=1.0, purity=70)]  # mCPBA 172.56
    res = ansatz.calculate(items, 0)
    assert res.rows[1].volume == pytest.approx(4.4) and res.rows[1].mass is None
    assert res.rows[2].mass == pytest.approx(10 * 172.564 / 0.7, rel=1e-4)
    bad = ansatz.calculate([Row(formula="C6H6", given="ml", value=1)], 0)
    assert "Dichte" in bad.rows[0].error and bad.n_ref is None
    for wrong in (Row(formula="C6H6", given="mg", value=-1), Row(formula="C6H6", given="mg", value=float("nan")),
                  Row(formula="C6H6", given="mg", value=1, purity=101)):
        assert ansatz.calculate([wrong], 0).rows[0].error


def test_skalieren_ohne_drift():
    items = ansatz.scale(rows(), 3)
    assert items[0].value == pytest.approx(3.66) and items[1].value == 1.5 and items[4].value is None
    res = ansatz.calculate(items, 0)
    assert res.rows[1].n == pytest.approx(3 * ansatz.calculate(rows(), 0).rows[1].n, rel=1e-12)
    with pytest.raises(ValueError):
        ansatz.scale(rows(), 0)


def test_text_und_stellen():
    assert [ansatz.sig(v) for v in (10, 1.2198, 0.0499949, 1234.6)] == ["10.0", "1.22", "0.0500", "1230"]
    res = ansatz.calculate(rows(), 0)
    text = ansatz.procedure_text(rows(), res)
    assert "Benzoic acid (1.22 g, 9.99 mmol, 1.00 eq)" in text
    assert "SOCl2 (1.09 mL, 1.78 g, 15.0 mmol, 1.50 eq)" in text
    assert "5.0 mol%" in text and "toluene (20.0 mL)" in text and "(1.20 g, 8.54 mmol, 85%)" in text
    de = ansatz.procedure_text(rows(), res, "Deutsch")
    assert "Benzoic acid (1,22 g, 9,99 mmol, 1,00 Äq.)" in de and "5,0 Mol-%" in de


def test_schema_vektoriell_und_einheitliche_bindungslaenge():
    items = [Row(smiles="CC"), Row(smiles="CCCCCCCCCCCC"), Row(role="Produkt", formula="H2O"),
             Row(role="Lösungsmittel", name="THF")]
    svg = ansatz.scheme_svg(items, ansatz.calculate(items, None), "a < b", "80 °C", "2 h")
    assert "<image" not in svg and "a &lt; b" in svg and "80 °C, 2 h" in svg and "H₂O" in svg
    bonds = {}
    for n, (cls, x1, y1, x2, y2) in enumerate(re.findall(
            r"class='(bond-\d+)[^']*' d='M ([\d.]+),([\d.]+) L ([\d.]+),([\d.]+)'", svg)):
        bonds[n] = ((float(x2) - float(x1)) ** 2 + (float(y2) - float(y1)) ** 2) ** 0.5
    assert len(bonds) >= 12 and max(bonds.values()) == pytest.approx(min(bonds.values()), abs=0.5)
    with pytest.raises(ValueError):
        ansatz.scheme_svg(items[:1], ansatz.calculate(items[:1], None))


def test_dialog_sitzung_publikation_und_ohne_netz(tmp_path):
    from PySide6 import QtCore, QtSvg, QtWidgets

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk import publication, session
    from peakwerk.app import MainWindow

    win = MainWindow()
    win._tool("ansatz_dialog")
    d = win._tool_dialogs["ansatz_dialog"]
    d.entry.setText("C7H6O2")
    d.add_entry()
    d.entry.setText("CC(=O)O")
    d.role.setCurrentIndex(1)
    d.add_entry()
    assert [r.formula for r in d.items] == ["C7H6O2", "C2H4O2"] and d.ref == 0
    d.table.item(0, 7).setText("1,22")  # Wert ohne Vorgabeart bleibt ungenutzt
    d.table.cellWidget(0, 6).setCurrentIndex(d.table.cellWidget(0, 6).findData("g"))
    app.processEvents()
    assert d.table.item(0, 11).text() == "9.99"
    d.table.item(0, 7).setText("abc")
    assert d.items[0].value == 1.22 and "abc" in d.status.text()

    # ohne Netz: Zeile trotzdem anlegen
    d._found("Triethylamine", "Reagenz", ConnectionError("kein Netz"))
    assert d.items[-1].name == "Triethylamine"

    d.add_row(Row(role="Produkt", smiles="O=C(Cl)c1ccccc1", formula="C7H5ClO"))
    win.publication = {"procedure": "Eigener Text."}
    d.to_publication()
    assert win.publication["procedure"].startswith("Eigener Text.\n\n") and "1.22 g" in win.publication["procedure"]

    assert not [s for s in publication.collect(win) if s.label == "Reaktionsschema"]
    d.publish.setChecked(True)
    assert [s for s in publication.collect(win) if s.label == "Reaktionsschema"]

    d.save_scheme("svg", str(tmp_path / "s.svg"))
    d.save_scheme("png", str(tmp_path / "s.png"))
    assert QtSvg.QSvgRenderer(QtCore.QByteArray((tmp_path / "s.svg").read_bytes())).isValid()
    assert (tmp_path / "s.png").stat().st_size > 1000
    d.write_csv(tmp_path / "a.csv")
    assert "9.9899" in (tmp_path / "a.csv").read_text(encoding="utf-8-sig")

    d.close()
    session.save(win, tmp_path / "s.aprog")
    win2 = MainWindow()
    session.load(win2, tmp_path / "s.aprog")
    win2._tool("ansatz_dialog")
    d2 = win2._tool_dialogs["ansatz_dialog"]
    assert [r.to_dict() for r in d2.items] == [r.to_dict() for r in d.items] and d2.publish.isChecked()


def test_schema_formel_als_name_mit_tiefgestellten_ziffern():
    rows = [ansatz.Row("Edukt", "SOCl2", "SOCl2"), ansatz.Row("Produkt", "Produkt 2", "C2H6O")]
    svg = ansatz.scheme_svg(rows, ansatz.calculate(rows, None))
    assert "SOCl₂" in svg and "Produkt 2" in svg
