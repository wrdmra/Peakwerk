"""MS/MS: Teilformeln, Neutralverluste, Teilstrukturen, Kosinus und Oberfläche (Daten: MassBank Eawag, CC BY)."""
from pathlib import Path

import numpy as np
import pytest
from PySide6 import QtWidgets

from peakwerk.mol.references import parse_massbank
from peakwerk.ms import core, fragments

DATA = Path(__file__).parent / "data" / "ms" / "massbank"
DEET = "CCN(CC)C(=O)c1cccc(C)c1"  # C12H17NO, [M+H]+ 192.1383


def record(acc):
    return parse_massbank((DATA / f"MSBNK-Eawag-{acc}.json").read_text(encoding="utf-8"))


def test_formel_und_neutralverlust_handrechnung():
    ion, z = fragments.ion_of(core.parse_formula("C12H17NO"), "[M+H]+")
    # m-Toluoyl C8H7O+: 8·12 + 7·1.0078250 + 15.9949146 − 0.0005486 = 119.04914
    hits = fragments.formula_hits([119.0491], ion, z)[0]
    assert core.hill(hits[0].formula) == "C8H7O" and abs(hits[0].mz - 119.04914) < 2e-5
    assert hits[0].even and hits[0].dbe == 5.5
    assert core.hill(hits[0].loss) == "C4H11N"  # Diethylamin; als Summe zweier Listeneinträge lesbar
    assert hits[0].loss_name == "C4H11N (= NH3 + C4H8)" and hits[0].plausible


def test_radikalion_und_toleranzuntergrenze():
    ion, z = fragments.ion_of(core.parse_formula("C7H8"), "[M]+")
    # Tropylium C7H7+ (geradelektronisch), Molekülion C7H8+• (ungerade)
    a, b = fragments.formula_hits([91.0542, 92.0621], ion, z)
    assert a[0].even and a[0].loss_name == "" or a[0].loss == {"H": 1}
    assert not b[0].even and b[0].text.endswith("+•") and b[0].loss == {}
    # 0,8 mDa daneben: 5 ppm (0,46 mDa) reichen nicht, die Untergrenze 1 mDa schon
    assert fragments.formula_hits([91.0550], ion, z, ppm=5, mda=0)[0] == []
    assert fragments.formula_hits([91.0550], ion, z, ppm=5, mda=1)[0]


def test_negativ_elektronenmasse():
    ion, z = fragments.ion_of(core.parse_formula("C7H6O2"), "[M-H]-")
    # Phenid C6H5-: 6·12 + 5·1.0078250 + 0.0005486 = 77.03967 (CO2-Verlust aus Benzoat)
    h = fragments.formula_hits([77.0397], ion, z)[0][0]
    assert core.hill(h.formula) == "C6H5" and h.loss_name == "CO2" and abs(h.mz - 77.03967) < 2e-5


def test_verlust_allein_aus_der_differenz():
    assert fragments.loss_by_mass(181.0, 181.0 - 18.010565) == "H2O"
    assert fragments.loss_by_mass(181.0, 181.0 - 46.005479) == "HCOOH"  # auch = CO + H2O, der Listenname gewinnt
    assert fragments.loss_by_mass(181.0, 100.0) == ""


def test_teilstrukturen_deet():
    mz = [91.0542, 119.0491, 192.1383, 300.0]
    a, b, m, none = fragments.substructure_hits(mz, DEET)
    assert b.bonds_broken == 1 and len(b.atoms) == 9 and b.h_shift == 0  # Toluoyl nach Amidbruch
    assert m.bonds_broken == 0 and m.h_shift == 1 and m.cost == 0  # Vorläufer
    assert len(a.atoms) == 7 and none is None
    assert fragments.highlight_svg(DEET, b.atoms).startswith("<?xml")


def test_richtige_struktur_erklaert_mehr_als_isomer():
    r = record("EA021304")
    pre = float(r.meta["precursor_mz"])
    share = {}
    for smiles in (DEET, "CCCCCNC(=O)c1ccccc1"):
        sub = fragments.substructure_hits(r.x, smiles)
        share[smiles] = fragments.explained(r.y, [s is not None for s in sub], r.x, pre)
    assert share[DEET] > 0.9 > 0.5 > share["CCCCCNC(=O)c1ccccc1"]


@pytest.mark.parametrize("acc", ["EA028804", "EA016604", "EA030304", "EA019404", "EA021304", "EA257204",
                                 "EA255004", "EQ300803", "EA024304", "EA029804"])
def test_massbank_alle_peaks_haben_eine_teilformel(acc):
    r = record(acc)
    assert r.license == "CC BY"
    ion, z = {"EA028804": "C8H14ClN5", "EA016604": "C6H5N3", "EA030304": "C8H10N4O2", "EA019404": "C15H12N2O",
              "EA021304": "C12H17NO", "EA257204": "C14H22N2O", "EA255004": "C4H11N5", "EQ300803": "C10H14N2",
              "EA024304": "C8H9NO2", "EA029804": "C10H11N3O3S"}[acc], 1
    parent, z = fragments.ion_of(core.parse_formula(ion), "[M+H]+")
    assert all(fragments.formula_hits(r.x, parent, z))


def test_kosinus():
    a = [(100.0, 100.0), (200.0, 25.0)]
    assert fragments.cosine(a, a) == (pytest.approx(1.0), 2)
    # nur der erste Peak gemeinsam: √100·√100 / (|(10, 5)|·10) = 10/√125 = 0.894427
    s, n = fragments.cosine(a, [(100.0004, 100.0)])
    assert n == 1 and s == pytest.approx(10 / np.sqrt(125))
    assert fragments.cosine(a, [(300.0, 1.0)]) == (0.0, 0)
    with pytest.raises(ValueError):
        fragments.cosine(a, [])


@pytest.mark.parametrize("call", [
    lambda: fragments.formula_hits([float("nan")], {"C": 1}, 1),
    lambda: fragments.formula_hits([-1.0], {"C": 1}, 1),
    lambda: fragments.formula_hits([50.0], {"C": 1}, 1, ppm=0, mda=0),
    lambda: fragments.substructure_hits([50.0], "kein smiles"),
    lambda: fragments.substructure_hits([50.0], "CC(=O)[O-].[Na+]"),
    lambda: fragments.substructure_hits([50.0], "C" * 120),
    lambda: fragments.ion_of({"C": 2, "H": 6}, "[M+2H]2+"),
])
def test_ungueltige_eingaben(call):
    with pytest.raises(ValueError):
        call()


def test_oberflaeche_und_sitzung(tmp_path):
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk.ms.view import MsView

    r = record("EA021304")
    mgf = tmp_path / "deet.mgf"
    mgf.write_text("BEGIN IONS\nPEPMASS=192.1383\n" + "".join(f"{m} {i}\n" for m, i in zip(r.x, r.y))
                   + "END IONS\n", encoding="utf-8")
    v = MsView()
    v.open_path(mgf)
    p = v.msms
    assert p.precursor.text() == "192.1383"
    p.smiles.setText(DEET)
    assert p.evaluate() and p.table.rowCount() == len(v.peaks)
    texts = [p.table.item(k, 2).text() for k in range(p.table.rowCount())]
    assert "C8H7O+" in texts and "Mit Teilstruktur erklärt: 100 %" in p.note.text()
    assert p._labels
    assert p.load_reference(DATA / "MSBNK-Eawag-EA021304.json")
    assert "1.000" in p.note.text() and min(p.mirror.opts["height"]) < 0
    state = v.state()

    w = MsView()
    w.restore(state, mgf)
    assert w.msms.done and w.msms.table.rowCount() == p.table.rowCount() and w.msms.ref["title"].startswith("MassBank")
    w.restore({k: x for k, x in state.items() if k != "msms"}, mgf)  # alte Sitzung
    assert not w.msms.done and w.msms.ref is None

    w.msms.smiles.setText("C1CC")  # nicht lesbar: Meldung statt Absturz
    assert not w.msms.evaluate() and "SMILES" in w.msms.note.text()
    w.msms.smiles.setText("")
    w.formula.setText("")
    assert w.msms.evaluate() and "Neutralverluste" in w.msms.note.text()
    app.processEvents()


def test_ladungsvorzeichen_im_negativmodus():
    ion, z = fragments.ion_of(core.parse_formula("C7H6O2"), "[M-H]-")
    assert fragments.formula_hits([77.0397], ion, z)[0][0].text == "C6H5−"  # Benzoat − CO2
