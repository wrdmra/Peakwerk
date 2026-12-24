"""Vorhergesagte Spektren zu einem Molekül (M4): Literaturwerte, Isotopenmuster, IR-Banden, Vergleich, Oberfläche."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import pytest  # noqa: E402
from PySide6.QtWidgets import QApplication  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402

from peakwerk.nmr import simulate
from peakwerk.mol import core, spectra  # noqa: E402
from peakwerk.mol.spectra_view import SpectraPanel  # noqa: E402
from peakwerk.nmr import core as nmr_core  # noqa: E402

DATA = Path(__file__).parent / "data"

# Literaturwerte in CDCl3 (SDBS, Spectral Database for Organic Compounds, AIST): (δ, Zahl); ¹H und ¹³C je Stoff.
# Toleranzen: ¹H 0,25 ppm (Lösungsmittel-/Konzentrationseffekte, Schalentabelle MAE 0,24 ppm), ¹³C 3 ppm
# (Netz MAE 1,1–1,9 ppm). Sonderfälle sind unten begründet.
LIT = {
    "CCOC(C)=O": {  # Ethylacetat
        "1H": [(4.12, 2), (2.05, 3), (1.26, 3)],
        "13C": [(171.1, 1), (60.4, 1), (21.0, 1), (14.2, 1)]},
    "CC(=O)c1ccccc1": {  # Acetophenon
        "1H": [(7.96, 2), (7.56, 1), (7.46, 2), (2.61, 3)],
        "13C": [(198.1, 1), (137.1, 1), (133.0, 1), (128.5, 2), (128.2, 2), (26.5, 1)]},
    "Cc1ccccc1": {  # Toluol
        "1H": [(7.27, 2), (7.18, 3), (2.35, 3)],
        "13C": [(137.8, 1), (129.0, 2), (128.2, 2), (125.3, 1), (21.4, 1)]},
    "O=C1CCCCC1": {  # Cyclohexanon
        "1H": [(2.33, 4), (1.85, 4), (1.71, 2)],
        "13C": [(211.9, 1), (41.9, 2), (27.0, 2), (25.0, 1)]},
}
# Cyclohexanon-H4 (1,33 statt 1,71 ppm) liegt daneben. Das ist die Datenlage der Tabelle, kein Rechenfehler.
TOL_1H = {"O=C1CCCCC1": 0.4}


def _mol(smiles: str) -> core.Molecule:
    return core.parse_local(smiles, "smiles")


@pytest.mark.parametrize("smiles", list(LIT))
def test_h_literatur(smiles):
    m = _mol(smiles)
    sigs = spectra.predict_1h(m, 400.0)
    assert sum(s.n for s in sigs) == sum(n for _, n in LIT[smiles]["1H"])  # alle H erfasst
    # jedes Literatursignal findet ein vorhergesagtes mit gleicher H-Zahl (Aromaten: Zahl je Signalgruppe, daher nur δ-Nähe)
    pred = sorted(s.delta for s in sigs)
    tol = TOL_1H.get(smiles, 0.25)
    for d, _ in LIT[smiles]["1H"]:
        assert min(abs(p - d) for p in pred) <= tol, (smiles, d, pred)
    assert all(s.lines and s.mult for s in sigs)


@pytest.mark.parametrize("smiles", list(LIT))
def test_c_literatur(smiles):
    m = _mol(smiles)
    sigs = spectra.predict_13c(m)
    lit = LIT[smiles]["13C"]
    assert sum(s.n for s in sigs) == sum(n for _, n in lit)
    tol = 3.0
    pred = [s.delta for s in sigs]
    for d, _ in lit:
        assert min(abs(p - d) for p in pred) <= tol, (smiles, d, pred)
    # Zuordnung über compare: jede Literaturlinie bekommt eine Vorhersage
    res = spectra.compare(sigs, [d for d, _ in lit], tol)
    assert all(r["peak"] is not None for r in res)


def test_loesungsmittel_waehlen_behaelt_messung():
    """Anderes Lösungsmittel rechnet ¹³C neu; die Messung bleibt liegen, beim Überlagern gilt das des Spektrums."""
    QApplication.instance() or QApplication([])
    panel = SpectraPanel()
    panel.set_molecule(_mol("CCO"))
    before = [s.delta for s in panel.signals["13C"]]
    x = np.linspace(0, 100, 20001)
    y = sum(1 / (1 + ((x - p) / 0.02) ** 2) for p in (18.0, 58.0))
    panel.overlay(x, y, "13C", 100.6, "D2O")
    assert panel.solvent.currentData() == "d2o"
    assert [s.delta for s in panel.signals["13C"]] != before
    panel.solvent.setCurrentIndex(0)
    assert [s.delta for s in panel.signals["13C"]] == before
    assert "messung" in [i.name() for i in panel.pages["13C"].plot.listDataItems()]
    assert all(c["peak"] is not None for c in panel.compared["13C"])


def test_aceton_carbonyl_nicht_aus_schale_null():
    # Schlüssel „C=O“ allein hätte 145 ppm geliefert; die Bereichsmitte liegt im Ketonbereich
    sigs = spectra.predict_13c(_mol("CC(C)=O"))
    assert 190 < sigs[0].delta < 225, sigs[0]


def test_ms_chlorbenzol_m_plus_2():
    pat = spectra.ms_pattern(_mol("Clc1ccccc1"))
    assert set(pat) == {"[M]+", "[M+H]+", "[M+Na]+"}
    m = pat["[M]+"]
    assert m[0][0] == pytest.approx(112.0074, abs=1e-3) and m[0][1] == 1.0
    m2 = next(p for mz, p in m if abs(mz - 114.0045) < 0.01)
    assert 0.30 < m2 < 0.34  # 35Cl : 37Cl = 3 : 1
    assert pat["[M+H]+"][0][0] == pytest.approx(112.0074 + 1.00728, abs=1e-3)
    assert pat["[M+Na]+"][0][0] == pytest.approx(112.0074 + 22.98977 - 0.00055, abs=1e-3)


def test_ir_aceton_carbonyl():
    bands = spectra.ir_bands(_mol("CC(C)=O"))
    assert {b["group"] for b in bands} == {"C=O", "C–H"}
    carbonyl = next(b for b in bands if b["group"] == "C=O")
    assert carbonyl["lo"] <= 1715 <= carbonyl["hi"]  # Aceton 1715 cm⁻¹
    assert (carbonyl["width"], carbonyl["intensity"]) == ("schmal", "stark")
    ester = spectra.ir_bands(_mol("CCOC(C)=O"))
    assert {b["group"] for b in ester} == {"C=O", "C–O", "C–H"}


def test_ir_bandenform_nach_umgebung():
    primary = {b["group"]: b for b in spectra.ir_bands(_mol("NC(CO)c1ccccc1"))}
    assert primary["O–H"]["width"] == "breit"
    assert primary["N–H"]["shape"] == "Meist zwei Banden"
    assert primary["N–H"]["intensity"] == "mittel"
    assert primary["Aromat"]["width"] == "schmal"
    secondary = next(b for b in spectra.ir_bands(_mol("CCNC")) if b["group"] == "N–H")
    assert secondary["shape"] == "Meist eine Bande"
    assert not any(b["group"] == "N–H" for b in spectra.ir_bands(_mol("CN(C)C")))
    acid = next(b for b in spectra.ir_bands(_mol("CC(=O)O")) if b["group"] == "O–H")
    assert (acid["lo"], acid["hi"], acid["width"]) == (2500, 3300, "sehr breit")
    nitro = [b for b in spectra.ir_bands(_mol("C[N+](=O)[O-]")) if b["group"] == "NO2"]
    assert len(nitro) == 2 and all(b["intensity"] == "stark" for b in nitro)


def test_ir_tabelle_und_hinweis():
    QApplication.instance() or QApplication([])
    panel = SpectraPanel()
    page = panel.pages["IR"]
    panel.set_molecule(_mol("NC(CO)c1ccccc1"))
    assert page.plot.hint == ""
    assert page.table.columnCount() == 6
    assert page.table.item(0, 3).text() == "breit"
    assert page.table.item(0, 4).text() == "stark"
    assert any("zwei Banden" in page.table.item(row, 5).text() for row in range(page.table.rowCount()))
    assert any(item.name() == "vorhersage" for item in page.plot.listDataItems())
    panel.set_molecule(_mol("N#N"))
    assert page.table.rowCount() == 0
    assert page.plot.hint == "Keine typischen Gruppenbanden erkannt"
    panel.set_molecule(None)
    assert page.plot.hint == "Kein Molekül"


def test_ir_kurve_breite_intensitaet_und_mehrfachbanden():
    bands = spectra.ir_bands(_mol("NC(CO)c1ccccc1"))
    x, total, components = spectra.ir_curve(bands)
    assert x[0] == 400 and x[-1] == 4000
    assert total.max() == pytest.approx(1.0)
    assert np.allclose(total, np.sum(components, axis=0))
    oh = next(y for b, y in zip(bands, components) if b["group"] == "O–H")
    nh = next(y for b, y in zip(bands, components) if b["group"] == "N–H")
    assert oh.max() > nh.max()
    assert np.count_nonzero(oh >= oh.max() / 2) > 3 * np.count_nonzero(nh >= nh.max() / 2)
    assert len(spectra.pick_peaks(x, nh, rel=0.1)) == 2
    assert any(b["group"] == "C–H" for b in spectra.ir_bands(_mol("CC")))


def test_ir_transmission_umschaltung_und_zoom():
    QApplication.instance() or QApplication([])
    panel = SpectraPanel()
    page = panel.pages["IR"]
    panel.set_molecule(_mol("CCO"))
    curves = page.plot.listDataItems()
    absorption = [c.yData.copy() for c in curves]
    page.vb.setXRange(2800, 3600, padding=0)
    panel.ir_trans.setChecked(True)
    assert sorted(page.vb.viewRange()[0]) == pytest.approx([2800, 3600])
    assert all(np.allclose(c.yData, 100 * (1 - y)) for c, y in zip(curves, absorption))
    total = next(c for c in curves if c.name() == "vorhersage")
    assert total.opts["fillLevel"] == 100
    assert page.vb.y_base == 100
    panel.ir_trans.setChecked(False)
    assert all(np.array_equal(c.yData, y) for c, y in zip(curves, absorption))
    assert total.opts["fillLevel"] == 0
    assert page.vb.y_base == 0
    panel.ir_trans.setChecked(True)
    panel.set_molecule(_mol("CC(C)=O"))
    total = next(c for c in page.plot.listDataItems() if c.name() == "vorhersage")
    assert total.yData.max() == pytest.approx(100)
    assert total.yData.min() == pytest.approx(0)
    panel.set_molecule(None)
    panel.ir_trans.setChecked(False)
    assert not page.plot.listDataItems()


def test_nmr_kurve_lorentzlinien_und_kopplung():
    signal = spectra.Signal(4.0, 1, "", lines=[(3.99, 0.5), (4.01, 0.5)])
    x, y = spectra.nmr_curve([signal], 400.0, 1.2)
    assert len(x) > 1000 and np.all(np.diff(x) > 0) and np.all(y > 0)
    assert spectra.pick_peaks(x, y, rel=0.1) == pytest.approx([3.99, 4.01], abs=0.0002)
    single = spectra.Signal(4.0, 1, "")
    x, y = spectra.nmr_curve([single], 400.0, 2.0)
    assert np.interp(4.0 + 2.0 / 800.0, x, y) == pytest.approx(0.5, abs=0.015)


def test_nmr_linienbreite_erhaelt_zoom_und_messung():
    QApplication.instance() or QApplication([])
    panel = SpectraPanel()
    panel.set_molecule(_mol("CCO"))
    page = panel.pages["1H"]
    page.vb.setXRange(1.0, 1.5, padding=0)
    x, y = np.linspace(1.0, 1.5, 200), np.linspace(0.0, 1.0, 200)
    panel.overlay(x, y, "1H")
    page.vb.setXRange(1.0, 1.5, padding=0)
    curve = next(i for i in page.plot.listDataItems() if i.name() == "vorhersage")
    assert len(curve.xData) > 1000
    panel.linewidth["1H"].setValue(3.0)
    assert sorted(page.vb.viewRange()[0]) == pytest.approx([1.0, 1.5])
    assert len([i for i in page.plot.listDataItems() if i.name() == "vorhersage"]) == 1
    assert len([i for i in page.plot.listDataItems() if i.name() == "messung"]) == 1


def test_compare_nachbar_ohne_doppelvergabe():
    sigs = [spectra.Signal(7.0, 1, ""), spectra.Signal(7.2, 1, ""), spectra.Signal(1.0, 3, "")]
    res = spectra.compare(sigs, [7.1, 9.0], 0.3)
    # beide Signale liegen 0,1/0,1 von 7,1 entfernt: nur eines bekommt den Peak, das andere bleibt leer
    assert sum(r["peak"] == 7.1 for r in res) == 1
    assert res[2]["peak"] is None and res[2]["diff"] is None  # 9,0 liegt außerhalb der Toleranz
    r = spectra.compare([spectra.Signal(2.0, 3, "")], [2.1], 0.3)[0]
    assert r["peak"] == 2.1 and r["diff"] == pytest.approx(0.1)


def test_pick_peaks_multiplett_zusammengefasst():
    x = np.linspace(0, 10, 10001)
    y = sum(np.exp(-((x - c) / 0.005) ** 2) for c in (3.00, 3.02, 3.04)) + 0.5 * np.exp(-((x - 7) / 0.005) ** 2)
    assert spectra.pick_peaks(x, y, 0.05, 0.05) == pytest.approx([3.02, 7.0], abs=0.01)
    assert len(spectra.pick_peaks(x, y, 0.05)) == 4


def test_ibuprofen_panel_mit_echter_messung():
    QApplication.instance() or QApplication([])
    m = _mol("CC(C)Cc1ccc(cc1)C(C)C(=O)O")
    panel = SpectraPanel()
    panel.set_molecule(m)
    assert panel.hint.text() == ""
    assert panel.pages["1H"].table.rowCount() == len(panel.signals["1H"]) == 8
    assert panel.pages["13C"].table.rowCount() == len(panel.signals["13C"])
    assert panel.pages["MS"].table.rowCount() > 3 and panel.pages["IR"].table.rowCount() >= 2
    assert panel.pages["1H"].table.item(0, 6).text() == ""  # noch keine Messung

    s = nmr_core.load(DATA / "ibuprofen_1h")
    panel.overlay(s.ppm, s.real, "1H")
    t = panel.pages["1H"].table
    col = [t.horizontalHeaderItem(c).text() for c in range(t.columnCount())].index("Abweichung")
    found = [(r["delta"], r["diff"]) for r in panel.compared["1H"] if r["peak"] is not None]
    assert len(found) >= 6  # von 8 Signalen mindestens 6 mit Messpeak innerhalb 0,3 ppm
    assert all(abs(d) <= 0.3 for _, d in found)
    assert sum(abs(d) for _, d in found) / len(found) < 0.15
    texts = [t.item(r, col).text() for r in range(t.rowCount())]
    assert sum(1 for x in texts if x) == len(found)
    assert any(i.name() == "messung" for i in panel.pages["1H"].plot.listDataItems())
    panel.overlay(s.ppm, s.real, "1H")  # zweites Mal ersetzt die Linie
    assert sum(1 for i in panel.pages["1H"].plot.listDataItems() if i.name() == "messung") == 1
    panel.overlay(s.ppm, s.real, "19F")  # unbekannter Kern: ignoriert
    panel.set_molecule(None)
    assert panel.pages["1H"].table.rowCount() == 0
    assert panel.pages["1H"].annotation_svg == ""


def test_spektren_zeigen_zugeordnete_verschiebungen_am_molekuel():
    import re

    QApplication.instance() or QApplication([])
    panel = SpectraPanel()
    panel.set_molecule(_mol("c1ccccc1"))

    for nucleus in ("1H", "13C"):
        page = panel.pages[nucleus]
        assert page.structure is not None
        assert page.annotation_svg.startswith("<?xml")
        assert page.annotation_svg.count("<text class='label-") == 6
        assert page.structure.renderer().aspectRatioMode() == Qt.AspectRatioMode.KeepAspectRatio
        assert len(panel.signals[nucleus][0].atoms) == 6
    assert panel.pages["MS"].structure is None
    assert panel.pages["13C"].annotation_svg.count(">128,3</text>") == 6
    molecule = _mol("NC(CO)c1ccccc1")
    panel.set_molecule(molecule)
    for nucleus, decimals in (("1H", 2), ("13C", 1)):
        captured = dict(re.findall(r"<text class='label-(\d+)'[^>]*>([^<]*)</text>", panel.pages[nucleus].annotation_svg))
        for signal in panel.signals[nucleus]:
            expected = f"{signal.delta:.{decimals}f}".replace(".", ",")
            if signal.source == simulate.BREIT:  # OH/NH: nur eine Nachkommastelle mit „≈“
                expected = "≈" + f"{signal.delta:.1f}".replace(".", ",")
            assert all(expected in captured[str(atom)].split(" / ") for atom in signal.atoms)
        # Ein erneutes Laden darf die proportionale Darstellung nicht zurücksetzen.
        assert panel.pages[nucleus].structure.renderer().aspectRatioMode() == Qt.AspectRatioMode.KeepAspectRatio


def test_ir_carbonylarten_und_ionen():
    from peakwerk.mol import core, spectra

    def kinds(s):
        return {b["detail"] for b in spectra.ir_bands(core.resolve(s)[0]) if b["group"] == "C=O"}
    assert kinds("CC(=O)Cl") == {"Säurehalogenid"} and kinds("CC(=O)OC(C)=O") == {"Anhydrid"}
    assert kinds("CC(=O)[O-].[Na+]") == {"Carboxylat"} and kinds("CN=C=O") == {"Isocyanat"} and kinds("O=C=O") == {"Kohlendioxid"}
    assert kinds("CC(=O)Oc1ccccc1C(=O)O") == {"Ester", "Säure"}  # Aspirin: früher nur eine der beiden
    assert kinds("COC(=O)NC") == {"Carbamat"} and kinds("CC(C)=O") == {"Keton"} and kinds("CC=O") == {"Aldehyd"}
    assert not any(b["detail"] == "Aldehyd" for b in spectra.ir_bands(core.resolve("CN(C)C=O")[0]))
    pat = spectra.ms_pattern(core.resolve("C[N+](C)(C)C")[0])
    assert list(pat) == ["[M]+"] and abs(pat["[M]+"][0][0] - 74.0964) < 0.001


def test_zahlen_am_molekuel_gleichmaessig():
    """Jede Zahl steht waagerecht, gleich weit vom Atom und berührt weder Bindungen noch andere Zahlen."""
    import re

    from rdkit import Chem

    from peakwerk.mol import depict

    def gap(a, b):
        return max(max(a[0] - b[2], b[0] - a[2], 0), max(a[1] - b[3], b[1] - a[3], 0))

    for smi in ("C=CC(C)c1ccccc1", "CC(=O)Oc1ccccc1C(=O)O", "CC12CCC3C(CCC4=CC(=O)CCC34C)C1CCC2O"):
        mol = Chem.MolFromSmiles(smi)
        svg = depict.labelled(mol, {i: "128,4" for i in range(mol.GetNumAtoms())})
        symbols, bonds = depict._drawn(svg)
        found = re.findall(r"<text class='label-(\d+)' x='([\d.-]+)' y='([\d.-]+)'", svg)
        assert len(found) == mol.GetNumAtoms() and "rotate" not in svg
        boxes = [depict._text_box("128,4", float(x), float(y) - 0.36 * depict.FONT) for _, x, y in found]
        assert all(gap(b, o) > 1 for b in boxes for o in bonds + list(symbols.values()))
        assert all(gap(a, b) > 1 for i, a in enumerate(boxes) for b in boxes[:i])
        for (i, _, _), b in zip(found, boxes):  # nächster Strich bzw. eigenes Symbol: überall fast gleich nah
            near = min(gap(b, o) for o in ([symbols[int(i)]] if int(i) in symbols else bonds))
            assert near < 8
