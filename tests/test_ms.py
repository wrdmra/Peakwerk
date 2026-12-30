import os
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pytest

from peakwerk.ms import core as ms


def test_masses_and_line():
    ibu = ms.parse_formula("C13H18O2")
    assert ms.mass(ibu) == pytest.approx(206.13068, abs=1e-5)
    assert ms.mz(ibu, "[M+Na]+") == pytest.approx(229.11990, abs=1e-5)
    assert ms.mz(ibu, "[M-H]-") == pytest.approx(205.12340, abs=1e-5)
    assert ms.mz(ms.parse_formula("C8H10N4O2"), "[M+H]+") == pytest.approx(195.08765, abs=1e-5)  # Coffein
    assert ms.mz(ibu, "[M+2H]2+") == pytest.approx(104.07262, abs=1e-5)
    line = ms.hrms_line(ibu, "[M+Na]+", 229.1201)
    assert line == "HRMS (ESI): m/z [M+Na]+ calcd for C13H18NaO2 229.1199, found 229.1201 (Δ +0.9 ppm)."
    assert ms.dbe(ibu) == 5
    with pytest.raises(ValueError):
        ms.parse_formula("C13Xy2")


def test_isotope_pattern():
    p = ms._nominal(ms.isotope_pattern(ms.parse_formula("C13H18O2")))
    assert p[1] == pytest.approx(0.146, abs=0.005)  # 13 × 1,1 % + H/O
    br = ms._nominal(ms.isotope_pattern(ms.parse_formula("C6H4Br2")), 5)
    assert br[2] == pytest.approx(1.95, abs=0.05) and br[4] == pytest.approx(0.95, abs=0.05)  # 1 : 2 : 1


def test_search_finds_formula_and_uses_pattern():
    t = time.perf_counter()
    res = ms.search(229.1201, "[M+Na]+", tol_ppm=3, elements="CHNO")
    assert time.perf_counter() - t < 3
    assert "C13H18O2" in [c.text for c in res]
    # mit Chlor erlaubt: Muster (kein M+2 von 32 %) entscheidet gegen Cl-Formeln
    pat = ms.isotope_pattern(ms.parse_formula("C13H18O2"), "[M+Na]+")
    obs = [(m, 1000 * i) for m, i in pat]
    res = ms.search(229.1199, "[M+Na]+", tol_ppm=5, elements="CHNOCl", observed=obs)
    assert res[0].text == "C13H18O2"


def test_pick_profile():
    x = np.linspace(228, 232, 4001)
    y = sum(h * np.exp(-((x - m) / 0.004) ** 2) for m, h in ((229.1199, 100), (230.1233, 14.6), (231.1250, 1.5)))
    peaks = ms.pick(x, y, rel=0.005)
    assert len(peaks) == 3 and peaks[0][0] == pytest.approx(229.1199, abs=2e-4)
    assert ms._observed_pattern(peaks, 229.1199, 1)[1] == pytest.approx(0.146, abs=0.01)


def test_ms_view_and_session(tmp_path):
    from PySide6 import QtWidgets

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk import session
    from peakwerk.app import MainWindow
    from peakwerk.ms.view import MsView

    w = MainWindow()
    v = w.views[2]
    assert isinstance(v, MsView)
    pat = ms.isotope_pattern(ms.parse_formula("C13H18O2"), "[M+Na]+")
    csv = tmp_path / "ms.csv"
    csv.write_text("m/z;Intensität\n" + "\n".join(f"{m:.5f};{1e5 * p:.1f}".replace(".", ",") for m, p in pat))
    w.tabs.setCurrentWidget(v)
    w.open_path(csv)  # CSV im MS-Reiter → Massenspektrum, nicht IR
    assert v.path == csv and w.views[1].path is None
    assert v.found.text() == f"{pat[0][0]:.4f}"
    v.formula.setText("CC(C)Cc1ccc(cc1)C(C)C(=O)O")  # SMILES wird als Formel gelesen
    v.calculate()
    assert v.line().startswith("HRMS (ESI): m/z [M+Na]+ calcd for C13H18NaO2 229.1199, found 229.1199")
    v.elements.setText("CHNOCl")
    assert v.search()[0].text == "C13H18O2"
    f = tmp_path / "a.aprog"
    session.save(w, f)
    w2 = MainWindow()
    assert session.load(w2, f) == []
    assert w2.views[2].path == csv and w2.views[2].formula.text().startswith("CC(C)")


def test_elementaranalyse():
    ibu = ms.parse_formula("C13H18O2")
    c = ms.composition(ibu)
    assert c["C"] == pytest.approx(75.69, abs=0.01) and c["H"] == pytest.approx(8.80, abs=0.01)
    assert ms.ea_line(ibu, {"C": 75.52, "H": 8.91}) == \
        "Anal. calcd for C13H18O2: C 75.69, H 8.80. Found: C 75.52, H 8.91."
    assert ms.ea_line(ms.parse_formula("C8H10N4O2"), {}) == \
        "Anal. calcd for C8H10N4O2: C 49.48, H 5.19, N 28.85."  # Coffein, ohne Messwerte
    chk = ms.ea_check(ibu, {"C": 75.0, "H": 8.91})
    assert not chk["C"][2] and chk["H"][2]
    hyd = ms.composition(ms.with_solvate(ibu, "0.5 H2O"))
    assert hyd["C"] == pytest.approx(72.53, abs=0.02)  # C13H19O2.5, M = 215,29
    assert ms.composition(ms.with_solvate(ibu, "1/3 CH2Cl2"))["C"] < c["C"]
    with pytest.raises(ValueError):
        ms.with_solvate(ibu, "halb Wasser")


def test_mzxml_mittelt_scans(tmp_path):
    # Zwei MS1-Scans (einer zlib-komprimiert) und ein MS2-Scan, der nicht mitzählen darf
    import base64
    import zlib

    def peaks(pairs, z=False):
        raw = np.array(pairs, dtype=">f4").tobytes()
        attr = ' compressionType="zlib"' if z else ""
        return f'<peaks precision="32" byteOrder="network" pairOrder="m/z-int"{attr}>' \
               f'{base64.b64encode(zlib.compress(raw) if z else raw).decode()}</peaks>'

    xml = ('<mzXML xmlns="http://sashimi.sourceforge.net/schema_revision/mzXML_2.1"><msRun>'
           f'<scan num="1" msLevel="1">{peaks([[271.1437, 100], [300.0, 50]])}</scan>'
           f'<scan num="2" msLevel="1">{peaks([[271.1440, 300]], z=True)}</scan>'
           f'<scan num="3" msLevel="2">{peaks([[100.0, 999]])}</scan></msRun></mzXML>')
    f = tmp_path / "probe.mzXML"
    f.write_text(xml, encoding="utf-8")
    x, y = ms.read_spectrum(f)
    assert len(x) == 2  # 271.1437 und 271.1440 liegen 1,1 ppm auseinander: ein Peak
    assert x[0] == pytest.approx((271.1437 * 100 + 271.1440 * 300) / 400, abs=1e-4)
    assert y.tolist() == pytest.approx([200, 25])  # Summe / 2 Scans


def test_isotopenmuster_mehrfach_geladen_und_schwerstes_isotop_nicht_leichtestes():
    f = ms.parse_formula("C60H80N10O12")
    single = ms._nominal(ms.isotope_pattern(f, "[M+H]+"))
    double = ms._nominal(ms.isotope_pattern(f, "[M+2H]2+"), z=2, m0=ms.mz(f, "[M+2H]2+"))
    assert double == pytest.approx(single, abs=0.01)  # früher M+1 (Abstand 0,5) in M gezählt
    fe = ms.parse_formula("C10H10Fe")
    assert ms._nominal(ms.isotope_pattern(fe), m0=ms.mass(fe))[1] < 0.2  # bezogen auf 56Fe, nicht 54Fe
    b = ms.parse_formula("C6H7BO2")  # Phenylboronsäure
    assert ms.mass(b) == pytest.approx(122.0539, abs=1e-3) and ms.isotope_pattern(b)[0][1] == pytest.approx(0.248, abs=0.01)


def test_wahl_ei_stellt_molekuelion():
    from PySide6 import QtWidgets

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk.ms.view import MsView

    v = MsView()
    v.method.setCurrentText("EI")  # Laden einer Sitzung lässt das gespeicherte Ion stehen
    assert v.adduct.currentText() == "[M+Na]+"
    v.method.activated.emit(v.method.currentIndex())
    assert v.adduct.currentText() == "[M]+"
