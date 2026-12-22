"""Nanopartikel-Zusätze: TEM-Liste, Scherrer, Ligandendichte, Yu-Konzentration, NIR-Standards (Zahlen von Hand bzw. aus
den genannten Arbeiten nachgerechnet)."""

import numpy as np
import pytest
from PySide6 import QtWidgets
from PySide6.QtPdf import QPdfDocument

from peakwerk import partikel, session
from peakwerk.app import MainWindow
from peakwerk.pl import core as pl

app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


@pytest.mark.parametrize("text, d, unit, assumed", [
    ("5,1\n5,3\n4,8\n", [5.1, 5.3, 4.8], "nm", True),
    ("5.1, 5.3, 4.8", [5.1, 5.3, 4.8], "nm", True),
    ("d (nm)\n5,1\n5,3", [5.1, 5.3], "nm", False),
    ("Durchmesser [Å];x\n51;1\n53;2", [5.1, 5.3], "Å", False),
    ("Diameter (µm)\n0,005\n0,006", [5.0, 6.0], "µm", False),
    # ImageJ: Fläche → d = 2·√(A/π); die angehängten Zeilen aus „Summarize“ zählen nicht
    (" \tArea\tMean\n1\t19.635\t200\n2\t78.540\t190\nMean\t49\t195\nSD\t4\t1\n", [5.0, 10.0], "nm", True),
    ("Area (µm²),Circ.\n0.0000196350,1", [5.0], "µm", False),
    # Linienmessung: die Fläche gehört zur Linie, der Durchmesser ist die Länge
    (" \tArea\tAngle\tLength\n1\t0.5\t90\t5.2", [5.2], "nm", True),
])
def test_tem_einlesen(text, d, unit, assumed):
    got, info = partikel.parse_tem(text)
    assert got == pytest.approx(d, abs=1e-3)
    assert (info["unit"], info["assumed"]) == (unit, assumed)


@pytest.mark.parametrize("text, reason", [
    ("", "Keine Zahlen"), ("Feret\n5\n6", "Keine Spalte"), ("a;b\n1;2", "Keine Spalte"), ("1,23\n2,25\n3,28", "Mehrdeutig"),
    ("Area (pixel²)\n100", "Pixel"), ("5\n-3", "größer als 0"),
])
def test_tem_ablehnen(text, reason):
    with pytest.raises(ValueError, match=reason):
        partikel.parse_tem(text)


def test_histogramm_freedman_diaconis_und_kurve():
    d = np.arange(1.0, 9.0)  # n = 8, IQR = 3,5 → h = 2·3,5/2 = 3,5
    assert partikel.bin_width(d) == pytest.approx(3.5)
    edges, counts = partikel.histogram(d)
    assert np.diff(edges) == pytest.approx(3.5) and counts.sum() == 8
    edges, counts = partikel.histogram(d, 1.0)
    assert edges[0] == 1.0 and counts.tolist() == [1] * 8
    for kind in ("gauss", "lognormal"):
        x, y = partikel.tem_curve(d, 1.0, kind)
        assert np.sum((y[1:] + y[:-1]) / 2 * np.diff(x)) == pytest.approx(8, rel=0.08)  # Fläche = n·h
    assert partikel.sauter(np.array([1.0, 3.0])) == pytest.approx(28 / 10)


def test_ligandenanteil_trennt_loesungsmittel():
    t = np.array([30.0, 150.0, 600.0])
    m = np.array([100.0, 90.0, 72.0])  # 10 % Lösungsmittel, dann 18 von 90 = 20 %
    w, solvent, rest, lo, hi = partikel.ligand_share(t, m, 150.0)
    assert (w, solvent, rest, lo, hi) == pytest.approx((0.2, 0.1, 0.8, 150.0, 600.0))
    with pytest.raises(ValueError):
        partikel.ligand_share(t, m, 700.0)


def test_belegungsdichte_und_einheiten():
    # CdSe d = 3 nm, ρ = 5,81 g/cm³, 20 % Ölsäure (M = 282,46). Unabhängig über die Teilchenmasse gerechnet:
    d_cm, rho, molar, w = 3e-7, 5.81, 282.46, 0.2
    core = rho * np.pi * d_cm**3 / 6  # g je Teilchen
    expected = w / (1 - w) * core / molar * 6.02214076e23 / (np.pi * 3.0**2)  # Moleküle je nm²
    sigma, u = partikel.density_sigma(w, rho, 3.0, molar)
    assert sigma == pytest.approx(expected) == pytest.approx(1.548, abs=1e-3) and u == 0
    # Fortpflanzung: ∂σ/σ = ∂w/(w(1−w)), ∂ρ/ρ, ∂d/d – gegen numerische Ableitungen
    _, u = partikel.density_sigma(w, rho, 3.0, molar, 0.01, 0.1, 0.2)
    terms = [partikel.density_sigma(*a, molar)[0] - sigma
             for a in ((w + 0.01, rho, 3.0), (w, rho + 0.1, 3.0), (w, rho, 3.2))]
    assert u == pytest.approx(np.hypot(np.hypot(terms[0], terms[1]), terms[2]), rel=0.02)


def test_ligandenmasse_aus_formel_und_smiles():
    for text in ("C18H34O2", "CCCCCCCC/C=C\\CCCCCCCC(=O)O", "CCCCCCCCC=CCCCCCCCC(O)=O"):
        m, formula = partikel.ligand_mass(text)
        assert m == pytest.approx(282.46, abs=0.01) and formula == "C18H34O2"
    assert partikel.ligand_mass("CCCCCCCCCCCCS")[0] == pytest.approx(202.40, abs=0.01)  # Dodecanthiol


@pytest.mark.parametrize("material, eps, k", [("CdSe", 5857 * 3**2.65, 14), ("CdS", 21536 * 3**2.3, 11),
                                             ("CdTe", 10043 * 3**2.12, 18)])
def test_konzentration_yu(material, eps, k):
    # Yu 2003 Gl. 5–8: c = A·(HWHM/K)/(ε·L)
    c, got = partikel.concentration(material, 3.0, 0.5, 2 * k)
    assert got == pytest.approx(eps) and c == pytest.approx(1.0 / eps)
    assert partikel.concentration(material, 3.0, 0.5, None, 2.0)[0] == pytest.approx(0.25 / eps)


def test_langwellige_halbwertsbreite():
    nm = np.arange(400.0, 700.0, 0.5)
    y = np.exp(-4 * np.log(2) * (nm - 500) ** 2 / 40**2)  # FWHM 40 nm
    assert partikel.hwhm_long(nm, y, 500.0) == pytest.approx(20.0, abs=0.01)
    assert partikel.hwhm_long(nm[nm < 510], y[nm < 510], 500.0) is None


def test_nir_standards():
    std = {(s.name, s.solvent): s for s in pl.STANDARDS}
    for key, phi, n in ((("IR-125 (ICG)", "EtOH"), 0.132, 1.361), (("IR-140", "EtOH"), 0.167, 1.361),
                        (("IR-26", "1,2-Dichlorethan"), 0.00048, 1.444)):
        s = std[key]
        assert (s.phi, s.n) == (phi, n) and s.note
        # Probe = Standard, gleiches A und F → Φ des Standards
        assert pl.quantum_yield(10.0, 0.05, n, 10.0, 0.05, n, s.phi) == pytest.approx(phi)
    assert "Umstritten" in std[("IR-26", "1,2-Dichlorethan")].note
    assert pl.STANDARDS[0].name == "quinine sulfate" and pl.STANDARDS[7].name == "cresyl violet"  # Sitzungsindex


# ------------------------------------------------------------ Blatt

def _csv(path, x, y, head):
    path.write_text(head + "\n" + "\n".join(f"{a:.4f};{b:.5f}" for a, b in zip(x, y)) + "\n", encoding="utf-8")
    return path


@pytest.fixture
def files(tmp_path):
    g = lambda x, mu, s: np.exp(-0.5 * ((x - mu) / s) ** 2)  # noqa: E731
    d = np.geomspace(1, 1000, 60)
    nm = np.arange(300, 800.5, 1.0)
    tt = np.arange(20, 60.01, 0.05)
    t = np.arange(30, 800.5, 1.0)
    return {
        "dls": _csv(tmp_path / "d.csv", d, 10 * g(np.log(d), np.log(12), 0.3), "Size (d.nm);Intensity (Percent)"),
        "uv": _csv(tmp_path / "u.csv", nm, 0.6 * g(nm, 540, 18), "Wavelength (nm);Abs"),
        "xrd": _csv(tmp_path / "x.csv", tt, 100 + 1000 * np.exp(-4 * np.log(2) * (tt - 38) ** 2), "2theta;counts"),
        "tga": _csv(tmp_path / "t.csv", t, np.interp(t, [30, 100, 150, 250, 400, 800], [100, 90, 90, 90, 72, 72]),
                    "Temperatur (°C);Masse (%)"),
    }


@pytest.fixture
def window():
    w = MainWindow()
    w._ask_temp = lambda: "keep"
    return w


def _values(dlg):
    return {r[0]: r for r in dlg.rows()}


def test_blatt_zeilen_sitzung_und_eine_seite(tmp_path, files, window):
    window.nanoparticle_sheet()
    dlg = window._blatt_dialog
    assert not any(k.startswith(("TEM", "PXRD", "TGA", "Teilchen")) for k in _values(dlg))  # altes Blatt unverändert
    for kind, path in files.items():
        dlg.set_file(kind, path)
    dlg.material.setCurrentIndex(dlg.material.findData("CdSe"))
    assert dlg.set_tem("d (nm)\n" + "\n".join(["3,0", "3,2", "3,4"] * 4))
    dlg.ligand.setText("C18H34O2")
    dlg.ligand.editingFinished.emit()
    v = _values(dlg)
    assert v["TEM-Durchmesser (Kern) / nm"][1] == "3.20 ± 0.17 (n = 12)" and "< 50" in v["TEM-Durchmesser (Kern) / nm"][2]
    assert v["DLS − TEM (Anzahl) / nm"][1] == "–" and "nicht direkt" in v["DLS − TEM (Anzahl) / nm"][2]
    # FWHM 1° bei 38°, K = 0,9, Cu Kα: 0,9·0,15406/(π/180·cos 19°) = 8,40 nm, ohne Gerätebreite als Untergrenze
    size = v["PXRD Kristallitgröße (Scherrer) / nm"]
    assert size[1] == "≥ 8.4" and "Untergrenze" in size[2] and "volumengewichtet" in size[2]
    assert v["TGA Ligandenanteil / %"][1].startswith("20.0 ± 1.0") and "(Lösungsmittel) 10.0 %" in v["TGA Ligandenanteil / %"][2]
    d32 = partikel.sauter(np.tile([3.0, 3.2, 3.4], 4))
    sigma = partikel.density_sigma(0.2, 5.81, d32, 282.46)[0]
    assert float(v["Belegungsdichte / nm⁻²"][1].split()[0]) == pytest.approx(sigma, abs=0.02)
    assert "Kugel" in v["Belegungsdichte / nm⁻²"][2]
    conc = v["Teilchenkonzentration / µmol/L"]
    assert float(conc[1]) > 0 and "Yu" in conc[2] and "Jasieniak" in conc[2]
    assert dlg.plots["tem"].isVisibleTo(dlg)

    before = dlg.rows()
    session.save(window, tmp_path / "s.aprog")
    other = MainWindow()
    assert session.load(other, tmp_path / "s.aprog") == []
    other.nanoparticle_sheet()
    assert other._blatt_dialog.rows() == before

    dlg.write_pdf(tmp_path / "b.pdf")
    pdf = QPdfDocument()
    pdf.load(str(tmp_path / "b.pdf"))
    assert pdf.pageCount() == 1

    dlg.clear_tem()
    assert "TEM-Durchmesser (Kern) / nm" not in _values(dlg)


def test_dls_anzahl_gegen_tem(tmp_path, window):
    d = np.geomspace(1, 100, 40)
    p = np.exp(-0.5 * ((np.log(d) - np.log(8)) / 0.2) ** 2)
    path = _csv(tmp_path / "n.csv", d, 10 * p, "Size (d.nm);Number (Percent)")
    window.nanoparticle_sheet()
    dlg = window._blatt_dialog
    dlg.set_file("dls", path)
    dlg.set_tem("5\n5\n5")
    row = _values(dlg)["DLS − TEM (Anzahl) / nm"]
    assert float(row[1]) == pytest.approx(8 * np.exp(0.02) - 5, abs=0.3) and "hydrodynamisch" in row[2]


def test_blatt_nennt_umstrittenen_standard(tmp_path, files, window):
    plv = window.views[7]
    plv.open_path(files["uv"])
    plv.standard.setCurrentIndex(1 + [s.name for s in pl.STANDARDS].index("IR-26"))
    assert plv.phi_ref.value() == pytest.approx(0.00048) and plv.n_ref.value() == pytest.approx(1.444)  # nicht auf 0 gerundet
    for w, v in ((plv.a, 0.05), (plv.a_ref, 0.05), (plv.f_ref, 1000.0)):
        w.setValue(v)
    plv.analyse()
    window.nanoparticle_sheet()
    window._blatt_dialog.take("pl")
    row = _values(window._blatt_dialog)["Quantenausbeute ΦF"]
    assert row[1] != "–" and "umstritten" in row[2]
