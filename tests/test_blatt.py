"""Nanopartikel-Blatt: Werte wie in den Einzelreitern, Eichkurven gegen publizierte Zahlenpaare, Sitzung, PDF."""

import csv

import numpy as np
import pytest
from PySide6 import QtWidgets

from peakwerk import blatt, session
from peakwerk.app import DlsView, IrView, MainWindow, PlView, UvView

app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


@pytest.mark.parametrize("material, nm, d", [
    ("CdSe", 526.0, 2.64),  # Edinburgh Instruments, Application Note (CdSe/ZnS)
    ("CdSe", 579.0, 3.8),  # arXiv:1610.03026 („579 nm, size approximately 3.8 nm“)
    ("CdS", 410.0, 3.73),  # PMC10631473
    ("PbS", 1239.84 / 1.07, 3.96),  # PMC6641286 (Eg = 1,07 eV)
])
def test_eichkurve_gegen_publizierte_paare(material, nm, d):
    assert blatt.diameter(material, nm)[0] == pytest.approx(d, abs=0.05)


def test_cdte_polynom():
    # CdTe: kein exaktes publiziertes Paar im Gültigkeitsbereich gefunden; 540 nm → 3,2 nm (gerundet, SCIRP) prüft nur
    # das Polynom, die unabhängig angepasste Kurve der Übersichtsarbeit (Eg(5,18 nm) = 1,825 eV) den Bereich
    assert blatt.CURVES["CdTe"].d(540.0) == pytest.approx(3.2, abs=0.1)
    d, note = blatt.diameter("CdTe", 680.0)
    assert d == pytest.approx(5.18, abs=0.02) and "Yu" in note
    assert 1.581 + 1 / (-1.846 + 0.758 * d + 0.0751 * d**2) == pytest.approx(1239.84 / 680, abs=0.01)


@pytest.mark.parametrize("material", list(blatt.CURVES))
def test_gueltigkeitsbereich(material):
    c = blatt.CURVES[material]
    found = [d for nm in np.arange(200.0, 2500.0, 1.0) if (d := blatt.diameter(material, nm)[0]) is not None]
    assert found and min(found) >= c.lo and max(found) <= c.hi
    assert found == sorted(found)  # außerhalb des monotonen Teils taucht kein Wert auf
    for nm in (200.0, 2400.0):
        d, note = blatt.diameter(material, nm)
        assert d is None and "außerhalb" in note and c.source in note


def test_ohne_material_und_ag2s():
    assert blatt.diameter("", 500.0)[0] is None
    d, note = blatt.diameter("Ag2S", 800.0)
    assert d is None and "keine belegte Eichkurve" in note


def _write(path, x, y, head):
    path.write_text(head + "\n" + "\n".join(f"{a:.3f};{b:.5f}" for a, b in zip(x, y)) + "\n", encoding="utf-8")
    return path


def _gauss(x, mu, s):
    return np.exp(-0.5 * ((x - mu) / s) ** 2)


@pytest.fixture
def files(tmp_path):
    d = np.geomspace(1, 1000, 60)
    nm = np.arange(300, 800.5, 1.0)
    wn = np.arange(400, 4000.5, 2.0)
    return {
        "dls": _write(tmp_path / "d.csv", d, 10 * _gauss(np.log(d), np.log(12), 0.3), "Size (d.nm);Intensity (Percent)"),
        "uv": _write(tmp_path / "u.csv", nm, 0.6 * _gauss(nm, 540, 18) + 1.2 / (1 + np.exp((nm - 420) / 25)),
                     "Wavelength (nm);Abs"),
        "pl": _write(tmp_path / "p.csv", nm, 500 * _gauss(nm, 565, 17), "Wavelength (nm);Emission"),
        "ir_vor": _write(tmp_path / "v.csv", wn, 0.8 * _gauss(wn, 1710, 12) + 0.5 * _gauss(wn, 2920, 15),
                         "Wavenumber (cm-1);Absorbance"),
        "ir_nach": _write(tmp_path / "n.csv", wn, 0.6 * _gauss(wn, 2920, 15) + 0.4 * _gauss(wn, 1060, 12),
                          "Wavenumber (cm-1);Absorbance"),
    }


@pytest.fixture
def window():
    w = MainWindow()
    w._ask_temp = lambda: "keep"
    return w


def _values(dlg):
    return {r[0]: r[1] for r in dlg.rows()}


def _fill_tabs(window, files):
    dv, uvv, plv, irv = (window.views[i] for i in (14, 3, 7, 1))
    assert isinstance(dv, DlsView) and isinstance(uvv, UvView) and isinstance(plv, PlView) and isinstance(irv, IrView)
    dv.open_path(files["dls"])
    uvv.gap_mode.setCurrentIndex(2)  # indirekt
    uvv.open_path(files["uv"])
    plv.open_path(files["pl"])
    for w, v in ((plv.a, 0.05), (plv.a_ref, 0.04), (plv.f_ref, 1000.0), (plv.phi_ref, 0.95)):
        w.setValue(v)
    plv.analyse()
    irv.open_path(files["ir_nach"])
    irv.analyse()
    return dv, uvv, plv, irv


def test_werte_wie_in_den_reitern(files, window):
    dv, uvv, plv, irv = _fill_tabs(window, files)
    window.nanoparticle_sheet()
    dlg = window._blatt_dialog
    dlg.take_all()
    assert dlg.take("ir_nach")
    dlg.set_file("ir_vor", files["ir_vor"])
    v = _values(dlg)
    cell = lambda t, r, c: t.item(r, c).text()  # noqa: E731
    # DLS: Spalten der Reitertabelle: Gewichtung, Mittelwert, Modus, D10, D50, D90
    for c, key in enumerate(("DLS-Mittelwert / nm", "DLS-Modus / nm", "DLS D10 / nm", "DLS D50 / nm",
                             "DLS D90 / nm"), start=1):
        assert v[key] == cell(dv.table, 0, c)
    assert dlg.tauc.currentData() == 2  # aus dem Reiter übernommen
    tiles = {t[0]: t[1] for t in uvv.metrics.items}
    assert v["Optische Bandlücke Eg / eV"] + " eV" == tiles["Optische Bandlücke Eg"]
    assert v["Absorptionskante / nm"] + " nm" == tiles["Kante (Tauc)"]
    assert v["1. Exzitonenmaximum / nm"] == cell(uvv.table, uvv.table.rowCount() - 1, 0)
    assert v["Emissionsmaximum / nm"] == cell(plv.table, 0, 0)
    assert v["Halbwertsbreite / nm"] == cell(plv.table, 0, 2)
    assert v["Quantenausbeute ΦF"] == f"{plv.phi:.3f}"
    after = {cell(irv.peaks, r, 0) for r in range(irv.peaks.rowCount())}
    shown = {cell(dlg.ir_table, r, 1) for r in range(dlg.ir_table.rowCount())} - {"fehlt"}
    assert shown and shown <= after
    assert any(cell(dlg.ir_table, r, 1) == "fehlt" for r in range(dlg.ir_table.rowCount()))  # C=O weg
    assert v["Kerndurchmesser aus Eichkurve / nm"] == "–"  # Vorgabe „keins“
    dlg.material.setCurrentIndex(dlg.material.findData("CdSe"))
    peak = float(_values(dlg)["1. Exzitonenmaximum / nm"])
    assert float(_values(dlg)["Kerndurchmesser aus Eichkurve / nm"]) == pytest.approx(blatt.CURVES["CdSe"].d(peak),
                                                                                       abs=0.06)


def test_gesaettigt_und_fehlend(tmp_path, window):
    nm = np.arange(300, 800.5, 1.0)
    sat = _write(tmp_path / "s.csv", nm, 4.5 * _gauss(nm, 540, 25), "Wavelength (nm);Abs")
    window.nanoparticle_sheet()
    dlg = window._blatt_dialog
    dlg.set_file("uv", sat)
    rows = {r[0]: r for r in dlg.rows()}
    for key in ("1. Exzitonenmaximum / nm", "Absorptionskante / nm", "Optische Bandlücke Eg / eV"):
        assert rows[key][1:] == ["–", "Detektor gesättigt"]
    assert rows["Quantenausbeute ΦF"][1:] == ["–", "Keine Datei gewählt"]
    dlg.set_file("pl", tmp_path / "gibt-es-nicht.csv")
    assert {r[0]: r for r in dlg.rows()}["Emissionsmaximum / nm"][2] == "Datei nicht gefunden"


def test_sitzung_pdf_und_csv(tmp_path, files, window):
    _fill_tabs(window, files)
    window.nanoparticle_sheet()
    dlg = window._blatt_dialog
    dlg.take_all()
    dlg.set_file("ir_vor", files["ir_vor"])
    dlg.set_file("ir_nach", files["ir_nach"])
    dlg.material.setCurrentIndex(dlg.material.findData("CdSe"))
    before = dlg.rows()
    out = tmp_path / "s.aprog"
    session.save(window, out)

    dlg.write_pdf(tmp_path / "blatt.pdf")
    assert (tmp_path / "blatt.pdf").read_bytes().startswith(b"%PDF")
    dlg.write_csv(tmp_path / "blatt.csv")
    table = list(csv.reader((tmp_path / "blatt.csv").read_text(encoding="utf-8-sig").splitlines(), delimiter=";"))
    assert table[1:len(before) + 1] == before

    other = MainWindow()
    assert session.load(other, out) == []
    other.nanoparticle_sheet()
    assert other._blatt_dialog.rows() == before
    # alte Sitzung ohne Blatt
    import json

    data = json.loads(out.read_text(encoding="utf-8"))
    del data["blatt"]
    out.write_text(json.dumps(data), encoding="utf-8")
    assert session.load(other, out) == [] and other.blatt == {}
