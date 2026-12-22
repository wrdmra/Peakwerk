"""Probenübersicht (Roadmap X3): Werte wie im Einzelreiter, Zustände, Zuordnung, Filter, Auftragung, Rückgängig."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pathlib import Path

import numpy as np
import pytest
from PySide6 import QtCore, QtWidgets

from peakwerk import ordner, series, uebersicht
from test_geraeteformate import _zetasizer

DATA = Path(__file__).parent / "data"


@pytest.fixture
def window():
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk.app import MainWindow

    w = MainWindow()
    w._ask_temp = lambda: "keep"
    return w


def _uv(path, peak=420.0, height=0.8):
    x = np.linspace(200, 800, 601)
    y = height * np.exp(-0.5 * ((x - peak) / 25) ** 2) + 0.01
    path.write_text("Wavelength (nm);Abs\n" + "".join(f"{a:.1f};{b:.6f}\n" for a, b in zip(x, y)), encoding="utf-8")
    return path


def _projekt(root: Path) -> Path:
    for i, name in enumerate(("P1", "P2", "P3")):
        d = root / name
        d.mkdir(parents=True)
        _uv(d / f"{name}_uv.csv", 420 + 10 * i)
    (root / "DLS").mkdir()
    _zetasizer(root / "DLS" / "P1.txt")
    _zetasizer(root / "DLS" / "P2.txt", blocks=((5.0, 0.0), (6.0, 60.0)))
    return root


def _cells(ser, key):
    return {name: cells[0] for name, cells in uebersicht.table(ser, [key])}


def test_zuordnung_vorschlag_und_wiederholungen(tmp_path):
    root = _projekt(tmp_path / "p")
    found = ordner.scan(root)
    proposals, _ = uebersicht.propose(root, found.funde)
    assert {(p.probe, p.method) for p in proposals} == {("P1", "uv"), ("P2", "uv"), ("P3", "uv"), ("P1", "dls"),
                                                        ("P2", "dls")}
    assert uebersicht.probe_name(root, root / "daten" / "DLS" / "x_frisch.txt") == "x_frisch"
    ser = series.new()
    assert uebersicht.assign(ser, proposals) == 5 and len(ser["samples"]) == 3
    assert uebersicht.assign(ser, proposals) == 0  # nichts doppelt
    second = uebersicht.Proposal(_uv(root / "P1" / "zweite_uv.csv", 424), "uv", "P1")
    ohne = series.new()
    uebersicht.assign(ohne, [*proposals, second])
    assert [n for n, _ in uebersicht.probes(ohne)] == ["P1", "P2", "P3", "P1 (2)"]  # nicht bestätigt: nicht gemittelt
    uebersicht.assign(ser, [second], repeat=True)
    assert [n for n, _ in uebersicht.probes(ser)] == ["P1", "P2", "P3"]
    series.run(ser)
    cell = _cells(ser, "uv:lmax_main")["P1"]
    assert cell.n == 2 and cell.value == pytest.approx(422, abs=0.6) and "± " in cell.text and "n = 2" in cell.text


def test_zustaende_filter_auftragung(tmp_path):
    root = _projekt(tmp_path / "p")
    ser = series.new()
    uebersicht.assign(ser, uebersicht.propose(root, ordner.scan(root).funde)[0])
    ser["samples"].append({"name": "P4", "files": {"uv": str(_uv(tmp_path / "sat.csv", height=9.0))}})
    series.run(ser)
    cells = _cells(ser, "uv:lmax_main")
    assert cells["P4"].state == uebersicht.FAILED and "gesättigt" in cells["P4"].note  # nicht auswertbar, mit Grund
    dls = _cells(ser, "dls:mean_num")
    assert dls["P3"].state == uebersicht.MISSING and dls["P3"].text == "nicht gemessen"
    assert uebersicht.matches(cells["P2"], "P2", ">425") and not uebersicht.matches(cells["P1"], "P1", ">425")
    assert uebersicht.matches(cells["P1"], "P1", "419..421") and uebersicht.matches(None, "P1", "p1")
    assert uebersicht.matches(dls["P3"], "P3", "nicht gemessen")
    points, missing = uebersicht.pairs(ser, "uv:lmax_main", "dls:mean_num")
    assert [p[0] for p in points] == ["P1", "P2"] and [m[0] for m in missing] == ["P3", "P4"]
    assert "nicht gemessen" in missing[0][1]
    # veraltet: Datei geändert, Wert bleibt sichtbar und wird gekennzeichnet; der Lauf liest nur diese neu
    _uv(root / "P1" / "P1_uv.csv", 500, 0.7)
    cell = _cells(ser, "uv:lmax_main")["P1"]
    assert cell.old and cell.value == pytest.approx(420, abs=0.6) and "Datei geändert" in cell.note
    assert series.run(ser) == 1 and not _cells(ser, "uv:lmax_main")["P1"].old
    ser["template"]["uv"]["lo"] = 210.0
    assert "Einstellung geändert" in _cells(ser, "uv:lmax_main")["P2"].note
    # alte Sitzung: Werte bleiben, der Stand ist nicht prüfbar
    for s in ser["samples"]:
        s.pop("sig")
    cell = _cells(ser, "uv:lmax_main")["P2"]
    assert cell.value is not None and cell.old


def test_werte_wie_im_einzelreiter(window, tmp_path):
    """Jeder Wert gleich dem im Reiter, nachdem er aus der Übersicht geöffnet wurde."""
    from peakwerk import uebersicht_view

    ser = window.series
    uv = _uv(tmp_path / "a.csv", 437)
    ser["samples"] = [{"name": "A", "files": {"uv": str(uv), "dls": str(_zetasizer(tmp_path / "a.txt")),
                                              "ir": str(DATA / "ir/aceton.jdx"),
                                              "nmr": str(DATA / "ibuprofen_1h")}}]
    series.fill(ser)
    ser["template"]["uv"]["lo"] = 250.0
    ser["template"]["ir"]["prom"] = 0.1
    series.run(ser)
    s = ser["samples"][0]
    open_ = lambda m, what="": uebersicht_view.open_measurement(window, ser, s, m, what)  # noqa: E731
    assert open_("uv", "lmax_main")
    view = window.views[3]
    assert view.lo.value() == 250 and [round(b.nm, 1) for b in view.bands] == [nm for nm, _ in s["results"]["uv"]["bands"]]
    assert open_("uv", "tauc_i") and view.gap_mode.currentIndex() == 2
    assert view.tauc_res.eg == pytest.approx(s["results"]["uv"]["tauc_i"], abs=5e-4)
    assert open_("dls", "mean_num")
    assert window.views[14].st.mean == s["results"]["dls"]["values"]["mean_num"]
    assert open_("ir")
    ir = window.views[1]
    assert ir.prom.value() == 0.1
    assert [p["cm-1"] for p in sorted(ir.res["peaks"], key=lambda q: -q["rel_int"])[:8]] == s["results"]["ir"]["bands"]
    assert open_("nmr")
    mults = window.views[0].ds.mults
    assert [[round(m.center, 3), m.kind, m.nh] for m in mults] == s["results"]["nmr"]["signals"]


def test_kurvenmethoden_wie_im_reiter(window, tmp_path):
    from peakwerk import uebersicht_view
    from test_vergleich_methoden import make

    ser = window.series
    files = {m: str(make(m, tmp_path, n=2000)) for m in ("xrd", "raman", "cd", "cv", "chrom")}
    files["thermal"] = str(make("tga", tmp_path, n=2000))
    ser["samples"] = [{"name": "A", "files": files}]
    series.run(ser)
    s = ser["samples"][0]
    assert all(s["status"][m] == "ok" for m in files), s["status"]
    for m in files:
        assert uebersicht_view.open_measurement(window, ser, s, m)
    r = s["results"]
    raman = window.views[11]
    assert max(raman.bs, key=lambda b: b.rel).nu == r["raman"]["values"]["band"]
    xrd = window.views[6]
    reflexes = [[round(q.two_theta, 3), round(q.d, 4)] for q in xrd.refl]
    assert reflexes == [q[:2] for q in r["xrd"]["reflexes"]]
    cd_values = [b.nm for b in window.views[12].bs]
    assert r["cd"]["values"]["lp"] in cd_values
    from peakwerk.chrom import core as chrom
    from peakwerk.thermal import core as thermal

    c = window.views[4]
    main = chrom.main_peak(c.peaks)
    assert [round(main.rt, 3), round(main.pct, 2)] == r["chrom"]["main"]
    t = window.views[5]
    assert round(thermal.tga(t.t, t.y, t.min_loss.value()).residue, 2) == r["thermal"]["residue"]
    assert any(c.e_half is not None and round(c.e_half, 3) == r["cv"]["values"]["ehalf"] for c in window.views[8].cs)


def test_dialog_spalten_rueckgaengig_und_ungespeichert(window, tmp_path):
    from peakwerk import uebersicht_view

    root = _projekt(tmp_path / "p")
    d = window.series_dialog()
    assert d.scan(root, lambda folder, proposals, skipped: None) == 0 and not window.series["samples"]  # abgelehnt
    window.history.commit()
    assert d.scan(root) == 5
    window.history.commit()
    d.run()
    window.history.commit()
    page = d.overview
    assert page.table.rowCount() == 3 and "uv:lmax_main" in page.keys
    page.choose_columns(keys=["uv:lmax_main"])
    window.history.commit()
    assert page.table.columnCount() == 2
    window.history.step(False, "series")
    assert page.table.columnCount() > 2
    window.history.step(False, "series")
    assert _cells(window.series, "uv:lmax_main")["P1"].state == uebersicht.PENDING  # Auswertung zurück
    window.history.step(False, "series")
    assert page.table.rowCount() == 0
    for _ in range(3):
        window.history.step(True, "series")
    assert page.table.rowCount() == 3 and page.table.columnCount() == 2
    page.table.sortItems(1, QtCore.Qt.SortOrder.DescendingOrder)
    assert page.table.item(0, 0).text() == "P3"
    page.filter_column.setCurrentIndex(page.filter_column.findData("uv:lmax_main"))
    page.filter_text.setText(">435")
    assert [page.table.isRowHidden(r) for r in range(3)] == [False, True, True]
    page.export(path=str(tmp_path / "u.xlsx"))
    assert (tmp_path / "u.xlsx").stat().st_size
    d.plot_page.refresh()
    assert "keinen ursächlichen" in d.plot_page.info.toPlainText()
    page.open_cell(0, 1)
    assert window.views[3].path == root / "P3" / "P3_uv.csv"
    # Änderungen im Reiter: erst fragen
    window.views[3].lo.setValue(260)
    window.history.poke(window.views[3].lo)
    window.history.commit()
    asked = []
    s = window.series["samples"][0]
    assert not uebersicht_view.open_measurement(window, window.series, s, "uv", ask=lambda t: asked.append(t))
    assert asked and window.views[3].path.name == "P3_uv.csv" and window.views[3].lo.value() == 260


def test_wahl_je_probe_aus_dem_vergleich(window, tmp_path):
    """Segment, Übergang und Redoxpaar aus „Proben vergleichen“: Übersicht, Vergleich und Reiter zeigen dasselbe."""
    from peakwerk import uebersicht_view, vergleich
    from test_vergleich_methoden import _dsc_zwei_segmente

    dsc = _dsc_zwei_segmente(tmp_path / "a.csv")
    e = np.concatenate([np.linspace(-0.2, 1.2, 1000), np.linspace(1.2, -0.2, 1000)])
    g = lambda x, mu: np.exp(-0.5 * ((x - mu) / 0.04) ** 2)  # noqa: E731
    i = 1e-6 * 20 * e
    i[:1000] += 1e-6 * (10 * g(e[:1000], 0.33) + 6 * g(e[:1000], 0.83))
    i[1000:] -= 1e-6 * (9 * g(e[1000:], 0.27) + 5 * g(e[1000:], 0.77))
    cv = tmp_path / "cv.csv"
    cv.write_text("Potential (V),Current (A)\n" + "".join(f"{a:.6g},{b:.8g}\n" for a, b in zip(e, i)), encoding="utf-8")
    ser = window.series
    ser["samples"] = [{"name": "A", "files": {"thermal": str(dsc), "cv": str(cv)}}]
    series.run(ser)
    assert _cells(ser, "thermal:main_peak")["A"].value == pytest.approx(100, abs=1)
    assert _cells(ser, "cv:ehalf")["A"].value == pytest.approx(0.80, abs=0.02)

    window.compare("dsc", [dsc])
    window.compare("cv", [cv])
    window.vergleich["dsc"]["samples"][0].update(segment=1, pick=230.0)
    window.vergleich["cv"]["samples"][0]["pick"] = 0.30
    uebersicht.take_choices(ser, window.vergleich)
    old = _cells(ser, "cv:ehalf")["A"]
    assert old.old and "Einstellung geändert" in old.note
    series.run(ser)
    s = ser["samples"][0]
    x, y, meta = vergleich.read("dsc", dsc, segment=1)
    want = vergleich.values("dsc", x, y, cfg=vergleich.config("dsc", {"pick": 230.0}, meta))
    assert [_cells(ser, f"thermal:main_{k}")["A"].value for k in ("onset", "peak")] == pytest.approx(want[:2])
    assert want[1] == pytest.approx(230, abs=1) and _cells(ser, "cv:ehalf")["A"].value == pytest.approx(0.30, abs=0.02)
    assert uebersicht_view.open_measurement(window, ser, s, "thermal", "main_peak")
    tab = window.views[5]
    assert tab.segment.currentIndex() == 1 and tab.result[tab.table.currentRow()].peak == pytest.approx(want[1])
    assert uebersicht_view.open_measurement(window, ser, s, "cv", "ehalf")
    assert window.views[8].cs[window.views[8].table.currentRow()].e_half == pytest.approx(0.30, abs=0.02)

    # Wiederholungen mit verschiedener Wahl werden wie im Vergleich nicht gemittelt
    ser["samples"].append({"name": "B", "group": "G", "files": {"thermal": str(dsc)}})
    ser["samples"][0]["group"] = "G"
    series.run(ser)
    cell = _cells(ser, "thermal:main_peak")["G"]
    assert cell.value is None and "keine Mittelwerte" in cell.note
    # Wahl im Vergleich zurückgenommen: die Übersicht folgt
    window.vergleich["cv"]["samples"][0].pop("pick")
    uebersicht.take_choices(ser, window.vergleich)
    assert "pick" not in (s.get("template") or {}).get("cv", {})


def test_fluoreszenz_wie_im_reiter(window, tmp_path):
    import numpy as np

    from peakwerk import uebersicht_view

    x = np.linspace(350, 800, 901)
    y = 40 * np.exp(-((x - 450) / 15) ** 2) + 100 * np.exp(-((x - 600) / 25) ** 2) + 1
    path = tmp_path / "pl.csv"
    path.write_text("Wavelength (nm),Emission\n" + "\n".join(f"{a:.2f},{b:.5f}" for a, b in zip(x, y)), "utf-8")
    ser = window.series
    ser["samples"] = [{"name": "A", "files": {"pl": str(path)}}]
    series.run(ser)
    s = ser["samples"][0]
    view = window.views[7]
    view.set_correction({"x": [300.0, 800.0], "y": [1.0, 3.0], "divide": True, "name": "test"})
    assert uebersicht_view.open_measurement(window, ser, s, "pl", ask=lambda _: True)
    assert view.correction is None and len(view.em) == 2
    top = max(view.em, key=lambda b: b.a)
    assert s["results"]["pl"]["values"] == {"max": top.nm, "fwhm": core_fwhm(view, top)}
    assert abs(top.nm - 600) < 1


def core_fwhm(view, band):
    from peakwerk.pl import core

    return core.fwhm(view.x, view.y, band.nm)
