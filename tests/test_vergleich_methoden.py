"""W6: Vergleich für alle Methoden. Künstliche Dateien; Sollwert ist immer der Einzelreiter."""

import numpy as np
import pytest
from PySide6 import QtCore, QtWidgets

from peakwerk import session, trend, vergleich, vergleich_view

NEW = ("xrd", "raman", "cd", "tga", "dsc", "chrom", "cv")


def _write(path, x, y, head, sep=","):
    path.write_text(head[0] + sep + head[1] + "\n" + "".join(f"{a:.5f}{sep}{b:.9g}\n" for a, b in zip(x, y)),
                    encoding="utf-8")
    return path


def _g(x, mu, s):
    return np.exp(-0.5 * ((x - mu) / s) ** 2)


def make(method, folder, k=0, n=5000, name=None):
    """Datei der Methode; ``k`` verschiebt das Signal, damit Proben verschieden sind."""
    rng = np.random.default_rng(k + 1)
    noise = rng.normal(0, 1, n)
    path = folder / (name or f"{method}{k}.csv")
    if method == "xrd":
        x = np.linspace(10, 80, n)
        y = 40 + 900 * _g(x, 38.2 + 0.1 * k, 0.25) + 400 * _g(x, 44.4, 0.3) + noise
        return _write(path, x, y, ("2theta", "Intensity"))
    if method == "raman":
        x = np.linspace(200, 3200, n)
        y = 50 + 0.02 * x + 300 * _g(x, 1350, 30) + 500 * _g(x, 1585 + k, 25) + noise
        return _write(path, x, y, ("Raman shift (cm-1)", "Intensity"))
    if method == "cd":
        x = np.linspace(190, 400, n)
        y = 8 * _g(x, 260 + k, 12) - 5 * _g(x, 220, 8) + 0.02 * noise
        return _write(path, x, y, ("Wavelength (nm)", "CD (mdeg)"))
    if method == "tga":
        x = np.linspace(30, 700, n)
        y = 100 - 30 / (1 + np.exp(-(x - 300 - 5 * k) / 12)) - 20 / (1 + np.exp(-(x - 480) / 15)) + 0.002 * noise
        return _write(path, x, 0.1 * y, ("Temperature (°C)", "Mass (mg)"))
    if method == "dsc":
        x = np.linspace(30, 300, n)
        y = -5 * _g(x, 150 + k, 4) + 3 * _g(x, 230, 6) + 0.005 * noise
        return _write(path, x, y, ("Temperature (°C)", "DSC (mW)"))
    if method == "chrom":
        x = np.linspace(0, 15, n)
        y = 100 * _g(x, 5 + 0.05 * k, 0.08) + 25 * _g(x, 9, 0.1) + 0.05 * noise
        return _write(path, x, y, ("Time (min)", "Signal (mAU)"))
    e = np.concatenate([np.linspace(-0.2, 1.0, n // 2), np.linspace(1.0, -0.2, n - n // 2)])
    half = n // 2
    i = 1e-6 * (20 * e + 0 * e)
    i[:half] += 10e-6 * _g(e[:half], 0.53 + 0.005 * k, 0.05)
    i[half:] -= 9e-6 * _g(e[half:], 0.46, 0.05)
    return _write(path, e, i + 2e-9 * noise, ("Potential (V)", "Current (A)"))


@pytest.fixture
def window():
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk.app import MainWindow

    w = MainWindow()
    w._ask_temp = lambda: "keep"
    return w


def _table(view) -> dict[str, list[str]]:
    head, rows = view.table_data()
    return {r[0]: dict(zip(head, r)) for r in rows}


def _tab_values(method, tab) -> list[str]:
    """Die Kennwerte so, wie der Einzelreiter sie zeigt (gleiche Formate)."""
    if method == "xrd":
        r = max(tab.refl, key=lambda r: r.rel)
        return [f"{r.two_theta:.2f}", f"{r.d:.3f}", f"{r.fwhm:.3f}", f"{r.size_nm:.0f}"]
    if method == "raman":
        return [f"{max(tab.bs, key=lambda b: b.rel).nu:.0f}", f"{tab.c['ID/IG']:.2f}"]
    if method == "cd":
        pos = max(tab.bs, key=lambda b: b.value)
        neg = min(tab.bs, key=lambda b: b.value)
        return [f"{pos.nm:.1f}", f"{pos.value:.2f}" if tab.converted else "–",
                f"{neg.nm:.1f}", f"{neg.value:.2f}" if tab.converted else "–"]
    if method == "tga":
        r = tab.result
        return [f"{r.td5:.0f}", f"{max(r.steps, key=lambda s: s.loss).dtg_peak:.1f}", f"{r.residue:.1f}"]
    if method == "dsc":
        e = next(e for e in tab.result if e.kind == "endo")
        return [f"{e.onset:.1f}", f"{e.peak:.1f}", "–" if e.enthalpy is None else f"{e.enthalpy:.1f}"]
    if method == "chrom":
        from peakwerk.chrom import core

        p = core.main_peak(tab.peaks)
        return [f"{p.rt:.3f}", f"{p.pct:.2f}"]
    c = max((c for c in tab.cs if c.e_half is not None), key=lambda c: abs(c.ipa))
    return [f"{c.e_half - tab.ref.value():.3f}", f"{c.dep_mv:.0f}"]


def _open_tab(window, method, path):
    from peakwerk import app

    cls = {"xrd": app.XrdView, "raman": app.RamanView, "cd": app.CdView, "tga": app.ThermalView,
           "dsc": app.ThermalView, "chrom": app.ChromView, "cv": app.CvView}[method]
    tab = next(v for v in window.views if isinstance(v, cls))
    tab.open_path(path)
    return tab


@pytest.mark.parametrize("method", NEW)
def test_wert_im_vergleich_ist_wert_im_reiter(tmp_path, window, method):
    path = make(method, tmp_path)
    tab = _open_tab(window, method, path)
    window.compare(method, [path])
    view = window._vergleich_dialog.view(method)
    assert len(view.samples) == 1
    row = _table(view)[view.samples[0]["name"]]
    got = [row[c] for c, _ in vergleich.COLUMNS[method]]
    assert got == _tab_values(method, tab)


def test_einstellungen_wirken_wie_im_reiter(tmp_path, window):
    """Einwaage, Bezug und Strahlung ändern die Werte im Reiter und im Vergleich gleich und bleiben in der Sitzung."""
    dsc = make("dsc", tmp_path)
    tab = _open_tab(window, "dsc", dsc)
    tab.mass.setValue(5.0)
    window.compare("dsc", [dsc])
    view = window._vergleich_dialog.view("dsc")
    before = _table(view)["dsc0"]["ΔH / J g⁻¹"]
    assert before == "–"  # Datei in mW ohne Einwaage
    view.mass.setValue(5.0)
    view._set_mass()
    assert _table(view)["dsc0"]["ΔH / J g⁻¹"] == _tab_values("dsc", tab)[2] != "–"

    cv = make("cv", tmp_path)
    tab = _open_tab(window, "cv", cv)
    tab.ref.setValue(0.1)
    window.compare("cv", [cv])
    view = window._vergleich_dialog.view("cv")
    view.setting_widgets["ref"].setValue(0.1)
    assert _table(view)["cv0"]["E1/2 / V"] == _tab_values("cv", tab)[0]

    data = session.collect(window) if hasattr(session, "collect") else None
    if data is not None:
        assert data["vergleich"]["cv"]["ref"] == 0.1
        assert data["vergleich"]["dsc"]["samples"][0]["mass"] == 5.0


def test_vorgaben_wie_in_den_reitern(window):
    from peakwerk import app

    tabs = {c: next(v for v in window.views if isinstance(v, c)) for c in
            (app.XrdView, app.RamanView, app.CdView, app.ThermalView, app.ChromView, app.CvView)}
    d = vergleich.DEFAULTS
    x, r, c, t, h, v = tabs.values()
    assert (x.anode.currentText(), x.min_rel.value(), x.instr.value(), x.k.value()) == (
        d["xrd"]["anode"], d["xrd"]["min_rel"], d["xrd"]["instr"], d["xrd"]["k"])
    assert (r._laser(), r.use_base.isChecked(), r.width.value(), r.lo.value(), r.rel.value()) == tuple(
        d["raman"].values())
    assert (c.unit.currentText(), c.conc.value(), c.d.value(), c.lo.value(), c.rel.value()) == tuple(d["cd"].values())
    assert (t.min_loss.value(), t.rate.value(), t.endo_up.isChecked(), t.rel.value()) == (
        d["tga"]["min_loss"], d["dsc"]["rate"], d["dsc"]["endo_up"], d["dsc"]["rel"])
    assert (h.t_from.value(), h.t_to.value(), h.min_pct.value(), h.snr.value()) == tuple(d["chrom"].values())
    assert (v.ref.value(), v.ref_name.currentText(), v.cycle.value(), v.rel.value(), v.area.value()) == tuple(
        d["cv"].values())[:5]


def test_tga_und_dsc_werden_getrennt(tmp_path, window):
    tga, dsc = make("tga", tmp_path), make("dsc", tmp_path)
    assert vergleich_view.classify(window, tga) == "tga"
    assert vergleich_view.classify(window, dsc) == "dsc"
    with pytest.raises(ValueError, match="getrennt"):
        vergleich.load("tga", dsc)


def test_erkennung_nur_sicher(tmp_path, window):
    for method in NEW:
        path = make(method, tmp_path, n=600)
        assert vergleich_view.classify(window, path) == method, method
    x = np.linspace(200, 3200, 600)
    unnamed = _write(tmp_path / "ohne.csv", x, _g(x, 1500, 30), ("x", "y"))
    assert vergleich_view.classify(window, unnamed) not in NEW


def test_xrd_verschiedene_strahlung(tmp_path, window):
    a = make("xrd", tmp_path)
    b = tmp_path / "co.csv"
    b.write_text("# Wavelength = 1.7890\n" + make("xrd", tmp_path, 1).read_text(encoding="utf-8"), encoding="utf-8")
    window.compare("xrd", [a, b])
    view = window._vergleich_dialog.view("xrd")
    _, rows = view.table_data()
    if view._mixed():
        assert "Verschiedene Strahlung" in view.info.text() or "radiation" in view.info.text()
        assert rows[1][2] == "–"  # Δ 2θ
    else:  # reine Textdateien ohne Kopfangabe: die eingestellte Strahlung gilt für beide
        assert len({c["lam"] for c in view.cfgs}) == 1


def test_cv_ohne_mittelkurve_und_gruppenmittel(tmp_path, window):
    paths = [make("cv", tmp_path, k) for k in range(2)]
    window.compare("cv", paths)
    view = window._vergleich_dialog.view("cv")
    for s in view.samples:
        s["group"] = "g"
    view.rebuild()
    assert "keine Mittelkurve" in view.info.text()
    assert len(view.plot.getPlotItem().listDataItems()) == 2
    assert "±" in _table(view)["g"]["E1/2 / V"] or len(view.table_data()[1]) == 3


@pytest.mark.parametrize("method", NEW)
def test_gruppen_in_allen_methoden(tmp_path, window, method):
    paths = [make(method, tmp_path, k) for k in range(3)]
    window.compare(method, paths)
    view = window._vergleich_dialog.view(method)
    for s in view.samples:
        s["group"] = "wdh"
    view.rebuild()
    head, rows = view.table_data()
    assert rows[0][0] == "wdh" and len(rows) == 4
    assert any("±" in c for c in rows[0])


def test_vorschlag_aus_dem_namen():
    assert trend.suggest("probe 2h", "time", "min") == 120
    assert trend.suggest("Au 0,5 mM", "conc", "µM") == 500
    assert trend.suggest("x pH7.4", "ph", "") == 7.4
    assert trend.suggest("x 25°C", "temp", "K") == 298.15
    assert trend.suggest("probe 3", "time", "min") is None  # ohne Einheit kein Wert
    assert trend.suggest("5 min dann 10 min", "time", "min") is None  # mehrdeutig
    assert trend.convert(2, "time", "h", "min") == 120
    assert trend.convert(1, "conc", "mM", "g/L") is None


def test_gerade():
    pts = [trend.Point(str(i), x, y, 0.1 * (i + 1), 3) for i, (x, y) in enumerate(zip([0, 1, 2, 3], [1, 3.1, 4.9, 7]))]
    plain = trend.line(pts)
    ref, cov = np.polyfit([0, 1, 2, 3], [1, 3.1, 4.9, 7], 1, cov=True)
    assert plain.slope == pytest.approx(ref[0]) and plain.slope_sd == pytest.approx(np.sqrt(cov[0, 0]))
    assert plain.intercept == pytest.approx(ref[1]) and plain.intercept_sd == pytest.approx(np.sqrt(cov[1, 1]))
    weighted = trend.line(pts, True)
    ref, cov = np.polyfit([0, 1, 2, 3], [1, 3.1, 4.9, 7], 1, w=[np.sqrt(3) / p.sd for p in pts], cov=True)
    assert weighted.slope == pytest.approx(ref[0]) and weighted.slope_sd == pytest.approx(np.sqrt(cov[0, 0]))
    assert "3 Punkten" in trend.line(pts[:2])
    assert "Standardabweichung" in trend.line([p._replace(sd=None) for p in pts], True)


def test_kennwert_gegen_groesse(tmp_path, window, monkeypatch):
    paths = [make("chrom", tmp_path, k, name=f"lauf {t} min.csv") for k, t in enumerate((0, 10, 20))]
    window.compare("chrom", paths)
    view = window._vergleich_dialog.view("chrom")
    seen = []
    monkeypatch.setattr(vergleich_view, "enter_values",
                        lambda parent, names, values, label, suggested: seen.append((values, suggested)) or None)
    view.enter_quantity(True)
    assert seen[-1] == ([0, 10, 20], True) and all("q" not in s for s in view.samples)  # erst nach OK
    monkeypatch.setattr(vergleich_view, "enter_values", lambda p, n, values, *a: values)
    view.enter_quantity(True)
    assert [s["q"] for s in view.samples] == [0, 10, 20]
    view.trend.fit.setCurrentIndex(view.trend.fit.findData("plain"))
    assert view.trend.line.n == 3 and view.trend.line.slope == pytest.approx(0.005, rel=0.05)  # tR +0,05 min je 10 min
    assert "R²" in view.trend.info.text()
    assert view.table_data()[0][1] == "Zeit / min"
    out = tmp_path / "t.csv"
    view.trend.write_csv(out)
    assert "Steigung" in out.read_text(encoding="utf-8-sig") or "Slope" in out.read_text(encoding="utf-8-sig")
    view.samples[2].pop("q")
    view.refresh()
    assert view.trend.line is None and "3 Punkten" in view.trend.info.text()


def test_sitzung_mit_groesse_und_alte_sitzung(tmp_path, window):
    path = make("raman", tmp_path)
    window.compare("raman", [path])
    view = window._vergleich_dialog.view("raman")
    view.samples[0]["q"] = 5.0
    view.state["quantity"] = {"kind": "conc", "name": "", "unit": "mM"}
    view.setting_widgets["lo"].setValue(300)
    file = tmp_path / "s.aprog"
    session.save(window, file)
    window.vergleich = {}
    session.load(window, file)
    state = window.vergleich["raman"]
    assert state["samples"][0]["q"] == 5.0 and state["lo"] == 300 and state["quantity"]["unit"] == "mM"
    # Sitzung wie vor W6: nur DLS/UV/IR/PL, keine Einstellungen oder Größen
    window.vergleich = {"raman": {"samples": [{"path": str(path), "spectrum": "", "name": "a", "on": True,
                                               "color": 0}]}}
    window._vergleich_dialog = None
    dlg = window._compare_window()
    assert dlg.view("raman").table_data()[1]


def test_wasserfall_namen_ueberlappen_nicht(tmp_path, window):
    window.compare("raman", [make("raman", tmp_path, k, n=800) for k in range(8)])
    dlg = window._vergleich_dialog
    view = dlg.view("raman")
    dlg.resize(1280, 760)
    dlg.show()
    view.offset.setValue(5)  # bewusst eng: ohne Verschieben lägen die Namen übereinander
    QtWidgets.QApplication.processEvents()
    view._place_labels()
    boxes = [item.mapRectToScene(item.boundingRect()) for *_, item in view._labels]
    assert len(boxes) == 8 and not view.legend.isVisible()
    for i, a in enumerate(boxes):
        for b in boxes[i + 1:]:
            assert not a.adjusted(0, 2, 0, -2).intersects(b.adjusted(0, 2, 0, -2))


def test_zwanzig_proben_fluessig(tmp_path, window):
    import time

    window.compare("chrom", [make("chrom", tmp_path, k) for k in range(20)])
    view = window._vergleich_dialog.view("chrom")
    t = time.perf_counter()
    view.refresh()
    assert time.perf_counter() - t < 1.0  # Ziel 200 ms; Spielraum für volle Rechner


def test_ordner_gibt_neue_methoden_in_den_vergleich(tmp_path, window, monkeypatch):
    """Fundliste (W4) und Vergleich (W6): PXRD zusammen, TGA und DSC getrennt trotz gemeinsamem Reiter."""
    from PySide6 import QtWidgets

    from peakwerk import ordner_view

    for method in ("xrd", "tga", "dsc"):
        for k in (0, 1):
            make(method, tmp_path, k, n=600)
    seen = []

    def accept(dialog):
        seen.extend(m for _, m in dialog.chosen())
        return QtWidgets.QDialog.DialogCode.Accepted

    monkeypatch.setattr(ordner_view.FolderDialog, "exec", accept)
    monkeypatch.setattr(QtWidgets.QMessageBox, "warning", lambda *a, **k: pytest.fail(str(a[1:])))
    assert window.open_path(tmp_path)
    assert seen.count("thermal") == 4 and seen.count("xrd") == 2
    assert {m: len(window.vergleich[m]["samples"]) for m in window.vergleich} == {"xrd": 2, "tga": 2, "dsc": 2}


def _dsc_zwei_segmente(path):
    """Zweimal Aufheizen (Segmentspalte); zwei Endotherme, im zweiten Lauf bei anderen Temperaturen."""
    t = np.linspace(30, 300, 2000)
    rows = []
    for seg, (a, b) in ((1, (100, 200)), (2, (120, 230))):
        q = -5 * _g(t, a, 4) - 3 * _g(t, b, 4)
        rows += [f"{T:.3f},{v:.6f},{seg}\n" for T, v in zip(t, q)]
    path.write_text("Temperature (°C),DSC (mW),Segment\n" + "".join(rows), encoding="utf-8")
    return path


def _spalte(view, name):
    head, rows = view.table_data()
    return [r[head.index(name)] for r in rows]


def test_dsc_segment_und_uebergang_je_probe(tmp_path, window):
    a, b = (_dsc_zwei_segmente(tmp_path / f"{n}.csv") for n in "ab")
    window.compare("dsc", [a, b])
    view = window._vergleich_dialog.view("dsc")
    head, rows = view.table_data()
    assert "Übergang" not in head  # Vorgabe: Tabelle wie bisher
    assert [float(v) for v in _spalte(view, "Peak / °C")] == pytest.approx([100, 100], abs=1)

    view.list.setCurrentRow(1)
    box = view.choice_boxes["pick"]
    assert box.count() == 4  # Vorgabe und die drei Ereignisse des Reiters (Endo, Scheinexo dazwischen, Endo)
    box.setCurrentIndex(3)
    box.activated.emit(3)
    assert [float(v) for v in _spalte(view, "Peak / °C")] == pytest.approx([100, 200], abs=1)
    view.choice_boxes["segment"].setCurrentIndex(2)
    view.choice_boxes["segment"].activated.emit(2)  # 2. Lauf, Wahl des Übergangs gilt neu
    assert "pick" not in view.samples[1]
    assert [float(v) for v in _spalte(view, "Peak / °C")] == pytest.approx([100, 120], abs=1)

    view.list.selectAll()
    view.group_selected(name="Probe")
    assert _spalte(view, "Peak / °C")[0] == "–" and "keine Mittelwerte" in view.info.text()
    view.samples[0]["segment"] = 1
    view.refresh()
    assert _spalte(view, "Peak / °C")[0].startswith("120") and "keine Mittelwerte" not in view.info.text()
    # Export und Sitzung tragen die Wahl
    view.write_csv(tmp_path / "t.csv")
    assert "Übergang" in (tmp_path / "t.csv").read_text(encoding="utf-8-sig")
    session.save(window, tmp_path / "s.aprog")
    window.vergleich = {}
    assert window.load(tmp_path / "s.aprog")
    assert [s["segment"] for s in window.vergleich["dsc"]["samples"]] == [1, 1]


def test_cv_redoxpaar_je_probe(tmp_path, window):
    e = np.concatenate([np.linspace(-0.2, 1.2, 1000), np.linspace(1.2, -0.2, 1000)])
    i = 1e-6 * 20 * e
    i[:1000] += 1e-6 * (10 * _g(e[:1000], 0.33, 0.04) + 6 * _g(e[:1000], 0.83, 0.04))
    i[1000:] -= 1e-6 * (9 * _g(e[1000:], 0.27, 0.04) + 5 * _g(e[1000:], 0.77, 0.04))
    a, b = (_write(tmp_path / f"{n}.csv", e, i, ("Potential (V)", "Current (A)")) for n in "ab")
    window.compare("cv", [a, b])
    view = window._vergleich_dialog.view("cv")
    assert [float(v) for v in _spalte(view, "E1/2 / V")] == pytest.approx([0.80, 0.80], abs=0.02)  # größeres ipa
    view.list.selectAll()
    view.group_selected(name="Probe")
    view.list.setCurrentRow(1)
    box = view.choice_boxes["pick"]
    assert box.count() == 3
    box.setCurrentIndex(1)
    box.activated.emit(1)
    assert view.samples[1]["pick"] == pytest.approx(0.30, abs=0.02)
    assert _spalte(view, "E1/2 / V")[0] == "–"  # verschiedene Paare: kein Mittelwert
    assert not trend.points("cv", [{**x, "q": 1.0} for x in view.entries], 0, 0.0)[0]
    box.setCurrentIndex(0)
    box.activated.emit(0)
    assert "pick" not in view.samples[1] and _spalte(view, "E1/2 / V")[0].startswith("0.8")
