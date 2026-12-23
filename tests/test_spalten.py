"""Eigene Spalten je Probe (Roadmap Y3): Eingabe, Einfügen aus Excel, Tabelle, Auftragen, Rückgängig, Sitzung,
Export und Namensregel. Alle Daten sind erfunden."""
import json
import time
import zipfile
from pathlib import Path

import numpy as np
import pytest
from PySide6 import QtCore, QtWidgets

from peakwerk import series, spalten, uebersicht

app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
NUM = {"name": "T", "kind": "number", "unit": "°C"}


def made(n=3, **kw):
    ser = series.new()
    ser["samples"] = [spalten.new_sample(f"P{i}") for i in range(1, n + 1)]
    ser.update(kw)
    return ser


def test_eingabe_wird_nicht_geraten():
    assert spalten.parse(NUM, "80,5 °C") == 80.5 and spalten.parse(NUM, "-20") == -20 and spalten.parse(NUM, " ") is None
    for bad in ("1.234,5", "80 K", "ca. 80", "nan", "80-90"):
        with pytest.raises(ValueError):
            spalten.parse(NUM, bad)
    day = {"name": "D", "kind": "date", "unit": ""}
    assert spalten.parse(day, "3.2.26") == "2026-02-03" == spalten.parse(day, "2026-02-03")
    with pytest.raises(ValueError):
        spalten.parse(day, "31.02.2026")


def test_einfuegen_aus_excel_ordnet_nach_namen_und_meldet():
    ser = made(4)
    text = ("Probe\tT (°C)\tLigand\tTag\n"
            "P2\t80\tTOP\t01.03.2026\n"
            "P1\t\t\"Öl\nsäure\"\t02.03.2026\n"
            "X9\t90\tTOP\t01.03.2026\n"
            "P3\t70\tTOP\t01.03.2026\textra\n"
            "P4\tviel\tTOP\n")
    count, messages = spalten.paste(ser, text)
    extra = {s["name"]: s.get("extra", {}) for s in ser["samples"]}
    assert extra["P2"] == {"T": 80.0, "Ligand": "TOP", "Tag": "2026-03-01"}
    assert extra["P1"] == {"Ligand": "Öl\nsäure", "Tag": "2026-03-02"}  # Lücke verschiebt nichts
    assert extra["P3"] == {}
    assert extra["P4"] == {"Ligand": "TOP"} and any("viel" in m for m in messages)
    assert count and any("X9" in m for m in messages) and any("mehr Zellen" in m for m in messages)
    assert any("P1" in m and "Lücke" in m for m in messages)


def test_einfuegen_in_vorhandene_spalte_prueft_typ_und_doppelte_namen():
    ser = made(3)
    spalten.add_field(ser, "T", "number", "°C")
    spalten.set_value(ser, ["P1", "P2", "P3"], "T", 20.0)
    count, messages = spalten.paste(ser, "Name\tT (°C)\nP1\t25 °C\nP2\t30 K\nP3\t1\nP3\t2")
    assert count == 1
    assert [s["extra"]["T"] for s in ser["samples"]] == [25.0, 20.0, 20.0]
    assert any("30 K" in m for m in messages) and sum("mehrfach" in m for m in messages) == 2
    assert spalten.paste(ser, "Name\tT (K)\nP1\t3")[0] == 0 and ser["samples"][0]["extra"]["T"] == 25.0


def test_tabelle_mittelt_wiederholungen_und_alte_sitzung_bleibt():
    ser = made(3)
    old = json.loads(json.dumps(ser))
    assert uebersicht.columns(old) == [] and series.table_head(old) == series.TABLE_HEAD
    for s in ser["samples"][:2]:
        s["group"] = "G"
    spalten.add_field(ser, "Ausbeute", "number", "%")
    ser["samples"][0]["extra"] = {"Ausbeute": 60.0}
    ser["samples"][1]["extra"] = {"Ausbeute": 70.0}
    (name, [cell]), (_, [empty]) = uebersicht.table(ser, ["syn:Ausbeute"])
    assert name == "G" and cell.value == 65 and cell.sd == pytest.approx(7.0711, 1e-3) and cell.n == 2
    assert empty.value is None and empty.text == ""
    assert series.table(ser)[0][-1] == "60" and series.table_head(ser)[-1] == "Ausbeute (%)"


def test_auftragen_textspalte_und_fehlende():
    ser = made(4)
    spalten.paste(ser, "Probe\tT (°C)\tLigand\nP1\t20\tA\nP2\t40\tB\nP3\t40\tA\nP4\t\tA")
    points, missing = uebersicht.pairs(ser, "syn:Ligand", "syn:T")
    assert [p[0] for p in points] == ["P1", "P2", "P3"] and missing[0][0] == "P4"


def test_namensregel(tmp_path):
    f = tmp_path / "AB12-3_run2.csv"
    assert uebersicht.rule_name(f, "first", 4, "x") == ("AB12", True)
    assert uebersicht.rule_name(f, "until", "_", "x") == ("AB12-3", True)
    assert uebersicht.rule_name(f, "regex", r"^([A-Z]+\d+)", "x") == ("AB12", True)
    assert uebersicht.rule_name(f, "regex", r"zz", "x") == ("x", False)
    assert uebersicht.rule_name(f, "until", "#", "x") == ("x", False)
    exp = tmp_path / "PX7_a" / "10"
    exp.mkdir(parents=True)
    assert uebersicht.rule_name(exp, "until", "_", "x") == ("PX7", True)
    with pytest.raises(ValueError):
        uebersicht.rule_name(f, "regex", "(", "x")


@pytest.fixture
def window(tmp_path):
    from peakwerk.app import MainWindow

    QtCore.QSettings.setDefaultFormat(QtCore.QSettings.Format.IniFormat)
    QtCore.QSettings.setPath(QtCore.QSettings.Format.IniFormat, QtCore.QSettings.Scope.UserScope, str(tmp_path))
    w = MainWindow()
    yield w
    w._confirm_changes = lambda *a: True
    w.close()
    w.deleteLater()


def fill_series(w, n):
    w.series.clear()
    w.series.update(series.new())
    w.series["samples"] = [spalten.new_sample(f"P{i:02d}") for i in range(n)]
    w.history.reset()
    return w.series_dialog()


def test_tabelle_bearbeiten_rueckgaengig_sitzung_export(window, tmp_path):
    from peakwerk import session, xlsx

    dlg = fill_series(window, 3)
    page = dlg.overview
    page.new_column(spec=("T", "number", "°C"))
    window.history.commit()
    page.table.item(0, 1).setText("55,5")
    app.processEvents()
    window.history.commit()
    assert window.series["samples"][0]["extra"] == {"T": 55.5}
    page.table.item(1, 1).setText("heiß")
    app.processEvents()
    assert "keine Zahl" in dlg.output.toPlainText() and "extra" not in window.series["samples"][1]
    page.fill(name="T", text="90")  # nichts markiert: alle angezeigten
    window.history.commit()
    assert [s["extra"]["T"] for s in window.series["samples"]] == [90.0] * 3
    window.history.step(False, "series")
    assert window.series["samples"][0]["extra"] == {"T": 55.5}
    path = tmp_path / "a.xlsx"
    page.export(path=str(path))
    with zipfile.ZipFile(path) as z:
        text = "".join(z.read(n).decode() for n in z.namelist() if n.endswith(".xml"))
    assert "T (°C)" in text and "55.5" in text
    csv_path = tmp_path / "a.csv"
    dlg.export_csv(str(csv_path))
    assert "T (°C)" in csv_path.read_text("utf-8-sig") and "55.5" in csv_path.read_text("utf-8-sig")
    saved = tmp_path / "s.aprog"
    session.save(window, saved)
    window.series["samples"] = []
    session.load(window, saved)
    assert window.series["samples"][0]["extra"] == {"T": 55.5} and window.series["fields"][0]["unit"] == "°C"


def test_auftragen_farben_und_gleiche_x(window):
    dlg = fill_series(window, 6)
    dlg.overview.paste_excel(text="Probe\tT (°C)\tAusbeute (%)\tLigand\n" + "\n".join(
        f"P{i:02d}\t{t}\t{y}\t{lig}" for i, (t, y, lig) in enumerate(
            [(20, 10, "A"), (20, 14, "A"), (40, 30, "A"), (40, 35, "B"), (60, 50, "B"), (80, 55, "B")])))
    plot = dlg.plot_page
    for box, key in ((plot.x_key, "syn:T"), (plot.y_key, "syn:Ausbeute"), (plot.color_key, "syn:Ligand")):
        box.setCurrentIndex(box.findData(key))
    assert [(g[0], len(g[3])) for g in plot.groups] == [("A", 3), ("B", 3)]
    assert plot.groups[0][1:3] != plot.groups[1][1:3]
    assert plot.means == [(20.0, 12.0, pytest.approx(2.828, 1e-3), 2)]  # bei 40 verschiedene Farben
    assert "Weniger als 5" not in plot.info.toPlainText()
    plot.x_key.setCurrentIndex(plot.x_key.findData("syn:Ligand"))
    assert [t for _, t in plot.plot.getAxis("bottom")._tickLevels[0]] == ["A", "B"]
    window.series["samples"][3:] = []
    dlg.refresh()
    assert "Weniger als 5" in dlg.plot_page.info.toPlainText()


def test_50_proben_10_spalten_sind_fluessig(window):
    dlg = fill_series(window, 50)
    head = "Probe\t" + "\t".join(f"S{k} (mg)" for k in range(10))
    rng = np.random.default_rng(1)
    dlg.overview.paste_excel(text=head + "\n" + "\n".join(
        f"P{i:02d}\t" + "\t".join(f"{v:.2f}" for v in rng.random(10)) for i in range(50)))
    page, took = dlg.overview, {}
    t = time.perf_counter()
    page.table.item(0, 1).setText("3")
    app.processEvents()
    took["bearbeiten"] = time.perf_counter() - t
    t = time.perf_counter()
    page.table.sortItems(2)
    took["sortieren"] = time.perf_counter() - t
    t = time.perf_counter()
    dlg.plot_page.draw()
    took["auftragen"] = time.perf_counter() - t
    print({k: f"{v * 1000:.0f} ms" for k, v in took.items()})
    # großzügig: der Rechner ist mit anderen Läufen geteilt
    assert took["bearbeiten"] < 2 and took["sortieren"] < 0.5 and took["auftragen"] < 1


def test_namensregel_in_der_zuordnung(window, tmp_path):
    from peakwerk.uebersicht_view import AssignDialog

    props = [uebersicht.Proposal(tmp_path / "Q1_uv_a.csv", "uv", "alt"),
             uebersicht.Proposal(tmp_path / "Q1_pl.csv", "pl", "alt2")]
    box = AssignDialog(window, tmp_path, props, [])
    box.rule.setCurrentIndex(box.rule.findData("until"))
    assert [p.probe for p in box.chosen()] == ["Q1", "Q1"]
    box.rule.setCurrentIndex(box.rule.findData("folder"))
    assert [p.probe for p in box.chosen()] == ["alt", "alt2"]


def test_ansatzrechner_und_blatt(window):
    from peakwerk import ansatz

    dlg = fill_series(window, 2)
    page = dlg.overview
    page.take_ansatz(probes=["P00"])
    assert "kein Ansatz" in dlg.output.toPlainText()
    rows = [ansatz.Row(role=ansatz.EDUKT, name="Alpha", formula="C6H6", given="mg", value=78.11),
            ansatz.Row(role=ansatz.REAGENZ, name="Beta", formula="H2O", given="eq", value=2.0),
            ansatz.Row(role=ansatz.PRODUKT, name="Gamma", formula="C6H6O", given="mg", value=47.06)]
    window.tool_states["ansatz_dialog"] = {"rows": [r.to_dict() for r in rows], "ref": 0, "temperature": "80 °C",
                                           "time": "über Nacht"}
    page.take_ansatz(probes=["P00"])
    extra = window.series["samples"][0]["extra"]
    assert extra["Äq Beta"] == pytest.approx(2.0) and extra["n Edukt"] == pytest.approx(1.0, 1e-3)
    assert extra["Ausbeute"] == pytest.approx(50.0, 1e-2) and extra["Temperatur"] == 80 and "Zeit" not in extra
    assert "über Nacht" in dlg.output.toPlainText()

    window.nanoparticle_sheet()
    sheet = window._blatt_dialog
    assert sheet.set_tem("4.0\n5.0\n6.0\n5.0\n5.5\n4.5", "erfunden")
    page.take_sheet(probe="P01")
    shown = {r[0]: r[1] for r in sheet.rows()}
    got = window.series["samples"][1]["extra"]
    hit = [k for k in got if "TEM" in k and "±" not in k]
    assert hit
    for k, v in got.items():
        label = next(l for l in shown if k in (f"Blatt: {l.partition(' / ')[0]}", f"Blatt: ± {l.partition(' / ')[0]}"))
        assert f"{v:g}" in shown[label] or str(v) in shown[label]


# ------------------------------------------------------------------ neue Methoden: Wert = Reiter
def decay_file(tmp_path):
    t = np.linspace(0, 100, 501)
    rng = np.random.default_rng(3)
    y = rng.poisson(np.where(t >= 5, 5000 * np.exp(-(t - 5) / 12.0), 2) + 1)
    path = tmp_path / "abkling.csv"
    path.write_text("\n".join(f"{a:.2f},{b}" for a, b in zip(t, y)), "utf-8")
    return path


def ms_file(tmp_path):
    path = tmp_path / "masse.csv"
    x = np.arange(100.0, 300.0, 1.0)
    y = 3 + 1000 * (x == 181) + 400 * (x == 182)
    path.write_text("\n".join(f"{a},{b}" for a, b in zip(x, y)), "utf-8")
    return path


def epr_file(tmp_path):
    path = tmp_path / "epr.csv"
    b = np.linspace(320, 350, 1501)
    y = -(b - 335) / 0.4 * np.exp(-((b - 335) / 0.4) ** 2 / 2)
    path.write_text("\n".join(f"{a:.4f},{c:.6f}" for a, c in zip(b, y)), "utf-8")
    return path


def cif_file(tmp_path):
    path = tmp_path / "zelle.cif"
    path.write_text("data_x\n_cell_length_a 5.000(2)\n_cell_length_b 6.0\n_cell_length_c 7.0\n_cell_angle_alpha 90\n"
                    "_cell_angle_beta 101.5\n_cell_angle_gamma 90\n_cell_volume 205.8\n_cell_formula_units_Z 2\n"
                    "_chemical_formula_sum 'C6 H6'\n", "utf-8")
    return path


def test_neue_methoden_werte_wie_im_reiter(window, tmp_path):
    from peakwerk.cif import core as cif
    from peakwerk.uebersicht_view import open_measurement

    files = {"ms": ms_file(tmp_path), "epr": epr_file(tmp_path), "decay": decay_file(tmp_path),
             "cif": cif_file(tmp_path)}
    ser = series.new()
    sample = spalten.new_sample("P")
    sample["files"] = {m: str(p) for m, p in files.items()}
    ser["samples"] = [sample]
    series.run(ser)
    assert {m: sample["status"][m] for m in files} == {m: "ok" for m in files}, sample["status"]
    keys = ["ms:ms_base", "epr:g", "decay:tau", "cif:a", "cif:beta", "cif:rho"]
    assert set(keys) <= {k for k, _ in uebersicht.columns(ser)}
    got = {k: c.value for k, c in zip(keys, uebersicht.table(ser, keys)[0][1])}
    for method in files:
        assert open_measurement(window, ser, sample, method, ask=lambda _: True)
    ms, decay, epr, cifv = (window.views[i] for i in (2, 9, 10, 13))
    assert got["ms:ms_base"] == max(ms.peaks, key=lambda p: p[1])[0] == 181
    assert got["epr:g"] == max(epr.ls, key=lambda q: q.amp).g
    assert got["decay:tau"] == pytest.approx(decay.res.taus[0], rel=1e-12) and 11 < got["decay:tau"] < 13
    assert got["cif:a"] == 5.0 and got["cif:beta"] == 101.5
    d = cif.load(files["cif"])
    assert got["cif:rho"] == cif.density(d) and cifv is not None
