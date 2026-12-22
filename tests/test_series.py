"""Abnahme 2.0.0: gemischte Reihe mit elf Proben, fehlenden und fehlerhaften Messungen; Abbruch und Fortsetzung;
Einzel- gegen Reihenauswertung; Projektkopie öffnen und Berichte neu erzeugen."""
import csv
import shutil
from pathlib import Path

import numpy as np

from peakwerk import series

DATA = Path(__file__).parent / "data"


def _chrom(path, impurity=0.0, main=1.0):
    t = np.linspace(0, 15, 3000)
    y = main * np.exp(-((t - 5.0) / 0.08) ** 2) + 0.02 * np.exp(-((t - 9.0) / 0.08) ** 2)
    y += impurity * np.exp(-((t - 7.0) / 0.08) ** 2) + np.random.default_rng(1).normal(0, 2e-4, len(t))
    path.write_text("min,mAU\n" + "\n".join(f"{a:.4f},{b:.6f}" for a, b in zip(t, y)))


def _reihe(root: Path) -> Path:
    for k in range(1, 12):
        d = root / f"P{k:02d}"
        d.mkdir(parents=True)
        if k <= 4:
            shutil.copytree(DATA / "ibuprofen_1h", d / "10")
        if k not in (5, 8):
            shutil.copy(DATA / "ir" / ("aceton.jdx" if k != 10 else "essigsaeure.jdx"), d / "probe.jdx")
        if k not in (5, 8):
            _chrom(d / f"P{k:02d}_hplc.csv", impurity=0.05 if k == 9 else 0.0)
    (root / "P05" / "P05_hplc.csv").write_text("kaputt\n")  # fehlerhafte Messung
    shutil.copy(DATA / "ir" / "ethanol.jdx", root / "P07" / "zweite.jdx")  # mehrdeutig
    return root


def test_mixed_series_abort_resume_and_reports(tmp_path):
    ser = series.new()
    ser["samples"] = series.scan(_reihe(tmp_path / "reihe"))
    names = [s["name"] for s in ser["samples"]]
    assert len(names) == 11 and all(s["files"].get("nmr", "").endswith("10") for s in ser["samples"][:4])
    p07 = ser["samples"][6]
    assert "ir" not in p07["files"] and "mehrere Dateien" in p07["note"]
    assert ser["samples"][7]["files"] == {}  # leerer Ordner bleibt als Probe stehen
    ser["reference"] = "P01"

    preview, status = series.evaluate(ser["samples"][0], ser["template"])  # Vorschau ändert nichts
    assert status == {"nmr": "ok", "ir": "ok", "chrom": "ok"} and not ser["samples"][0]["status"]

    saves = []
    stop = lambda i, n, name: i < 3  # noqa: E731  Abbruch vor der vierten Probe
    assert series.run(ser, stop, lambda: saves.append(1)) == 9 and len(saves) == 3
    assert ser["samples"][3]["status"] == {}
    done = series.run(ser, save=lambda: saves.append(1))  # Fortsetzen: erste drei Proben übersprungen
    assert done == sum(1 for s in ser["samples"][3:] for m in series.METHODS if s["files"].get(m))
    assert series.run(ser) == 0  # nichts mehr zu tun

    first = ser["samples"][0]
    assert first["results"] == preview  # Einzel- und Reihenauswertung mit denselben Parametern
    assert ser["samples"][4]["status"]["chrom"].startswith("Fehler") and "nmr" not in ser["samples"][4]["files"]
    checks = {s["name"]: series.checks(ser, s) for s in ser["samples"]}
    assert any("neue Peaks 7.00 min" in c for c in checks["P09"])
    assert any(c.startswith("HPLC/GC: Fehler") for c in checks["P05"]) and "¹H-NMR: fehlt" in checks["P05"]
    assert any("IR: zusätzlich" in c or "IR: fehlt" in c for c in checks["P10"])
    assert not checks["P02"] and checks["P01"] == []

    ser["samples"][1]["excluded"] = True  # eine Probe ausnehmen
    ser["template"]["chrom"]["min_pct"] = 0.1  # geänderte Vorlage: nur HPLC/GC neu
    again = series.run(ser)
    assert again == sum(1 for s in ser["samples"] if not s["excluded"] and s["files"].get("chrom"))
    assert "ausgenommen" in series.checks(ser, ser["samples"][1])

    out = series.write_reports(ser, tmp_path / "berichte")
    assert len(out) == 13 and "Offene Prüfungen" in out[8].read_text(encoding="utf-8")
    with open(tmp_path / "berichte" / "messdateien.csv", encoding="utf-8-sig") as f:
        rows = list(csv.reader(f, delimiter=";"))
    assert rows[0] == series.FILES_HEAD and all(r[4] for r in rows[1:]) and "min_pct" in rows[-1][6]
    with open(tmp_path / "berichte" / "vergleich.csv", encoding="utf-8-sig") as f:
        assert len(list(csv.reader(f, delimiter=";"))) == 12


def test_project_copy_reopens_series_and_rebuilds_reports(tmp_path):
    from PySide6 import QtWidgets

    from peakwerk import session
    from peakwerk.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    ser = series.new()
    ser["samples"] = series.scan(_reihe(tmp_path / "reihe"))[:4] + series.scan(tmp_path / "reihe")[8:9]
    uv = tmp_path / "reihe" / ser["samples"][0]["name"] / "probe_uv.csv"
    _uv(uv)
    ser["samples"][0]["files"]["uv"] = str(uv)  # neue Methoden (2.4.0) müssen mit in die Kopie
    ser["reference"] = "P01"
    series.run(ser)
    w = MainWindow()
    w.series = ser
    copy = session.export_project(w, tmp_path / "kopie")
    shutil.rmtree(tmp_path / "reihe")  # „zweiter Rechner“: Originale fehlen
    w2 = MainWindow()
    assert not session.load(w2, copy)
    files = [s["files"][m] for s in w2.series["samples"] for m in s["files"]]
    assert files and all(Path(f).is_relative_to(copy.parent / "Messdaten") and Path(f).exists() for f in files)
    before = series.table(ser)
    for s in w2.series["samples"]:
        s["status"], s["stamp"], s["results"] = {}, {}, {}
    series.run(w2.series)
    assert series.table(w2.series) == before  # Berichte aus der Kopie gleich
    assert series.write_reports(w2.series, tmp_path / "neu")


def test_dialog_preview_run_and_reports(tmp_path, monkeypatch):
    monkeypatch.setattr("PySide6.QtWidgets.QMessageBox.warning", lambda *a: None)
    from PySide6 import QtWidgets

    from peakwerk.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    root = tmp_path / "reihe"
    for k in range(1, 4):
        (root / f"P{k}").mkdir(parents=True)
        _chrom(root / f"P{k}" / f"P{k}_hplc.csv", impurity=0.05 if k == 3 else 0.0)
    w = MainWindow()
    w.session_path = tmp_path / "reihe.aprog"
    d = w.series_dialog()
    d.scan(root)
    assert d.table.rowCount() == 3 and "nicht ausgewertet" in d.table.item(0, 3).text()
    d.table.selectRow(0)
    d.set_reference()
    assert "★" in d.table.item(0, 0).text()
    w.views[4].min_pct.setValue(0.2)
    d.take_template()
    assert w.series["template"]["chrom"]["min_pct"] == 0.2
    d.preview()
    assert "Vorschau für P1" in d.output.toPlainText() and not w.series["samples"][0]["status"]
    d.run()
    assert all(s["status"]["chrom"] == "ok" for s in w.series["samples"]) and w.session_path.exists()
    assert "neue Peaks" in d.table.item(2, 4).text()
    d.table.selectRow(1)
    d.toggle_excluded()
    assert "ausgenommen" in d.table.item(1, 0).text()
    d.assign_file("chrom", str(root / "P3" / "P3_hplc.csv"))
    assert "nicht ausgewertet" in d.table.item(1, 3).text()
    d.open_sample()
    assert w.views[4].path == root / "P3" / "P3_hplc.csv"
    d.save_reports(str(tmp_path / "berichte"))
    assert (tmp_path / "berichte" / "vergleich.csv").exists()
    d.save_reports(str(tmp_path / "berichte"))  # existiert schon: Warnung statt Überschreiben
    d.close()


# ------------------------------------------------------------------ 2.4.0: UV/Vis, Thermoanalyse, PXRD, Trend

def _uv(path, nm=254.0, a=0.8):
    x = np.arange(200, 500.5, 0.5)
    y = a * np.exp(-((x - nm) / 12) ** 2) + np.random.default_rng(2).normal(0, 1e-4, len(x))
    path.write_text("nm;A\n" + "\n".join(f"{p:.1f};{q:.5f}" for p, q in zip(x, y)))


def _tga(path, loss1=0.10, step2=True):
    t = np.arange(25, 600.01, 0.5)
    sig = lambda t0, w: 1 / (1 + np.exp(-(t - t0) / w))  # noqa: E731
    m = 12.0 * (1 - loss1 * sig(120, 6) - (0.60 * sig(350, 10) if step2 else 0))
    m += np.random.default_rng(1).normal(0, 0.002, len(t))
    path.write_text("Time/min;Temp./°C;Mass/mg\n" + "\n".join(f"{i * 0.05:.2f};{a:.2f};{b:.5f}".replace(".", ",")
                                                              for i, (a, b) in enumerate(zip(t, m))))


def _xrd(path, peaks):
    tt = np.arange(5, 80, 0.02)
    y = 50 + sum(h * np.exp(-0.5 * ((tt - x) / 0.085) ** 2) for x, h in peaks)
    y = y + np.random.default_rng(0).normal(0, 2, len(tt))
    path.write_text("\n".join(f"{a} {b}" for a, b in zip(tt, y)))


def _neue_reihe(root: Path) -> dict:
    for k, (nm, loss, peaks) in enumerate([(254, 0.10, [(28.4, 1000), (47.3, 600)]),
                                           (256, 0.12, [(28.5, 1000), (47.3, 580)]),
                                           (254, 0.10, [(28.4, 1000), (47.3, 600)]),
                                           (290, 0.10, [(28.4, 1000), (47.3, 600), (33.0, 500)])], 1):
        d = root / f"P{k}"
        d.mkdir(parents=True)
        _uv(d / f"P{k}_uv.csv", nm)
        _tga(d / f"P{k}_tga.csv", loss, step2=k != 4)
        if k != 3:  # Probe 3: keine PXRD-Messung
            _xrd(d / f"P{k}_pxrd.xy", peaks)
    ser = series.new()
    ser["samples"] = series.scan(root)
    ser["reference"] = "P1"
    return ser


def test_kind_detection_for_new_methods(tmp_path):
    for name, kind in (("a_uv.csv", "uv"), ("a_vis.txt", "uv"), ("x_dsc.csv", "thermal"), ("x_sta.csv", "thermal"),
                       ("p_pxrd.xy", "xrd"), ("p_xrd.dat", "xrd"), ("plain.csv", None), ("a_ir.csv", "ir")):
        assert series._kind(Path(name)) == kind


def test_uv_thermal_xrd_series_compare_trend_reports(tmp_path):
    ser = _neue_reihe(tmp_path / "reihe")
    assert ser["samples"][2]["files"].keys() == {"uv", "thermal"}
    assert series.run(ser) == 11  # 4 UV + 4 TGA + 3 PXRD
    st = [s["status"] for s in ser["samples"]]
    assert all(x["uv"] == x["thermal"] == "ok" for x in st) and "xrd" not in st[2] or st[2]["xrd"] == "fehlt"
    assert series.active(ser) == series.METHODS[:6]
    r1 = ser["samples"][0]["results"]
    assert r1["uv"]["bands"][0][0] == 254.0 and r1["thermal"]["kind"] == "TGA" and len(r1["thermal"]["steps"]) == 2
    assert abs(r1["thermal"]["steps"][0][4] - 10) < 0.5 and abs(r1["xrd"]["reflexes"][0][0] - 28.4) < 0.1

    checks = {s["name"]: series.checks(ser, s) for s in ser["samples"]}
    assert not any("UV/Vis" in c or "TGA" in c or "PXRD" in c for c in checks["P1"] + checks["P3"][:1])
    assert "PXRD: fehlt" in checks["P3"] and not any("UV/Vis:" in c and "Banden" in c for c in checks["P2"])  # 2 nm < Toleranz
    assert any("TGA: Stufe 120 °C verliert 12" in c for c in checks["P2"])
    assert any("UV/Vis: zusätzliche Banden 290" in c for c in checks["P4"])
    assert any("TGA: fehlende Stufen bei 350" in c for c in checks["P4"])
    assert any("PXRD: zusätzliche Reflexe 33.0" in c for c in checks["P4"])

    keys = dict(series.trend_keys(ser))
    assert "uv:gap" in keys and "thermal:td5" in keys and "thermal:residue" in keys
    xk = next(k for k in keys if k.startswith("xrd:2theta@28"))
    tt = series.trend(ser, xk)
    assert [n for n, _ in tt] == ["P1", "P2", "P3", "P4"] and tt[2][1] is None and abs(tt[1][1] - 28.5) < 0.1
    lk = next(k for k in keys if k.startswith("thermal:loss@119"))
    assert [round(v) if v else v for _, v in series.trend(ser, lk)] == [10, 12, 10, 10]
    assert series.trend(ser, next(k for k in keys if k.startswith("thermal:loss@350")))[3][1] is None
    uk = next(k for k in keys if k.startswith("uv:lmax"))
    ser["samples"][1]["excluded"] = True  # ausgenommen: kein Wert
    assert series.trend(ser, uk)[1][1] is None and series.trend(ser, "uv:gap")[0][1] is not None
    assert series.trend(ser, "chrom:main_pct") == [(n, None) for n in ("P1", "P2", "P3", "P4")]

    out = series.write_reports(ser, tmp_path / "berichte")
    assert "λmax" in out[0].read_text(encoding="utf-8") and "Reflexe" in out[0].read_text(encoding="utf-8")
    with open(tmp_path / "berichte" / "vergleich.csv", encoding="utf-8-sig") as f:
        rows = list(csv.reader(f, delimiter=";"))
    assert rows[0] == series.TABLE_HEAD and rows[1][8].startswith("λmax 254") and rows[1][9].startswith("TGA")
    assert all(len(r) == len(series.TABLE_HEAD) for r in rows)


def test_old_series_without_new_methods_still_works(tmp_path):
    ser = {"samples": [{"name": "A", "files": {"chrom": str(tmp_path / "A_hplc.csv")}, "excluded": False, "note": "",
                        "status": {}, "results": {}, "stamp": {}}],
           "reference": "", "template": {"nmr": {"total_h": 0}, "ir": {"prom": 0.05, "baseline": False, "atr": False},
                                         "chrom": {"t_from": 0.0, "t_to": 0.0, "min_pct": 0.05, "snr": 10.0}}}
    _chrom(tmp_path / "A_hplc.csv")
    assert series.active(ser) == ("nmr", "ir", "chrom")
    assert series.run(ser) == 1 and ser["template"]["uv"]["lo"] == 200.0 and ser["template"]["xrd"]["k"] == 0.9
    assert ser["samples"][0]["status"]["chrom"] == "ok" and series.checks(ser, ser["samples"][0]) == [
        "¹H-NMR: fehlt", "IR: fehlt"]
    assert series.trend_keys(ser) and len(series.table(ser)[0]) == len(series.TABLE_HEAD)


def test_dialog_trend_and_new_columns(tmp_path):
    from PySide6 import QtWidgets

    from peakwerk.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    _neue_reihe(tmp_path / "reihe")
    w = MainWindow()
    d = w.series_dialog()
    d.scan(tmp_path / "reihe")
    w.series["reference"] = "P1"
    d.take_template()
    assert w.series["template"]["xrd"]["anode"] == "Cu Kα" and d.table.columnCount() == 8  # Probe, sechs Methoden, Prüfungen
    d.run()
    assert d.trend_key.count() > 5
    d.trend_key.setCurrentIndex(d.trend_key.findData("uv:gap"))
    x, y = d.trend_curve.getData()
    assert len(x) == 4 and not np.isnan(y).any()
    d.trend_key.setCurrentIndex(next(i for i in range(d.trend_key.count()) if d.trend_key.itemData(i).startswith("xrd:2theta@28")))
    assert np.isnan(d.trend_curve.getData()[1][2])
    d.table.selectRow(0)
    d.preview()
    assert "Thermoanalyse" in d.output.toPlainText() and "PXRD" in d.output.toPlainText()
    d.close()
