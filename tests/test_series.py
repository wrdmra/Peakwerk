"""Abnahme 2.0.0: gemischte Reihe mit elf Proben, fehlenden und fehlerhaften Messungen; Abbruch und Fortsetzung;
Einzel- gegen Reihenauswertung; Projektkopie öffnen und Berichte neu erzeugen."""
import csv
import shutil
from pathlib import Path

import numpy as np

from aprogram import series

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

    from aprogram import session
    from aprogram.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    ser = series.new()
    ser["samples"] = series.scan(_reihe(tmp_path / "reihe"))[:4] + series.scan(tmp_path / "reihe")[8:9]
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

    from aprogram.app import MainWindow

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
