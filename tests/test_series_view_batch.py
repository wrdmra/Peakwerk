"""Messreihen-Dialog: Einstellung auf Auswahl anwenden (Messdaten unverändert) und Ergebnistabelle als CSV."""
import csv
from pathlib import Path

import numpy as np
from PySide6 import QtCore, QtWidgets as W

from peakwerk import series


def _reihe(root: Path):
    t = np.linspace(0, 15, 1500)
    y = np.exp(-((t - 5.0) / 0.08) ** 2) + 0.02 * np.exp(-((t - 9.0) / 0.08) ** 2)
    for k in (1, 2, 3):
        d = root / f"P{k}"
        d.mkdir(parents=True)
        (d / f"P{k}_hplc.csv").write_text("min,mAU\n" + "\n".join(f"{a:.4f},{b:.6f}" for a, b in zip(t, y)))


def test_apply_to_selection_and_csv(tmp_path, monkeypatch):
    from peakwerk.app import MainWindow

    W.QApplication.instance() or W.QApplication([])
    _reihe(tmp_path / "r")
    w = MainWindow()
    d = w.series_dialog()
    d.scan(tmp_path / "r")
    d.run()
    stamps = {s["name"]: dict(s["stamp"]) for s in w.series["samples"]}
    files = {s["name"]: Path(s["files"]["chrom"]).read_bytes() for s in w.series["samples"]}

    # P1 bekommt eine eigene Schwelle, dann auf P2 und P3 übertragen
    d.table.selectRow(0)
    w.series["samples"][0]["template"] = {"chrom": {"min_pct": 5.0}}
    d.table.selectionModel().select(d.table.model().index(1, 0), QtCore.QItemSelectionModel.SelectionFlag.Select
                                    | QtCore.QItemSelectionModel.SelectionFlag.Rows)
    d.table.selectionModel().select(d.table.model().index(2, 0), QtCore.QItemSelectionModel.SelectionFlag.Select
                                    | QtCore.QItemSelectionModel.SelectionFlag.Rows)
    d.table.setCurrentCell(0, 0, QtCore.QItemSelectionModel.SelectionFlag.NoUpdate)
    assert d.selected_rows() == [0, 1, 2]
    d.apply_to_selection()
    s1, s2, s3 = w.series["samples"]
    assert s2["template"]["chrom"]["min_pct"] == 5.0 == s3["template"]["chrom"]["min_pct"]
    assert d.selected_rows() == [0, 1, 2]  # Auswahl bleibt nach dem Neuzeichnen
    assert d.run() is None
    assert s2["stamp"]["chrom"] != stamps["P2"]["chrom"]  # neu ausgewertet
    assert len(s2["results"]["chrom"]["peaks"]) < 2  # Nebenpeak (2 %) unter der neuen Schwelle
    assert all(Path(s["files"]["chrom"]).read_bytes() == files[s["name"]] for s in w.series["samples"])  # Messdaten gleich

    d.apply_to_selection(reset=True)
    assert not any("template" in s for s in w.series["samples"])

    out = tmp_path / "t.csv"
    monkeypatch.setattr(W.QFileDialog, "getSaveFileName", lambda *a, **k: (str(out), ""))
    d.export_csv()
    rows = list(csv.reader(out.open(encoding="utf-8-sig"), delimiter=";"))
    assert rows[0] == series.TABLE_HEAD and [r[0] for r in rows[1:]] == ["P1", "P2", "P3"]
    d.close()
