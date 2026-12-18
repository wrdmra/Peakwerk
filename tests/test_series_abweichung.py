"""Probenspezifische Einstellung erscheint in messdateien.csv und im Probenbericht."""
from pathlib import Path

from peakwerk import series


def _reihe(tmp_path):
    f = tmp_path / "a.csv"
    f.write_text("min,mAU\n1,0\n")
    ser = series.new()
    ser["samples"] = [{"name": "A", "files": {"chrom": str(f)}}, {"name": "B", "files": {"chrom": str(f)}}]
    ser["samples"][1]["template"] = {"chrom": {"min_pct": 0.77}}
    return series.fill(ser) or ser


def test_deviations_in_files_and_report(tmp_path):
    ser = _reihe(tmp_path)
    a, b = ser["samples"]
    assert series.deviations(ser, a) == [] and series.deviations(ser, b) == [series.LABELS["chrom"]]
    rows = series.files(ser)
    assert len(rows[0]) == len(series.FILES_HEAD) and rows[0][-1] == "" and rows[1][-1] == "ja"
    assert "0.77" in rows[1][6] and "0.77" not in rows[0][6]
    assert "weicht von der Reihe ab" not in series.sample_report(ser, a)
    assert "weicht von der Reihe ab:</b> " + series.LABELS["chrom"] in series.sample_report(ser, b)
