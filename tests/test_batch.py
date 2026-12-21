"""Kommandozeile ohne Fenster: Ordner und .aprog auswerten, Fehler und leere Ordner liefern Exitcode != 0."""
import json
import shutil
import subprocess
import sys
from pathlib import Path

from peakwerk import batch, series

DATA = Path(__file__).parent / "data"


def _reihe(root: Path) -> Path:
    for name, ir in (("A", "aceton.jdx"), ("B", "ethanol.jdx")):
        (root / name).mkdir(parents=True)
        shutil.copy(DATA / "ir" / ir, root / name / "probe.jdx")
    return root


def test_ordner_und_aprog(tmp_path, capsys):
    root = _reihe(tmp_path / "reihe")
    assert batch.main([str(root), "--out", str(tmp_path / "o1"), "--methods", "ir"]) == 0
    assert "[2/2]" in capsys.readouterr().out
    assert (tmp_path / "o1" / "vergleich.csv").read_text(encoding="utf-8-sig").count("\n") == 3
    assert not list(root.rglob("*.csv")) and not list(root.rglob("*.html"))  # nichts in die Messdaten geschrieben
    ser = series.new()
    ser["samples"] = series.scan(root)
    (tmp_path / "s.aprog").write_text(json.dumps({"series": ser}), encoding="utf-8")
    assert batch.main([str(tmp_path / "s.aprog"), "--out", str(tmp_path / "o2")]) == 0
    assert len(list((tmp_path / "o2").glob("*.html"))) == 2


def test_fehler_und_leer(tmp_path):
    root = _reihe(tmp_path / "reihe")
    (root / "A" / "probe.jdx").write_text("kaputt")
    assert batch.main([str(root), "--out", str(tmp_path / "o"), "--methods", "ir"]) == 1
    (tmp_path / "leer").mkdir()
    assert batch.main([str(tmp_path / "leer"), "--out", str(tmp_path / "o3")]) == 1
    assert batch.main([str(root), "--out", str(tmp_path / "o"), "--methods", "ir"]) == 2  # Ziel nicht leer
    assert batch.main([str(root), "--out", str(tmp_path / "o4"), "--methods", "xyz"]) == 2


def test_modul_ohne_app_und_qt(tmp_path):
    root = _reihe(tmp_path / "reihe")
    code = ("import sys; sys.argv=['peakwerk','batch',%r,'--out',%r,'--methods','ir']; import runpy; "
            "runpy.run_module('peakwerk',run_name='__main__')" % (str(root), str(tmp_path / "o")))
    r = subprocess.run([sys.executable, "-c", code + "" ], capture_output=True, text=True)
    # runpy beendet mit SystemExit(0); danach prüft ein zweiter Lauf die Importe
    assert r.returncode == 0, r.stderr
    probe = ("import sys,runpy; sys.argv=['peakwerk','batch',%r,'--out',%r,'--methods','ir']\n"
             "try: runpy.run_module('peakwerk',run_name='__main__')\n"
             "except SystemExit: pass\n"
             "assert 'peakwerk.app' not in sys.modules and 'PySide6' not in sys.modules" % (str(root), str(tmp_path / "o2")))
    r = subprocess.run([sys.executable, "-c", probe], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr


def test_projektkopie_mit_relativen_pfaden(tmp_path):
    import json

    from peakwerk import batch
    f = tmp_path / "Reihe.aprog"
    f.write_text(json.dumps({"portable": True, "series": {"samples": [{"name": "P1", "files": {"uv": "Messdaten/1/a.csv"}}]}}))
    assert Path(batch._load(f)["samples"][0]["files"]["uv"]) == tmp_path.resolve() / "Messdaten/1/a.csv"
