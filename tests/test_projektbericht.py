"""Projektbericht (Roadmap Y7): jede Zahl wie in der Übersicht, Kennzeichen und Gründe, gültiges OOXML, alte Datei
bleibt bei Abbruch und Fehler."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import json
import re
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import numpy as np
import pytest
from PySide6 import QtWidgets

from peakwerk import projektbericht, series, spalten, uebersicht
from test_uebersicht import _uv

W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"


def _reihe(root: Path) -> dict:
    """P1: zwei Wiederholungen (eine davon mit eigener Einstellung), P2: später geändert (veraltet), P3: gesättigt
    (nicht auswertbar), P4: Datei gelöscht, P5: unlesbar, P6: nicht ausgewertet."""
    root.mkdir(parents=True, exist_ok=True)
    ser = series.new()

    def add(name, path, **more):
        ser["samples"].append({"name": name, "files": {"uv": str(path)}, **more})

    add("P1", _uv(root / "a_uv.csv", 420), group="P1")
    add("P1b", _uv(root / "b_uv.csv", 424), group="P1", template={"uv": {"rel": 0.1}})
    add("P2", _uv(root / "c_uv.csv", 430))
    add("P3", _uv(root / "d_uv.csv", height=9.0))
    add("P4", _uv(root / "e_uv.csv", 440))
    (root / "f_uv.csv").write_text("kaputt", encoding="utf-8")
    add("P5", root / "f_uv.csv")
    series.run(ser)
    add("P6", _uv(root / "g_uv.csv", 450))
    _uv(root / "c_uv.csv", 500, 0.5)
    os.utime(root / "c_uv.csv", ns=(1, 1))
    (root / "e_uv.csv").unlink()
    ser["samples"][0]["results"]["uv"]["of"] = 3
    spalten.add_field(ser, "T", spalten.NUMBER, "°C")
    spalten.set_value(ser, ["P1"], "T", 80.0)
    return ser


def _read(path):
    """(Tabellen als Zeilen mit Zelltexten, ganzer Text); prüft nebenbei, dass das Paket in sich stimmt."""
    with ZipFile(path) as z:
        assert z.testzip() is None
        names = set(z.namelist())
        types = z.read("[Content_Types].xml").decode()
        assert all(f'Extension="{n.rsplit(".", 1)[-1]}"' in types or f'PartName="/{n}"' in types
                   for n in names - {"[Content_Types].xml"})
        for n in names:
            if not n.endswith((".xml", ".rels")):
                continue
            tree = ET.fromstring(z.read(n))
            if n.endswith(".rels"):
                base = Path(n).parent.parent
                assert all((base / r.get("Target")).as_posix().lstrip("./") in names for r in tree)
        body = ET.fromstring(z.read("word/document.xml")).find(f"{W}body")

    def text(node):
        return "\n".join("".join(t.text or "" for t in p.iter(f"{W}t")) for p in node.iter(f"{W}p"))

    tables = [[[text(c) for c in r.findall(f"{W}tc")] for r in t.findall(f"{W}tr")] for t in body.findall(f"{W}tbl")]
    return tables, text(body)


@pytest.fixture
def app():
    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


def test_jede_zahl_und_jedes_kennzeichen_wie_in_der_uebersicht(tmp_path, app):
    ser = _reihe(tmp_path / "p")
    names = [n for n, _ in uebersicht.probes(ser)]
    keys = [k for k, _ in uebersicht.columns(ser)]  # alle wählbaren, also mehrere Tabellenblöcke
    assert len(keys) > 2
    projektbericht.PER_TABLE, old = 2, projektbericht.PER_TABLE
    try:
        projektbericht.save(tmp_path / "b.docx", projektbericht.content(ser, names, keys, {}))
    finally:
        projektbericht.PER_TABLE = old
    tables, text = _read(tmp_path / "b.docx")
    rows, clean = dict(uebersicht.table(ser, keys)), projektbericht.cleaner(ser, False)
    blocks = tables[:(len(keys) + 1) // 2]
    for name in names:
        got = [c for t in blocks for r in t[1:] if r[0] == name for c in r[1:]]
        assert [re.sub(r" \[\d+\]$", "", c) for c in got] == [c.text or "nicht angegeben" for c in rows[name]]
        assert all(re.search(r"\[\d+\]$", c) for c, cell in zip(got, rows[name]) if cell.note)
        for cell in rows[name]:
            assert clean(cell.note.replace("\n", "; ")) in text  # Grund, Einzelwerte, Kennzeichnungen
    assert all(c for t in tables for r in t for c in r)  # keine leere Zelle
    for expected in ("⟳", "◆", "nicht auswertbar", "gesättigt", "Datei nicht gefunden", "Datei geändert",
                     "Datei mit 3 Messungen, ausgewertet ist die erste", "nicht ausgewertet", "rel = 0.1 (Reihe: 0.05)",
                     f"Peakwerk {series.__version__}", "Nicht gefundene Dateien", "e_uv.csv"):
        assert expected in text, expected
    assert str(tmp_path) not in text and json.dumps(str(tmp_path))[1:-1] not in text
    projektbericht.save(tmp_path / "c.docx", projektbericht.content(ser, ["P2"], keys, {}, appendix=False, paths=True))
    _, short = _read(tmp_path / "c.docx")
    assert str(tmp_path / "p" / "c_uv.csv") in short and "Anhang" not in short and "P3" not in short


def test_pfade_auch_aus_meldungen():
    ser = {"samples": [{"files": {"uv": r"C:\Users\Erika Muster\mess\a.csv"}}]}
    clean = projektbericht.cleaner(ser, False)
    assert clean(r"Fehler: C:\Users\Erika Muster\mess\a.csv fehlt") == "Fehler: a.csv fehlt"
    assert clean(r"Fehler: 'C:\\Users\\Erika Muster\\mess\\a.csv'") == "Fehler: 'a.csv'"
    assert clean(r"siehe D:\anderswo\tief\x.txt") == "siehe x.txt"
    assert clean("UV/Vis, m/z 1:2") == "UV/Vis, m/z 1:2"


def test_dialog_abbildungen_abbruch_und_gesperrte_datei(tmp_path, app, monkeypatch):
    from peakwerk import projektbericht_view as view

    ser = _reihe(tmp_path / "p")
    box = view.ReportDialog(None, ser, ["uv:lmax_main"], ["P2", "P1"], ["P1", "P4", "P5"])
    assert view.checked(box.probes) == ["P1", "P4", "P5"] and view.checked(box.methods) == ["uv"]
    target = tmp_path / "bericht.docx"
    assert box.create(target)
    _, text = _read(target)
    with ZipFile(target) as z:
        assert sum(n.startswith("word/media/") for n in z.namelist()) == 2  # P1 und P1b
    assert "Abbildung nicht erstellt: Datei nicht gefunden" in text and text.count("Abbildung nicht erstellt") == 2
    before = target.read_bytes()
    said = []
    monkeypatch.setattr(QtWidgets.QMessageBox, "warning", lambda *a: said.append(a[2]))
    if os.name == "nt":
        with open(target, "rb"):  # wie in Word geöffnet: Ersetzen wird verweigert
            assert not box.create(target)
        assert "unverändert" in said[0]
    monkeypatch.setattr(QtWidgets.QProgressDialog, "wasCanceled", lambda self: True)
    assert not box.create(target)
    assert target.read_bytes() == before and not list(tmp_path.glob("*.tmp"))


@pytest.mark.parametrize("method, head", [("chrom", "Time (min);Signal"), ("pl", "Wavelength (nm);Intensity"),
                                          ("raman", "Raman shift (cm-1);Intensity"), ("cd", "Wavelength (nm);CD (mdeg)"),
                                          ("cv", "E (V);I (A)"), ("epr", "Field (mT);Signal"),
                                          ("thermal", "Temperature (°C);Mass (%)"), ("decay", "t (ns);Counts")])
def test_abbildung_je_methode(tmp_path, app, method, head):
    import pyqtgraph as pg

    from peakwerk import abbildung

    x = np.linspace(30, 800, 900)
    y = 100 - 40 / (1 + np.exp(-(x - 400) / 20))
    f = tmp_path / f"{method}.csv"
    f.write_text(head + "\n" + "".join(f"{a:.3f};{b:.4f}\n" for a, b in zip(x, y)), encoding="utf-8")
    png = projektbericht.figure(pg.PlotWidget(), abbildung.Stil(dpi=100), method, str(f),
                                series.fill({"template": {}})["template"][method], None)
    assert png.startswith(b"\x89PNG")


def test_ausduennen_behaelt_spitzen():
    x = np.arange(65536.0)
    y = np.zeros_like(x)
    y[[7, 30001, 65535]] = 5.0, -3.0, 9.0
    a, b = projektbericht.thin(x, y)
    assert len(a) < 8000 and {7.0, 30001.0, 65535.0} <= set(a) and b.max() == 9 and b.min() == -3 and np.all(np.diff(a) > 0)


def test_strichspektrum_verbindet_peaks_nicht(tmp_path, app, monkeypatch):
    import pyqtgraph as pg

    from peakwerk import abbildung

    f = tmp_path / "ms.csv"
    f.write_text("100,50\n150,100\n200,20\n", encoding="utf-8")
    drawn = []
    monkeypatch.setattr(abbildung, "rendern", lambda items, *a, **k: drawn.append(items[0].listDataItems()[0].getData()) or b"")
    projektbericht.figure(pg.PlotWidget(), abbildung.Stil(), "ms", str(f), {}, None)
    x, y = drawn[0]
    assert list(x) == [100, 100, 100, 150, 150, 150, 200, 200, 200] and list(y) == [0, 50, 0, 0, 100, 0, 0, 20, 0]
