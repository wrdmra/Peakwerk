"""Berichte bei englischer Oberfläche: keine typischen deutschen Wörter."""
import os
import re
from pathlib import Path

import pytest
from PySide6 import QtWidgets

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from peakwerk import i18n, series, ui  # noqa: E402

DATA = Path(__file__).parent / "data"
DEUTSCH = re.compile(r"[äöüÄÖÜß]|\b(und|oder|der|die|das|mit|nicht|keine?|Erstellt|Experimentalteil|Banden|Reflexe|Gruppen?|"
                     r"Probe|Datei|fehlt|Lösungsmittel|Ergebnis|Zuordnung|Referenz|Spektrum|Typ|Gesamtprüfung)\b")


def pruefen(text):
    hits = [line for line in text.splitlines() if DEUTSCH.search(line)]
    assert not hits, "\n".join(hits[:20])


@pytest.fixture
def englisch(monkeypatch):
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    monkeypatch.setattr(i18n, "LANG", "en")
    monkeypatch.setattr(i18n, "set_language", lambda code: None)
    i18n._templates.cache_clear()
    texts = []
    original = ui.save_pdf
    monkeypatch.setattr(ui, "save_pdf", lambda doc, path: (texts.append(doc.toPlainText()), original(doc, path)))
    yield texts
    i18n._templates.cache_clear()


def test_messreihe(tmp_path, englisch):
    root = tmp_path / "messungen"
    (root / "A").mkdir(parents=True)
    data = series.new()
    data["samples"] = series.scan(root)
    data["samples"][0]["results"] = {
        "uv": {"bands": [(254.0, 1.0)], "gap": 4.5},
        "thermal": {"kind": "TGA", "td5": 120.0, "steps": [(0, 0, 0, 150.0, 10.0)], "residue": 1.0, "t_end": 600.0},
        "ir": {"groups": [("Carbonsäure", 0.9)], "bands": [1710]},
        "xrd": {"reflexes": [(20.0, 1.0, 100.0)]},
    }
    html = series.write_reports(data, tmp_path / "html")[0].read_text(encoding="utf-8")
    pruefen(re.sub(r"<[^>]+>", "\n", html))
    for name in ("vergleich.csv", "messdateien.csv"):
        pruefen((tmp_path / "html" / name).read_text(encoding="utf-8-sig").replace(";", "\n"))


@pytest.mark.slow
def test_methodenberichte(tmp_path, englisch):
    from peakwerk.app import MainWindow

    w = MainWindow()
    w.open_path(DATA / "ibuprofen_1h")
    w.open_path(DATA / "ir" / "aceton.jdx")
    w.open_path(DATA / "cif" / "sucrose.cif")
    w.open_path(DATA / "ms" / "ethylbenzene_ei.jdx")
    written = 0
    for view in w.views:
        if (getattr(view, "path", None) or getattr(view, "ds", None)) and hasattr(view, "write_pdf"):
            view.write_pdf(tmp_path / f"{written}.pdf")
            written += 1
    assert written >= 4
    assert w.sample_report(tmp_path / "probe.pdf")
    for text in englisch:
        pruefen(text)
