"""Bedienkomfort im Hauptfenster: zuletzt geöffnet, Ablegen, Fehlerprotokoll, Update-Hinweis (ohne Netz)."""
import sys
import threading
from pathlib import Path

from PySide6 import QtCore, QtWidgets

from peakwerk import app


def _qapp():
    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


def test_versionsvergleich():
    assert app.version_newer("v3.6.1", "3.6.0")
    assert app.version_newer("4.0", "3.9.9")
    assert not app.version_newer("v3.6.0", "3.6.0")
    assert not app.version_newer("3.5.9", "3.6.0")
    assert not app.version_newer("latest", "3.6.0")


def test_zuletzt_ueberspringt_fehlende_und_begrenzt(tmp_path):
    _qapp()
    w = app.MainWindow()
    files = []
    for i in range(12):
        f = tmp_path / f"p{i}.csv"
        f.write_text("1,2\n")
        files.append(f)
        w._remember(f)
    assert len(app.settings().value("recent", [], list)) == 10
    files[-1].unlink()
    w._fill_recent()
    names = [a.text() for a in w.recent_menu.actions()]
    assert len(names) == 9 and str(files[-1].resolve()) not in names


def test_ablegen_oeffnet_alle_pfade(tmp_path):
    _qapp()
    w = app.MainWindow()
    opened = []
    w.open_path = opened.append
    mime = QtCore.QMimeData()
    mime.setUrls([QtCore.QUrl.fromLocalFile(str(tmp_path / "a.cif")), QtCore.QUrl.fromLocalFile(str(tmp_path))])
    w.open_paths(w._dropped(mime))
    assert opened == [tmp_path / "a.cif", tmp_path]


def test_fehlerprotokoll(tmp_path, monkeypatch):
    log = tmp_path / "x" / "fehler.log"
    monkeypatch.setattr(app, "error_log_path", lambda: log)
    seen = []
    hook = app.logging_hook(lambda *a: seen.append(a[1]))
    try:
        raise ValueError("kaputt")
    except ValueError:
        hook(*sys.exc_info())
    text = log.read_text(encoding="utf-8")
    assert "ValueError: kaputt" in text and text.startswith("[20") and len(seen) == 1
    monkeypatch.setattr(app, "LOG_LIMIT", 300)
    for _ in range(5):
        app.log_error("z" * 200)
    assert log.stat().st_size <= 300


def test_update_hinweis_einmal_pro_tag(monkeypatch):
    _qapp()
    w = app.MainWindow()
    calls = []
    done = threading.Event()

    def fetch():
        calls.append(1)
        done.set()
        return ("v99.0.0", "https://example.invalid/r")

    got = []
    w.update_found.connect(lambda t, u: got.append((t, u)))
    app.settings().setValue("update/check", True)
    app.settings().setValue("update/last", "")
    w.start_update_check(fetch)
    assert done.wait(3)
    w.start_update_check(fetch)  # am selben Tag nicht noch einmal
    for _ in range(50):
        QtWidgets.QApplication.processEvents()
        if got:
            break
        QtCore.QThread.msleep(20)
    assert calls == [1] and got == [("v99.0.0", "https://example.invalid/r")]


def test_update_abgeschaltet(monkeypatch):
    _qapp()
    w = app.MainWindow()
    app.settings().setValue("update/check", False)
    app.settings().setValue("update/last", "")
    w.start_update_check(lambda: (_ for _ in ()).throw(AssertionError("kein Netz erwartet")))
    assert app.settings().value("update/last", "", str) == ""
    app.settings().setValue("update/check", True)
