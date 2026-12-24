"""Bedienkomfort im Hauptfenster: zuletzt geöffnet, Ablegen, Fehlerprotokoll, Update-Hinweis (ohne Netz)."""
import hashlib
import io
import json
import sys
import threading
from pathlib import Path

import pytest
from PySide6 import QtCore, QtWidgets

from peakwerk import app, update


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


def _release(monkeypatch, data=b"setup" * 200_000, digest=None, name="peakwerk-setup.exe", host=update.DOWNLOADS):
    """GitHub ohne Netz: Release-Angaben und Datei."""
    asset = {"name": name, "size": len(data), "browser_download_url": host + "v99.0.0/peakwerk-setup.exe",
             "digest": "sha256:" + (digest or hashlib.sha256(data).hexdigest())}
    release = json.dumps({"tag_name": "v99.0.0", "html_url": "https://example.invalid/r", "assets": [asset]}).encode()
    monkeypatch.setattr("urllib.request.urlopen",
                        lambda req, timeout: io.BytesIO(release if req.full_url == update.RELEASES_API else data))
    return data


def test_update_laden_und_pruefen(monkeypatch, tmp_path):
    data = _release(monkeypatch)
    seen = []
    setup = update.download(tmp_path / "neu", lambda n, total: seen.append((n, total)) or True)
    assert setup.read_bytes() == data and seen[-1] == (len(data), len(data)) and len(seen) > 1
    assert [f.name for f in setup.parent.iterdir()] == ["peakwerk-setup.exe"]
    assert update.download(tmp_path / "ab", lambda *_: False) is None  # abgebrochen: nichts bleibt liegen
    for bad in ({"digest": "0" * 64}, {"name": "anderes.exe"}, {"host": "https://example.invalid/"}):
        _release(monkeypatch, **bad)
        with pytest.raises(ValueError):
            update.download(tmp_path / "ab", lambda *_: True)
    assert not list((tmp_path / "ab").iterdir())


@pytest.mark.parametrize("save", [True, False])
def test_update_installieren(monkeypatch, tmp_path, save):
    """Laden, nach ungespeicherter Arbeit fragen, Installation starten, schließen; „Abbrechen“ lässt alles, wie es ist."""
    _qapp()
    _release(monkeypatch)
    monkeypatch.setattr(update, "installable", lambda: True)
    monkeypatch.setattr(QtCore.QStandardPaths, "writableLocation", lambda *_: str(tmp_path))
    started, asked = [], []
    monkeypatch.setattr(update, "install", started.append)
    w = app.MainWindow()
    w.show()
    w._confirm_changes = lambda q: asked.append(q) or save
    w._show_update("v99.0.0", "https://example.invalid/r")
    w._show_update("v99.0.0", "https://example.invalid/r")
    assert len([b for b in w.findChildren(QtWidgets.QPushButton) if b.text() == "Jetzt installieren"]) == 1
    w._update_button.click()
    for _ in range(200):
        QtWidgets.QApplication.processEvents()
        if asked and (not save or not w.isVisible()):
            break
        QtCore.QThread.msleep(20)
    assert asked == ["Vor dem Update speichern?"]
    assert started == ([tmp_path / "Update" / "peakwerk-setup.exe"] if save else [])
    assert w.isVisible() is not save
    w._confirm_changes = lambda q: True
    w.close()


def test_update_nur_in_installierter_fassung(monkeypatch, tmp_path):
    assert not update.installable()  # Quelltext
    monkeypatch.setattr(sys, "platform", "win32")
    monkeypatch.setattr(sys, "frozen", True, raising=False)
    monkeypatch.setattr(sys, "executable", str(tmp_path / "peakwerk.exe"))
    assert not update.installable()  # Zip-Ordner
    (tmp_path / "unins000.exe").touch()
    assert update.installable()


@pytest.mark.parametrize("found, text", [(None, "nicht prüfen"), (("v0.1", "x"), "neueste Version"), (("v99.0.0", "x"), "v99.0.0")])
def test_update_von_hand_suchen(monkeypatch, found, text):
    _qapp()
    shown = []
    for name in ("warning", "information"):
        monkeypatch.setattr(QtWidgets.QMessageBox, name, lambda parent, title, message: shown.append(message))
    w = app.MainWindow()
    w.check_update(lambda: found)
    for _ in range(100):
        QtWidgets.QApplication.processEvents()
        if shown:
            break
        QtCore.QThread.msleep(20)
    assert len(shown) == 1 and text in shown[0]


def test_update_abgeschaltet(monkeypatch):
    _qapp()
    w = app.MainWindow()
    app.settings().setValue("update/check", False)
    app.settings().setValue("update/last", "")
    w.start_update_check(lambda: (_ for _ in ()).throw(AssertionError("kein Netz erwartet")))
    assert app.settings().value("update/last", "", str) == ""
    app.settings().setValue("update/check", True)
