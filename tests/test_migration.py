from pathlib import Path

from PySide6 import QtCore

from peakwerk.migration import migrate_dir, migrate_settings


def _ini(tmp_path, name):
    return QtCore.QSettings(str(tmp_path / f"{name}.ini"), QtCore.QSettings.Format.IniFormat)


def test_settings_werden_einmal_uebernommen(tmp_path):
    alt, neu = _ini(tmp_path, "alt"), _ini(tmp_path, "neu")
    alt.setValue("ordner/zuletzt", "C:/x")
    alt.setValue("a", 1)
    alt.sync()
    assert migrate_settings(neu, alt) == 2
    assert neu.value("ordner/zuletzt") == "C:/x" and alt.value("a") == 1
    neu.setValue("a", 5)
    assert migrate_settings(neu, alt) == 0  # neu nicht leer: nichts überschreiben
    assert neu.value("a") == 5


def test_ordner_wird_kopiert_alt_bleibt(tmp_path):
    alt, neu = tmp_path / "aprogram", tmp_path / "peakwerk"
    (alt / "sub").mkdir(parents=True)
    (alt / "sub" / "d.json").write_text("{}")
    assert migrate_dir(neu, alt)
    assert (neu / "sub" / "d.json").read_text() == "{}" and (alt / "sub" / "d.json").exists()
    (alt / "neu.txt").write_text("x")
    assert not migrate_dir(neu, alt) and not (neu / "neu.txt").exists()  # neu existiert: unberührt


def test_ordner_fehlt_oder_fehler(tmp_path, monkeypatch):
    assert not migrate_dir(tmp_path / "n", tmp_path / "gibtsnicht")
    (tmp_path / "a").mkdir()
    monkeypatch.setattr("shutil.copytree", lambda *a, **k: (_ for _ in ()).throw(OSError("voll")))
    assert not migrate_dir(tmp_path / "n", tmp_path / "a") and (tmp_path / "a").exists()
