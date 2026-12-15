"""Einmalige Übernahme von Einstellungen und Benutzerdaten aus der Zeit, als das Programm noch „aprogram“ hieß."""

from __future__ import annotations

import logging
import shutil
from pathlib import Path

from PySide6 import QtCore

ALT = "aprogram"
NEU = "peakwerk"
log = logging.getLogger(__name__)


def migrate_settings(neu: QtCore.QSettings, alt: QtCore.QSettings) -> int:
    """Kopiert alle Schlüssel, wenn neu noch leer ist. Alt bleibt unverändert. Gibt die Zahl kopierter Schlüssel zurück."""
    if neu.allKeys():
        return 0
    keys = alt.allKeys()
    for k in keys:
        neu.setValue(k, alt.value(k))
    neu.sync()
    return len(keys)


def migrate_dir(neu: Path, alt: Path) -> bool:
    """Kopiert den alten Benutzerdatenordner, wenn der neue fehlt. Löscht nie etwas; Fehler werden nur protokolliert."""
    if neu.exists() or not alt.is_dir():
        return False
    try:
        shutil.copytree(alt, neu)
    except OSError as e:
        log.warning("Benutzerdaten aus %s nicht übernommen: %s", alt, e)
        return False
    return True


def migrate_from_aprogram() -> None:
    """Beim Start (nicht im Testmodus): QSettings und Benutzerdatenordner von aprogram nach peakwerk übernehmen."""
    try:
        fmt, scope = QtCore.QSettings.defaultFormat(), QtCore.QSettings.Scope.UserScope
        migrate_settings(QtCore.QSettings(fmt, scope, NEU, NEU), QtCore.QSettings(fmt, scope, ALT, ALT))
        neu = Path(QtCore.QStandardPaths.writableLocation(QtCore.QStandardPaths.StandardLocation.AppDataLocation))
        migrate_dir(neu, Path(*[ALT if p == NEU else p for p in neu.parts]))
    except Exception as e:  # nie am Start scheitern
        log.warning("Übernahme aus aprogram fehlgeschlagen: %s", e)
