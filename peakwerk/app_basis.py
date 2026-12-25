"""Von Hauptfenster und seinen Teilen gemeinsam benutzt."""

from __future__ import annotations

import os
from pathlib import Path

from PySide6 import QtCore

from . import ui

SESSION = ".aprog"


def settings() -> QtCore.QSettings:
    return ui.settings()


def available(path: str) -> bool:
    """Gibt es den gemerkten Pfad noch? Netzlaufwerke gelten ungeprüft als vorhanden: ein abgeschalteter Server hielte
    das Fenster sonst bei jedem Start und nach jedem Öffnen sekundenlang an."""
    if os.name == "nt":
        import ctypes

        root = os.path.splitdrive(path)[0]
        if root.startswith("\\\\") or ctypes.windll.kernel32.GetDriveTypeW(root + "\\") == 4:  # DRIVE_REMOTE
            return True
    return Path(path).exists()
