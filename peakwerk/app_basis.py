"""Von Hauptfenster und seinen Teilen gemeinsam benutzt."""

from __future__ import annotations

from PySide6 import QtCore

from . import ui

SESSION = ".aprog"


def settings() -> QtCore.QSettings:
    return ui.settings()
