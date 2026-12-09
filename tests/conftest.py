from PySide6 import QtCore

# Bibliotheken und eingefügte IR-Daten landen im Test in Qts Testordner, nicht im echten Benutzerdatenordner
QtCore.QStandardPaths.setTestModeEnabled(True)

# Einstellungen (zuletzt geöffnet, Seitenleisten) in eine Wegwerfdatei statt in die Registry des Nutzers
_ini = __import__("tempfile").mkdtemp(prefix="aprogram_settings_")
QtCore.QSettings.setDefaultFormat(QtCore.QSettings.Format.IniFormat)
QtCore.QSettings.setPath(QtCore.QSettings.Format.IniFormat, QtCore.QSettings.Scope.UserScope, _ini)


def pytest_collection_modifyitems(items):
    """Tests, die das ganze Hauptfenster bauen, sind langsam (je 5–70 s): Markierung „slow“, damit
    `pytest -m "not slow"` zwischendurch in wenigen Minuten läuft. Vor jedem Commit trotzdem alle."""
    import inspect

    import pytest

    for item in items:
        fn = getattr(item, "function", None)
        if fn is not None and "MainWindow(" in inspect.getsource(fn):
            item.add_marker(pytest.mark.slow)
