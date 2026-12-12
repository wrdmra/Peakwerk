import pytest
from PySide6 import QtCore, QtWidgets

# Bibliotheken und eingefügte IR-Daten landen im Test in Qts Testordner, nicht im echten Benutzerdatenordner
QtCore.QStandardPaths.setTestModeEnabled(True)

# Einstellungen (zuletzt geöffnet, Seitenleisten) in eine Wegwerfdatei statt in die Registry des Nutzers
_ini = __import__("tempfile").mkdtemp(prefix="aprogram_settings_")
QtCore.QSettings.setDefaultFormat(QtCore.QSettings.Format.IniFormat)
QtCore.QSettings.setPath(QtCore.QSettings.Format.IniFormat, QtCore.QSettings.Scope.UserScope, _ini)


@pytest.fixture(autouse=True)
def cleanup_windows():
    """Alte Hauptfenster filtern sonst auch die Ereignisse aller späteren Tests."""
    yield
    app = QtWidgets.QApplication.instance()
    if app is not None:
        for w in app.topLevelWidgets():
            if isinstance(w, QtWidgets.QMainWindow):
                w.deleteLater()
        app.sendPostedEvents(None, QtCore.QEvent.Type.DeferredDelete)


def pytest_collection_modifyitems(items):
    """Tests, die das ganze Hauptfenster bauen, sind langsam (je 5–70 s): Markierung „slow“, damit
    `pytest -m "not slow"` zwischendurch in wenigen Minuten läuft. Vor jedem Commit trotzdem alle."""
    import inspect

    for item in items:
        fn = getattr(item, "function", None)
        if fn is not None and "MainWindow(" in inspect.getsource(fn):
            item.add_marker(pytest.mark.slow)
