import peakwerk  # noqa: F401 - zuerst: begrenzt die BLAS-Threads vor dem numpy-Import
import pytest
from PySide6 import QtCore, QtWidgets

# Bibliotheken und eingefügte IR-Daten landen im Test in Qts Testordner, nicht im echten Benutzerdatenordner
QtCore.QStandardPaths.setTestModeEnabled(True)

# Einstellungen (zuletzt geöffnet, Seitenleisten) in eine Wegwerfdatei statt in die Registry des Nutzers
_ini = __import__("tempfile").mkdtemp(prefix="peakwerk_settings_")
QtCore.QSettings.setDefaultFormat(QtCore.QSettings.Format.IniFormat)
QtCore.QSettings.setPath(QtCore.QSettings.Format.IniFormat, QtCore.QSettings.Scope.UserScope, _ini)


_windows = []  # in diesem Test gebaute Hauptfenster


def _track(init):
    def wrapped(self, *args, **kwargs):
        init(self, *args, **kwargs)
        _windows.append(self)
    return wrapped


@pytest.fixture(autouse=True)
def cleanup_windows(monkeypatch):
    """Alte Hauptfenster filtern sonst auch die Ereignisse aller späteren Tests. Nicht über
    ``app.topLevelWidgets()``: die Liste kann bereits freigegebene Fenster enthalten (z. B. Menüs von
    pyqtgraph), und PySide stürzt beim Einpacken ab (0xc0000374 unter Windows, SIGSEGV unter Linux)."""
    from shiboken6 import isValid

    from peakwerk.app import MainWindow

    monkeypatch.setattr(MainWindow, "__init__", _track(MainWindow.__init__))
    yield
    app = QtWidgets.QApplication.instance()
    while _windows:
        w = _windows.pop()
        if isValid(w):
            w.deleteLater()
    if app is not None:
        app.sendPostedEvents(None, QtCore.QEvent.Type.DeferredDelete)


def pytest_collection_modifyitems(items):
    """Tests, die das ganze Hauptfenster bauen, sind langsam (je 5–70 s): Markierung „slow“, damit
    `pytest -m "not slow"` zwischendurch in wenigen Minuten läuft. Vor jedem Commit trotzdem alle."""
    import inspect

    for item in items:
        fn = getattr(item, "function", None)
        if fn is not None and "MainWindow(" in inspect.getsource(fn):
            item.add_marker(pytest.mark.slow)


def pytest_sessionfinish():
    """Qt „offscreen“ stürzt beim Beenden ab, wenn noch eigene Daten in der Zwischenablage liegen (Windows nicht)."""
    from PySide6 import QtWidgets

    if app := QtWidgets.QApplication.instance():
        app.clipboard().clear()
