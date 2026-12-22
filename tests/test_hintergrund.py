"""ui.background: keine zyklische Speicherbereinigung im Faden (sie gab dort Qt-Objekte frei und blockierte)."""
import gc
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6 import QtCore, QtTest, QtWidgets  # noqa: E402

from peakwerk import ui  # noqa: E402


def wait_for(cond):
    for _ in range(250):
        if cond():
            break
        QtTest.QTest.qWait(20)
    return cond()


def test_bereinigung_ruht_im_faden_und_ergebnis_kommt_im_oberflaechenfaden():
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    owner, got = QtCore.QObject(), []
    ui.background(owner, gc.isenabled, got.append)
    ui.background(owner, lambda: 1 / 0, got.append)
    assert wait_for(lambda: len(got) == 2)
    assert False in got and any(isinstance(r, ZeroDivisionError) for r in got)
    assert gc.isenabled()


def test_geloeschter_besitzer_bekommt_nichts():
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    owner, got = QtCore.QObject(), []
    ui.background(owner, lambda: 1, got.append)
    owner.deleteLater()
    QtWidgets.QApplication.sendPostedEvents(None, QtCore.QEvent.Type.DeferredDelete)
    assert wait_for(gc.isenabled) and not got


def test_ordner_suchlauf_ruht_die_bereinigung():
    from peakwerk.ordner_view import Job

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    job = Job(None, lambda cancel: gc.isenabled())
    job.start()
    assert wait_for(gc.isenabled) and job.wait() and job.result is False


def test_kein_faden_ohne_when_finished():
    """Jeder Fadenstart im Programm muss die Bereinigung anhalten, sonst kann es hängen."""
    from pathlib import Path

    for path in Path(ui.__file__).parent.rglob("*.py"):
        text = path.read_text(encoding="utf-8")
        starts = text.count("threading.Thread(") + text.count("(QtCore.QThread)")
        assert "vendor" in path.parts or text.count("when_finished(") >= starts, path
