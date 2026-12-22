"""X4: Rückgängig in jedem Reiter – zehn Änderungen, ganz zurück und wieder vor, Zahl für Zahl gleich."""
import os
from collections import Counter
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pyqtgraph as pg
import pytest
from PySide6 import QtCore, QtGui, QtWidgets
from PySide6.QtTest import QTest

from test_vergleich_methoden import make

DATA = Path(__file__).parent / "data"
VIEWS = ["nmr", "ir", "ms", "uv", "chrom", "thermal", "xrd", "pl", "cv", "decay", "epr", "raman", "cd", "cif", "dls",
         "dc", "mol"]


@pytest.fixture
def window():
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk.app import MainWindow

    w = MainWindow()
    w._ask_temp = lambda: "keep"
    return w


def _xy(path, x, y, sep=";"):
    path.write_text("".join(f"{a:.6g}{sep}{b:.8g}\n" for a, b in zip(x, y)), encoding="utf-8")
    return path


def _g(x, mu, s):
    return np.exp(-0.5 * ((x - mu) / s) ** 2)


def _file(name, tmp) -> Path | None:
    if name in ("xrd", "raman", "cd", "chrom", "cv"):
        return make(name, tmp, n=2000)
    if name == "thermal":
        return make("tga", tmp, n=2000)
    x = np.linspace(200, 800, 601)
    if name == "uv":
        return _xy(tmp / "uv.csv", x, 0.8 * _g(x, 420, 25) + 0.3 * _g(x, 280, 15) + 0.01)
    if name == "pl":
        return _xy(tmp / "em.csv", x, 500 * _g(x, 520, 20) + 1)
    if name == "decay":
        t = np.linspace(0, 50, 1000)
        return _xy(tmp / "decay.csv", t, np.round(1000 * np.exp(-t / 6.0) + 5), "\t")
    if name == "dls":
        d = np.logspace(0, 3, 60)
        return _xy(tmp / "dls.csv", d, 100 * _g(np.log10(d), 1.5, 0.15))
    return {"nmr": DATA / "ibuprofen_1h", "ir": DATA / "ir/aceton.jdx", "ms": DATA / "ms", "epr": DATA / "epr",
            "cif": DATA / "cif"}.get(name)


def _load(window, name, tmp):
    i = VIEWS.index(name)
    view = window.views[i]
    window.tabs.setCurrentIndex(i)
    p = _file(name, tmp)
    if name == "nmr" and not (p / "acqus").is_file():
        p = next(a.parent for a in sorted(p.rglob("acqus")))
    if name in ("ms", "epr", "cif"):
        for f in sorted(p.iterdir()):
            view.open_path(f)
            if view.path:
                break
    elif p:
        view.open_path(p)
    if name == "mol":
        view.query.setText("CCO")
    if name == "dc":
        view.analyse()
    window.history.commit()
    return view


def _numbers(a):
    return None if a is None else np.asarray(a, float).round(9).tobytes()


def _result(view, state):
    """Zustand, alle Tabellen, Beschriftungen und Kurven eines Bereichs."""
    QtWidgets.QApplication.sendPostedEvents(None, QtCore.QEvent.Type.DeferredDelete)  # ersetzte Kennwert-Labels
    out = [repr(state)]
    for t in view.findChildren(QtWidgets.QTableWidget):
        out.append([[(it.text(), it.checkState()) if (it := t.item(r, c)) else None for c in range(t.columnCount())]
                    for r in range(t.rowCount())])
    out.append(sorted(x.text() for x in view.findChildren(QtWidgets.QLabel) if not x.isHidden()))
    for p in view.findChildren(pg.PlotWidget):
        if p.isHidden():
            continue
        out.append([tuple(map(_numbers, c.getData())) for c in p.getPlotItem().listDataItems()
                    if isinstance(c, pg.PlotDataItem)])
    return out


def _mutations(view):
    """Jede Einstellung des Reiters, die man anklicken oder tippen kann."""
    if type(view).__name__ == "MolView":  # wenige Schalter (die Spektrenvorschau wird nicht gespeichert)
        from peakwerk.mol import core

        yield view.numbers.click
        for smiles in ("CCO", "CCN", "CCCC", "CC(C)O", "c1ccccc1"):
            yield lambda smiles=smiles: view._show(core.parse_local(smiles, "SMILES"))
        return
    for w in view.findChildren(QtWidgets.QWidget):
        if isinstance(w, (QtWidgets.QDoubleSpinBox, QtWidgets.QSpinBox)):
            def spin(w=w):
                v = w.value()
                w.setValue(v + w.singleStep())
                if w.value() == v:
                    w.setValue(v - w.singleStep())
            yield spin
        elif isinstance(w, QtWidgets.QCheckBox):
            yield lambda w=w: w.click() if w.isEnabled() else None
        elif isinstance(w, QtWidgets.QComboBox):
            def combo(w=w):
                if w.isEnabled() and w.count() > 1:
                    w.setCurrentIndex((w.currentIndex() + 1) % w.count())
                    w.activated.emit(w.currentIndex())
            yield combo
        elif (isinstance(w, QtWidgets.QLineEdit) and not w.isReadOnly()
              and not isinstance(w.parentWidget(), (QtWidgets.QAbstractSpinBox, QtWidgets.QComboBox))):
            def text(w=w):
                w.setText("CCO" if w.text() != "CCO" else "CCN")
                w.editingFinished.emit()
            yield text


def _run(history, name, mutations, snapshot, count=10):
    """``count`` Änderungen, ganz zurück und wieder vor; jeder Zwischenstand muss genau wiederkommen."""
    stack = history.stack(name)
    states = [snapshot()]
    base = len(stack._done)
    rounds = list(mutations) * 4
    assert rounds, "nichts zu ändern"
    for change in rounds:
        before = len(stack._done)
        change()
        history.commit()
        if len(stack._done) > before:
            states.append(snapshot())
        if len(states) > count:
            break
    n = len(states) - 1
    assert n == count, f"nur {n} Schritte möglich"
    for k in range(n - 1, -1, -1):
        history.step(False, name)
        assert not _diff(snapshot(), states[k]), f"zurück auf Stand {k} " + repr(_diff(snapshot(), states[k])[:4])
    assert len(stack._done) == base
    for k in range(1, n + 1):
        history.step(True, name)
        assert not _diff(snapshot(), states[k]), f"wieder vor auf Stand {k} " + repr(_diff(snapshot(), states[k])[:4])


@pytest.mark.parametrize("name", VIEWS)
def test_reiter(window, tmp_path, name):
    view = _load(window, name, tmp_path)
    if name not in ("dc", "mol", "nmr"):
        assert view.path, "Beispieldatei nicht geladen"
    _run(window.history, str(VIEWS.index(name)), _mutations(view), lambda: _result(view, view.state() if name != "nmr"
                                                                                   else window._state()))


def _diff(a, b, at=""):
    if type(a) is type(b) and isinstance(a, list) and len(a) == len(b):
        return [d for i, (x, y) in enumerate(zip(a, b)) for d in _diff(x, y, f"{at}.{i}")]
    if a == b:
        return []
    if isinstance(a, list) and isinstance(b, list):
        ca, cb = Counter(map(repr, a)), Counter(map(repr, b))
        return [f"{at}: nur jetzt {list((ca - cb).elements())[:3]} / nur erwartet {list((cb - ca).elements())[:3]}"]
    if isinstance(a, str) and at == ".0":
        i = next(i for i, (x, y) in enumerate(zip(a, b)) if x != y) if any(x != y for x, y in zip(a, b)) else len(a)
        return [f"{at}: {a[max(0, i - 60):i + 60]} / {b[max(0, i - 60):i + 60]}"]
    return [f"{at}: {str(a)[:80]} / {str(b)[:80]}"]


def test_vergleich(window, tmp_path):
    window.compare("uv", [_file("uv", tmp_path), _xy(tmp_path / "uv2.csv", np.arange(200, 801.0),
                                                     0.5 * _g(np.arange(200, 801.0), 450, 30) + 0.01)])
    window.history.commit()
    dlg = window._vergleich_dialog
    view = dlg.tabs.widget(0)

    def snapshot():
        return _result(dlg.tabs.widget(0), window.vergleich)

    def rename(i, name):
        dlg.tabs.widget(0).list.item(i).setText(name)

    def check(i):
        item = dlg.tabs.widget(0).list.item(i)
        on = item.checkState() == QtCore.Qt.CheckState.Checked
        item.setCheckState(QtCore.Qt.CheckState.Unchecked if on else QtCore.Qt.CheckState.Checked)

    changes = [lambda: rename(0, "A"), lambda: rename(1, "B"), lambda: check(1), lambda: check(1),
               lambda: view.norm.setCurrentIndex(1), lambda: view.offset.setValue(20), lambda: view.offset.setValue(40),
               lambda: view.norm.setCurrentIndex(2), lambda: view.at.setValue(420), lambda: rename(0, "C"),
               lambda: view.offset.setValue(10)]
    _run(window.history, "vergleich", changes[:10], snapshot)


def test_messreihe(window, tmp_path):
    window.series["samples"] = [{"name": f"P{i}", "files": {}, "results": {}} for i in range(4)]
    dlg = window.series_dialog()
    dlg.refresh()
    window.history.rebase()

    def pick(*rows):
        dlg.table.clearSelection()
        dlg.table.setCurrentCell(rows[0], 0)
        for r in rows:
            for c in range(dlg.table.columnCount()):
                if item := dlg.table.item(r, c):
                    item.setSelected(True)

    def do(rows, call):
        return lambda: (pick(*rows), call())

    changes = [do((0,), dlg.toggle_excluded), do((1,), dlg.set_reference),
               do((0, 1), lambda: dlg.group_selected(name="G")), do((2,), dlg.toggle_excluded),
               do((2, 3), lambda: dlg.group_selected(name="H")), do((2,), dlg.set_reference),
               do((0,), dlg.ungroup_selected), do((3,), dlg.toggle_excluded),
               do((0, 1), lambda: dlg.set_sample_amounts(values=(2.0, 0.5))),
               do((2,), lambda: dlg.set_sample_amounts(values=(3.0, 0.1)))]
    _run(window.history, "series", changes, lambda: _result(dlg, window.series))


def test_blatt(window, tmp_path):
    window.nanoparticle_sheet()
    window._blatt_dialog.set_file("uv", _file("uv", tmp_path))
    window.history.commit()

    def dlg():
        return window._blatt_dialog

    changes = [lambda: dlg().name.setText("Probe 1") or dlg().name.editingFinished.emit(),
               lambda: dlg().tauc.setCurrentIndex(1), lambda: dlg().path_cm.setValue(0.5),
               lambda: dlg().exciton.setValue(400), lambda: dlg().material.setCurrentIndex(1),
               lambda: dlg().clear("uv"), lambda: dlg().set_file("uv", _file("uv", tmp_path)),
               lambda: dlg().path_cm.setValue(0.2), lambda: dlg().exciton.setValue(430),
               lambda: dlg().tauc.setCurrentIndex(0)]
    _run(window.history, "blatt", changes, lambda: _result(dlg(), window.blatt))


def test_laden_leert_nur_diesen_reiter_und_sitzung_ist_kein_schritt(window, tmp_path):
    from peakwerk import session

    uv, raman = _load(window, "uv", tmp_path), _load(window, "raman", tmp_path)
    h = window.history
    uv.lo.setValue(250)
    raman.lo.setValue(150)
    h.commit()
    assert uv.undo_stack.can_undo and raman.undo_stack.can_undo
    uv.open_path(_xy(tmp_path / "neu.csv", np.arange(200, 801.0), np.ones(601)))
    h.commit()
    assert not uv.undo_stack.can_undo and raman.undo_stack.can_undo
    f = tmp_path / "s.aprog"
    session.save(window, f)
    window._saved = window._state()
    assert window.load(f)
    window.history.commit()
    assert not any(r.stack.can_undo or r.stack.can_redo for r in window.history.recorders.values())
    assert not window.changed()


def test_nie_fremde_messung_und_keine_meldung(window, tmp_path, monkeypatch):
    boxes = []
    for name in ("warning", "information", "question", "critical"):
        monkeypatch.setattr(QtWidgets.QMessageBox, name, lambda *a, **k: boxes.append(a))
    view = _load(window, "uv", tmp_path)
    h = window.history
    view.lo.setValue(250)
    h.commit()
    (tmp_path / "uv.csv").unlink()
    h.step(False, "3")
    assert view.lo.value() == 200 and len(view.x)
    h.step(True, "3")
    other = _xy(tmp_path / "andere.csv", np.arange(200, 801.0), np.ones(601))
    view.open_path(other)  # ohne Eingabeereignis: noch nicht als Laden bemerkt
    view.undo_stack.undo()  # Knopf im Reiter, direkt am Stapel
    assert view.path == other and view.y.max() == 1
    assert not boxes


def test_ungespeichert_menue_zahlenfeld(window, tmp_path):
    view = _load(window, "uv", tmp_path)
    before = (tmp_path / "uv.csv").read_bytes()
    window._saved = window._state()
    view.lo.setValue(250)
    window.history.commit()
    assert window.changed()
    window._edit_menu()
    assert window.undo_action.text() == "Rückgängig: Änderung" and window.redo_action.text() == "Wiederholen"
    window.undo_action.trigger()
    assert not window.changed() and view.lo.value() == 200
    window._edit_menu()
    assert window.redo_action.text() == "Wiederholen: Änderung"
    assert (tmp_path / "uv.csv").read_bytes() == before


def test_tasten_ziehen_und_textfeld(window, tmp_path):
    """Echte Ereignisse: eine Folge am Zahlenfeld = ein Schritt; im Textfeld gehört Strg+Z dem Textfeld."""
    view = _load(window, "uv", tmp_path)
    window.show()
    window.activateWindow()
    QtWidgets.QApplication.processEvents()
    ctrl = QtCore.Qt.KeyboardModifier.ControlModifier
    Z = QtCore.Qt.Key.Key_Z
    view.lo.setFocus()
    for _ in range(3):
        QTest.keyClick(view.lo, QtCore.Qt.Key.Key_Up)
        window.history.commit()
    assert view.lo.value() == 203 and len(view.undo_stack._done) == 1
    window._edit_menu()
    assert window.undo_action.text() != "Rückgängig: Änderung"  # nennt die Beschriftung des Felds
    QTest.keyClick(view.lo, Z, ctrl)  # Zahlenfeld ohne eigenen Textschritt: Reiter
    QTest.keyRelease(view.lo, QtCore.Qt.Key.Key_Control)
    assert view.lo.value() == 200
    view.formula.setFocus()
    QTest.keyClicks(view.formula, "C6H6")
    window.history.commit()
    steps = len(view.undo_stack._done)
    assert view.formula.isUndoAvailable()
    QTest.keyClick(view.formula, Z, ctrl)
    QTest.keyRelease(view.formula, QtCore.Qt.Key.Key_Control)
    assert view.formula.text() != "C6H6" and len(view.undo_stack._done) == steps  # Textfeld, nicht Reiter
    window.tabs.setFocus()
    QTest.keyClick(window, Z, ctrl)
    QTest.keyRelease(window, QtCore.Qt.Key.Key_Control)
    assert view.formula.text() == ""


def test_nmr_gemischt_mit_phase(window, tmp_path):
    """Integrale (eigener Befehl), Phase und Referenzierung liegen in einer Reihenfolge."""
    view = _load(window, "nmr", tmp_path)
    h = window.history
    ds = view.ds

    def shot():
        return (window._state(), view.ds.spec.real.tobytes(), view.ds.spec.ppm.tobytes())

    states = [shot()]
    with view._edit("Integrale automatisch"):
        ds.integrals = [[1.0, 1.5, 3.0]]
        view.redraw()
    h.commit()
    states.append(shot())
    ds.spec.ph0 += 15
    ds.spec.update()
    view._refresh_values()
    h.commit()
    states.append(shot())
    with view._edit("Kalibrierung"):
        ds.calibrated = 2.0
    h.commit()
    states.append(shot())
    view.q["ns"].setValue(view.q["ns"].value() + 1) if "ns" in view.q else view.q_purity.setValue(90)
    h.commit()
    states.append(shot())
    for k in range(len(states) - 2, -1, -1):
        h.step(False, "0")
        now = shot()
        assert now[1:] == states[k][1:], k
        assert not [(x, y) for x, y in zip(now[0]["nmr"], states[k][0]["nmr"]) for x, y in [(
            {n: v for n, v in x.items() if y[n] != v}, {n: v for n, v in y.items() if x[n] != v})] if x], k
        assert now[0] == states[k][0], k
    for k in range(1, len(states)):
        h.step(True, "0")
        assert shot() == states[k], k


def test_stapel_ist_begrenzt():
    from peakwerk import undo

    s = undo.UndoStack()
    for _ in range(150):
        s.append(lambda: None, lambda: None, "x", 10)
    assert len(s._done) == undo.LIMIT
    for _ in range(5):
        s.append(lambda: None, lambda: None, "x", undo.MAX_BYTES // 2)
    assert 1 <= len(s._done) <= 2


@pytest.mark.parametrize("kind", [QtWidgets.QLineEdit, QtWidgets.QPlainTextEdit])
def test_strg_z_im_textfeld_ohne_eigenen_schritt_gilt_dem_reiter(kind):
    from PySide6 import QtCore, QtGui

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk.history import History

    field = kind()
    key = lambda: QtGui.QKeyEvent(QtCore.QEvent.Type.ShortcutOverride, QtCore.Qt.Key.Key_Z,  # noqa: E731
                                  QtCore.Qt.KeyboardModifier.ControlModifier)
    assert History.watch(None, field, key())  # nichts getippt: Feld bekommt Strg+Z nicht
    field.insert("abc") if kind is QtWidgets.QLineEdit else field.insertPlainText("abc")
    assert not History.watch(None, field, key())
