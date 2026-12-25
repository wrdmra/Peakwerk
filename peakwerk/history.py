"""Rückgängig in jedem Reiter: nach einer Eingabe wird der Zustand (`state()` wie in der Sitzung) verglichen und bei
Änderung als Schritt gemerkt. Zurückgenommen wird im Speicher – die Messdatei wird nicht neu gelesen und nie beschrieben.

Bereiche mit eigenem Stapel: jeder Reiter, „Proben vergleichen“, Messreihe, Nanopartikel-Blatt, Karte.

# shortcut: nur was in `state()` steht (nicht Zoom, Auswahl, Vorschau im Molekül-Reiter); bei Bedarf in `state()` aufnehmen.
# shortcut: Referenzdateien (IR, Fluoreszenz, PXRD) und eine IR-Neuzeichnung lesen beim Zurücknehmen erneut von der
# Platte; wurden sie inzwischen gelöscht, meldet das die Ansicht. Bei Bedarf ebenfalls im Speicher halten."""
from __future__ import annotations

import copy
import json
import time
from pathlib import Path

from PySide6 import QtCore, QtGui, QtWidgets

from . import session, vorlagen_view
from .i18n import tr
from .undo import UndoStack

WAIT = 300  # ms Ruhe nach der letzten Eingabe
MERGE = 1.5  # s: so lange gehören Tasten/Rad am selben Feld zu einem Schritt
# Wechselt eine dieser Angaben, wurde geladen: der Stapel des Bereichs wird geleert
SOURCES = ("path", "ref", "irf", "ex", "reflections")
# Diese Einstellungen stecken in den eingelesenen Werten: dafür liest die Ansicht ihre Datei erneut
REOPEN = ("spectrum", "segment", "correction")
_EXTRA = {i: (key, extras) for i, key, extras in session.METHODS} | {1: ("ir", ("ref",))}
_MERGING = (QtWidgets.QLineEdit, QtWidgets.QAbstractSpinBox, QtWidgets.QAbstractSlider, QtWidgets.QPlainTextEdit)
_TEXT = (QtWidgets.QAbstractSpinBox, QtWidgets.QLineEdit, QtWidgets.QPlainTextEdit, QtWidgets.QTextEdit)
_INPUT = {QtCore.QEvent.Type.MouseButtonRelease, QtCore.QEvent.Type.KeyRelease, QtCore.QEvent.Type.Wheel,
          QtCore.QEvent.Type.Drop}


def _key(value) -> str:
    return json.dumps(value, sort_keys=True, default=repr)


class Recorder:
    """`get()` → (Vergleichswert, Daten), `put(Daten)` stellt sie her."""

    def __init__(self, stack: UndoStack, get, put, sources=lambda sig: None, weight=lambda old, new: 0,
                 after=lambda: None) -> None:
        self.stack, self._get, self._put, self._sources, self.after_step_all = stack, get, put, sources, after
        self.changed = None  # (vorher, nachher) nach dem Laden einer anderen Messung (Vorlagen)
        self._weight = weight  # Bytes, die ein Schritt über den Zustandstext hinaus festhält
        stack.recorder = self
        stack.clear()
        self._origin = (None, 0.0)
        self.rebase()

    def _now(self) -> tuple:
        sig, data = self._get()
        return _key(sig), self._sources(sig), data

    def rebase(self) -> None:
        self.cur = self._now()

    def _apply(self, snap: tuple) -> None:
        now = self._now()
        if now[1] == snap[1] and now[0] != snap[0]:  # nie den Stand einer anderen Messung aufspielen
            self._put(snap[2])

    def _size(self, old: tuple, new: tuple) -> int:
        return len(old[0]) + self._weight(old[2], new[2])

    def wrap(self, do, undo) -> tuple:
        """Befehl eines Reiters (Peaks, Basislinie …): danach auch die Eingaben auf den Stand davor bringen."""
        before, after = self.cur, self._now()
        self.cur, self._origin = after, (None, 0.0)
        if before[1] != after[1]:
            return do, undo, 0
        return (lambda: (do(), self._apply(after))), (lambda: (undo(), self._apply(before))), self._size(before, after)

    def commit(self, text: str, origin=None) -> None:
        new = self._now()
        if new[0] == self.cur[0]:
            return
        before, self.cur = self.cur, new
        if before[1] != new[1]:  # neue Messung: nur dieser Stapel
            self.stack.clear()
            self._origin = (None, 0.0)
            if self.changed:
                self.changed(before, new)
            return
        old, at = self._origin
        now = time.monotonic()
        if origin is not None and origin is old and now - at < MERGE and self.stack.can_undo and not self.stack.can_redo:
            before = self._merged
            self.stack._done.pop()
        self._origin, self._merged = (origin, now), before
        self.stack.append(lambda: self._apply(new), lambda: self._apply(before), text, self._size(before, new))

    def after_step(self) -> None:
        self._origin = (None, 0.0)
        self.after_step_all()


# ------------------------------------------------------------------ Bereiche

def _view(window, i: int, view) -> tuple:
    def get():
        state = view.state()
        extra = copy.deepcopy(view.res) if i == 1 else None  # IR: Auswertung samt Handänderungen
        return state, (copy.deepcopy(state), extra)

    def put(data):
        state, extra = copy.deepcopy(data[0]), copy.deepcopy(data[1])
        now = view.state()
        keep = i < 15 and (all(state.get(k) == now.get(k) for k in REOPEN)
                           # Datei inzwischen weg: lieber die Werte im Speicher behalten als eine Meldung öffnen
                           or not Path(state.get("path") or "").exists())
        if keep:  # Werte liegen im Speicher
            view.open_path = lambda p, *a, **k: setattr(view, "path", p)
        saved = i == 1 and extra is not None
        if saved:  # IR-Auswertung liegt im Schnappschuss: nicht neu rechnen (0,9 s)
            view.analyse = lambda *a, **k: None
        try:
            if i in _EXTRA:
                key_extras = _EXTRA[i][1]
                view.restore(state, *(Path(state[k]) if state.get(k) else None for k in ("path", *key_extras)))
            else:
                view.restore(state)
            if saved:
                view.res = extra
                view.redraw()
                view._render_analysis()
        finally:
            if saved:
                del view.analyse
            if keep:
                del view.open_path

    def sources(sig):
        files = [x if isinstance(x, str) else None for x in map(sig.get, SOURCES)]  # CV: "ref" ist eine Zahl
        return (files, [o.get("path") for o in sig.get("overlays") or []])

    return get, put, sources


def _nmr(window, v) -> tuple:
    from .nmr.view import Dataset

    def get():
        sets = [d for d in v.sets if isinstance(d, Dataset)]
        q = {k: w.value() for k, w in v.q.items()} | {"purity": v.q_purity.value()}
        head = (q, v.smiles.text(), v.sim_struct.isChecked())
        rows = [(d, v._snapshot(d), copy.copy(d.spec), d.lit_text) for d in sets]
        sig = [head, [id(d) for d in v.sets],
               [[s.ph0, s.ph1, s.baseline, float(s.ppm[0]), s.from_fid, s.lb, repr(s.proc), lit,
                 repr({k: x for k, x in snap.items() if k != "match"})] for _, snap, s, lit in rows]]
        return sig, (head, rows)

    def fields(rows):
        for d, snap, spec, lit in rows:
            if d in v.sets:
                for k, x in snap.items():
                    setattr(d, k, x if k == "match" else copy.deepcopy(x))
                d.spec, d.lit_text = copy.copy(spec), lit

    def put(data):
        (q, smiles, sim), rows = data
        fields(rows)
        for k, w in (*v.q.items(), ("purity", v.q_purity)):
            w.setValue(q[k])
        if v.smiles.text() != smiles:
            v.smiles.setText(smiles)
            v._struct_changed()
        v.sim_struct.setChecked(sim)
        if v.ds:
            v._select(v.list.currentRow())  # Drehfelder und Plot nachführen
            fields(rows)  # … die dabei nicht in die Daten zurückschreiben dürfen
            v.redraw(keep=True)

    def weight(old, new):
        held = {id(spec.real) for _, _, spec, _ in old[1]}
        return sum(spec.real.nbytes for _, _, spec, _ in new[1] if id(spec.real) not in held)

    return get, put, lambda sig: sig[1], weight


def _dict(window, name: str, refresh) -> tuple:
    """Vergleich, Messreihe, Blatt: der Zustand ist ein Dictionary am Hauptfenster."""
    def get():
        value = getattr(window, name)
        return value, copy.deepcopy(value)

    def put(data):
        value = getattr(window, name)
        value.clear()
        value.update(copy.deepcopy(data))
        refresh(window)

    return get, put


def _refresh_compare(window) -> None:
    dlg = window._vergleich_dialog
    if not dlg:
        return
    current = dlg.tabs.currentWidget()
    current = current.method if current else None
    caches = {}
    while dlg.tabs.count():
        w = dlg.tabs.widget(0)
        caches[w.method] = w._cache  # nichts neu einlesen
        dlg.tabs.removeTab(0)
        w.hide()
        w.deleteLater()
    from . import vergleich

    for method in vergleich.METHODS:
        if method in window.vergleich:
            old = caches.get(method)
            v = dlg.view(method)
            if old:
                v._cache.update(old)
    for i in range(dlg.tabs.count()):
        if dlg.tabs.widget(i).method == current:
            dlg.tabs.setCurrentIndex(i)


def _refresh_series(window) -> None:
    dlg = getattr(window, "_series", None)
    if dlg:
        dlg.refresh()
        dlg.update_trend_keys()


def _refresh_map(window) -> None:
    if window._karte_dialog:
        window._karte_dialog.restore()


def _refresh_sheet(window) -> None:
    old = window._blatt_dialog
    if not old:
        return
    window._blatt_dialog = None
    visible, geometry = old.isVisible(), old.geometry()
    old.hide()
    old.deleteLater()
    if visible:
        window.nanoparticle_sheet()
        window._blatt_dialog.setGeometry(geometry)
        window._blatt_dialog.activateWindow()


# ------------------------------------------------------------------ Fenster

def describe(w: QtWidgets.QWidget | None) -> str:
    """Beschriftung der Stelle, an der die Eingabe geschah (für den Menüeintrag)."""
    while w is not None and not w.isWindow():
        if isinstance(w, QtWidgets.QAbstractButton) and w.text():
            return w.text().replace("&", "").rstrip(" …:")
        if isinstance(w, QtWidgets.QAbstractItemView):
            return tr("Tabelle")
        if isinstance(w, QtWidgets.QGraphicsView):
            return tr("Bereich im Diagramm")
        parent = w.parentWidget()
        for form in parent.findChildren(QtWidgets.QFormLayout) if parent else ():
            label = form.labelForField(w)
            if isinstance(label, QtWidgets.QLabel) and label.text():
                return label.text().rstrip(" :")
        w = parent
    return tr("Änderung")


class History(QtCore.QObject):
    def __init__(self, window) -> None:
        super().__init__(window)
        self.window = window
        self._origin = None
        self.timer = QtCore.QTimer(self, singleShot=True, interval=WAIT)
        self.timer.timeout.connect(self._timeout)
        self.reset()

    def reset(self) -> None:
        """Neue Reiter (Start, Sitzung geladen): leere Stapel, aktueller Stand als Ausgang."""
        window = self.window
        self.timer.stop()
        self.recorders: dict[str, Recorder] = {}
        for i, view in enumerate(window.views):
            stack = getattr(view, "undo_stack", None) or getattr(view, "baseline_undo", None) or UndoStack()
            view.undo_stack = stack
            parts = _nmr(window, view) if i == 0 else _view(window, i, view)
            self.recorders[str(i)] = Recorder(stack, *parts, after=self.rebase)
            self.recorders[str(i)].changed = lambda a, b, i=i: vorlagen_view.neue_datei(window, i, a, b)
            for s in view.findChildren(QtGui.QShortcut):  # Strg+Z kommt jetzt vom Menü des Fensters
                if s.key().toString() in ("Ctrl+Z", "Ctrl+Y", "Ctrl+Shift+Z"):
                    s.setEnabled(False)
        for name, attr, refresh in (("vergleich", "vergleich", _refresh_compare), ("series", "series", _refresh_series),
                                    ("blatt", "blatt", _refresh_sheet), ("karte", "karte", _refresh_map)):
            self.recorders[name] = Recorder(UndoStack(), *_dict(window, attr, refresh), after=self.rebase)

    def poke(self, obj=None) -> None:
        if isinstance(obj, QtWidgets.QWidget):
            try:
                if self._origin is not None and obj is not self._origin and obj.isAncestorOf(self._origin):
                    return  # dasselbe Ereignis, weitergereicht an die Eltern
            except RuntimeError:  # voriges Widget gelöscht
                pass
            self._origin = obj
        self.timer.start()

    def watch(self, obj, e) -> bool:
        """Aus dem Ereignisfilter des Hauptfensters; True = Ereignis verbraucht."""
        if not isinstance(e, QtCore.QEvent):
            return False
        t = e.type()
        if t in _INPUT:
            if isinstance(obj, QtWidgets.QWidget):
                self.poke(obj)
        elif t == QtCore.QEvent.Type.ShortcutOverride and isinstance(obj, _TEXT):
            edit = obj.findChild(QtWidgets.QLineEdit) if isinstance(obj, QtWidgets.QAbstractSpinBox) else obj
            doc = edit if isinstance(edit, QtWidgets.QLineEdit) else edit.document()
            if (e.matches(QtGui.QKeySequence.StandardKey.Undo) and not doc.isUndoAvailable()
                    or e.matches(QtGui.QKeySequence.StandardKey.Redo) and not doc.isRedoAvailable()):
                e.ignore()  # Feld ohne eigenen Textschritt: Strg+Z gilt dem Reiter
                return True
        return False

    def _timeout(self) -> None:
        if (QtWidgets.QApplication.mouseButtons() != QtCore.Qt.MouseButton.NoButton
                or QtWidgets.QApplication.activeModalWidget() or QtWidgets.QApplication.overrideCursor()):
            self.timer.start()  # Ziehen, Dialog oder Rechnung läuft noch
            return
        self.commit()

    def commit(self) -> None:
        """Ausstehende Änderungen jetzt als Schritt merken."""
        self.timer.stop()
        try:
            origin = self._origin if self._origin is not None else None
            text = describe(origin)
        except RuntimeError:  # Widget inzwischen gelöscht
            origin, text = None, tr("Änderung")
        for r in self.recorders.values():
            r.commit(text, origin if isinstance(origin, _MERGING) else None)
        self._origin = None

    def rebase(self) -> None:
        for r in self.recorders.values():
            r.rebase()

    def scope(self, name: str | None = None) -> str:
        return name or str(self.window.tabs.currentIndex())

    def stack(self, name: str | None = None, redo: bool = False) -> UndoStack:
        name = self.scope(name)
        if name == "0":
            v = self.window.views[0]
            panel = v.panel2d.undo_stack
            if v.center.currentIndex() == 1 and (panel.can_redo if redo else panel.can_undo):
                return panel
        return self.recorders[name].stack

    def step(self, redo: bool = False, name: str | None = None) -> None:
        w = QtWidgets.QApplication.focusWidget()
        if name is None:
            from .mol.editor import StructureEditor

            while w is not None:
                if isinstance(w, StructureEditor):
                    return w.redo() if redo else w.undo()
                w = w.parentWidget()
        self.commit()  # erkennt auch eine inzwischen geladene Messung und leert dann den Stapel
        stack = self.stack(name, redo)
        text = stack.redo() if redo else stack.undo()
        if text is not None:
            self.window.statusBar().showMessage(f"{tr('Wiederholt') if redo else tr('Rückgängig')}: {tr(text)}", 4000)
