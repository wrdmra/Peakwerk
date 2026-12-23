"""Ordner öffnen und beobachten (Roadmap W4): Suchlauf im Hintergrund, Fundliste mit Häkchen und Methode, Meldung
neuer Messungen in der Statuszeile. Der Suchlauf selbst steht in ``ordner``."""

from __future__ import annotations

import threading
from pathlib import Path

from PySide6 import QtCore, QtWidgets
from shiboken6 import isValid

from . import i18n, ordner, ui, vergleich
from .i18n import tr, KeyComboBox

WAIT_MS = 500  # so lange darf der Suchlauf wie ein normales Öffnen wirken, danach läuft er sichtbar im Hintergrund
POLL_MS = 10_000
# shortcut: so viele Dateien je vergleichbarer Methode werden vorangehakt (Vergleich bleibt lesbar), bei Bedarf einstellbar
MAX_COMPARE = 12
COMPARABLE = {*vergleich.METHODS, "thermal"}  # TGA/DSC ist ein Reiter, im Vergleich aber zwei Methoden
MANY = COMPARABLE | {"nmr"}  # NMR: die Spektrenliste des Reiters nimmt beliebig viele auf


def classes() -> dict:
    """Methodenkürzel → Reiterklasse."""
    from . import app, tabelle_view

    return {"nmr": app.NmrView, **tabelle_view.views(), "cif": app.CifView, "mol": app.MolView, "dc": app.DcView}


def _templates() -> list:
    from . import tabelle_view

    return tabelle_view.templates()


class Job(QtCore.QThread):
    """``fn(cancel)`` im Hintergrund; Ergebnis in ``result``, Fehler in ``error``."""

    def __init__(self, parent, fn) -> None:
        super().__init__(parent)
        self.fn, self.cancel, self.result, self.error = fn, threading.Event(), None, ""

    def start(self) -> None:
        ui.when_finished(lambda: isValid(self) and self.isRunning())
        super().start()

    def run(self) -> None:
        try:
            self.result = self.fn(self.cancel)
        except Exception as e:  # noqa: BLE001 - sonst endet der Faden stumm
            self.error = f"{type(e).__name__}: {e}"

    def stop(self) -> None:
        self.cancel.set()
        self.wait()


# ------------------------------------------------------------------ Öffnen

def open_folder(window, folder: Path, nmr: bool = False) -> bool | None:
    """None: nichts gefunden, der NMR-Reiter meldet es. ``nmr``: alle NMR-Messungen ohne Fundliste öffnen. Dauert der
    Suchlauf länger, geht es im Hintergrund weiter und die Oberfläche bleibt bedienbar."""
    stop_scan(window)
    templates = _templates()
    job = window._folder_job = Job(window, lambda cancel: ordner.scan(folder, cancel, templates))
    background = []

    def done() -> None:
        if not background:  # schon beim kurzen Warten erledigt
            return
        box.reset()
        box.deleteLater()
        if _found(window, folder, job, nmr) is None:
            window._leave_start()
            window._remember(folder)
            window._show(classes()["nmr"]).open_path(folder)

    job.finished.connect(done)  # vor dem Start, sonst kann das Signal verloren gehen
    job.start()
    if job.wait(WAIT_MS):
        return _found(window, folder, job, nmr)

    background.append(True)
    box = QtWidgets.QProgressDialog(tr("Ordner wird durchsucht: {a}").format(a=folder.name), tr("Abbrechen"), 0, 0,
                                    window)
    box.setWindowTitle(tr("Ordner öffnen"))
    box.setWindowModality(QtCore.Qt.WindowModality.NonModal)
    box.setAutoClose(False)
    box.canceled.connect(job.cancel.set)
    job.box = box
    box.show()
    return True


def _found(window, folder: Path, job: Job, nmr: bool = False) -> bool | None:
    if job is not window._folder_job or job.cancel.is_set():
        return False
    if job.error:
        QtWidgets.QMessageBox.warning(window, tr("Ordner öffnen"), job.error)
        return False
    result = job.result
    if not (result.funde or result.skipped):
        return None
    spectra = [f.path for f in result.funde if f.method == "nmr" and f.sure]
    if spectra and (nmr or ordner.only_nmr(result)):
        _open_nmr(window, folder, spectra)
        _tell_rest(window, result)
        return True
    dialog = FolderDialog(window, folder, result)
    ok = dialog.exec() == QtWidgets.QDialog.DialogCode.Accepted
    chosen = dialog.chosen()
    dialog.deleteLater()
    if not ok or not chosen:
        return False
    open_chosen(window, chosen)
    window._remember(folder)  # zuletzt: der nächste Dialog startet im gewählten Ordner, nicht in einer Probe
    return True


def _open_nmr(window, folder: Path, paths: list[Path]) -> None:
    """Alle Messungen in die Spektrenliste: Bruker-Proben zusammen, damit es nur einen Fortschritt gibt."""
    from .nmr import core

    window._leave_start()
    window._remember(folder)
    view = window._show(classes()["nmr"])
    exps, single = [], []
    for p in paths:
        found = core.experiments(p) if p.is_dir() else []
        exps += found
        if not found:
            single.append(p)  # Datei oder Varian-Ordner
    first = len(view.sets)
    if exps:
        view.open_experiments(exps)
    for p in single:
        view.open_path(p)
    if len(view.sets) > first:
        view.list.setCurrentRow(first)
    window._warn_foreign(folder)
    window._temp_note([folder])


def _tell_rest(window, result: ordner.Result) -> None:
    """Ohne Fundliste darf trotzdem nichts still fehlen."""
    count: dict[str, int] = {}
    for f in result.funde:
        if f.method not in (None, "nmr"):
            name = tr("Auswertung") if f.method == "session" else tr(classes()[f.method].title)
            count[name] = count.get(name, 0) + 1
    notes = [tr("Außerdem im Ordner, nicht geöffnet: {a}").format(a=", ".join(f"{n} × {m}" for m, n in count.items()))
             ] if count else []
    if result.skipped:
        notes.append(tr("Übersprungen:") + " " + "; ".join(f"{p.name}: {tr(r)}" for p, r in result.skipped[:3])
                     + (" …" if len(result.skipped) > 3 else ""))
    if result.truncated or result.too_deep:
        notes.append(tr("Der Ordner ist zu groß oder zu tief, um ihn ganz zu durchsuchen."))
    if notes:
        window.statusBar().showMessage(" · ".join(notes), 20000)


def open_chosen(window, chosen: list[tuple[Path, str]]) -> None:
    """``(Pfad, Methode)`` öffnen. Mehrere Dateien einer vergleichbaren Methode gehen in den Vergleich."""
    from . import tabelle_view

    groups: dict[str, list[Path]] = {}
    for path, method in chosen:
        groups.setdefault(method, []).append(path)
    for path in groups.pop("session", [])[:1]:  # zuerst: Laden ersetzt alle Reiter (fragt vorher)
        window.load(path)
    if len(groups.get("thermal", [])) > 1:
        for path in groups.pop("thermal"):
            groups.setdefault(_thermal_kind(path), []).append(path)
    if spectra := groups.pop("nmr", []):
        _open_nmr(window, spectra[0], spectra)
    with tabelle_view.batch():
        for method, paths in groups.items():
            if method in ("tga", "dsc") or len(paths) > 1 and method in vergleich.METHODS:
                window.compare(method, paths)
                if method in window.vergleich:
                    view = window._compare_window().view(method)
                    if view.proposals():
                        view.suggest_groups()
                continue
            for path in paths:
                _open_one(window, path, method)


def _thermal_kind(path: Path) -> str:
    try:
        vergleich.load("dsc", path)
        return "dsc"
    except (OSError, ValueError):
        return "tga"  # auch Unlesbares: der Vergleich meldet es


def _open_one(window, path: Path, method: str) -> None:
    cls = classes()[method]
    view = window._show(cls)
    from . import tabelle

    if path.is_file() and (path.suffix.lower() in tabelle.SUFFIXES or window._target(path, view) is cls):
        window.open_path(path)
        return
    view.open_path(path)  # Ordner, oder die Methode wurde von Hand anders gewählt
    window._remember(path)
    window._warn_foreign(path)
    window._temp_note([path])


class FolderDialog(QtWidgets.QDialog):
    """Fundliste nach Methode gruppiert. NMR öffnet beliebig viele, vergleichbare Methoden dürfen mehrere haben, sonst
    gilt je Reiter eine Messung. Das Häkchen der Gruppe wählt alle ihre Messungen."""

    def __init__(self, window, folder: Path, result: ordner.Result) -> None:
        super().__init__(window)
        self.window_, self.folder = window, folder
        self.setWindowTitle(tr("Ordner öffnen"))
        self.resize(900, 560)
        self.funde = list(result.funde)
        self.methods = [f.method for f in self.funde]
        taken: dict[str, int] = {}
        self.on = []
        for f in self.funde:  # vorangehakt: sicher erkannt; NMR alle, sonst nicht Vergleichbares nur die erste
            limit = len(self.funde) if f.method == "nmr" else MAX_COMPARE if f.method in COMPARABLE else 1
            on = f.sure and f.method is not None and taken.get(f.method, 0) < limit
            self.on.append(on)
            if on:
                taken[f.method] = taken.get(f.method, 0) + 1
        self.tree = QtWidgets.QTreeWidget()
        self.tree.setColumnCount(3)
        self.tree.setHeaderLabels([tr("Datei"), tr("Methode"), tr("Hinweis")])
        self.tree.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.ExtendedSelection)
        self.tree.setUniformRowHeights(True)
        self.tree.itemChanged.connect(self._changed)
        self.tree.itemSelectionChanged.connect(self._selected)
        self.method_box = KeyComboBox()  # eine Auswahl für alle Zeilen: je Zeile eine wäre bei großen Ordnern träge
        self.method_box.activated.connect(lambda _: self._assign(self.method_box.currentData() or None))
        method_label = QtWidgets.QLabel(tr("Methode der markierten Dateien:"))
        method_label.setBuddy(self.method_box)
        notes = []
        if result.truncated:
            notes.append(tr("Obergrenze von {a} Dateien erreicht, der Rest wurde nicht durchsucht.")
                         .format(a=ordner.MAX_FILES))
        if result.too_deep:
            notes.append(tr("Ordner tiefer als {a} Ebenen wurden nicht durchsucht.").format(a=ordner.MAX_DEPTH))
        if result.skipped:
            names = [f"{p.name}: {tr(r)}" for p, r in result.skipped]
            notes.append(tr("Übersprungen:") + " " + "; ".join(names[:5])
                         + (" " + tr("und {a} weitere").format(a=len(names) - 5) if len(names) > 5 else ""))
        if result.others:
            notes.append(tr("{a} andere Dateien sind keine Messungen.").format(a=result.others))
        buttons = QtWidgets.QDialogButtonBox()
        self.ok = buttons.addButton(tr("Öffnen"), QtWidgets.QDialogButtonBox.ButtonRole.AcceptRole)
        buttons.addButton(tr("Abbrechen"), QtWidgets.QDialogButtonBox.ButtonRole.RejectRole)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        lay = QtWidgets.QVBoxLayout(self)
        lay.addWidget(ui.muted(str(folder)))
        lay.addWidget(self.tree, 1)
        lay.addLayout(ui.row(method_label, self.method_box, stretch_last=False))
        for text in notes:
            label = QtWidgets.QLabel(text)
            label.setWordWrap(True)
            lay.addWidget(label)
        lay.addWidget(buttons)
        i18n.translate_tree(self)
        for key in [None, *classes()]:
            self.method_box.addItem(self._label(key), key or "")
        self._fill()
        self._selected()

    def _label(self, method: str | None) -> str:
        if method is None:
            return tr("nicht zugeordnet")
        if method == "session":
            return tr("Auswertung")
        return tr(classes()[method].title)

    def _name(self, f: ordner.Fund) -> str:
        name = str(f.path.relative_to(self.folder)) if f.path != self.folder else f.path.name
        if f.experiments > 1:
            name += "  " + tr("({a} Experimente)").format(a=f.experiments)
        return name

    def _header(self, method: str | None, rows: list[int]) -> str:
        text = self._label(method)
        if method is None or method == "session":
            return text
        checked = sum(self.on[i] for i in rows)
        if checked > 1 and method in COMPARABLE:
            text += " · " + tr("{a} werden verglichen").format(a=checked)
        elif method == "nmr":  # kommt zu den schon geöffneten Spektren dazu
            return text + " · " + tr("{a} von {b} werden geöffnet").format(a=checked, b=len(rows))
        elif len(rows) > 1 and method not in COMPARABLE:
            text += " · " + tr("eine auswählen")
        view = next(v for v in self.window_.views if isinstance(v, classes()[method]))
        source = self.window_._source(view)
        if checked == 1 and source is not None:
            text += " · " + tr("im Reiter offen: {a} (wird ersetzt)").format(a=Path(source).name)
        return text

    def _fill(self) -> None:
        self.tree.blockSignals(True)
        self.tree.clear()
        order = [*classes(), "session", None]
        self.rows: dict[int, QtWidgets.QTreeWidgetItem] = {}
        groups: dict[str | None, list[int]] = {}
        for i, m in enumerate(self.methods):
            groups.setdefault(m, []).append(i)
        self.tops = []
        for method in sorted(groups, key=order.index):
            top = QtWidgets.QTreeWidgetItem()
            children = []
            for i in groups[method]:
                f = self.funde[i]
                it = self.rows[i] = QtWidgets.QTreeWidgetItem(
                    [self._name(f), self._label(method), tr(f.reason) if f.reason else ""])
                it.setData(0, QtCore.Qt.ItemDataRole.UserRole, i)
                it.setToolTip(0, str(f.path))
                it.setToolTip(2, it.text(2))
                children.append(it)
            top.addChildren(children)
            self.tree.addTopLevelItem(top)
            top.setFirstColumnSpanned(True)
            top.setExpanded(True)
            self.tops.append((top, method, groups[method]))
        self.tree.setColumnWidth(0, 380)
        self.tree.setColumnWidth(1, 170)
        self.tree.blockSignals(False)
        self._update()

    def _update(self) -> None:
        """Häkchen und Gruppenzeilen an ``on`` angleichen, ohne den Baum neu aufzubauen."""
        self.tree.blockSignals(True)
        state = QtCore.Qt.CheckState
        for i, it in self.rows.items():
            it.setCheckState(0, state.Checked if self.on[i] else state.Unchecked)
        for top, method, rows in self.tops:
            top.setText(0, self._header(method, rows))
            if method in MANY and len(rows) > 1:
                on = sum(self.on[i] for i in rows)
                top.setCheckState(0, state.Checked if on == len(rows) else state.PartiallyChecked if on else state.Unchecked)
        self.tree.blockSignals(False)
        self.ok.setEnabled(any(self.on))

    def _check(self, i: int, on: bool) -> None:
        self.on[i] = on and self.methods[i] is not None
        if self.on[i] and self.methods[i] not in MANY:
            for j, m in enumerate(self.methods):
                if j != i and m == self.methods[i]:
                    self.on[j] = False

    def _changed(self, item, column: int) -> None:
        i = item.data(0, QtCore.Qt.ItemDataRole.UserRole)
        rows = [i] if i is not None else next((r for top, m, r in self.tops if top is item and m in MANY), [])
        if column or not rows:
            return
        for k in rows:
            self._check(k, item.checkState(0) == QtCore.Qt.CheckState.Checked)
        self._update()

    def _editable(self) -> list[int]:
        """Markierte Zeilen, deren Methode wählbar ist (Bruker-Ordner und Auswertungen liegen fest)."""
        rows = [it.data(0, QtCore.Qt.ItemDataRole.UserRole) for it in self.tree.selectedItems()]
        return [i for i in rows if i is not None and not self.funde[i].experiments and self.funde[i].method != "session"]

    def _selected(self) -> None:
        rows = self._editable()
        self.method_box.setEnabled(bool(rows))
        self.method_box.setCurrentIndex(self.method_box.findData(self.methods[rows[0]] or "") if rows else -1)

    def _assign(self, method: str | None) -> None:
        rows = self._editable()
        for i in rows:
            self._set_method(i, method)
        self._fill()
        for i in rows:
            self.rows[i].setSelected(True)

    def _set_method(self, i: int, method: str | None) -> None:
        self.methods[i] = method
        self._check(i, method is not None)

    def chosen(self) -> list[tuple[Path, str]]:
        return [(f.path, m) for f, m, on in zip(self.funde, self.methods, self.on) if on]


# ------------------------------------------------------------------ Beobachten

class Watcher(QtCore.QObject):
    """Beobachtet einen Ordner bis zum Beenden: Dateisystemmeldungen plus Nachkontrolle alle ``POLL_MS``."""

    def __init__(self, window, folder: Path) -> None:
        super().__init__(window)
        self.window_, self.folder = window, folder
        self.watch = ordner.Watch(folder, _templates())
        self.job: Job | None = None
        self.new: list[ordner.Fund] = []
        self.fs = QtCore.QFileSystemWatcher(self)
        self.soon = QtCore.QTimer(self, singleShot=True, interval=1000)
        self.soon.timeout.connect(self.poll)
        self.fs.directoryChanged.connect(lambda _: self.soon.isActive() or self.soon.start())
        self.timer = QtCore.QTimer(self, interval=POLL_MS)
        self.timer.timeout.connect(self.poll)
        self.bar = QtWidgets.QWidget()
        self.text = QtWidgets.QLabel()
        self.open_button = ui.button("Öffnen", self.open_new, "Neue Messungen öffnen")
        self.later = ui.button("Verwerfen", self.dismiss, "Meldung ausblenden")
        for b in (self.open_button, self.later):
            b.setFocusPolicy(QtCore.Qt.FocusPolicy.TabFocus)
        lay = QtWidgets.QHBoxLayout(self.bar)
        lay.setContentsMargins(0, 0, 0, 0)
        for w in (self.text, self.open_button, self.later):
            lay.addWidget(w)
        i18n.translate_tree(self.bar)
        window.statusBar().addPermanentWidget(self.bar)
        self.bar.hide()
        self.timer.start()
        self.poll()

    def poll(self) -> None:
        if self.job is not None:
            return
        self.job = Job(self, self.watch.poll)
        self.job.finished.connect(self._polled)
        self.job.start()

    def _polled(self) -> None:
        job, self.job = self.job, None
        if job is None or job.cancel.is_set():
            return
        job.wait()
        job.deleteLater()
        watched = set(self.fs.directories())
        # shortcut: höchstens 200 Ordner mit Meldungen, tiefere findet die Nachkontrolle
        add = [str(d) for d in self.watch.dirs[:200] if str(d) not in watched]
        if add:
            self.fs.addPaths(add)
        if self.watch.pending:
            QtCore.QTimer.singleShot(int(self.watch.gap * 1000) + 200, self, self.poll)
        if job.result:
            self.new += job.result
            names = ", ".join(f.path.name for f in self.new[:3]) + (" …" if len(self.new) > 3 else "")
            self.text.setText(tr("Neue Messungen: {a}").format(a=f"{len(self.new)} ({names})"))
            self.bar.show()

    def open_new(self) -> None:
        new, self.new = self.new, []
        self.bar.hide()
        if len(new) == 1 and new[0].sure and new[0].method:
            open_chosen(self.window_, [(new[0].path, new[0].method)])
            return
        dialog = FolderDialog(self.window_, self.folder, ordner.Result(funde=new))
        if dialog.exec() == QtWidgets.QDialog.DialogCode.Accepted:
            open_chosen(self.window_, dialog.chosen())
        else:
            self.new = new + self.new
            self.bar.show()
        dialog.deleteLater()

    def dismiss(self) -> None:
        self.new = []
        self.bar.hide()

    def stop(self) -> None:
        self.timer.stop()
        self.soon.stop()
        if self.job is not None:
            self.job.stop()
            self.job = None
        self.window_.statusBar().removeWidget(self.bar)
        self.bar.deleteLater()
        self.deleteLater()


def toggle_watch(window, on: bool) -> None:
    """Menü „Ordner beobachten …“: nur für die laufende Sitzung, standardmäßig aus."""
    if window._watcher is not None:
        window._watcher.stop()
        window._watcher = None
    if not on:
        window.statusBar().showMessage(tr("Ordner wird nicht mehr beobachtet."), 5000)
        return
    folder = QtWidgets.QFileDialog.getExistingDirectory(window, tr("Ordner beobachten"),
                                                        ui.settings().value("last_dir", ""))
    if not folder:
        window.watch_action.setChecked(False)
        return
    window._watcher = Watcher(window, Path(folder))
    window.statusBar().showMessage(tr("Ordner wird beobachtet: {a}").format(a=folder), 10000)


def stop_scan(window) -> None:
    job = window._folder_job
    if job is not None and job.isRunning():
        job.stop()
        if box := getattr(job, "box", None):
            box.reset()


def stop(window) -> None:
    """Beim Beenden: Suchlauf und Beobachtung anhalten."""
    stop_scan(window)
    window._folder_job = None
    if window._watcher is not None:
        window._watcher.stop()
        window._watcher = None
