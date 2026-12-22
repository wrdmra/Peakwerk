"""Dialog „Tabelle öffnen“: erscheint, wenn eine Textdatei beim Ablegen nicht direkt gelesen werden kann oder die
Methode unklar ist. Rechnung in ``tabelle.py``; hier Vorschau, Auswahl, Vorlagen und Übergabe an den Reiter."""

from __future__ import annotations

import json
from contextlib import contextmanager
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets

from . import tabelle, ui
from .i18n import tr

LABELS = {"ir": "IR", "raman": "Raman", "uv": "UV/Vis", "pl": "Fluoreszenz", "cd": "CD", "ms": "MS",
          "xrd": "PXRD", "chrom": "HPLC/GC", "thermal": "TGA/DSC", "cv": "Cyclovoltammetrie",
          "decay": "Abklingkurve", "epr": "EPR", "dls": "DLS"}
MAX_FILES = 200  # so viele Dateiregeln werden gemerkt
_BATCH: dict | None = None  # beim Ablegen mehrerer Dateien: gleiche Struktur nur einmal fragen


def views() -> dict:
    """Methodenkürzel → Reiterklasse."""
    from . import app

    return {"ir": app.IrView, "raman": app.RamanView, "uv": app.UvView, "pl": app.PlView, "cd": app.CdView,
            "ms": app.MsView, "xrd": app.XrdView, "chrom": app.ChromView, "thermal": app.ThermalView,
            "cv": app.CvView, "decay": app.DecayView, "epr": app.EprView, "dls": app.DlsView}


def _probe(method: str, path: Path) -> bool:
    """True, wenn der Leser der Methode die Datei so, wie sie ist, lesen kann."""
    import importlib

    try:
        if method == "ir":
            from .ir import irlib

            irlib.load(str(path))
        elif method == "ms":
            importlib.import_module(".ms.core", __package__).read_spectrum(path)
        else:
            importlib.import_module(f".{method}.core", __package__).load(path)
    except (Exception, SystemExit):  # ir.py beendet sich bei unlesbaren Daten
        return False
    return True


def _settings_json(name: str, default):
    try:
        return json.loads(ui.settings().value(name, "", str) or "null") or default
    except ValueError:
        return default


def restore() -> None:
    """Gemerkte Leseregeln beim Programmstart laden (für „Zuletzt geöffnet“ und Neuladen)."""
    stored = _settings_json("tabellen/dateien", {})
    if isinstance(stored, dict):
        tabelle.REGELN.update({k: v for k, v in stored.items() if isinstance(v, dict)})


def _persist() -> None:
    keep = dict(list(tabelle.REGELN.items())[-MAX_FILES:])
    ui.settings().setValue("tabellen/dateien", json.dumps(keep, ensure_ascii=False))


def templates() -> list[dict]:
    stored = _settings_json("tabellen/vorlagen", [])
    return [t for t in stored if isinstance(t, dict) and "sig" in t] if isinstance(stored, list) else []


def _store_templates(items: list[dict]) -> None:
    ui.settings().setValue("tabellen/vorlagen", json.dumps(items, ensure_ascii=False))


def delete_template(sig: str) -> None:
    """Vorlage samt der daraus entstandenen Dateiregeln löschen: beim nächsten Ablegen wird wieder gefragt."""
    _store_templates([t for t in templates() if t["sig"] != sig])
    for k in [k for k, v in tabelle.REGELN.items() if v.get("sig") == sig]:
        del tabelle.REGELN[k]
    _persist()


@contextmanager
def batch():
    global _BATCH
    _BATCH = {}
    try:
        yield
    finally:
        _BATCH = None


def manage_templates(parent) -> None:
    dlg = QtWidgets.QDialog(parent)
    dlg.setWindowTitle(tr("Tabellenvorlagen"))
    dlg.resize(560, 300)
    lay = QtWidgets.QVBoxLayout(dlg)
    lst = QtWidgets.QListWidget()

    def fill():
        lst.clear()
        for t in templates():
            head = t["sig"].split("|", 3)[3]
            it = QtWidgets.QListWidgetItem(f"{LABELS.get(t['method'], t['method'])}: {head[:90]}")
            it.setData(QtCore.Qt.ItemDataRole.UserRole, t["sig"])
            lst.addItem(it)

    def delete():
        if it := lst.currentItem():
            delete_template(it.data(QtCore.Qt.ItemDataRole.UserRole))
            fill()

    fill()
    lay.addWidget(lst)
    row = QtWidgets.QDialogButtonBox()
    row.addButton(tr("Vorlage löschen"), QtWidgets.QDialogButtonBox.ButtonRole.ActionRole).clicked.connect(delete)
    row.addButton(tr("Schließen"), QtWidgets.QDialogButtonBox.ButtonRole.RejectRole).clicked.connect(dlg.reject)
    lay.addWidget(row)
    dlg.exec()
    dlg.deleteLater()


class TableDialog(QtWidgets.QDialog):
    def __init__(self, parent, path: Path, text: list[str], rez: dict) -> None:
        super().__init__(parent)
        self.text, self.rez = text, rez
        self.setWindowTitle(tr("Tabelle öffnen") + f": {path.name}")
        self.resize(1000, 640)
        lay = QtWidgets.QVBoxLayout(self)
        self.table = QtWidgets.QTableWidget()
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.NoSelection)
        self.table.setMinimumHeight(220)
        lay.addWidget(self.table, 1)
        low = QtWidgets.QHBoxLayout()
        lay.addLayout(low, 1)
        form = QtWidgets.QFormLayout()
        low.addLayout(form)

        self.method, self.sep, self.dec = (QtWidgets.QComboBox() for _ in range(3))
        self.x, self.xunit, self.yunit = (QtWidgets.QComboBox() for _ in range(3))
        self.skip = QtWidgets.QSpinBox()
        self.skip.setRange(0, len(text))
        self.y = QtWidgets.QListWidget()
        self.y.setMaximumHeight(96)
        self.y.setMinimumWidth(260)
        for m in tabelle.METHODS:
            self.method.addItem(tr(LABELS[m]), m)
        for label, value in (("Tabulator", "\t"), ("Semikolon", ";"), ("Leerzeichen", None), ("Komma", ",")):
            self.sep.addItem(tr(label), value)
        for label, value in (("Punkt", "."), ("Komma", ",")):
            self.dec.addItem(tr(label), value)
        for label, w in (("Methode", self.method), ("Trennzeichen", self.sep), ("Dezimalzeichen", self.dec),
                         ("Kopfzeilen", self.skip), ("x-Spalte", self.x), ("y-Spalte(n)", self.y),
                         ("Einheit x", self.xunit), ("Einheit y", self.yunit)):
            form.addRow(tr(label), w)

        right = QtWidgets.QVBoxLayout()
        low.addLayout(right, 1)
        self.plot = pg.PlotWidget()
        self.plot.setMinimumSize(420, 240)
        right.addWidget(self.plot, 1)
        self.status = QtWidgets.QLabel()
        self.status.setWordWrap(True)
        right.addWidget(self.status)
        self.keep = QtWidgets.QCheckBox(tr("Als Vorlage für Dateien mit gleicher Kopfzeile merken"))
        right.addWidget(self.keep)

        buttons = QtWidgets.QDialogButtonBox()
        self.ok = buttons.addButton(tr("Öffnen"), QtWidgets.QDialogButtonBox.ButtonRole.AcceptRole)
        self.ok.setDefault(True)
        buttons.addButton(tr("Abbrechen"), QtWidgets.QDialogButtonBox.ButtonRole.RejectRole)
        b = buttons.addButton(tr("Vorlagen …"), QtWidgets.QDialogButtonBox.ButtonRole.ActionRole)
        b.setAutoDefault(False)
        b.clicked.connect(lambda: manage_templates(self))
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        lay.addWidget(buttons)

        self._fill()
        self.keep.setChecked(self.keep.isEnabled())
        self.method.activated.connect(self._method_changed)
        self.sep.activated.connect(lambda: self._reguess(sep=self.sep.currentData()))
        self.dec.activated.connect(lambda: self._reguess(sep=self.rez["sep"], dec=self.dec.currentData()))
        self.skip.valueChanged.connect(
            lambda n: self._reguess(sep=self.rez["sep"], dec=self.rez["dec"], skip=n))
        for combo in (self.x, self.xunit, self.yunit):
            combo.activated.connect(self._read)
        self.y.itemChanged.connect(self._read)
        self.ok.setFocus()

    def _reguess(self, **fixed) -> None:
        method = self.rez["method"]
        rez = tabelle.guess(self.text, method, **fixed)
        self.rez = self._with_method(rez, method)
        self._fill()

    def _with_method(self, rez: dict, method: str) -> dict:
        ys = rez["y"]
        if method in tabelle.MULTI and len(ys) < 2:
            ys = tabelle.guess(self.text, method, sep=rez["sep"], dec=rez["dec"], skip=rez["skip"])["y"]
        elif method not in tabelle.MULTI:
            ys = ys[:1]
        rez = dict(rez, method=method, y=ys)
        head = self._heads(rez)[1]
        try:
            x = tabelle.columns(self.text, dict(rez, xunit="", yunit=""))[1]
        except (ValueError, IndexError):
            x = np.empty(0)
        return tabelle.units(rez, head, x)

    def _method_changed(self) -> None:
        self.rez = self._with_method(self.rez, self.method.currentData())
        self._fill()

    def _heads(self, rez: dict) -> tuple[list[list[str]], list[str]]:
        rows = [tabelle.split(ln, rez["sep"]) for ln in self.text[:max(rez["skip"] + 40, 60)]]
        width = max((len(r) for r in rows[rez["skip"]:]), default=0)
        return rows, tabelle.names(rows, rez["skip"], width)

    def _fill(self) -> None:
        """Alle Felder aus ``self.rez`` setzen."""
        r = self.rez
        widgets = (self.method, self.sep, self.dec, self.skip, self.x, self.xunit, self.yunit, self.y)
        for w in widgets:
            w.blockSignals(True)
        for combo, value in ((self.method, r["method"]), (self.sep, r["sep"]), (self.dec, r["dec"])):
            combo.setCurrentIndex(next(i for i in range(combo.count()) if combo.itemData(i) == value))
        self.skip.setValue(r["skip"])
        _, head = self._heads(r)
        self.x.clear()
        self.y.clear()
        for j, name in enumerate(head):
            label = tr("Spalte {n}").format(n=j + 1) + (f": {name}" if name else "")
            self.x.addItem(label, j)
            it = QtWidgets.QListWidgetItem(label)
            it.setData(QtCore.Qt.ItemDataRole.UserRole, j)
            it.setFlags(QtCore.Qt.ItemFlag.ItemIsUserCheckable | QtCore.Qt.ItemFlag.ItemIsEnabled)
            it.setCheckState(QtCore.Qt.CheckState.Checked if j in r["y"] else QtCore.Qt.CheckState.Unchecked)
            self.y.addItem(it)
        self.x.setCurrentIndex(r["x"] if r["x"] < len(head) else -1)
        for combo, options, value in ((self.xunit, tabelle.X_UNITS, r["xunit"]), (self.yunit, tabelle.Y_UNITS, r["yunit"])):
            combo.clear()
            for u in options.get(r["method"], ()):
                # „Extinktion“ bleibt Schlüssel gespeicherter Leseregeln, angezeigt wird „Absorption“
                combo.addItem(tr({"auto": "automatisch", "Extinktion": "Absorption"}.get(u, u)), u)
            combo.setEnabled(combo.count() > 0)
            combo.setCurrentIndex(max(combo.findData(value), 0) if combo.count() else -1)
        for w in widgets:
            w.blockSignals(False)
        self._update()

    def _read(self, *_args) -> None:
        """Wahl aus den Feldern übernehmen."""
        ys = [self.y.item(i).data(QtCore.Qt.ItemDataRole.UserRole) for i in range(self.y.count())
              if self.y.item(i).checkState() == QtCore.Qt.CheckState.Checked]
        if self.rez["method"] not in tabelle.MULTI and len(ys) > 1:
            ys = [j for j in ys if j not in self.rez["y"]][:1] or ys[:1]  # das neu angehakte zählt
        self.rez = dict(self.rez, x=max(self.x.currentIndex(), 0), y=ys,
                        xunit=self.xunit.currentData() or "", yunit=self.yunit.currentData() or "")
        self._fill()

    def _update(self) -> None:
        r = self.rez
        rows, head = self._heads(r)
        shown = rows[:max(r["skip"] + 8, 12)]
        width = max(map(len, shown), default=0)
        self.table.clear()
        self.table.setRowCount(len(shown))
        self.table.setColumnCount(width)
        self.table.setHorizontalHeaderLabels(
            [("x" if j == r["x"] else "y" if j in r["y"] else str(j + 1)) for j in range(width)])
        for i, row in enumerate(shown):
            for j, cell in enumerate(row):
                it = QtWidgets.QTableWidgetItem(cell)
                if i < r["skip"]:
                    it.setForeground(QtGui.QColor("#8a8a8a"))
                elif j == r["x"]:
                    it.setBackground(QtGui.QColor("#e1f3fe"))
                elif j in r["y"]:
                    it.setBackground(QtGui.QColor("#edf3ec"))
                self.table.setItem(i, j, it)
        self.table.resizeColumnsToContents()
        self.plot.clear()
        error = ""
        try:
            found, x, ys = tabelle.columns(self.text, r)
            points = int(np.isfinite(x).sum())
            if points < 2:
                raise ValueError("Mit dieser Wahl gibt es keine zwei Datenpunkte.")
            for i, y in enumerate(ys[:12]):
                m = np.isfinite(x) & np.isfinite(y)
                self.plot.plot(x[m], y[m], pen=pg.mkPen(pg.intColor(i, 12, maxValue=180), width=1))
            self.plot.getViewBox().invertX(r["method"] == "ir")
            self.plot.getViewBox().autoRange()
            status = tr("{n} Punkte, x von {a} bis {b}").format(
                n=points, a=f"{np.nanmin(x):g}", b=f"{np.nanmax(x):g}")
        except (ValueError, IndexError) as e:
            status = error = tr(str(e))
        if r["method"] in ("ir", "raman"):
            status += " · " + tr("IR und Raman sehen ähnlich aus: Methode prüfen.")
        self.status.setText(status)
        self.ok.setEnabled(not error)
        header = not error and tabelle.has_header(tabelle.signature(rows, r))
        self.keep.setEnabled(header)
        if not header:
            self.keep.setChecked(False)


def _open(window, path: Path, rez: dict) -> bool:
    tabelle.remember(path, rez)
    _persist()
    window._remember(path)
    window._leave_start()
    window._show(views()[rez["method"]]).open_path(path)
    window._warn_foreign(path)
    return True


def _needs_dialog(window, path: Path, text: list[str], current) -> bool:
    """Nur wenn das direkte Öffnen am Format scheitert oder die Methode wirklich unklar ist."""
    target = window._target(path, current)
    method = next((m for m, cls in views().items() if cls is target), None)
    rez = tabelle.guess(text, method)
    data = tabelle.columns(text, dict(rez, y=rez["y"][:1], xunit="", yunit=""))[1]
    if method is None:  # NMR o. Ä.: eine Zahlentabelle ist dort nicht lesbar
        return len(data) >= 2
    if not _probe(method, path):
        return len(data) >= 2  # ohne erkennbare Zahlen meldet der Reiter den Fehler selbst
    rows = [tabelle.split(ln, rez["sep"]) for ln in text[:rez["skip"] + 50]]
    header = tabelle.has_header(tabelle.signature(rows, rez))
    width = rez["width"]  # Zahlenspalten ohne laufende Nummer
    if width > 2 and method not in tabelle.MULTI and not (header and method in ("thermal", "cv")):
        return True
    fits = isinstance(current, tuple(views().values()))
    if fits or path.suffix.lower() in (".xy", ".dpt"):
        return False
    if rez["named"] and rez["named"] != method:
        return True
    return not header and width == 2 and len(data) >= 2


def open_table(window, path: Path, force: bool = False) -> bool | None:
    """True: geöffnet. False: abgebrochen. None: kein Fall für die Tabelle, weiter wie bisher."""
    from . import app

    current = None if window.pages.currentIndex() == 0 else window.tabs.currentWidget()
    if not force:
        if rez := tabelle.lookup(path):
            return _open(window, path, rez)
        if path.suffix.lower() != ".xlsx" and (
                app.sniffed(path) is not None or (path.parent / "acqus").is_file()  # Gerätedatei, Bruker-Ordner
                or isinstance(current, app.DcView) and path.suffix.lower() in (".csv", ".txt")):
            return None
    try:
        text = tabelle.lines(path)
        if not force:
            for t in templates():
                if rez := tabelle.from_template(text, t):
                    return _open(window, path, rez)
            if path.suffix.lower() != ".xlsx" and not _needs_dialog(window, path, text, current):
                return None
        fallback = next((m for m, cls in views().items() if isinstance(current, cls)), None)
        rez = tabelle.guess(text, fallback)
        rows = [tabelle.split(ln, rez["sep"]) for ln in text[:rez["skip"] + 50]]
        same = (tabelle.signature(rows, rez), rez["method"])
    except (OSError, ValueError, IndexError) as e:
        if not force and path.suffix.lower() != ".xlsx":
            return None  # der bisherige Weg meldet den Fehler
        QtWidgets.QMessageBox.warning(window, tr("Tabelle öffnen"), tr(str(e)))
        return False
    if not force and _BATCH is not None and same in _BATCH:
        chosen = _BATCH[same]
        return _open(window, path, chosen) if chosen else False
    dlg = TableDialog(window, path, text, rez)
    accepted = dlg.exec() == QtWidgets.QDialog.DialogCode.Accepted
    rez, keep = dlg.rez, dlg.keep.isChecked()
    dlg.deleteLater()
    if _BATCH is not None:
        _BATCH[same] = rez if accepted else None
    if not accepted:
        return False
    if keep:
        new = tabelle.template(text, rez)
        _store_templates([t for t in templates() if t["sig"] != new["sig"]] + [new])
    return _open(window, path, rez)
