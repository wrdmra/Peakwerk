"""Oberfläche der Probenübersicht (Roadmap X3): Tabelle je Probe mit Filter und Spaltenwahl, Auftragung zweier
Kennwerte, Bestätigung der Zuordnung und Öffnen einer Messung mit den Einstellungen, aus denen ihr Wert stammt."""
from __future__ import annotations

import copy
import math
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets as W

from . import series, ui, uebersicht, vergleich
from .i18n import tr, translated_items

NAME = QtCore.Qt.ItemDataRole.UserRole
BLUE = "#1f5fbf"
# Reiter je Methode (Stelle in MainWindow.views) und Bedienelemente der Vorlage
VIEWS = {"nmr": 0, "ir": 1, "uv": 3, "chrom": 4, "thermal": 5, "xrd": 6, "pl": 7, "cv": 8, "raman": 11, "cd": 12,
         "dls": 14}
WIDGETS = {"nmr": ("total_h",), "ir": ("prom", ("baseline", "base"), "atr"),
           "chrom": ("t_from", "t_to", "min_pct", "snr", "dilution", "istd_conc"), "uv": ("lo", "rel"),
           "thermal": ("min_loss", "rate", "mass", "endo_up", "rel"), "xrd": ("anode", "min_rel", "instr", "k"),
           "dls": ("t", "eta", "n", "lam", "theta"), "pl": ("lo", "rel"), "raman": ("use_base", "width", "lo", "rel"),
           "cd": ("conc", "d", "lo", "rel"), "cv": ("ref", "rel")}


def _widgets(view, method: str):
    for item in WIDGETS[method]:
        key, attr = item if isinstance(item, tuple) else (item, item)
        yield key, getattr(view, attr)


def template_from(window, method: str) -> dict:
    """Einstellungen des Reiters als Vorlage der Methode."""
    view = window.views[VIEWS[method]]
    out = {}
    for key, w in _widgets(view, method):
        out[key] = (w.isChecked() if isinstance(w, W.QAbstractButton) else w.currentText()
                    if isinstance(w, W.QComboBox) else w.value())
    if method == "chrom":
        out |= {"channel": view.column(),
                "quant": copy.deepcopy(view.quant) if view.quant["substances"] else None}
    if method == "thermal":
        out["kind"] = "auto"
    if method == "raman":
        out["laser"] = view._laser()
    if method == "cd":
        out["unit"] = view.unit.currentText()
    if method == "cv":
        out |= {"ref_name": view.ref_name.currentText(), "cycle": view.cycle.value()}
    return out


def apply_template(view, method: str, p: dict, what: str = "") -> None:
    """Umkehrung von ``template_from``; vor ``open_path``. ``what``: gewählter Kennwert (Tauc, DLS-Gewichtung)."""
    for key, w in _widgets(view, method):
        if key not in p:
            continue
        if isinstance(w, W.QAbstractButton):
            w.setChecked(p[key])
        elif isinstance(w, W.QComboBox):
            w.setCurrentText(p[key])
        else:
            w.setValue(p[key])
    if method == "chrom":
        from .chrom import quant

        view.quant = quant.empty() | copy.deepcopy(p.get("quant") or {})
    if method == "uv":
        view.km.setChecked(False)
        view._tauc_range = None
        view.gap_mode.setCurrentIndex({"tauc_d": 1, "tauc_i": 2}.get(what, 0))
    if method == "pl":
        view.set_correction(None)  # die Übersicht rechnet ohne Korrekturkurve des Detektors
    if method == "ir":
        view.formula.setText("")  # die Übersicht rechnet ohne Summenformel
    if method == "raman":
        view.laser.setCurrentText(f"{p['laser']:g}")
    if method == "cv":
        view.ref_name.setCurrentText(p["ref_name"])


def _after_open(view, method: str, p: dict, what: str) -> None:
    if method == "ir":
        view.analyse()
    elif method == "chrom":
        i = view.channel.findData(p.get("channel", 1))
        if i >= 0:
            view.channel.setCurrentIndex(i)
    elif method == "uv":
        view.gap_mode.setCurrentIndex({"tauc_d": 1, "tauc_i": 2}.get(what, 0))
    elif method == "dls":
        basis = {"int": "intensity", "vol": "volume", "num": "number"}.get(what.rsplit("_", 1)[-1], "intensity")
        i = view.basis.findData(basis)
        if i >= 0:
            view.basis.setCurrentIndex(i)
    elif method == "cd" and not view._head_unit:
        view.unit.setCurrentText(p["unit"])
    elif method == "cv":
        view.cycle.setValue(p["cycle"])
        _select_pick(view, "cv", view.cs, p.get("pick"))
    elif method == "thermal":
        if p.get("segment") is not None:
            view.segment.setCurrentIndex(p["segment"])
        if p.get("pick") is not None and view.kind.currentText() == "DSC":
            _select_pick(view, "dsc", view.result, p["pick"])


def _select_pick(view, kind: str, items: list, pick: float | None) -> None:
    """Gewählten Übergang bzw. Redoxpaar in der Tabelle des Reiters markieren."""
    if pick is None:
        return
    near = [(abs(vergleich.position(kind, x) - pick), row) for row, x in enumerate(items)
            if vergleich.position(kind, x) is not None]
    if near and min(near)[0] <= vergleich.PICK_TOL[kind]:
        view.table.selectRow(min(near)[1])


def open_measurement(window, ser: dict, sample: dict, method: str, what: str = "", ask=None) -> bool:
    """Messung im Reiter öffnen, eingestellt wie bei der Auswertung. Hat der Reiter Änderungen, die dabei verloren
    gehen könnten, erst nachfragen (``ask``)."""
    path = Path(sample["files"].get(method) or "")
    if not sample["files"].get(method) or not path.exists():
        W.QMessageBox.warning(window, tr("Probenübersicht"), tr("Datei nicht gefunden"))
        return False
    index = VIEWS[method]
    view = window.views[index]
    p = series.template_for(ser, sample)[method]
    if method == "nmr":
        return _open_nmr(window, view, path, p)
    window.history.commit()
    stack = window.history.stack(str(index))
    if view.path is not None and (stack.can_undo or stack.can_redo):
        ask = ask or (lambda text: W.QMessageBox.question(window, tr("Probenübersicht"), text)
                      == W.QMessageBox.StandardButton.Yes)
        if not ask(tr("Im Reiter wurden Einstellungen oder Peaks geändert. Beim Öffnen gehen diese Änderungen "
                      "verloren, falls sie nicht in einer Auswertung gespeichert sind. Trotzdem öffnen?")):
            return False
    window._show(type(view))
    apply_template(view, method, p, what)
    view.open_path(path)
    _after_open(view, method, p, what)
    window.history.commit()
    return True


def _open_nmr(window, view, path: Path, p: dict) -> bool:
    """NMR ersetzt nichts: ein schon geladenes Experiment wird nur gewählt, ein neues hinzugefügt und wie in der
    Übersicht ausgewertet (Lösungsmittelreferenz, Multipletts)."""
    from .nmr.view import Dataset

    window._show(type(view))
    for row, d in enumerate(view.sets):
        if isinstance(d, Dataset) and Path(d.spec.path) == path:
            view.list.setCurrentRow(row)
            window.statusBar().showMessage(tr("Experiment war schon geöffnet: Auswertung im Reiter nicht "
                                              "überschrieben."), 8000)
            return True
    view.total_h.setValue(int(p.get("total_h") or 0))
    view.open_path(path)
    if not view.ds:
        return False
    from .nmr import core

    old = view.ds.spec.ppm.copy()
    shift = core.reference_to_solvent(view.ds.spec)
    view.ds.spec.ppm = old
    if shift is not None:
        view._shift(shift)
    view._analyse(view.ds)
    view._auto_integrals()
    view.redraw()
    window.history.commit()
    return True


class _Item(W.QTableWidgetItem):
    """Sortiert nach dem Zahlenwert; Zeilen ohne Wert ans Ende (aufsteigend)."""

    def __init__(self, text: str, value: float | None = None) -> None:
        super().__init__(text)
        self.value = value

    def __lt__(self, other) -> bool:
        a, b = self.value, getattr(other, "value", None)
        if a is None and b is None:
            return self.text().lower() < other.text().lower()
        return (math.inf if a is None else a) < (math.inf if b is None else b)


class OverviewPage(W.QWidget):
    def __init__(self, dialog) -> None:
        super().__init__(dialog)
        self.dialog = dialog
        self.keys: list[str] = []
        self.rows: list = []
        lay = W.QVBoxLayout(self)
        top = W.QHBoxLayout()
        self.filter_column = W.QComboBox()
        self.filter_text = W.QLineEdit(placeholderText=tr("Filter: Name, >5, <=3, 2..4, nicht gemessen"),
                                       clearButtonEnabled=True)
        self.filter_text.textChanged.connect(lambda _: self.apply_filter())
        self.filter_column.currentIndexChanged.connect(lambda _: self.apply_filter())
        top.addWidget(W.QLabel(tr("Filtern")))
        top.addWidget(self.filter_column)
        top.addWidget(self.filter_text, 1)
        top.addWidget(ui.button("Spalten …", self.choose_columns))
        top.addWidget(ui.button("Excel …", self.export))
        lay.addLayout(top)
        self.table = W.QTableWidget(0, 0)
        self.table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.horizontalHeader().setSectionResizeMode(W.QHeaderView.ResizeMode.Interactive)
        self.table.horizontalHeader().setSortIndicator(0, QtCore.Qt.SortOrder.AscendingOrder)
        self.table.cellClicked.connect(self.open_cell)
        lay.addWidget(self.table, 1)
        self.info = ui.muted("")
        self.info.setWordWrap(True)
        lay.addWidget(self.info)

    def refresh(self) -> None:
        ser = self.dialog.ser
        cols = uebersicht.columns(ser)
        labels = dict(cols)
        self.keys = uebersicht.chosen(ser, cols)
        self.rows = uebersicht.table(ser, self.keys)
        mixed = uebersicht.mixed_columns(ser, self.keys)
        t = self.table
        t.setSortingEnabled(False)
        t.clear()
        t.setColumnCount(len(self.keys) + 1)
        head = [tr("Probe")] + [tr(labels[k]) + (" ≠" if k in mixed else "") for k in self.keys]
        t.setHorizontalHeaderLabels(head)
        for i, k in enumerate(self.keys, 1):
            if k in mixed:
                t.horizontalHeaderItem(i).setToolTip(tr("verschiedene Definitionen") + ": " + ", ".join(sorted(mixed[k])))
        t.setRowCount(len(self.rows))
        for r, (name, cells) in enumerate(self.rows):
            item = _Item(name)
            item.setData(NAME, name)
            t.setItem(r, 0, item)
            for c, cell in enumerate(cells, 1):
                item = _Item(cell.text, cell.value)
                if cell.note:
                    item.setToolTip(cell.note)
                if cell.state != uebersicht.OK:
                    item.setForeground(QtGui.QColor("#b03a2e" if cell.state == uebersicht.FAILED else "#7a7a7a"))
                elif cell.old:
                    item.setForeground(QtGui.QColor("#9a6700"))
                t.setItem(r, c, item)
        t.setSortingEnabled(True)
        t.resizeColumnsToContents()
        for c in range(t.columnCount()):
            t.setColumnWidth(c, min(t.columnWidth(c), 320))
        old = self.filter_column.currentData()
        self.filter_column.blockSignals(True)
        self.filter_column.clear()
        self.filter_column.addItem(tr("Probe"), "")
        for k in self.keys:
            self.filter_column.addItem(tr(labels[k]), k)
        self.filter_column.setCurrentIndex(max(0, self.filter_column.findData(old)))
        self.filter_column.blockSignals(False)
        self.apply_filter()

    def apply_filter(self) -> None:
        key = self.filter_column.currentData()
        column = self.keys.index(key) if key in self.keys else None
        cells = dict(self.rows)
        shown = 0
        for r in range(self.table.rowCount()):
            name = self.table.item(r, 0).data(NAME)
            ok = uebersicht.matches(None if column is None else cells[name][column], name, self.filter_text.text())
            self.table.setRowHidden(r, not ok)
            shown += ok
        self.info.setText(tr(f"{shown} von {len(self.rows)} Proben. ⟳ veraltet · ◆ eigene Einstellung · "
                             "≠ verschiedene Definition · * möglicher Ausreißer. Klick auf einen Wert öffnet die "
                             "Messung."))

    def choose_columns(self, _checked=False, keys: list[str] | None = None) -> None:
        ser = self.dialog.ser
        if keys is None:
            box = W.QDialog(self)
            box.setWindowTitle(tr("Spalten"))
            lay = W.QVBoxLayout(box)
            find = W.QLineEdit(placeholderText=tr("Suchen"), clearButtonEnabled=True)
            lay.addWidget(find)
            listing = W.QListWidget()
            for key, label in uebersicht.columns(ser):
                item = W.QListWidgetItem(tr(label), listing)
                item.setData(NAME, key)
                item.setCheckState(QtCore.Qt.CheckState.Checked if key in self.keys else QtCore.Qt.CheckState.Unchecked)
            find.textChanged.connect(lambda text: [listing.item(i).setHidden(
                text.lower() not in listing.item(i).text().lower()) for i in range(listing.count())])
            lay.addWidget(listing)
            buttons = W.QDialogButtonBox(W.QDialogButtonBox.StandardButton.Ok | W.QDialogButtonBox.StandardButton.Cancel)
            buttons.accepted.connect(box.accept)
            buttons.rejected.connect(box.reject)
            lay.addWidget(buttons)
            box.resize(420, 520)
            ok = box.exec() == W.QDialog.DialogCode.Accepted
            keys = [listing.item(i).data(NAME) for i in range(listing.count())
                    if listing.item(i).checkState() == QtCore.Qt.CheckState.Checked]
            box.deleteLater()
            if not ok:
                return
        ser["columns"] = keys
        self.dialog.window.history.poke()
        self.refresh()
        self.dialog.plot_page.refresh()

    def open_cell(self, row: int, column: int) -> None:
        if column < 1 or not (item := self.table.item(row, 0)):
            return
        name = item.data(NAME)
        key = self.keys[column - 1]
        cell = dict(self.rows)[name][column - 1]
        if not cell.members:
            return
        m, what = key.split(":", 1)
        sample = cell.members[0]
        if len(cell.members) > 1:
            menu = W.QMenu(self)
            actions = {menu.addAction(f"{s['name']} · {Path(s['files'][m]).name}"): s for s in cell.members}
            chosen = menu.exec(QtGui.QCursor.pos())
            menu.deleteLater()
            if not chosen:
                return
            sample = actions[chosen]
        if open_measurement(self.dialog.window, self.dialog.ser, sample, m, what.partition("@")[0]):
            self.dialog.window.activateWindow()
            self.dialog.window.raise_()

    def export(self, _checked=False, path: str = "") -> None:
        head = [self.table.horizontalHeaderItem(c).text() for c in range(self.table.columnCount())]
        head, rows, _ = ui.table_content(self.table, selection=False)
        if path:
            from . import xlsx

            xlsx.write(path, [(tr("Übersicht"), head, rows)])
        else:
            ui.save_xlsx(self, [(tr("Übersicht"), head, rows)], "uebersicht")


class PlotPage(W.QWidget):
    """Zwei Kennwerte gegeneinander: nur die Punkte, keine Gerade – ein Zusammenhang ist damit nicht belegt."""

    def __init__(self, dialog) -> None:
        super().__init__(dialog)
        self.dialog = dialog
        lay = W.QVBoxLayout(self)
        top = W.QHBoxLayout()
        self.x_key, self.y_key = W.QComboBox(), W.QComboBox()
        for label, box in (("x", self.x_key), ("y", self.y_key)):
            top.addWidget(W.QLabel(label))
            top.addWidget(box, 1)
            box.currentIndexChanged.connect(lambda _: self.draw())
        lay.addLayout(top)
        self.plot = pg.PlotWidget()
        self.plot.setBackground(None)
        lay.addWidget(self.plot, 1)
        self.info = W.QPlainTextEdit(readOnly=True)
        self.info.setMaximumHeight(120)
        lay.addWidget(self.info)

    def refresh(self) -> None:
        cols = [(k, v) for k, v in uebersicht.columns(self.dialog.ser) if k not in uebersicht.TEXT]
        shown = [k for k in uebersicht.chosen(self.dialog.ser) if k not in uebersicht.TEXT]
        for i, box in enumerate((self.x_key, self.y_key)):
            old = box.currentData()
            box.blockSignals(True)
            box.clear()
            for key, label in cols:
                box.addItem(tr(label), key)
            default = shown[min(i, len(shown) - 1)] if shown else None
            box.setCurrentIndex(max(0, box.findData(old if box.findData(old) >= 0 else default)) if cols else -1)
            box.blockSignals(False)
        self.draw()

    def draw(self) -> None:
        self.plot.clear()
        kx, ky = self.x_key.currentData(), self.y_key.currentData()
        if not kx or not ky:
            self.info.setPlainText(tr("Keine Kennwerte ausgewertet."))
            return
        points, missing = uebersicht.pairs(self.dialog.ser, kx, ky)
        self.plot.setLabel("bottom", self.x_key.currentText())
        self.plot.setLabel("left", self.y_key.currentText())
        x = [a.value for _, a, _ in points]
        y = [b.value for _, _, b in points]
        if points:
            self.plot.addItem(pg.ErrorBarItem(x=np.array(x), y=np.array(y),
                                              width=2 * np.array([a.sd or 0.0 for _, a, _ in points]),
                                              height=2 * np.array([b.sd or 0.0 for _, _, b in points]),
                                              pen=pg.mkPen(BLUE)))
            self.plot.plot(x, y, pen=None, symbol="o", symbolSize=8, symbolBrush=BLUE)
            for name, a, b in points:
                text = pg.TextItem(name, color="#555555", anchor=(0, 1))
                text.setPos(a.value, b.value)
                self.plot.addItem(text, ignoreBounds=True)
        lines = [tr(f"{len(points)} Proben mit beiden Werten (Fehlerbalken: ± Standardabweichung). Die Auftragung "
                    "belegt keinen ursächlichen Zusammenhang.")]
        mixed = uebersicht.mixed_columns(self.dialog.ser, [kx, ky])
        for k, found in mixed.items():
            lines.append(tr("Achtung, verschiedene Definitionen") + ": " + ", ".join(sorted(found)))
        lines += [f"{name}: " + "; ".join(f"{n} (n = {c.n}{', ⟳' if c.old else ''})" for n, c in (("x", a), ("y", b)))
                  for name, a, b in points if max(a.n, b.n) > 1 or a.old or b.old]
        if missing:
            lines.append(tr("Ohne beide Werte") + f" ({len(missing)}):")
            lines += [f"  {name}: {why}" for name, why in missing]
        self.info.setPlainText("\n".join(lines))


def _relative(path: Path, root: Path) -> str:
    return str(path.relative_to(root) if path.is_relative_to(root) else path)


class AssignDialog(W.QDialog):
    """Vorschlag Datei → Probe; übernommen wird erst, was hier bestätigt ist."""

    def __init__(self, parent, root: Path, proposals: list, skipped: list) -> None:
        super().__init__(parent)
        self.setWindowTitle(tr("Zuordnung Datei → Probe bestätigen"))
        self.proposals = proposals
        lay = W.QVBoxLayout(self)
        lay.addWidget(W.QLabel(tr("Vorschlag aus Ordner- und Dateinamen. Probenname ändern, um Dateien derselben Probe "
                                  "zuzuordnen; abwählen, was nicht übernommen werden soll."), wordWrap=True))
        self.table = W.QTableWidget(len(proposals), 4)
        self.table.setHorizontalHeaderLabels(translated_items(["Probe", "Methode", "Datei", "Hinweis"]))
        for r, p in enumerate(proposals):
            name = W.QTableWidgetItem(p.probe)
            name.setFlags(name.flags() | QtCore.Qt.ItemFlag.ItemIsUserCheckable)
            name.setCheckState(QtCore.Qt.CheckState.Checked)
            self.table.setItem(r, 0, name)
            for c, text in enumerate((series.LABELS[p.method], _relative(p.path, root), tr(p.note)), 1):
                item = W.QTableWidgetItem(text)
                item.setFlags(item.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
                self.table.setItem(r, c, item)
        self.table.horizontalHeader().setSectionResizeMode(W.QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setStretchLastSection(True)
        lay.addWidget(self.table, 1)
        if skipped:
            listing = W.QPlainTextEdit(readOnly=True, maximumHeight=90)
            listing.setPlainText(tr(f"Nicht übernommen ({len(skipped)}):") + "\n"
                                 + "\n".join(f"{_relative(p, root)}: {tr(why)}" for p, why in skipped))
            lay.addWidget(listing)
        self.repeat = W.QCheckBox(tr("Mehrere Dateien derselben Methode an einer Probe sind Wiederholmessungen "
                                     "(mitteln)"))
        self.repeat.setToolTip(tr("Ohne Haken bleibt jede weitere Datei eine eigene Probe „Name (2)“."))
        lay.addWidget(self.repeat)
        buttons = W.QDialogButtonBox()
        buttons.addButton(tr("Zuordnung übernehmen"), W.QDialogButtonBox.ButtonRole.AcceptRole)
        buttons.addButton(tr("Abbrechen"), W.QDialogButtonBox.ButtonRole.RejectRole)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        lay.addWidget(buttons)
        self.resize(900, 560)

    def chosen(self) -> list:
        return [p._replace(probe=self.table.item(r, 0).text()) for r, p in enumerate(self.proposals)
                if self.table.item(r, 0).checkState() == QtCore.Qt.CheckState.Checked]
