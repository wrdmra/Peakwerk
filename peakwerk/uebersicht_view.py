"""Oberfläche der Probenübersicht (Roadmap X3): Tabelle je Probe mit Filter und Spaltenwahl, Auftragung zweier
Kennwerte, Bestätigung der Zuordnung und Öffnen einer Messung mit den Einstellungen, aus denen ihr Wert stammt."""
from __future__ import annotations

import copy
import math
import re
from datetime import date
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets as W

from . import series, spalten, ui, uebersicht, vergleich, vorlagen_view, wiederholung
from .i18n import tr, translated_items

NAME = QtCore.Qt.ItemDataRole.UserRole
BLUE = "#1f5fbf"
# Reiter je Methode (Stelle in MainWindow.views) und Bedienelemente der Vorlage
VIEWS = {"nmr": 0, "ir": 1, "uv": 3, "chrom": 4, "thermal": 5, "xrd": 6, "pl": 7, "cv": 8, "raman": 11, "cd": 12,
         "dls": 14, "ms": 2, "decay": 9, "epr": 10, "cif": 13}
WIDGETS = {"nmr": ("total_h",), "ir": ("prom", ("baseline", "base"), "atr"),
           "chrom": ("t_from", "t_to", "min_pct", "snr", "dilution", "istd_conc"), "uv": ("lo", "rel"),
           "thermal": ("min_loss", "rate", "mass", "endo_up", "rel"), "xrd": ("anode", "min_rel", "instr", "k"),
           "dls": ("t", "eta", "n", "lam", "theta"), "pl": ("lo", "rel"), "raman": ("use_base", "width", "lo", "rel"),
           "cd": ("conc", "d", "lo", "rel"), "cv": ("ref", "rel"), "ms": (), "decay": ("n",),
           "epr": ("nu", "rel", "multiplet"), "cif": ()}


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
    if method == "decay":  # die Übersicht rechnet Exponentialterme ohne IRF
        view.set_irf(None)
        view.model.setCurrentIndex(0)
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
        with vorlagen_view.ohne_vorgabe(window, index):  # hier gilt die Vorlage der Reihe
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
    with vorlagen_view.ohne_vorgabe(window, index):
        apply_template(view, method, p, what)
        view.open_path(path)
        _after_open(view, method, p, what)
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


def _number_column(text: str) -> float | None:
    """„12.3 ± 0.4“ → 12.3 (None, wenn keine Zahl am Anfang steht)."""
    found = re.match(r"\s*(-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)(?![\d.])", text)
    return float(found[1]) if found else None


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
        top.addWidget(ui.button("Word-Bericht …", self.report,
                                "Ausgewählte Proben mit Kennwerten, Abbildungen und Herkunft als Word-Dokument"))
        top.addWidget(ui.button("Datenpaket …", self.package,
                                "Rohdaten, Kurven, Struktur und Kennwerte für ein Datenarchiv; nichts wird hochgeladen"))
        lay.addLayout(top)
        own = W.QHBoxLayout()
        for text, slot, tip in (
                ("Neue Spalte …", self.new_column, "Eigene Spalte je Probe: Zahl mit Einheit, Text oder Datum"),
                ("Spalte löschen …", self.delete_column, ""),
                ("Ausfüllen …", self.fill, "Einen Wert in die markierten bzw. alle angezeigten Proben schreiben"),
                ("Aus Excel einfügen", self.paste_excel, "Kopierter Bereich mit Kopfzeile; erste Spalte ist der "
                                                          "Probenname (Strg+V)"),
                ("Laborjournal (Word) …", self.eln_dialog, "ELN-Exporte lesen; die Dateien lassen sich auch hierher ziehen"),
                ("Aus Ansatzrechner", self.take_ansatz, "Mengen und Äquivalente in die markierten Proben"),
                ("Aus Nanopartikel-Blatt", self.take_sheet, "Zahlenwerte des Blatts in eine Probe")):
            own.addWidget(ui.button(text, slot, tip))
        own.addStretch()
        lay.addLayout(own)
        self.setAcceptDrops(True)
        self.table = W.QTableWidget(0, 0)
        trigger = W.QAbstractItemView.EditTrigger
        self.table.setEditTriggers(trigger.DoubleClicked | trigger.EditKeyPressed | trigger.AnyKeyPressed)
        self.table.itemChanged.connect(self._edited)
        QtGui.QShortcut(QtGui.QKeySequence.StandardKey.Paste, self.table, self.paste_excel,
                        context=QtCore.Qt.ShortcutContext.WidgetShortcut)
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
        t.blockSignals(True)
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
            item.setFlags(item.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
            t.setItem(r, 0, item)
            for c, cell in enumerate(cells, 1):
                item = _Item(cell.text, cell.value)
                if not self.keys[c - 1].startswith("syn:"):
                    item.setFlags(item.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
                if cell.note:
                    item.setToolTip(cell.note)
                if cell.state != uebersicht.OK:
                    item.setForeground(QtGui.QColor("#b03a2e" if cell.state == uebersicht.FAILED else "#7a7a7a"))
                elif cell.old:
                    item.setForeground(QtGui.QColor("#9a6700"))
                t.setItem(r, c, item)
        t.setSortingEnabled(True)
        t.blockSignals(False)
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

    # ------------------------------------------------------------------ eigene Spalten
    def _changed(self) -> None:
        self.dialog.window.history.poke()
        self.refresh()
        self.dialog.plot_page.refresh()

    def _say(self, text: str) -> None:
        self.dialog.output.setPlainText(text)

    def _edited(self, item) -> None:
        key = self.keys[item.column() - 1] if item.column() else ""
        if not key.startswith("syn:"):
            return
        ser, probe = self.dialog.ser, self.table.item(item.row(), 0).data(NAME)
        f = spalten.field(ser, key[4:])
        try:
            spalten.set_value(ser, [probe], f["name"], spalten.parse(f, item.text()))
        except ValueError as e:
            self._say(f"{probe}, {f['name']}: {e}")
        # erst nach dem Ende der Eingabe neu aufbauen (sonst löscht sich die bearbeitete Zelle selbst)
        QtCore.QTimer.singleShot(0, self, self._changed)

    def selected_probes(self) -> list[str]:
        rows = sorted({i.row() for i in self.table.selectedIndexes() if not self.table.isRowHidden(i.row())})
        return [self.table.item(r, 0).data(NAME) for r in rows]

    def new_column(self, _checked=False, spec: tuple[str, str, str] | None = None) -> None:
        if spec is None:
            box = W.QDialog(self)
            box.setWindowTitle(tr("Neue Spalte"))
            form = W.QFormLayout(box)
            name, unit = W.QLineEdit(), W.QLineEdit(placeholderText=tr("z. B. °C, h, mmol (nur bei Zahlen)"))
            kind = W.QComboBox()
            for text, data in (("Zahl", spalten.NUMBER), ("Text", spalten.TEXT), ("Datum", spalten.DATE)):
                kind.addItem(tr(text), data)
            form.addRow(tr("Name"), name)
            form.addRow(tr("Typ"), kind)
            form.addRow(tr("Einheit"), unit)
            buttons = W.QDialogButtonBox(W.QDialogButtonBox.StandardButton.Ok | W.QDialogButtonBox.StandardButton.Cancel)
            buttons.accepted.connect(box.accept)
            buttons.rejected.connect(box.reject)
            form.addRow(buttons)
            ok = box.exec() == W.QDialog.DialogCode.Accepted
            spec = name.text(), kind.currentData(), unit.text()
            box.deleteLater()
            if not ok:
                return
        try:
            spalten.add_field(self.dialog.ser, *spec)
        except ValueError as e:
            self._say(str(e))
            return
        self._changed()

    def _ask_column(self, title: str) -> str | None:
        names = [f["name"] for f in spalten.fields(self.dialog.ser)]
        if not names:
            self._say(tr("Noch keine eigene Spalte."))
            return None
        current = self.keys[self.table.currentColumn() - 1] if self.table.currentColumn() > 0 else ""
        start = names.index(current[4:]) if current.startswith("syn:") and current[4:] in names else 0
        name, ok = W.QInputDialog.getItem(self, title, tr("Spalte"), names, start, False)
        return name if ok else None

    def delete_column(self, _checked=False, name: str | None = None) -> None:
        name = name or self._ask_column(tr("Spalte löschen"))
        if name:
            spalten.remove_field(self.dialog.ser, name)
            self._say(tr(f"Spalte {name} gelöscht (rückgängig mit Strg+Z)."))
            self._changed()

    def fill(self, _checked=False, name: str | None = None, text: str | None = None) -> None:
        """Ein Wert für viele Proben: die markierten, bei höchstens einer Markierung alle angezeigten."""
        ser = self.dialog.ser
        name = name or self._ask_column(tr("Ausfüllen"))
        if not name:
            return
        probes = self.selected_probes()
        if len(probes) < 2:
            probes = [self.table.item(r, 0).data(NAME) for r in range(self.table.rowCount())
                      if not self.table.isRowHidden(r)]
        f = spalten.field(ser, name)
        if text is None:
            text, ok = W.QInputDialog.getText(self, tr("Ausfüllen"), tr(
                f"Wert von {spalten.label(f)} für {len(probes)} Proben (leer löscht):"))
            if not ok:
                return
        try:
            value = spalten.parse(f, text)
        except ValueError as e:
            self._say(str(e))
            return
        spalten.set_value(ser, probes, name, value)
        self._say(tr(f"{name}: {len(probes)} Proben gesetzt."))
        self._changed()

    def paste_excel(self, _checked=False, text: str | None = None) -> list[str]:
        text = W.QApplication.clipboard().text() if text is None else text
        count, messages = spalten.paste(self.dialog.ser, text)
        messages = [tr(f"{count} Zellen übernommen.")] + messages
        self._say("\n".join(messages))
        self._changed()
        return messages

    def take_ansatz(self, _checked=False, probes: list[str] | None = None) -> None:
        from . import ansatz

        window = self.dialog.window
        dialog = window._tool_dialogs.get("ansatz_dialog")
        state = dialog.state() if dialog else window.tool_states.get("ansatz_dialog") or {}
        rows = [ansatz.Row.from_dict(d) for d in state.get("rows", []) if isinstance(d, dict)]
        probes = probes or self.selected_probes()
        if not rows:
            self._say(tr("Im Ansatzrechner ist kein Ansatz offen."))
            return
        if not probes:
            self._say(tr("Zuerst die Proben in der Tabelle markieren."))
            return
        result = ansatz.calculate(rows, state.get("ref"))
        roles = {ansatz.EDUKT: "S", ansatz.PRODUKT: "P", ansatz.LOESUNGSMITTEL: "L"}
        items, solvents = [], []
        for row, out in zip(rows, result.rows):
            role = roles.get(row.role, "R")
            name = row.name or row.formula or "?"
            if role == "L":
                solvents.append((name, out.volume))
                continue
            items.append({"role": role, "name": name, "mass_mg": out.mass, "n_mmol": out.n, "eq": out.eq,
                          "volume_ml": out.volume, "yield_pct": out.yield_pct})
        values = spalten.amounts(items)
        for k, (name, volume) in enumerate(solvents, 1):
            suffix = "" if k == 1 else f" {k}"
            values["Lösungsmittel" + suffix] = (spalten.TEXT, "", name)
            if volume is not None:
                values["V Lösungsmittel" + suffix] = (spalten.NUMBER, "mL", volume)
        messages = [e.error for e in result.rows if e.error]
        for column, unit, key in (("Temperatur", "°C", "temperature"), ("Zeit", "h", "time")):
            if text := str(state.get(key) or "").strip():
                try:
                    values[column] = (spalten.NUMBER, unit, spalten.parse({"kind": spalten.NUMBER, "unit": unit}, text))
                except ValueError as e:
                    messages.append(str(e))
        for probe in probes:
            messages += spalten.take(self.dialog.ser, probe, values)
        self._say("\n".join([tr(f"Ansatz in {len(probes)} Proben übernommen."), *dict.fromkeys(map(tr, messages))]))
        self._changed()

    def take_sheet(self, _checked=False, probe: str | None = None) -> None:
        """Zahlenwerte, wie sie im Nanopartikel-Blatt stehen, in eine Probe schreiben (Stand von jetzt)."""
        window, ser = self.dialog.window, self.dialog.ser
        if not window.blatt:
            self._say(tr("Das Nanopartikel-Blatt ist leer."))
            return
        window.nanoparticle_sheet()
        sheet = window._blatt_dialog
        sheet.refresh()
        values = {}
        for row in sheet.rows():
            label, text = row[0], row[1]
            number = _number_column(text)
            if number is None:
                continue
            title, _, unit = label.partition(" / ")
            values[f"Blatt: {title}"] = (spalten.NUMBER, unit, number)
            if found := re.search(r"±\s*(\d+(?:\.\d+)?)", text):
                values[f"Blatt: ± {title}"] = (spalten.NUMBER, unit, float(found[1]))
        if not values:
            self._say(tr("Das Nanopartikel-Blatt enthält keine Zahlenwerte."))
            return
        names = list(spalten.probes(ser))
        if probe is None:
            wanted = window.blatt.get("name", "")
            selected = self.selected_probes()
            start = next((names.index(n) for n in (wanted, *selected) if n in names), 0)
            probe, ok = W.QInputDialog.getItem(self, tr("Aus Nanopartikel-Blatt"), tr("Probe"), names, start, False)
            if not ok:
                return
        messages = spalten.take(ser, probe, values)
        self._say("\n".join([tr(f"{len(values)} Werte des Nanopartikel-Blatts in {probe} übernommen."), *messages]))
        self._changed()

    # ------------------------------------------------------------------ Laborjournal
    def eln_dialog(self) -> None:
        files, _ = W.QFileDialog.getOpenFileNames(self, tr("Laborjournal-Exporte"), ui.settings().value("last_dir", ""),
                                                  "Word (*.docx)")
        if files:
            self.import_eln(files)

    def import_eln(self, files: list, confirm=None) -> int:
        from . import eln_view

        return eln_view.load(self, [Path(f) for f in files], confirm)

    def dragEnterEvent(self, event) -> None:
        if any(u.toLocalFile().lower().endswith(".docx") for u in event.mimeData().urls()):
            event.acceptProposedAction()

    def dropEvent(self, event) -> None:
        files = [u.toLocalFile() for u in event.mimeData().urls() if u.toLocalFile().lower().endswith(".docx")]
        event.acceptProposedAction()
        QtCore.QTimer.singleShot(0, self, lambda: self.import_eln(files))

    def open_cell(self, row: int, column: int) -> None:
        if column < 1 or not (item := self.table.item(row, 0)) or self.keys[column - 1].startswith("syn:"):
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

    def report_dialog(self):
        """Vorauswahl: die markierten Proben, sonst die angezeigten; Spalten wie in der Tabelle."""
        from .projektbericht_view import ReportDialog

        t = self.table
        order = [t.item(r, 0).data(NAME) for r in range(t.rowCount())]
        shown = [n for r, n in enumerate(order) if not t.isRowHidden(r)]
        return ReportDialog(self, self.dialog.ser, self.keys, order, self.selected_probes() or shown)

    def report(self, _checked=False) -> None:
        if not self.rows:
            self._say(tr("Noch keine Proben in der Übersicht."))
            return
        box = self.report_dialog()
        box.exec()
        box.deleteLater()

    def package(self):
        from . import datenpaket_view

        return datenpaket_view.open_dialog(self.dialog.window, self.selected_probes())

    def export(self, _checked=False, path: str = "") -> None:
        head = [self.table.horizontalHeaderItem(c).text() for c in range(self.table.columnCount())]
        head, rows, _ = ui.table_content(self.table, selection=False)
        if path:
            from . import xlsx

            xlsx.write(path, [(tr("Übersicht"), head, rows)])
        else:
            ui.save_xlsx(self, [(tr("Übersicht"), head, rows)], "uebersicht")


# Okabe-Ito: auch bei Farbfehlsichtigkeit unterscheidbar; dazu je Gruppe eine eigene Form
PALETTE = ("#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9", "#000000", "#999999")
SYMBOLS = ("o", "s", "t", "d", "+")


class PlotPage(W.QWidget):
    """Eine Größe gegen eine andere, nach einer dritten gefärbt: nur die Punkte, keine Gerade – ein Zusammenhang ist
    damit nicht belegt. Textspalten stehen als Kategorien auf der Achse."""

    def __init__(self, dialog) -> None:
        super().__init__(dialog)
        self.dialog = dialog
        lay = W.QVBoxLayout(self)
        top = W.QHBoxLayout()
        self.x_key, self.y_key, self.color_key = W.QComboBox(), W.QComboBox(), W.QComboBox()
        for label, box in (("x", self.x_key), ("y", self.y_key), (tr("Farbe nach"), self.color_key)):
            top.addWidget(W.QLabel(label))
            top.addWidget(box, 1)
            box.currentIndexChanged.connect(lambda _: self.draw())
        lay.addLayout(top)
        self.plot = pg.PlotWidget()
        self.plot.setBackground(None)
        self.legend = self.plot.addLegend(offset=(-10, 10))
        lay.addWidget(self.plot, 1)
        self.info = W.QPlainTextEdit(readOnly=True)
        self.info.setMaximumHeight(120)
        lay.addWidget(self.info)
        self.groups: list = []  # je Farbe: (Beschriftung, Farbe, Form, Punkte)
        self.means: list = []  # (x, Mittelwert, s, n) bei mehreren Proben mit gleichem x

    def refresh(self) -> None:
        ser = self.dialog.ser
        cols = [(k, v) for k, v in uebersicht.columns(ser) if k not in uebersicht.TEXT]
        shown = [k for k in uebersicht.chosen(ser) if k not in uebersicht.TEXT]
        own = [k for k in shown if k.startswith("syn:") and not uebersicht.is_category(ser, k)]
        measured = [k for k in shown if not k.startswith("syn:")]
        # Vorgabe: erste Synthesezahl gegen ersten Kennwert
        defaults = (own[:1] or shown[:1], measured[:1] or shown[1:2] or shown[:1], [""])
        for box, default in zip((self.x_key, self.y_key, self.color_key), defaults):
            old = box.currentData()
            box.blockSignals(True)
            box.clear()
            if box is self.color_key:
                box.addItem(tr("keine"), "")
            for key, label in cols:
                box.addItem(tr(label), key)
            want = old if old is not None and box.findData(old) >= 0 else (default[0] if default else None)
            box.setCurrentIndex(max(0, box.findData(want)) if box.count() else -1)
            box.blockSignals(False)
        self.draw()

    def _axis(self, side: str, key: str, cells: list) -> list[float]:
        """Lage je Punkt und passende Teilstriche: Kategorien, Datum oder Zahl."""
        axis = self.plot.getAxis(side)
        ser = self.dialog.ser
        f = spalten.field(ser, key[4:]) if key.startswith("syn:") else None
        if uebersicht.is_category(ser, key):
            names = sorted({c.text for c in cells})
            axis.setTicks([[(i, n) for i, n in enumerate(names)]])
            return [float(names.index(c.text)) for c in cells]
        values = [c.value for c in cells]
        if f and f["kind"] == spalten.DATE:
            days = sorted(set(values))
            step = max(1, len(days) // 8)
            axis.setTicks([[(d, date.fromordinal(int(d)).strftime("%d.%m.%y")) for d in days[::step]]])
        else:
            axis.setTicks(None)
        return values

    def _colors(self, key: str, names: list[str]) -> list[tuple[str, str, str]]:
        """Je Probe (Beschriftung, Farbe, Form) nach der dritten Spalte."""
        if not key:
            return [("", BLUE, "o")] * len(names)
        ser = self.dialog.ser
        cells = {name: c[0] for name, c in uebersicht.table(ser, [key])}
        found = [cells[n] for n in names]
        labels = [c.text.split(" ±")[0].rstrip(" ⟳*◆≠") or tr("keine Angabe") for c in found]
        distinct = sorted({(c.value is None, c.value if c.value is not None else 0.0, t) for c, t in zip(found, labels)})
        order = list(dict.fromkeys(t for *_, t in distinct))
        numbers = [c.value for c in found if c.value is not None]
        if len(order) > len(PALETTE) and len(numbers) >= len(order) - 1:  # viele Zahlen: Farbverlauf (viridis)
            cmap = pg.colormap.get("viridis")
            lo, hi = min(numbers), max(numbers)
            steps = np.linspace(lo, hi, 5)

            def bin_of(v: float) -> int:
                return int(np.argmin(np.abs(steps - v)))

            return [(tr("keine Angabe"), "#999999", "x") if c.value is None else
                    ("≈ " + format(steps[bin_of(c.value)], ".4g"), cmap.map(bin_of(c.value) / 4.0 * 0.9, "qcolor").name(),
                     SYMBOLS[bin_of(c.value) % len(SYMBOLS)]) for c in found]
        style = {t: (PALETTE[i % len(PALETTE)], SYMBOLS[(i + i // len(PALETTE)) % len(SYMBOLS)])
                 for i, t in enumerate(order)}
        return [(t, *style[t]) for t in labels]

    def draw(self) -> None:
        self.plot.clear()
        self.legend.clear()
        self.groups, self.means = [], []
        kx, ky = self.x_key.currentData(), self.y_key.currentData()
        ser = self.dialog.ser
        if not kx or not ky:
            self.info.setPlainText(tr("Keine Kennwerte ausgewertet."))
            return
        points, missing = uebersicht.pairs(ser, kx, ky)
        self.plot.setLabel("bottom", self.x_key.currentText())
        self.plot.setLabel("left", self.y_key.currentText())
        x = self._axis("bottom", kx, [a for _, a, _ in points])
        y = self._axis("left", ky, [b for _, _, b in points])
        styles = self._colors(self.color_key.currentData(), [name for name, _, _ in points])
        groups: dict = {}
        for i, style in enumerate(styles):
            groups.setdefault(style, []).append(i)
        lone = len(groups) == 1 and not self.color_key.currentData()
        for (label, color, symbol), idx in groups.items():
            px, py = np.array([x[i] for i in idx]), np.array([y[i] for i in idx])
            self.plot.addItem(pg.ErrorBarItem(
                x=px, y=py, pen=pg.mkPen(color), width=2 * np.array([points[i][1].sd or 0.0 for i in idx]),
                height=2 * np.array([points[i][2].sd or 0.0 for i in idx])))
            scatter = pg.ScatterPlotItem(x=px, y=py, data=[points[i][0] for i in idx], symbol=symbol, size=10,
                                         brush=pg.mkBrush(color), pen=pg.mkPen(color), hoverable=True,
                                         tip=lambda x, y, data: data)
            self.plot.addItem(scatter)
            if not lone:
                self.legend.addItem(scatter, label)
            self.groups.append((label, color, symbol, [points[i][0] for i in idx]))
            # Wiederholungen: mehrere Proben mit gleichem x derselben Farbe
            if not uebersicht.is_category(ser, ky):
                for value in sorted(set(px)):
                    same = py[px == value]
                    if len(same) > 1 and kx.startswith("syn:"):
                        stat = wiederholung.stats(list(same))
                        self.means.append((float(value), stat.mean, stat.sd, stat.n))
                        self.plot.addItem(pg.ErrorBarItem(x=np.array([value]), y=np.array([stat.mean]),
                                                          height=np.array([2 * stat.sd]), beam=0,
                                                          pen=pg.mkPen(color, width=3)))
                        self.plot.plot([value], [stat.mean], pen=None, symbol="d", symbolSize=17,
                                       symbolPen=pg.mkPen(color, width=2), symbolBrush=None)
        self.legend.setVisible(not lone and bool(points))
        if len(points) <= 25:  # sonst überdecken sich die Namen; dann zeigt sie der Mauszeiger
            for (name, _, _), px_, py_ in zip(points, x, y):
                text = pg.TextItem(name, color="#555555", anchor=(0, 1))
                text.setPos(px_, py_)
                self.plot.addItem(text, ignoreBounds=True)
        self.plot.autoRange()
        lines = [tr(f"{len(points)} Proben mit beiden Werten (Fehlerbalken: ± Standardabweichung). Die Auftragung "
                    "belegt keinen ursächlichen Zusammenhang.")]
        if len(points) < 5:
            lines.append(tr("Weniger als 5 Punkte: daraus lässt sich kein Zusammenhang ablesen."))
        if self.means:
            lines.append(tr("Offene Raute: Mittelwert ± s der Proben mit gleichem x und gleicher Farbe."))
            lines += [f"  x = {v:g}: {m:.4g} ± {s:.2g} (n = {n})" for v, m, s, n in self.means]
        mixed = uebersicht.mixed_columns(ser, [kx, ky])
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
        rules = W.QHBoxLayout()
        rules.addWidget(W.QLabel(tr("Probenname aus")))
        self.rule = W.QComboBox()
        for text, data in (("Ordner- und Dateiname (Vorschlag)", "folder"), ("ersten n Zeichen", "first"),
                           ("Anfang bis zum Trennzeichen", "until"), ("regulärem Ausdruck", "regex")):
            self.rule.addItem(tr(text), data)
        self.count = W.QSpinBox(minimum=1, maximum=100, value=6)
        self.text = W.QLineEdit("_", placeholderText=tr("Trennzeichen oder Muster, z. B. ^([A-Z]+\\d+)"))
        self.rule_info = ui.muted("")
        for w in (self.rule, self.count, self.text):
            rules.addWidget(w)
        rules.addWidget(self.rule_info, 1)
        lay.addLayout(rules)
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
        self.rule.currentIndexChanged.connect(lambda _: self.apply_rule())
        self.count.valueChanged.connect(lambda _: self.apply_rule())
        self.text.textChanged.connect(lambda _: self.apply_rule())
        self.apply_rule()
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

    def apply_rule(self) -> None:
        """Vorschau: die Probenspalte nach der gewählten Regel füllen (Eingaben von Hand gehen dabei verloren)."""
        rule = self.rule.currentData()
        self.count.setVisible(rule == "first")
        self.text.setVisible(rule in ("until", "regex"))
        missed = 0
        try:
            for r, p in enumerate(self.proposals):
                arg = self.count.value() if rule == "first" else self.text.text()
                name, ok = uebersicht.rule_name(p.path, rule, arg, p.probe)
                self.table.item(r, 0).setText(name)
                missed += not ok
        except ValueError as e:
            self.rule_info.setText(tr(str(e)))
            return
        self.rule_info.setText(tr(f"Regel passt bei {missed} Dateien nicht: dort bleibt der Vorschlag.") if missed else "")

    def chosen(self) -> list:
        return [p._replace(probe=self.table.item(r, 0).text()) for r, p in enumerate(self.proposals)
                if self.table.item(r, 0).checkState() == QtCore.Qt.CheckState.Checked]
