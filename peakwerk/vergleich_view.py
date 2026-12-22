"""Fenster „Proben vergleichen“: je Methode (DLS, UV/Vis, IR, Fluoreszenz) Kurven übereinander und eine
Wertetabelle mit Differenz zur ersten Probe. Der Zustand liegt in ``window.vergleich`` und wandert in die Sitzung."""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from . import i18n, tabelle, ui, vergleich
from .i18n import tr, KeyComboBox
from .nmr.view import _fill, _table
from .plot import make_plot

# Okabe-Ito: auch bei Farbfehlsichtigkeit unterscheidbar (Gelb wäre auf Weiß zu blass). Ab der achten Probe
# zusätzlich gestrichelt.
COLORS = ("#0072b2", "#d55e00", "#009e73", "#cc79a7", "#e69f00", "#56b4e9", "#000000")
XLABEL = {"dls": "d / nm", "uv": "λ / nm", "ir": "Wellenzahl / cm⁻¹", "pl": "λ / nm"}
UNITS = {"dls": "nm", "uv": "nm", "ir": "cm⁻¹", "pl": "nm"}
AT = {"dls": 100.0, "uv": 400.0, "ir": 1700.0, "pl": 500.0}


def classify(window, path: Path) -> str | None:
    """Methodenkürzel, wenn die Datei zu einer vergleichbaren Methode gehört: gemerkte Leseregel, Gerätedatei am
    Inhalt, Tabellen nach Vorlage bzw. Kopfzeile, offenem Reiter und Zahlenbereich, sonst wie beim Öffnen."""
    from . import app, tabelle_view

    if not path.is_file() or path.suffix.lower() == app.SESSION:
        return None
    views = tabelle_view.views()
    current = None if window.pages.currentIndex() == 0 else window.tabs.currentWidget()
    if rez := tabelle.lookup(path):
        method = rez["method"]
    elif path.suffix.lower() in tabelle.SUFFIXES and app.sniffed(path) is None and not (path.parent / "acqus").is_file():
        # nicht ``_target``: das schickt jede CSV ohne offenen Reiter zum IR, erst der Tabellendialog korrigiert das
        try:
            text = tabelle.lines(path)
            rez = next((r for t in tabelle_view.templates() if (r := tabelle.from_template(text, t))), None) \
                or tabelle.guess(text, next((m for m, cls in views.items() if isinstance(current, cls)), None))
            method = rez["method"]
        except (OSError, ValueError, IndexError):
            return None
    else:
        target = window._target(path, current)
        method = next((m for m, cls in views.items() if cls is target), None)
    return method if method in vergleich.METHODS else None


def choose_spectra(parent, path: Path, names: list[str]) -> list[str] | None:
    """Welche Spektren einer Datei mit mehreren? ``None`` bei Abbruch."""
    d = QtWidgets.QDialog(parent, windowTitle=tr("Spektren wählen"))
    lst = QtWidgets.QListWidget()
    on = vergleich.preselected(names)
    for n in names:
        it = QtWidgets.QListWidgetItem(n)
        it.setFlags(it.flags() | QtCore.Qt.ItemFlag.ItemIsUserCheckable)
        it.setCheckState(QtCore.Qt.CheckState.Checked if n in on else QtCore.Qt.CheckState.Unchecked)
        lst.addItem(it)
    buttons = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok
                                         | QtWidgets.QDialogButtonBox.StandardButton.Cancel)
    buttons.accepted.connect(d.accept)
    buttons.rejected.connect(d.reject)
    lay = QtWidgets.QVBoxLayout(d)
    lay.addWidget(QtWidgets.QLabel(path.name))
    lay.addWidget(lst)
    lay.addWidget(buttons)
    i18n.translate_tree(d)
    ok = d.exec() == QtWidgets.QDialog.DialogCode.Accepted
    chosen = [lst.item(i).text() for i in range(lst.count())
              if lst.item(i).checkState() == QtCore.Qt.CheckState.Checked]
    d.deleteLater()
    return chosen if ok else None


class CompareView(QtWidgets.QWidget):
    """Vergleich einer Methode; ``state`` ist der Eintrag in ``window.vergleich`` und wird direkt geändert."""

    def __init__(self, dialog: "CompareDialog", method: str, state: dict) -> None:
        super().__init__()
        self.dialog, self.method, self.state = dialog, method, state
        self._cache: dict[tuple, tuple] = {}
        self.curves: list[tuple[str, np.ndarray, np.ndarray]] = []  # sichtbare Proben (Name, x, y) wie geladen

        self.plot, self.vb = make_plot(tr(XLABEL[method]))
        self.vb.invertX(method == "ir")
        item = self.plot.getPlotItem()
        item.showAxis("left")
        if method == "dls":
            item.getAxis("bottom").setLogMode(True)  # Kurven liegen bei log10(d)
        self.legend = item.addLegend(offset=(-10, 10))

        self.list = QtWidgets.QListWidget()
        self.list.setToolTip(tr("Doppelklick: umbenennen; Haken: einblenden. Die erste Probe ist die Vergleichsbasis."))
        self.list.itemChanged.connect(self._item_changed)
        self.norm = KeyComboBox()
        for key, text in (("none", "keine"), ("max", "Maximum"), ("at", "Wert an einer Stelle")):
            self.norm.addItem(text, key)
        self.norm.setCurrentIndex(self.norm.findData(state.get("norm", "none")))
        self.at = QtWidgets.QDoubleSpinBox(decimals=1, minimum=0, maximum=100000, suffix=f" {UNITS[method]}",
                                           value=state.get("at", AT[method]))
        self.offset = QtWidgets.QDoubleSpinBox(decimals=0, minimum=0, maximum=200, singleStep=10, suffix=" %",
                                               value=state.get("offset", 0.0))
        self.offset.setToolTip(tr("Senkrechter Versatz je Probe in Prozent der höchsten Kurve"))
        form = QtWidgets.QFormLayout()
        form.addRow("Normieren", self.norm)
        form.addRow("bei", self.at)
        form.addRow("Versatz", self.offset)
        if method == "dls":
            self.basis = KeyComboBox()
            self.basis.currentIndexChanged.connect(lambda _: self._set("basis", self.basis.currentData()))
            form.addRow("Gewichtung", self.basis)
        if method == "ir":
            self.trans = QtWidgets.QCheckBox("Als Transmission anzeigen")
            self.trans.setChecked(state.get("trans", True))
            self.trans.toggled.connect(lambda on: self._set("trans", on))
            self.tol = QtWidgets.QDoubleSpinBox(decimals=0, minimum=1, maximum=100, suffix=" cm⁻¹",
                                                value=state.get("tol", 10.0))
            self.tol.setToolTip(tr("Banden gelten als dieselbe, wenn ihr Abstand höchstens so groß ist"))
            self.tol.valueChanged.connect(lambda v: self._set("tol", v))
            self.top = QtWidgets.QSpinBox(minimum=1, maximum=50, value=state.get("top", 10))
            self.top.valueChanged.connect(lambda v: self._set("top", v))
            form.addRow(self.trans)
            form.addRow("Toleranz", self.tol)
            form.addRow("Stärkste Banden", self.top)
        if method == "pl":
            self.lo = QtWidgets.QDoubleSpinBox(decimals=0, minimum=0, maximum=1500, suffix=" nm",
                                               value=state.get("lo", 0.0))
            self.lo.setToolTip(tr("Maxima erst ab hier (Streulicht der Anregung ausschließen)"))
            self.lo.valueChanged.connect(lambda v: self._set("lo", v))
            form.addRow("Auswerten ab", self.lo)
        self.norm.currentIndexChanged.connect(lambda _: self._set("norm", self.norm.currentData()))
        self.at.valueChanged.connect(lambda v: self._set("at", v))
        self.offset.valueChanged.connect(lambda v: self._set("offset", v))

        move = QtWidgets.QHBoxLayout()
        move.addWidget(ui.button("Nach oben", lambda: self.move_sample(-1)))
        move.addWidget(ui.button("Nach unten", lambda: self.move_sample(1)))
        side = ui.inspector(
            ui.column(ui.button("Dateien hinzufügen …", self.dialog.add_dialog, primary=True), self.list, move,
                      ui.button("Entfernen", self.remove_sample)),
            ui.Section("Darstellung", form),
            ui.Section("Export", ui.column(ui.button("Bild exportieren …", self.export_image),
                                           ui.button("Tabelle exportieren (CSV) …", self.export_table))))
        self.table = _table([""])
        self.info = ui.Hint()
        vsplit = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        vsplit.addWidget(self.plot)
        vsplit.addWidget(ui.column(self.table, self.info))
        vsplit.setSizes([460, 230])
        split = QtWidgets.QSplitter()
        split.addWidget(vsplit)
        split.addWidget(side)
        split.setStretchFactor(0, 1)
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(8, 6, 0, 0)
        lay.addWidget(split)
        self.rebuild()

    # ------------------------------------------------------------ Proben

    @property
    def samples(self) -> list[dict]:
        return self.state["samples"]

    def add(self, paths: list[Path]) -> None:
        for p in paths:
            try:
                names = vergleich.spectrum_names(self.method, p)
                chosen = choose_spectra(self, p, names) if names else [""]
                if chosen is None:
                    continue
                basis = self.state.get("basis", "")
                if self.method == "dls":
                    basis = next(iter(vergleich.bases([p])), "") if basis not in vergleich.bases([p]) else basis
                for s in chosen:
                    if any(x["path"] == str(p) and x["spectrum"] == s for x in self.samples):
                        continue
                    vergleich.load(self.method, p, s, basis)  # erst prüfen, ob lesbar
                    self.samples.append({"path": str(p), "spectrum": s, "on": True, "color": self._free_color(),
                                         "name": self._unique(f"{p.stem} · {s}" if s else p.stem)})
                    if self.method == "dls":
                        self.state.setdefault("basis", basis)
            except (OSError, ValueError) as e:
                QtWidgets.QMessageBox.warning(self, tr("Proben vergleichen"), f"{p.name}: {tr(str(e))}")
        if self.method == "pl":
            self.state.setdefault("norm", "max")  # wie der Reiter: auf das Maximum normiert
            self.norm.setCurrentIndex(self.norm.findData(self.state["norm"]))
        self.rebuild()

    def _free_color(self) -> int:
        used = {s["color"] for s in self.samples}
        return next(i for i in range(len(used) + 1) if i not in used)

    def _unique(self, name: str) -> str:
        names, out, i = {s["name"] for s in self.samples}, name, 2
        while out in names:
            out, i = f"{name} ({i})", i + 1
        return out

    def move_sample(self, step: int) -> None:
        i = self.list.currentRow()
        j = i + step
        if i < 0 or not 0 <= j < len(self.samples):
            return
        self.samples[i], self.samples[j] = self.samples[j], self.samples[i]
        self.rebuild()
        self.list.setCurrentRow(j)

    def remove_sample(self) -> None:
        i = self.list.currentRow()
        if i < 0:
            return
        del self.samples[i]
        if self.samples:
            self.rebuild()
        else:
            self.dialog.drop_method(self.method)

    def _item_changed(self, it: QtWidgets.QListWidgetItem) -> None:
        s = self.samples[self.list.row(it)]
        s["on"] = it.checkState() == QtCore.Qt.CheckState.Checked
        s["name"] = it.text().strip() or s["name"]
        self.refresh()

    def _set(self, key: str, value) -> None:
        self.state[key] = value
        self.refresh()

    def rebuild(self) -> None:
        """Liste (und DLS-Gewichtungen) neu füllen, dann zeichnen."""
        row = self.list.currentRow()
        self.list.blockSignals(True)
        self.list.clear()
        for s in self.samples:
            it = QtWidgets.QListWidgetItem(s["name"])
            it.setFlags(it.flags() | QtCore.Qt.ItemFlag.ItemIsUserCheckable | QtCore.Qt.ItemFlag.ItemIsEditable)
            it.setCheckState(QtCore.Qt.CheckState.Checked if s["on"] else QtCore.Qt.CheckState.Unchecked)
            it.setForeground(pg.mkColor(COLORS[s["color"] % len(COLORS)]))
            it.setToolTip(s["path"])
            self.list.addItem(it)
        self.list.setCurrentRow(min(row, len(self.samples) - 1))
        self.list.blockSignals(False)
        if self.method == "dls":
            self.basis.blockSignals(True)
            self.basis.clear()
            for k in vergleich.bases([s["path"] for s in self.samples]):
                self.basis.addItem(vergleich.dls.BASES[k], k)
            self.basis.setCurrentIndex(max(0, self.basis.findData(self.state.get("basis"))))
            self.state["basis"] = self.basis.currentData() or ""
            self.basis.blockSignals(False)
        self.refresh()

    # ------------------------------------------------------------ Zeichnen und Tabelle

    def _raw(self, s: dict):
        key = (s["path"], s["spectrum"], self.state.get("basis", "") if self.method == "dls" else "")
        if key not in self._cache:
            try:
                self._cache[key] = vergleich.load(self.method, *key)
            except (OSError, ValueError) as e:
                self._cache[key] = str(e)
        return self._cache[key]

    def refresh(self) -> None:
        norm, at = self.state.get("norm", "none"), self.at.value()
        self.at.setEnabled(norm == "at")
        self.curves, shown, problems, saturated = [], [], [], []
        for s in self.samples:
            if not s["on"]:
                continue
            raw = self._raw(s)
            if isinstance(raw, str):
                problems.append(f"{s['name']}: {tr(raw)}")
                continue
            x, y = raw
            self.curves.append((s["name"], x, y))
            if self.method == "uv" and float(np.max(y[x >= 200], initial=0.0)) > vergleich.uv.SATURATION:
                saturated.append(s["name"])
            f = vergleich.factor(x, y, norm, at)
            if f is None:
                problems.append(tr("{a}: bei {b} nicht normierbar, unverändert").format(a=s["name"],
                                                                                        b=f"{at:g} {UNITS[self.method]}"))
            shown.append((s, x, y * (f or 1.0)))
        trans = self.method == "ir" and self.trans.isChecked()
        if trans:
            shown = [(s, x, 100 * (1 - y)) for s, x, y in shown]
        step = self.offset.value() / 100 * max((float(np.max(np.abs(y))) for _, _, y in shown), default=0.0)
        self.plot.clear()
        self.legend.clear()
        for i, (s, x, y) in enumerate(shown):
            color = COLORS[s["color"] % len(COLORS)]
            pen = pg.mkPen(color, width=1.4, style=QtCore.Qt.PenStyle.DashLine if s["color"] >= len(COLORS)
                           else QtCore.Qt.PenStyle.SolidLine)
            kw = {"symbol": "o", "symbolSize": 4, "symbolBrush": color, "symbolPen": None} if self.method == "dls" else {}
            self.plot.plot(np.log10(x) if self.method == "dls" else x, y + i * step, pen=pen, name=s["name"], **kw)
        unit = ("Anteil / %" if self.method == "dls" else "Extinktion" if self.method == "uv" else
                ("T (normiert, %)" if trans else "A (normiert)") if self.method == "ir" else "Emission")
        self.plot.setLabel("left", tr(unit) + (" · " + tr("normiert") if norm != "none" else ""))
        self.vb.autoRange()
        self._fill_table()
        if self.method == "dls" and len(shown) < sum(s["on"] for s in self.samples):
            problems.append(tr("Proben ohne diese Gewichtung stehen nicht im Bild und in der Tabelle."))
        if saturated:
            problems.append(tr("Extinktion über {a}: Detektor gesättigt, Werte dort und ε nicht verlässlich (verdünnen "
                               "oder kürzere Küvette).").format(a=f"{vergleich.uv.SATURATION:g}")
                            + " " + ", ".join(saturated))
        self.info.setText(" · ".join(problems))

    def table_data(self) -> tuple[list[str], list[list[str]]]:
        if not self.curves:
            return [""], []
        if self.method == "ir":
            return vergleich.ir_table(self.curves, self.state.get("tol", 10.0), self.state.get("top", 10))
        return vergleich.table(self.method, self.curves, self.state.get("lo", 0.0))

    def _fill_table(self) -> None:
        head, rows = self.table_data()
        self.table.setColumnCount(len(head))
        self.table.setHorizontalHeaderLabels([tr(h) for h in head])
        _fill(self.table, [[tr(c) if c in ("neu", "fehlt") else c for c in r] for r in rows])
        self.table.resizeColumnsToContents()

    # ------------------------------------------------------------ Export

    def export_image(self) -> None:
        f, _ = QtWidgets.QFileDialog.getSaveFileName(self, tr("Spektrum exportieren"),
                                                     ui.settings().value("last_dir", ""), "PNG (*.png);;SVG (*.svg)")
        if f:
            ui.save_plot_image(self.plot.getPlotItem(), f)

    def export_table(self) -> None:
        f, _ = QtWidgets.QFileDialog.getSaveFileName(self, tr("Tabelle exportieren"),
                                                     ui.settings().value("last_dir", ""), "CSV (*.csv)")
        if f:
            self.write_csv(Path(f if f.lower().endswith(".csv") else f + ".csv"))

    def write_csv(self, path: Path) -> None:
        head, rows = self.table_data()
        try:
            with open(path, "w", newline="", encoding="utf-8-sig") as fh:
                w = csv.writer(fh, delimiter=";")
                w.writerow([tr(h) for h in head])
                # Namen, die eine Tabellenkalkulation als Formel läse, entschärfen
                w.writerows([["'" + r[0] if r[0].startswith(("=", "@")) else r[0], *r[1:]] for r in rows])
        except OSError as e:
            QtWidgets.QMessageBox.warning(self, tr("Exportieren"), tr(str(e)))


class CompareDialog(QtWidgets.QDialog):
    """Ein Fenster mit einem Reiter je verglichener Methode. Ablagen nimmt der Ereignisfilter des Hauptfensters an."""

    def __init__(self, window) -> None:
        super().__init__(window)
        self.window_ = window
        self.setWindowTitle(tr("Proben vergleichen"))
        self.setWindowFlag(QtCore.Qt.WindowType.WindowMaximizeButtonHint)
        self.resize(1240, 730)
        self.tabs = QtWidgets.QTabWidget()
        QtWidgets.QVBoxLayout(self).addWidget(self.tabs)
        for method in vergleich.METHODS:
            if method in window.vergleich:
                self.view(method)

    def view(self, method: str) -> CompareView:
        for i in range(self.tabs.count()):
            if self.tabs.widget(i).method == method:
                return self.tabs.widget(i)
        v = CompareView(self, method, self.window_.vergleich.setdefault(method, {"samples": []}))
        i18n.translate_tree(v)
        self.tabs.addTab(v, tr(vergleich.METHODS[method]))
        return v

    def add(self, method: str, paths: list[Path]) -> None:
        v = self.view(method)
        v.add(paths)
        if v.samples:
            self.tabs.setCurrentWidget(v)
        else:
            self.drop_method(method)

    def drop_method(self, method: str) -> None:
        self.window_.vergleich.pop(method, None)
        for i in range(self.tabs.count()):
            if self.tabs.widget(i).method == method:
                w = self.tabs.widget(i)
                self.tabs.removeTab(i)
                w.deleteLater()
                break

    def add_paths(self, paths: list[Path]) -> None:
        """Hinzufügen/Ablegen: nach Methode verteilen; nicht Erkanntes gehört zum offenen Reiter."""
        current = self.tabs.currentWidget()
        groups: dict[str, list[Path]] = {}
        for p in paths:
            if m := classify(self.window_, p) or (current.method if current else None):
                groups.setdefault(m, []).append(p)
        for m, ps in groups.items():
            self.add(m, ps)
        self.window_._temp_note(paths)

    def add_dialog(self) -> None:
        files, _ = QtWidgets.QFileDialog.getOpenFileNames(self, tr("Dateien hinzufügen"),
                                                          ui.settings().value("last_dir", ""))
        if files:
            self.add_paths([Path(f).resolve() for f in files])
