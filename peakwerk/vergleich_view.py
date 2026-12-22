"""Fenster „Proben vergleichen“: je Methode (DLS, UV/Vis, IR, Fluoreszenz) Kurven übereinander und eine
Wertetabelle mit Differenz zur ersten Probe. Der Zustand liegt in ``window.vergleich`` und wandert in die Sitzung."""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from . import i18n, tabelle, ui, vergleich, wiederholung
from .i18n import tr, KeyComboBox
from .ir import core as irc
from .nmr.view import _fill, _table
from .plot import make_plot

# Okabe-Ito: auch bei Farbfehlsichtigkeit unterscheidbar (Gelb wäre auf Weiß zu blass). Ab der achten Probe
# zusätzlich gestrichelt.
COLORS = ("#0072b2", "#d55e00", "#009e73", "#cc79a7", "#e69f00", "#56b4e9", "#000000")
XLABEL = {"dls": "Partikeldurchmesser / nm", "uv": "λ / nm", "ir": "Wellenzahl / cm⁻¹", "pl": "λ / nm"}
# Achsenwahl je Methode: (Schlüssel, Beschriftung); der erste ist die Vorgabe
_NM_AXIS = (("nm", "Wellenlänge / nm"), ("eV", "Energie / eV"), ("cm-1", "Wellenzahl / cm⁻¹"))
X_AXES = {"uv": _NM_AXIS, "pl": _NM_AXIS, "ir": (("cm-1", "Wellenzahl / cm⁻¹"), ("um", "Wellenlänge / µm"))}
Y_AXES = {"uv": (("A", "Absorption A"), ("T", "Transmission %T"), ("eps", "ε / L mol⁻¹ cm⁻¹")),
          "ir": (("T", "Transmission %"), ("A", "Absorption A"))}
UNITS = {"dls": "nm", "uv": "nm", "ir": "cm⁻¹", "pl": "nm"}
TABLE_WORDS = {"neu", "fehlt", "Mittelwert ± SD", vergleich.OUT, vergleich.OUTLIER, "Wiederholt",
               *wiederholung.REPEAT.values()}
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


def ask_group(parent, current: str) -> str | None:
    """Gruppenname für die gewählten Proben erfragen; None bei Abbruch."""
    text, ok = QtWidgets.QInputDialog.getText(parent, tr("Gruppieren"), tr("Name der Gruppe (Wiederholmessungen)"),
                                              text=current)
    return text.strip() if ok and text.strip() else None


def confirm_groups(parent, names: list[str], proposals: dict[str, list[int]]) -> bool:
    """Vorschlag zeigen; übernommen wird nur nach Bestätigung."""
    listing = "\n".join(f"{g}: " + ", ".join(names[i] for i in idx) for g, idx in proposals.items())
    box = QtWidgets.QMessageBox(QtWidgets.QMessageBox.Icon.Question, tr("Gruppen vorschlagen"),
                                tr("Diese Messungen als Wiederholungen gruppieren?") + "\n\n" + listing,
                                QtWidgets.QMessageBox.StandardButton.Yes | QtWidgets.QMessageBox.StandardButton.No,
                                parent)
    return box.exec() == QtWidgets.QMessageBox.StandardButton.Yes


def free_group(proposals: dict[str, list[int]], taken: set[str]) -> dict[str, list[int]]:
    """Vorschlagsnamen, die es schon als Gruppe gibt, mit Zähler versehen (nicht still dazuschlagen)."""
    out = {}
    for name, idx in proposals.items():
        new, i = name, 2
        while new in taken or new in out:
            new, i = f"{name} ({i})", i + 1
        out[new] = idx
    return out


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
        self.list.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.ExtendedSelection)
        self.list.currentRowChanged.connect(lambda _: self._show_repeat())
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
        self.axes_by_user = state.get("axes_by_user", False)
        for attr, key, axes, label in (("y_axis", "y_axis", Y_AXES, "y-Achse"), ("x_axis", "x_axis", X_AXES, "x-Achse")):
            if method not in axes:
                continue
            saved = state.get(key)
            if key == "y_axis" and method == "ir" and not saved:  # alte Sitzung: Haken „Als Transmission“
                saved = "T" if state.get("trans", True) else "A"
            combo = ui.axis_combo(self, dict(axes[method]), lambda k=key: self._set(k, getattr(self, k).currentData()))
            ui.pick(combo, saved)
            combo.activated.connect(lambda _: self._by_user())
            setattr(self, attr, combo)
            form.addRow(label, combo)
        if method in X_AXES:
            form.addRow(ui.auto_button(self))
            self.auto_axes_button.clicked.connect(lambda: self.state.__setitem__("axes_by_user", False))
        if method == "uv":
            ui.set_available(self.y_axis, {"eps": "Im Vergleich nicht verfügbar: Konzentration je Probe unbekannt"})
        if method == "dls":
            self.mode = ui.choice((("curve", "Kurve"), ("hist", "Histogramm"), ("both", "beides")))
            ui.pick(self.mode, state.get("view", "curve"))
            self.mode.currentIndexChanged.connect(lambda _: self._set("view", self.mode.currentData()))
            self.cum = QtWidgets.QCheckBox("Summenkurve")
            self.cum.setChecked(state.get("cum", False))
            self.cum.toggled.connect(lambda on: self._set("cum", on))
            form.addRow("Darstellung als", self.mode)
            self.fit = ui.choice((("gauss", "Gauß"), ("lognormal", "Lognormal"), ("none", "keine")),
                                 "Angepasste Kurve über den Histogrammen")
            ui.pick(self.fit, state.get("fit", "gauss"))
            self.fit.currentIndexChanged.connect(lambda _: self._set("fit", self.fit.currentData()))
            self.err = QtWidgets.QCheckBox("Fehlerbalken (Std Dev)")
            self.err.clicked.connect(lambda on: self._set("err", on))  # ohne Klick: nur bei einer Probe
            self.label = QtWidgets.QCheckBox("Mittelwert in der Legende")
            self.label.setChecked(state.get("label", True))
            self.label.toggled.connect(lambda on: self._set("label", on))
            form.addRow("Anpassung", self.fit)
            form.addRow(self.err)
            form.addRow(self.label)
            form.addRow(self.cum)
        if method == "ir":
            self.tol = QtWidgets.QDoubleSpinBox(decimals=0, minimum=1, maximum=100, suffix=" cm⁻¹",
                                                value=state.get("tol", 10.0))
            self.tol.setToolTip(tr("Banden gelten als dieselbe, wenn ihr Abstand höchstens so groß ist"))
            self.tol.valueChanged.connect(lambda v: self._set("tol", v))
            self.top = QtWidgets.QSpinBox(minimum=1, maximum=50, value=state.get("top", 10))
            self.top.valueChanged.connect(lambda v: self._set("top", v))
            form.addRow("Toleranz", self.tol)
            form.addRow("Stärkste Banden", self.top)
            form.addRow(ui.button("Ligandenaustausch …", self.open_ligand,
                                  "Erste Probe = freier Ligand, zweite = beladene Partikel: gebunden oder frei?"))
        if method == "pl":
            self.lo = QtWidgets.QDoubleSpinBox(decimals=0, minimum=0, maximum=1500, suffix=" nm",
                                               value=state.get("lo", 0.0))
            self.lo.setToolTip(tr("Maxima erst ab hier (Streulicht der Anregung ausschließen)"))
            self.lo.valueChanged.connect(lambda v: self._set("lo", v))
            form.addRow("Auswerten ab", self.lo)
        self.norm.currentIndexChanged.connect(lambda _: self._set("norm", self.norm.currentData()))
        self.at.valueChanged.connect(lambda v: self._set("at", v))
        self.offset.valueChanged.connect(lambda v: self._set("offset", v))

        self.repeat = ui.choice(tuple(wiederholung.REPEAT.items()),
                                "Was in der Gruppe der gewählten Probe wiederholt wurde")
        self.repeat.activated.connect(lambda _: self._set_repeat())
        self.means = QtWidgets.QCheckBox("Gruppen als Mittelwert ± SD")
        self.means.setChecked(state.get("means", True))
        self.means.toggled.connect(lambda on: self._set("means", on))
        self.singles = QtWidgets.QCheckBox("Einzelkurven zeigen")
        self.singles.setChecked(state.get("singles", False))
        self.singles.toggled.connect(lambda on: self._set("singles", on))
        groups = QtWidgets.QFormLayout()
        groups.addRow(ui.button("Gruppen vorschlagen …", self.suggest_groups))
        groups.addRow(ui.button("Auswahl gruppieren …", self.group_selected))
        groups.addRow(ui.button("Gruppe aufheben", self.ungroup_selected))
        groups.addRow("Was wurde wiederholt?", self.repeat)
        groups.addRow(self.means)
        groups.addRow(self.singles)

        move = QtWidgets.QHBoxLayout()
        move.addWidget(ui.button("Nach oben", lambda: self.move_sample(-1)))
        move.addWidget(ui.button("Nach unten", lambda: self.move_sample(1)))
        side = ui.inspector(
            ui.column(ui.button("Dateien hinzufügen …", self.dialog.add_dialog, primary=True), self.list, move,
                      ui.button("Entfernen", self.remove_sample)),
            ui.Section("Wiederholmessungen", groups),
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
        if method in X_AXES and self.samples:  # nur merken: gespeicherte Achsen (Sitzung) bleiben stehen
            self.file_axes_keys = tabelle.axes(method, tabelle.kopf(Path(self.samples[0]["path"])))
        self.rebuild()

    def open_ligand(self):
        from .ir.ligand_view import open_dialog

        return open_dialog(self)

    def set_axes(self, x: str | None = None, y: str | None = None) -> None:
        ui.select_axes(self, x, y)

    def _by_user(self) -> None:
        self.state["axes_by_user"] = True
        ui.set_by_user(self, True)

    def _file_axes(self) -> None:
        """Achsen nach der ersten Probe; alle Proben werden beim Laden in dieselbe Größe umgerechnet."""
        if self.method in X_AXES and self.samples:
            keys = tabelle.axes(self.method, tabelle.kopf(Path(self.samples[0]["path"])))
            ui.file_axes(self, *keys)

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
        self._file_axes()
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
        self._file_axes()
        self.rebuild()
        self.list.setCurrentRow(j)

    def remove_sample(self) -> None:
        i = self.list.currentRow()
        if i < 0:
            return
        del self.samples[i]
        if self.samples:
            self._file_axes()
            self.rebuild()
        else:
            self.dialog.drop_method(self.method)

    def _selected(self) -> list[dict]:
        rows = sorted(i.row() for i in self.list.selectedIndexes())
        return [self.samples[r] for r in rows]

    def group_selected(self, _checked=False, name: str | None = None) -> None:
        chosen = self._selected()
        if len(chosen) < 2:
            self.info.setText(tr("Zum Gruppieren mindestens zwei Proben wählen (Strg- oder Umschalt-Klick)."))
            return
        name = name or ask_group(self, chosen[0].get("group") or chosen[0]["name"])
        if name:
            for s in chosen:
                s["group"] = name
            self.rebuild()

    def ungroup_selected(self) -> None:
        for s in self._selected():
            s.pop("group", None)
        self.rebuild()

    def proposals(self) -> dict[str, list[int]]:
        """Vorschlag nur für noch ungruppierte Proben; Indizes beziehen sich auf ``self.samples``."""
        free = [i for i, s in enumerate(self.samples) if not s.get("group")]
        found = wiederholung.suggest([self.samples[i]["name"].split(" · ")[-1] for i in free])
        return free_group({g: [free[i] for i in idx] for g, idx in found.items()},
                          {s.get("group") for s in self.samples})

    def suggest_groups(self) -> None:
        found = self.proposals()
        if not found:
            self.info.setText(tr("Aus den Namen ist keine Wiederholung sicher zu erkennen. Bitte selbst gruppieren."))
            return
        if confirm_groups(self, [s["name"] for s in self.samples], found):
            for g, idx in found.items():
                for i in idx:
                    self.samples[i]["group"] = g
            self.rebuild()

    def _current_group(self) -> str:
        i = self.list.currentRow()
        return self.samples[i].get("group", "") if 0 <= i < len(self.samples) else ""

    def _show_repeat(self) -> None:
        group = self._current_group()
        self.repeat.setEnabled(bool(group))
        self.repeat.setCurrentIndex(max(0, self.repeat.findData(self.state.get("repeat", {}).get(group, ""))))

    def _set_repeat(self) -> None:
        if group := self._current_group():
            self.state.setdefault("repeat", {})[group] = self.repeat.currentData()
            self.refresh()

    def _item_changed(self, it: QtWidgets.QListWidgetItem) -> None:
        s = self.samples[self.list.row(it)]
        s["on"] = it.checkState() == QtCore.Qt.CheckState.Checked
        s["name"] = it.text().strip().removeprefix(f"[{s.get('group', '')}] ") or s["name"]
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
            it = QtWidgets.QListWidgetItem((f"[{s['group']}] " if s.get("group") else "") + s["name"])
            it.setFlags(it.flags() | QtCore.Qt.ItemFlag.ItemIsUserCheckable | QtCore.Qt.ItemFlag.ItemIsEditable)
            it.setCheckState(QtCore.Qt.CheckState.Checked if s["on"] else QtCore.Qt.CheckState.Unchecked)
            it.setForeground(pg.mkColor(COLORS[s["color"] % len(COLORS)]))
            it.setToolTip(s["path"])
            self.list.addItem(it)
        self.list.setCurrentRow(min(row, len(self.samples) - 1))
        self.list.blockSignals(False)
        self._show_repeat()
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
        xunit = self.x_axis.currentData() if self.method in X_AXES else ""
        yunit = self.y_axis.currentData() if self.method in Y_AXES else ""
        percent = self.method == "uv" and yunit == "T"  # 10^−A einer normierten Kurve wäre keine Transmission
        self.norm.setEnabled(not percent)
        if percent:
            norm = "none"
        self.at.setEnabled(norm == "at")
        self.curves, shown, problems, saturated = [], [], [], []
        self.entries: list[dict] = []  # auch ausgeschlossene Gruppenmitglieder (Tabelle)
        for s in self.samples:
            if not s["on"] and not s.get("group"):
                continue
            raw = self._raw(s)
            if isinstance(raw, str):
                problems.append(f"{s['name']}: {tr(raw)}")
                continue
            x, y = raw
            self.entries.append({"name": s["name"], "x": x, "y": y, "group": s.get("group", ""), "on": s["on"]})
            if not s["on"]:
                continue
            self.curves.append((s["name"], x, y))
            if self.method == "uv" and float(np.max(y[x >= 200], initial=0.0)) > vergleich.uv.SATURATION:
                saturated.append(s["name"])
            if self.method == "pl":  # Dichte je eV bzw. cm⁻¹ (Jacobi-Faktor), erst danach normieren
                y = y * vergleich.uv.jacobian(x, xunit)
            f = vergleich.factor(x, y, norm, at)
            if f is None:
                problems.append(tr("{a}: bei {b} nicht normierbar, unverändert").format(a=s["name"],
                                                                                        b=f"{at:g} {UNITS[self.method]}"))
            y = y * (f or 1.0)
            if percent:
                y = vergleich.uv.y_from_a(y, "T")
            elif self.method == "ir" and yunit == "T":
                y = 100 * (1 - y)
            shown.append((s, x, y))
        self.problems = problems
        means = self._group_curves(shown, problems) if self.means.isChecked() else {}
        step = self.offset.value() / 100 * max((float(np.max(np.abs(y))) for _, _, y in shown), default=0.0)
        grouped = any(s.get("group") for s in self.samples)
        self.means.setEnabled(grouped)
        self.singles.setEnabled(bool(means))
        if self.method == "dls":
            errors = self.state.get("err", len(shown) <= 1)
            self.err.setChecked(errors)
        self.plot.clear()
        self.legend.clear()
        slots: dict[str, int] = {}  # Versatz je Gruppe bzw. ungruppierter Probe
        for n, (s, x, y) in enumerate(shown):
            group = s.get("group", "") if s.get("group", "") in means else ""
            i = slots.setdefault(group or n, len(slots))
            color = COLORS[s["color"] % len(COLORS)]
            if group:
                curve, first = means[group]
                if self.singles.isChecked():
                    self._draw_single(x, y + i * step, COLORS[first["color"] % len(COLORS)], xunit)
                if s is first:
                    self._draw_mean(group, curve, i * step, COLORS[first["color"] % len(COLORS)], xunit,
                                    [e for e in shown if e[0].get("group") == group])
                continue
            pen = pg.mkPen(color, width=1.4, style=QtCore.Qt.PenStyle.DashLine if s["color"] >= len(COLORS)
                           else QtCore.Qt.PenStyle.SolidLine)
            if self.method == "dls":
                self._draw_dls(s, x, y, i * step, pen, color, norm)
                continue
            shown_x = (irc.x_from_cm if self.method == "ir" else vergleich.uv.x_from_nm)(x, xunit)
            self.plot.plot(shown_x, y + i * step, pen=pen, name=s["name"])
        if self.method in X_AXES:
            self.plot.setLabel("bottom", tr((irc.X_UNITS if self.method == "ir" else vergleich.uv.X_UNITS)[xunit]))
        if self.method == "ir":
            self.vb.invertX(xunit == "cm-1")
            unit = "T (normiert, %)" if yunit == "T" else "A (normiert)"
        elif self.method == "uv":
            unit = vergleich.uv.Y_UNITS[yunit]
        elif self.method == "pl":
            unit = "Intensität / a. u." if norm == "none" else "Intensität"
        else:
            unit = vergleich.dls.SHARE.get(self.state.get("basis"), "Anteil / %")
        label = tr(unit) + (" · " + tr("normiert") if norm != "none" else "")
        if self.method == "dls" and self.cum.isChecked():
            if norm == "none":
                label += " · " + tr("Summe / %")
            else:
                problems.append(tr("Summenkurve nur ohne Normierung"))
        if percent:
            problems.append(tr("Transmission wird nicht normiert."))
        self.plot.setLabel("left", label)
        self.vb.autoRange()
        self._fill_table()
        if self.method == "dls" and len(shown) < sum(s["on"] for s in self.samples):
            problems.append(tr("Proben ohne diese Gewichtung stehen nicht im Bild und in der Tabelle."))
        if grouped:
            problems.append(tr("* = Ausreißerhinweis nach Grubbs (5 %, erst ab n = 4); nichts wird weggelassen. "
                               "Δ mit fortgepflanzter Streuung."))
        elif found := self.proposals():
            problems.append(tr("Die Namen deuten auf Wiederholungen hin ({a}): „Gruppen vorschlagen …“.").format(
                a=", ".join(found)))
        if saturated:
            problems.append(tr("Absorption über {a}: Detektor gesättigt, Werte dort und ε nicht verlässlich (verdünnen "
                               "oder kürzere Küvette).").format(a=f"{vergleich.uv.SATURATION:g}")
                            + " " + ", ".join(saturated))
        self.info.setText(" · ".join(problems))

    def _group_curves(self, shown: list, problems: list[str]) -> dict:
        """Gruppe → (Mittelkurve, erstes Mitglied); Gruppen ohne gemeinsamen Bereich bleiben Einzelkurven."""
        out = {}
        for group in dict.fromkeys(s.get("group", "") for s, _, _ in shown):
            members = [(s, x, y) for s, x, y in shown if s.get("group", "") == group]
            if not group or len(members) < 2:
                continue
            combine = wiederholung.mean_distribution if self.method == "dls" else wiederholung.mean_curve
            curve = combine([(x, y) for _, x, y in members])
            if curve is None:
                problems.append(tr("{a}: kein gemeinsamer Messbereich, keine Mittelkurve").format(a=group))
                continue
            if curve.lost > 0.5:
                problems.append(tr("{a}: {b} % der Anteile liegen außerhalb des gemeinsamen Bereichs").format(
                    a=group, b=f"{curve.lost:.1f}"))
            out[group] = curve, members[0][0]
        return out

    def _shown_x(self, x: np.ndarray, xunit: str) -> np.ndarray:
        if self.method == "dls":
            return np.log10(x)
        return (irc.x_from_cm if self.method == "ir" else vergleich.uv.x_from_nm)(x, xunit)

    def _draw_single(self, x, y, color: str, xunit: str) -> None:
        faint = pg.mkColor(color)
        faint.setAlpha(90)
        self.plot.plot(self._shown_x(x, xunit), y, pen=pg.mkPen(faint, width=0.8))

    def _draw_mean(self, group: str, c: wiederholung.Curve, base: float, color: str, xunit: str, members: list) -> None:
        x, y = self._shown_x(c.x, xunit), c.mean + base
        name = f"{group} (n = {c.n})"
        if self.method == "dls" and self.label.isChecked():  # Mittel der Einzelkennwerte, nicht der Mittelkurve
            st = wiederholung.stats([getattr(vergleich.dls.stats(e["x"], e["y"]), "mean", None) for e in self.entries
                                     if e["group"] == group and e["on"]])
            if st.mean is not None:
                name += " · " + tr("Mittelwert") + " " + wiederholung.fmt(st, ".1f", count=False) + " nm"
        pen = pg.mkPen(color, width=1.8)
        fill = pg.mkColor(color)
        fill.setAlpha(55)
        if c.sd is not None:
            low, high = (pg.PlotDataItem(x, v, pen=pg.mkPen(None)) for v in (y - c.sd, y + c.sd))
            band = pg.FillBetweenItem(low, high, brush=fill)
        if self.method == "dls" and self.mode.currentData() != "curve":
            lo, hi = vergleich.dls.bins(c.x)
            bars = pg.BarGraphItem(x0=lo, x1=hi, y0=base, height=c.mean, brush=fill, pen=pen)
            self.plot.addItem(bars)
            self.legend.addItem(bars, name)
            if c.sd is not None:
                self.plot.addItem(pg.ErrorBarItem(x=x, y=y, top=c.sd, bottom=np.minimum(c.sd, c.mean),
                                                  pen=pg.mkPen(color, width=1), beam=0.3 * float(np.median(hi - lo))))
            if self.mode.currentData() == "both":
                self.plot.plot(x, y, pen=pen)
            return
        if c.sd is not None:
            self.plot.addItem(band)
        self.plot.plot(x, y, pen=pen, name=name)

    def table_data(self) -> tuple[list[str], list[list[str]]]:
        if any(s.get("group") for s in self.samples) and getattr(self, "entries", []):
            repeat = self.state.get("repeat", {})
            if self.method == "ir":
                return vergleich.ir_group_table(self.entries, self.state.get("tol", 10.0),
                                                self.state.get("top", 10), repeat)
            return vergleich.group_table(self.method, self.entries, self.state.get("lo", 0.0), repeat)
        if not self.curves:
            return [""], []
        if self.method == "ir":
            return vergleich.ir_table(self.curves, self.state.get("tol", 10.0), self.state.get("top", 10))
        return vergleich.table(self.method, self.curves, self.state.get("lo", 0.0))

    def _fill_table(self) -> None:
        head, rows = self.table_data()
        self.table.setColumnCount(len(head))
        self.table.setHorizontalHeaderLabels([tr(h) for h in head])
        _fill(self.table, [[tr(c) if c in TABLE_WORDS else c for c in r] for r in rows])
        self.table.resizeColumnsToContents()

    def _draw_dls(self, s: dict, d: np.ndarray, p: np.ndarray, base: float, pen, color: str, norm: str) -> None:
        """Histogramme liegen halbtransparent übereinander (eigene Umrandung je Probe), Kurven mit Klassenmitten."""
        mode, name = self.mode.currentData(), s["name"]
        basis = self.state.get("basis", "")
        if self.label.isChecked() and (st := vergleich.dls.stats(d, p)):
            name += " · " + vergleich.dls.mean_text(st.mean, i18n.LANG == "en")
        if mode != "curve":
            lo, hi = vergleich.dls.bins(d)
            m = p > 0
            fill = pg.mkColor(color)
            fill.setAlpha(80)
            bars = pg.BarGraphItem(x0=lo[m], x1=hi[m], y0=base, height=p[m], brush=fill, pen=pen)
            self.plot.addItem(bars)
            self.legend.addItem(bars, name)
            std = vergleich.dls_std(s["path"], basis) if self.err.isChecked() else None
            if std is not None:
                self.plot.addItem(pg.ErrorBarItem(x=np.log10(d)[m], y=p[m] + base, top=std[m],
                                                  bottom=np.minimum(std[m], p[m]), pen=pg.mkPen(color, width=1),
                                                  beam=0.3 * float(np.median((hi - lo)[m]))))
            kind = self.fit.currentData()
            if kind != "none":
                fit, why = vergleich.dls.fit_distribution(d, p / (np.sum(p) / 100), kind)
                if fit:
                    scale = np.sum(p) / 100  # y ist ggf. normiert: an Anteilen anpassen, dann zurückskalieren
                    cx, cy = vergleich.dls.fit_curve(fit, d)
                    self.plot.plot(cx, cy * scale + base, pen=pg.mkPen(pg.mkColor(color).darker(130), width=2))
                else:
                    self.problems.append(f"{s['name']}: {tr(why)}")
        if mode != "hist":
            o = vergleich.dls.occupied(d, p)
            self.plot.plot(np.log10(d[o]), p[o] + base, pen=pen, symbol="o", symbolSize=4, symbolBrush=color,
                           symbolPen=None, name=name if mode == "curve" else None)
        if self.cum.isChecked() and norm == "none":
            cx, cy = vergleich.dls.cumulative(d, p)
            self.plot.plot(cx, cy + base, pen=pg.mkPen(color, width=1.2, style=QtCore.Qt.PenStyle.DotLine))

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
        rows = [[tr(c) if c in TABLE_WORDS else c for c in r] for r in rows]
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
