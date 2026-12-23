"""Fenster „Karte aus einer Reihe“: Farbe = Signal über x und einer zweiten Achse, mit verschiebbaren Schnitten.
Der Zustand liegt in ``window.karte`` (Sitzung, Rückgängig)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from . import i18n, karte, trend, ui, vergleich, verrechnen
from .i18n import tr
from .nmr.view import _fill, _table
from .plot import make_plot
from .trend_view import enter_values
from .vergleich_view import XLABEL, choose_spectra, classify

YLABEL = {"uv": "Absorption", "pl": "Intensität", "ir": "Absorption", "raman": "Intensität", "xrd": "Intensität"}
CUT_PEN, DATA_PEN = "#d55e00", "#0072b2"
HINT = ("Noch keine Karte.\nDateien einer Reihe hinzufügen oder hierher ziehen, dann die Werte der zweiten "
        "Achse bestätigen.")
SCATTER_WIDTH = 10.0  # nm, halbe Breite beim Ausblenden; Vorgabe ohne Literaturwert, je nach Spaltbreite ändern


class MapDialog(QtWidgets.QDialog):
    def __init__(self, window) -> None:
        super().__init__(window)
        self.window_ = window
        self.setWindowTitle(tr("Karte aus einer Reihe"))
        self.setWindowFlag(QtCore.Qt.WindowType.WindowMaximizeButtonHint)
        self.resize(1240, 730)
        self._cache: dict[tuple, tuple] = {}
        self.spectra: list[tuple[np.ndarray, np.ndarray]] = []  # nach der zweiten Achse sortiert, wie gemessen
        self.entries: list[dict] = []  # dazugehörige Einträge
        self.values = self.x = self.z = np.array([])

        self.plot, vb = make_plot("")
        self.plot.hint = HINT
        self.plot.getPlotItem().showAxis("left")
        self.image = pg.ImageItem(axisOrder="row-major")
        self.plot.addItem(self.image)
        self.bar = pg.ColorBarItem(colorMap=pg.colormap.get("viridis"), width=14, interactive=True)
        self.bar.setImageItem(self.image, insert_in=self.plot.getPlotItem())
        line = dict(movable=True, pen=pg.mkPen("#ffffff", width=1.5), hoverPen=pg.mkPen(CUT_PEN, width=3))
        self.vline, self.hline = pg.InfiniteLine(angle=90, **line), pg.InfiniteLine(angle=0, **line)
        for item in (self.vline, self.hline):
            item.setZValue(20)
            self.plot.addItem(item, ignoreBounds=True)
        self.vline.sigPositionChanged.connect(lambda ln: self._cut("cut_x", float(ln.value())))
        self.hline.sigPositionChanged.connect(lambda ln: self._cut("cut_y", float(ln.value())))
        self.vline.sigPositionChangeFinished.connect(lambda _: self._fit())
        self.hline.sigPositionChangeFinished.connect(lambda _: self._snap())
        self._scatter: list = []

        self.hplot, hvb = make_plot("")
        self.vplot, vvb = make_plot("")
        for p in (self.hplot, self.vplot):
            p.getPlotItem().showAxis("left")
        vvb.invertX(False)
        self.hcurve = self.hplot.plot(pen=pg.mkPen(DATA_PEN), connect="finite")
        self.hmark = pg.InfiniteLine(angle=90, pen=pg.mkPen(CUT_PEN, style=QtCore.Qt.PenStyle.DashLine))
        self.hplot.addItem(self.hmark, ignoreBounds=True)
        self.vpoints = self.vplot.plot(pen=None, symbol="o", symbolSize=6, symbolBrush=DATA_PEN, symbolPen=None)
        self.vfit = self.vplot.plot(pen=pg.mkPen(CUT_PEN, width=1.6))
        self.htitle, self.vtitle = ui.muted(""), ui.muted("")
        self.fit_text = ui.Hint()
        self.info = ui.Hint()

        self.list = QtWidgets.QListWidget()
        self.list.setMinimumHeight(110)
        self.list.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.ExtendedSelection)
        self.kind = ui.choice(tuple(karte.KINDS.items()))
        self.unit = QtWidgets.QComboBox()
        self.name = QtWidgets.QLineEdit()
        self.kind.activated.connect(lambda _: self._set_kind(self.kind.currentData()))
        self.unit.activated.connect(lambda _: self._set_unit(self.unit.currentText()))
        self.name.editingFinished.connect(lambda: self._set("name", self.name.text().strip()))
        axis = QtWidgets.QFormLayout()
        axis.addRow("Größe", self.kind)
        axis.addRow("Einheit", self.unit)
        axis.addRow("Name", self.name)
        axis.addRow(ui.button("Werte eingeben …", self.enter_values, "Werte der zweiten Achse je Spektrum"))

        self.cx = QtWidgets.QDoubleSpinBox(decimals=2, minimum=-1e7, maximum=1e7)
        self.cx.valueChanged.connect(lambda v: (self._cut("cut_x", v), self._fit()))
        self.cy = QtWidgets.QComboBox()
        self.cy.activated.connect(lambda i: self._cut("cut_y", float(self.cy.itemData(i))))
        self.model = ui.choice((("", "keins"), ("line", "Gerade"), ("o0", "0. Ordnung"), ("o1", "1. Ordnung"),
                                ("o2", "2. Ordnung"), ("sat", "Sättigung aus null")))
        self.model.activated.connect(lambda _: self._set("model", self.model.currentData()))
        cuts = QtWidgets.QFormLayout()
        cuts.addRow("Bei x", self.cx)
        cuts.addRow("Spektrum bei", self.cy)
        cuts.addRow("Verlaufsmodell", self.model)
        cuts.addRow(ui.button("Spektrum in den Vergleich", self.to_compare,
                              "Das gemessene Spektrum am waagerechten Schnitt in „Proben vergleichen“ öffnen"))

        self.mark = QtWidgets.QCheckBox("Streulicht kennzeichnen")
        self.hide_scatter = QtWidgets.QCheckBox("Streulicht ausblenden")
        self.solvent = QtWidgets.QComboBox()
        self.solvent.addItems(["–", *verrechnen.RAMAN])
        self.width_ = QtWidgets.QDoubleSpinBox(decimals=0, minimum=1, maximum=60, suffix=" nm")
        self.mark.clicked.connect(lambda on: self._set("mark", on))
        self.hide_scatter.clicked.connect(lambda on: self._set("hide", on))
        self.solvent.activated.connect(lambda _: self._set("solvent", self.solvent.currentText()))
        self.width_.valueChanged.connect(lambda v: self._set("width", v))
        scatter = QtWidgets.QFormLayout()
        scatter.addRow(self.mark)
        scatter.addRow(self.hide_scatter)
        scatter.addRow("Lösungsmittel", self.solvent)
        scatter.addRow("Breite ±", self.width_)
        self.scatter_box = ui.Section("Streulicht", scatter)

        side = ui.inspector(
            ui.column(ui.button("Dateien hinzufügen …", self.add_dialog, primary=True), self.list,
                      ui.button("Entfernen", self.remove)),
            ui.Section("Zweite Achse", axis), ui.Section("Schnitte", cuts), self.scatter_box,
            ui.Section("Auswertung", ui.column(ui.button("Zahl der Beiträge (SVD) …", self.show_contributions))),
            ui.Section("Export", ui.column(ui.button("Abbildung exportieren …", self.export_image),
                                           ui.button("Matrix als CSV …", self.export_matrix))))
        bottom = QtWidgets.QSplitter()
        bottom.addWidget(ui.column(self.htitle, self.hplot))
        bottom.addWidget(ui.column(self.vtitle, self.vplot, self.fit_text))
        vsplit = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        vsplit.addWidget(ui.column(self.plot, self.info))
        vsplit.addWidget(bottom)
        vsplit.setSizes([430, 260])
        vsplit.setChildrenCollapsible(False)
        split = QtWidgets.QSplitter()
        split.addWidget(vsplit)
        split.addWidget(side)
        split.setStretchFactor(0, 1)
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(8, 6, 0, 0)
        lay.addWidget(split)
        self.restore()

    # ------------------------------------------------------------ Zustand

    @property
    def state(self) -> dict:
        return self.window_.karte

    @property
    def method(self) -> str:
        m = self.state.get("method", "")
        return m if m in karte.METHODS else ""

    @property
    def files(self) -> list[dict]:
        return self.state.get("files", [])

    def _kind_unit(self) -> tuple[str, str]:
        kind = self.state.get("kind", "")
        kind = kind if kind in karte.KINDS else "time"
        unit = self.state.get("unit")
        return kind, unit if unit in karte.units(kind) else karte.units(kind)[0]

    def _scatter_on(self) -> bool:
        return self.method == "pl" and self._kind_unit()[0] == "ex"

    def _set(self, key: str, value) -> None:
        self.state[key] = value
        self.restore()

    def restore(self) -> None:
        """Bedienelemente aus dem Zustand füllen und neu rechnen."""
        st = self.state
        kind, unit = self._kind_unit()
        widgets = (self.kind, self.unit, self.name, self.model, self.mark, self.hide_scatter, self.solvent, self.width_)
        for w in widgets:
            w.blockSignals(True)
        ui.pick(self.kind, kind)
        self.unit.clear()
        self.unit.addItems(karte.units(kind))
        self.unit.setCurrentText(unit)
        self.name.setText(str(st.get("name", "")))
        self.name.setEnabled(kind == "free")
        ui.pick(self.model, st.get("model", ""))
        self.mark.setChecked(bool(st.get("mark", True)))
        self.hide_scatter.setChecked(bool(st.get("hide", False)))
        self.solvent.setCurrentText(str(st.get("solvent", "–")))
        self.width_.setValue(float(st.get("width", SCATTER_WIDTH)))
        for w in widgets:
            w.blockSignals(False)
        self.scatter_box.setVisible(self._scatter_on())
        self.list.clear()
        for f in self.files:
            v = f.get("value")
            text = f"{f.get('name', '')}  —  " + (tr("Wert fehlt") if v is None else f"{v:g} {unit}".rstrip())
            self.list.addItem(text)
        self.rebuild()

    # ------------------------------------------------------------ Dateien

    def add_dialog(self) -> None:
        files, _ = QtWidgets.QFileDialog.getOpenFileNames(self, tr("Dateien hinzufügen"),
                                                          ui.settings().value("last_dir", ""))
        if files:
            self.add_paths([Path(f).resolve() for f in files])

    def _ask(self, title: str, label: str, options: dict, current: str) -> str | None:
        texts = [tr(t) for t in options.values()]
        start = list(options).index(current) if current in options else 0
        text, ok = QtWidgets.QInputDialog.getItem(self, tr(title), tr(label), texts, start, False)
        return list(options)[texts.index(text)] if ok else None

    def add_paths(self, paths: list[Path]) -> None:
        method = self.method
        if not method:
            guess = next((m for p in paths if (m := classify(self.window_, p)) in karte.METHODS), "")
            method = self._ask("Methode", "Methode der Reihe:", {m: vergleich.METHODS[m] for m in karte.METHODS}, guess)
            if not method:
                return
        new = []
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        for p in paths:
            try:
                names = karte.names(method, p)
                if names:  # Dialog mit normalem Zeiger
                    QtWidgets.QApplication.restoreOverrideCursor()
                    chosen = choose_spectra(self, p, names)
                    QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
                else:
                    chosen = [""]
                if not chosen:
                    continue
                have = {(f["path"], f["spectrum"]) for f in self.files}
                chosen = [s for s in chosen if (str(p), s) not in have]
                if not chosen:
                    continue
                loaded = karte.load_file(method, p, chosen)  # erst prüfen, ob lesbar
                for s, (x, y) in loaded.items():
                    if len(x) < 2:
                        raise ValueError("Zu wenige Messpunkte.")
                    self._cache[self._key(method, str(p), s)] = self._clean(x, y)
                    new.append({"path": str(p), "spectrum": s, "value": None,
                                "name": f"{p.stem} · {s}" if s else p.stem})
            except (OSError, ValueError) as e:
                QtWidgets.QMessageBox.warning(self, tr("Karte aus einer Reihe"), f"{p.name}: {tr(str(e))}")
        QtWidgets.QApplication.restoreOverrideCursor()
        if not new:
            return
        self.state["method"] = method
        self.state.setdefault("files", []).extend(new)
        for p in paths:
            self.window_._remember(p)
        self.window_._temp_note(paths)
        if not self.state.get("kind"):
            kind = self._ask("Zweite Achse", "Was ändert sich von Spektrum zu Spektrum?", karte.KINDS, "time")
            if kind:
                self.state["kind"], self.state["unit"] = kind, karte.units(kind)[0]
        if self.state.get("kind"):
            self.enter_values()
        self.restore()

    def remove(self) -> None:
        rows = {self.list.row(i) for i in self.list.selectedItems()}
        if not rows:
            return
        self.state["files"] = [f for i, f in enumerate(self.files) if i not in rows]
        if not self.files:
            self.state.clear()
        self.restore()

    def enter_values(self) -> None:
        """Werte je Spektrum mit Vorschlag aus Spaltenkopf, Dateikopf oder Dateiname; gelten erst mit OK."""
        if not self.files:
            return
        kind, unit = self._kind_unit()
        values, origins = [], set()
        for f in self.files:
            v = f.get("value")
            if v is None:
                v, origin = karte.suggest(f["path"], f["spectrum"], kind, unit)
                origins |= {origin} - {""}
            values.append(v)
        hint = "Werte prüfen; übernommen wird erst mit OK."
        if origins:
            hint = tr("Vorschlag aus {a}: bitte prüfen, übernommen wird erst mit OK.").format(
                a=", ".join(tr(o) for o in sorted(origins)))
        out = enter_values(self, [f["name"] for f in self.files], values, karte.axis_label(kind, unit),
                           True, hint)
        if out is None:
            return
        for f, v in zip(self.files, out):
            f["value"] = v
        self.restore()

    def _set_kind(self, kind: str) -> None:
        if kind == self._kind_unit()[0] and self.state.get("kind"):
            return
        self.state["kind"], self.state["unit"] = kind, karte.units(kind)[0]
        for f in self.files:  # Werte einer anderen Größe gelten nicht weiter
            f["value"] = None
        self.state.pop("cut_y", None)
        self.restore()
        self.enter_values()

    def _set_unit(self, unit: str) -> None:
        kind, old = self._kind_unit()
        if unit == old:
            return
        if kind not in ("ex", "free"):
            for f in self.files:
                if f.get("value") is not None:
                    f["value"] = trend.convert(f["value"], kind, old, unit)
            if self.state.get("cut_y") is not None:
                self.state["cut_y"] = trend.convert(self.state["cut_y"], kind, old, unit)
        self._set("unit", unit)

    # ------------------------------------------------------------ Rechnen und Zeichnen

    @staticmethod
    def _clean(x, y) -> tuple[np.ndarray, np.ndarray]:
        x, y = np.asarray(x, float), np.asarray(y, float)
        keep = np.isfinite(x) & np.isfinite(y)
        return x[keep], y[keep]

    def _key(self, method: str, path: str, spectrum: str) -> tuple:
        try:
            stat = Path(path).stat()
            stamp = (stat.st_mtime_ns, stat.st_size)
        except OSError:
            stamp = None  # inzwischen weg: aus dem Speicher
        return method, path, spectrum, stamp

    def _read(self, entries: list[dict]) -> tuple[list, list, list[str]]:
        by_path: dict[str, list[str]] = {}
        for f in entries:
            if self._key(self.method, f["path"], f["spectrum"]) not in self._cache:
                by_path.setdefault(f["path"], []).append(f["spectrum"])
        problems = []
        for path, names in by_path.items():
            try:
                for s, (x, y) in karte.load_file(self.method, path, names).items():
                    self._cache[self._key(self.method, path, s)] = self._clean(x, y)
            except (OSError, ValueError) as e:
                problems.append(f"{Path(path).name}: {tr(str(e))}")
        found, spectra = [], []
        for f in entries:
            data = self._cache.get(self._key(self.method, f["path"], f["spectrum"]))
            if data is None:  # Datei weg: letzter gelesener Stand
                data = next((d for k, d in self._cache.items() if k[:3] == (self.method, f["path"], f["spectrum"])), None)
            if data is not None and len(data[0]) > 1:
                found.append(f)
                spectra.append(data)
        return found, spectra, problems

    def _clear(self, note: str) -> None:
        self.spectra, self.entries = [], []
        self.values = self.x = self.z = np.array([])
        self.image.clear()
        self.plot.hint = HINT
        for item in (self.vline, self.hline, self.bar):
            item.setVisible(False)
        for item in self._scatter:
            self.plot.removeItem(item)
        self._scatter = []
        for curve in (self.hcurve, self.vpoints, self.vfit):
            curve.setData([], [])
        self.hmark.setVisible(False)
        self.cy.clear()
        for label in (self.htitle, self.vtitle):
            label.setText("")
        self.fit_text.setText("")
        self.info.setText(note)
        self.plot.viewport().update()

    def rebuild(self) -> None:
        ready = [f for f in self.files if isinstance(f.get("value"), (int, float))]
        if not self.method or len({f["value"] for f in ready}) < 2:
            missing = sum(f.get("value") is None for f in self.files)
            note = (tr("Werte der zweiten Achse fehlen bei {n} Spektren („Werte eingeben …“).").format(n=missing)
                    if missing else tr("Für eine Karte braucht es mindestens zwei verschiedene Werte.")
                    if self.files else "")
            return self._clear(note)
        entries, spectra, problems = self._read(sorted(ready, key=lambda f: f["value"]))
        if len({f["value"] for f in entries}) < 2:
            return self._clear("\n".join(problems))
        self.entries, self.spectra = entries, spectra
        self.values = np.array([f["value"] for f in entries], float)
        self.x, self.z = karte.matrix(spectra)
        hidden = self._scatter_on() and self.hide_scatter.isChecked()
        if hidden:
            self.z = np.where(karte.scatter_mask(self.x, self.values, self.solvent.currentText(),
                                                 self.width_.value()), np.nan, self.z)
        img, (x0, y0, w, h) = karte.image(self.values, self.x, self.z)
        finite = img[np.isfinite(img)]
        if not len(finite):
            return self._clear(tr("Nach dem Ausblenden bleibt kein Messwert."))
        lo, hi = float(finite.min()), float(finite.max())
        hi = hi if hi > lo else lo + 1.0
        self.plot.hint = ""
        self.image.setImage(img, autoLevels=False, levels=(lo, hi))
        self.image.setRect(QtCore.QRectF(x0, y0, w, h))
        self.bar.setVisible(True)
        self.bar.blockSignals(True)
        self.bar.setLevels((lo, hi))
        self.bar.blockSignals(False)
        kind, unit = self._kind_unit()
        label = (self.state.get("name") or tr("Größe")) if kind == "free" else karte.axis_label(kind, unit)
        xlabel = tr(XLABEL[self.method])
        vb = self.plot.getPlotItem().getViewBox()
        vb.invertX(self.method == "ir")
        self.plot.setLabel("bottom", xlabel)
        self.plot.setLabel("left", label)
        self.hplot.setLabel("bottom", xlabel)
        self.hplot.setLabel("left", tr(YLABEL[self.method]))
        self.hplot.getPlotItem().getViewBox().invertX(self.method == "ir")
        self.vplot.setLabel("bottom", label)
        self.vplot.setLabel("left", tr(YLABEL[self.method]))
        vb.setRange(xRange=(x0, x0 + w), yRange=(y0, y0 + h), padding=0)
        self._draw_scatter()

        cx = self.state.get("cut_x")
        if not isinstance(cx, (int, float)) or not self.x[0] <= cx <= self.x[-1]:
            column = np.nansum(np.abs(np.nan_to_num(self.z)), axis=0)
            cx = float(self.x[int(np.argmax(column))])
        cy = self.state.get("cut_y")
        cy = float(self.values[karte.cut_value(self.values, cy if isinstance(cy, (int, float)) else self.values[0])])
        self.cx.blockSignals(True)
        self.cx.setRange(float(self.x[0]), float(self.x[-1]))
        self.cx.setValue(cx)
        self.cx.blockSignals(False)
        self.cy.clear()
        for v in np.unique(self.values):
            self.cy.addItem(f"{v:g} {unit}".rstrip(), float(v))
        for line, v in ((self.vline, cx), (self.hline, cy)):
            line.blockSignals(True)
            line.setValue(v)
            line.blockSignals(False)
            line.setVisible(True)
        notes = list(problems)
        if len(entries) < len(self.files):
            notes.append(tr("{n} Spektren ohne Wert oder unlesbar fehlen in der Karte.").format(
                n=len(self.files) - len(entries)))
        if len(np.unique(self.values)) < len(self.values):
            notes.append(tr("Gleiche Werte der zweiten Achse: das Bild zeigt nur das erste Spektrum, Schnitte alle."))
        notes.append(tr("Farbe: gemessene Spektren, jedes bis zur Mitte zum Nachbarwert; leer = kein Messwert."))
        self.info.setText(" ".join(notes))
        self._update_cuts(cx, cy)
        self._fit()

    def _draw_scatter(self) -> None:
        for item in self._scatter:
            self.plot.removeItem(item)
        self._scatter = []
        if not (self._scatter_on() and self.mark.isChecked()):
            return
        ex = np.unique(self.values)
        for label, lo, hi in karte.scatter_lines(ex, self.solvent.currentText()):
            raman = label.startswith("Raman")
            pen = pg.mkPen("#ff66ff" if raman else "#ff3b30", width=1.2, style=QtCore.Qt.PenStyle.DashLine)
            for edge in ([lo] if np.array_equal(lo, hi, equal_nan=True) else [lo, hi]):
                item = pg.PlotDataItem(edge, ex, pen=pen, connect="finite")
                item.setZValue(10)
                self.plot.addItem(item, ignoreBounds=True)
                self._scatter.append(item)
            # Beschriftung nur, wo die Linie im Bild liegt
            inside = np.flatnonzero((lo >= self.x[0]) & (lo <= self.x[-1]))
            if len(inside):
                i = inside[len(inside) // 3 if raman else len(inside) * 2 // 3]  # versetzt, damit sie sich nicht decken
                text = pg.TextItem(label.replace("Ordnung", tr("Ordnung")), color="#ffffff",
                                   anchor=(1 if lo[i] > (self.x[0] + self.x[-1]) / 2 else 0, 1),
                                   fill=pg.mkBrush(0, 0, 0, 130))
                text.setPos(float(lo[i]), float(ex[i]))
                text.setZValue(15)
                self.plot.addItem(text, ignoreBounds=True)
                self._scatter.append(text)

    def _cut(self, key: str, value: float) -> None:
        if not self.spectra:
            return
        self.state[key] = value
        cx = self.state.get("cut_x", self.vline.value())
        cy = self.state.get("cut_y", self.hline.value())
        for spin, line, v in ((self.cx, self.vline, cx), (None, self.hline, cy)):
            line.blockSignals(True)
            line.setValue(v)
            line.blockSignals(False)
            if spin:
                spin.blockSignals(True)
                spin.setValue(v)
                spin.blockSignals(False)
        self.vfit.setData([], [])
        self.fit_text.setText("")
        self._update_cuts(float(cx), float(cy))

    def _snap(self) -> None:
        """Waagerechte Linie auf das gezeigte, gemessene Spektrum setzen."""
        if self.spectra:
            self._cut("cut_y", float(self.values[karte.cut_value(self.values, self.hline.value())]))
            self._fit()

    def _hidden(self, x: np.ndarray, ex: float) -> np.ndarray:
        if not (self._scatter_on() and self.hide_scatter.isChecked()):
            return np.zeros(len(x), bool)
        return karte.scatter_mask(x, np.array([ex]), self.solvent.currentText(), self.width_.value())[0]

    def signals(self, at: float) -> np.ndarray:
        """Senkrechter Schnitt: Signal je Spektrum bei ``at`` (NaN außerhalb und bei ausgeblendetem Streulicht)."""
        y = karte.cut_x(self.spectra, at)
        hide = np.array([self._hidden(np.array([at]), v)[0] for v in self.values])
        return np.where(hide, np.nan, y)

    def _update_cuts(self, cx: float, cy: float) -> None:
        i = karte.cut_value(self.values, cy)
        x, y = self.spectra[i]
        v = self.values[i]
        self.hcurve.setData(x, np.where(self._hidden(x, v), np.nan, y), connect="finite")
        self.hmark.setValue(cx)
        self.hmark.setVisible(True)
        unit = self._kind_unit()[1]
        more = int(np.sum(self.values == v)) - 1
        self.htitle.setText(tr("Spektrum bei {a}").format(a=f"{v:g} {unit}".rstrip())
                            + f": {self.entries[i]['name']}" + (f" (+{more})" if more else ""))
        self.cy.blockSignals(True)
        self.cy.setCurrentIndex(self.cy.findData(float(v)))
        self.cy.blockSignals(False)
        s = self.signals(cx)
        m = np.isfinite(s)
        self.vpoints.setData(self.values[m], s[m])
        self.vtitle.setText(tr("Verlauf bei x = {a}").format(a=f"{cx:g}"))

    def _fit(self) -> None:
        """Gewähltes Verlaufsmodell (``trend.models``) auf den senkrechten Schnitt."""
        self.vfit.setData([], [])
        self.fit_text.setText("")
        key = self.state.get("model")
        if not key or not self.spectra:
            return
        kind, unit = self._kind_unit()
        if key != "line" and kind != "time":
            self.fit_text.setText(tr("Ordnungen und Sättigung brauchen die Größe Zeit."))
            return
        y = self.signals(float(self.vline.value()))
        pts = [trend.Point(f["name"], float(v), float(s), None, 1)
               for f, v, s in zip(self.entries, self.values, y) if np.isfinite(s)]
        if len(pts) < trend.MIN_FIT:
            self.fit_text.setText(tr("Ausgleichsgerade erst ab 3 Punkten."))
            return
        found, errors = trend.models(pts, unit, "")
        model = next((m for m in found if m.key == key), None)
        if model is None:
            self.fit_text.setText(" ".join(dict.fromkeys(tr(e) for e in errors.values())) or tr("Kein Fit möglich."))
            return
        t = np.linspace(pts[0].x, pts[-1].x, 200)
        self.vfit.setData(t, model.curve(t))
        text = f"{tr(model.name)}: {model.params.replace('(fest)', '(' + tr('fest') + ')')}"
        delta = trend.ranking(found)
        if delta and kind == "time":
            text += f"; ΔAICc = {delta[key]:.1f}"
        self.fit_text.setText(text + ". " + tr("Ungewichtet (je Punkt ein Spektrum, keine Unsicherheit); ± ist das "
                                              "95-%-Intervall."))

    # ------------------------------------------------------------ Ausgaben

    def to_compare(self) -> None:
        if self.spectra:
            f = self.entries[karte.cut_value(self.values, self.hline.value())]
            self.window_.compare(self.method, [Path(f["path"])], [f["spectrum"]])

    def contributions_dialog(self) -> QtWidgets.QDialog:
        s, rest, sigma, k = karte.contributions(self.z)
        d = QtWidgets.QDialog(self, windowTitle=tr("Zahl der Beiträge (SVD)"))
        n = min(len(s), 15)
        head = ui.Hint()
        head.setText(tr("Unabhängige Beiträge über dem geschätzten Rauschen (σ = {s}): {k}").format(
            k=k, s=f"{sigma:.3g}"))
        t = _table(["Beiträge", "Singulärwert", "Rest (Standardabweichung)"])
        _fill(t, [[str(i + 1), f"{s[i]:.4g}", f"{rest[i]:.3g}"] for i in range(n)])
        plot, vb = make_plot("Beiträge")
        vb.invertX(False)
        plot.getPlotItem().showAxis("left")
        plot.setLabel("left", tr("Singulärwert"))
        plot.setLogMode(y=True)
        keep = s[:n] > 0
        plot.plot(np.arange(1, n + 1)[keep], s[:n][keep], pen=pg.mkPen(DATA_PEN), symbol="o", symbolBrush=DATA_PEN)
        note = ui.Hint()
        note.setText(tr("Nur eine Zahl, keine Stoffspektren. Rauschen wird aus den Daten geschätzt; Bandenverschiebung, "
                        "Grundlinie, Temperaturverbreiterung und Streulicht erhöhen die Zahl. Gerechnet über den "
                        "Bereich, in dem alle Spektren Werte haben."))
        lay = QtWidgets.QVBoxLayout(d)
        for w in (head, plot, t, note):
            lay.addWidget(w)
        d.resize(560, 620)
        i18n.translate_tree(d)
        return d

    def show_contributions(self) -> None:
        if not self.spectra:
            return
        try:
            d = self.contributions_dialog()
        except ValueError as e:
            QtWidgets.QMessageBox.warning(self, tr("Zahl der Beiträge (SVD)"), tr(str(e)))
            return
        d.exec()
        d.deleteLater()

    def export_image(self) -> None:
        if not self.spectra:
            return
        from .abbildung_view import exportieren

        lines = (self.vline, self.hline, self.bar.region)  # Schnittlinien und Schieber der Farbskala nicht mit
        for ln in lines:
            ln.setVisible(False)
        try:
            exportieren(self, self.plot.getPlotItem(), tr("Karte"))
        finally:
            for ln in lines:
                ln.setVisible(True)

    def export_matrix(self) -> None:
        if not self.spectra:
            return
        start = str(Path(ui.settings().value("export_dir", "") or ".") / "karte.csv")
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, tr("Matrix als CSV"), start, "CSV (*.csv)")
        if path:
            self.write_matrix(Path(path))

    def write_matrix(self, path: Path) -> None:
        kind, unit = self._kind_unit()
        corner = f"{karte.axis_label(kind, unit)} \\ {tr(XLABEL[self.method])}"
        try:
            karte.write_matrix(path, corner, self.values, self.x, self.z)
        except OSError as e:
            QtWidgets.QMessageBox.warning(self, tr("Matrix als CSV"), str(e))

