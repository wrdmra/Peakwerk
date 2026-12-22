"""Dialog „Messreihe“ (Roadmap 2.0.0): Probenliste mit Messstatus und offenen Prüfungen, Referenz, Vorlage,
Vorschau für eine Probe, fortsetzbare Auswertung der Reihe und Berichte."""

from .i18n import tr, translated_items
import json
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets as W

from . import series, session, ui, wiederholung
from .marks import marked
from .nmr.view import BLUE
from .vergleich_view import ask_group, confirm_groups, free_group


class SeriesDialog(W.QDialog):
    def __init__(self, window):
        super().__init__(window, windowTitle="Messreihe · mehrere Proben")
        self.resize(1050, 680)
        self.window = window
        lay = W.QVBoxLayout(self)
        top = W.QHBoxLayout()
        top.addWidget(ui.button("Ordner einlesen …", self.scan_dialog, primary=True))
        top.addWidget(ui.button("Vorlage aus den Reitern übernehmen", self.take_template))
        top.addStretch()
        lay.addLayout(top)
        self.template = W.QLabel(wordWrap=True, textFormat=QtCore.Qt.TextFormat.PlainText)
        lay.addWidget(self.template)
        self.table = W.QTableWidget(0, 0)
        self.table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(W.QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(W.QAbstractItemView.SelectionMode.ExtendedSelection)
        self.table.horizontalHeader().setSectionResizeMode(W.QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.cellDoubleClicked.connect(lambda *_: self.open_sample())
        self.kinetics_table = W.QTableWidget(0, 3)
        self.kinetics_table.setHorizontalHeaderLabels(translated_items(["Probe", "Temperatur (K)", "k (1/s)"]))
        self.kinetics_table.itemChanged.connect(self._kinetics_edited)
        pages = W.QTabWidget()
        pages.addTab(self.table, tr("Messreihe"))
        pages.addTab(self.kinetics_table, tr("Temperatur und k"))
        self.group_table = W.QTableWidget(0, len(series.REPLICATE_HEAD))
        self.group_table.setHorizontalHeaderLabels(translated_items(series.REPLICATE_HEAD))
        self.group_table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.group_table.horizontalHeader().setSectionResizeMode(W.QHeaderView.ResizeMode.ResizeToContents)
        pages.addTab(self.group_table, tr("Wiederholungen"))
        lay.addWidget(pages, 3)
        row = W.QHBoxLayout()
        for text, slot in (("Als Referenz", self.set_reference), ("Ausnehmen / einbeziehen", self.toggle_excluded),
                           ("Datei zuordnen …", self.assign_file), ("In den Reitern öffnen", self.open_sample),
                           ("Vorschau für diese Probe", self.preview)):
            row.addWidget(ui.button(text, slot))
        row.addStretch()
        self.run_button = ui.button("Reihe auswerten", self.run, primary=True)
        row.addWidget(self.run_button)
        row.addWidget(ui.button("Berichte speichern …", self.save_reports))
        row.addWidget(ui.button("Berichte als PDF …", lambda: self.save_reports(pdf=True)))
        row.addWidget(ui.button("Tabelle als CSV …", self.export_csv))
        lay.addLayout(row)
        sel = W.QHBoxLayout()
        sel.addWidget(ui.button("Einstellung dieser Probe auf Auswahl anwenden", self.apply_to_selection))
        sel.addWidget(ui.button("Auswahl auf Reihen-Vorlage zurücksetzen", lambda: self.apply_to_selection(reset=True)))
        sel.addWidget(ui.button("Verdünnung / ISTD-Konzentration …", self.set_sample_amounts,
                                "HPLC/GC: Werte der ausgewählten Proben für die Quantifizierung"))
        sel.addStretch()
        lay.addLayout(sel)
        grp = W.QHBoxLayout()
        grp.addWidget(ui.button("Gruppen vorschlagen …", self.suggest_groups))
        grp.addWidget(ui.button("Auswahl gruppieren …", self.group_selected))
        grp.addWidget(ui.button("Gruppe aufheben", self.ungroup_selected))
        grp.addWidget(W.QLabel(tr("Was wurde wiederholt?")))
        self.repeat = ui.choice(tuple(wiederholung.REPEAT.items()),
                                "Was in der Gruppe der gewählten Probe wiederholt wurde")
        self.repeat.activated.connect(lambda _: self._set_repeat())
        self.table.itemSelectionChanged.connect(self._show_repeat)
        grp.addWidget(self.repeat)
        grp.addStretch()
        lay.addLayout(grp)
        low = W.QHBoxLayout()
        self.output = W.QPlainTextEdit(readOnly=True)
        low.addWidget(self.output, 2)
        trend = W.QVBoxLayout()  # Trenddiagramm: ein Kennwert über die Proben der Reihe
        self.trend_key = W.QComboBox()
        self.trend_key.setToolTip(tr("Kennwert über die Proben der Reihe auftragen (nur ausgewertete, einbezogene Proben)"))
        self.trend_key.currentIndexChanged.connect(lambda _: self.draw_trend())
        trend.addWidget(self.trend_key)
        self.trend_plot = pg.PlotWidget()
        self.trend_plot.setBackground(None)
        self.trend_curve = self.trend_plot.plot([], [], pen=pg.mkPen(BLUE, width=1.4), symbol="o", symbolSize=7,
                                                symbolBrush=BLUE, connect="finite")
        trend.addWidget(self.trend_plot, 1)
        low.addLayout(trend, 3)
        lay.addLayout(low, 2)
        self.refresh()

    @property
    def ser(self) -> dict:
        return self.window.series  # nach dem Laden einer Auswertung die neue Reihe

    # ------------------------------------------------------------------ Anzeige

    def current(self):
        r = self.table.currentRow()
        return self.ser["samples"][r] if 0 <= r < len(self.ser["samples"]) else None

    def selected_rows(self) -> list[int]:
        return sorted({i.row() for i in self.table.selectedIndexes()})

    def apply_to_selection(self, _checked=False, reset: bool = False):
        """Einstellung der aktuellen Probe (Reihen-Vorlage + eigene Abweichung) auf die ausgewählten Proben übertragen;
        die Messdaten bleiben unberührt, betroffene Methoden werten beim nächsten Lauf neu aus. ``reset``: Abweichung löschen."""
        src, rows = self.current(), self.selected_rows()
        if not rows or (src is None and not reset):
            self.output.setPlainText(tr("Keine Probe ausgewählt."))
            return
        own = json.loads(json.dumps(series.template_for(self.ser, src))) if not reset else None
        if own and own.get("chrom", {}).get("quant") == self.ser["template"].get("chrom", {}).get("quant"):
            own.get("chrom", {}).pop("quant", None)  # sonst bliebe die alte Kalibrierung an der Probe hängen
        for r in rows:
            s = self.ser["samples"][r]
            if reset:
                s.pop("template", None)
            elif s is not src:
                s["template"] = json.loads(json.dumps(own))
        self.output.setPlainText(tr(f"Einstellung {'zurückgesetzt' if reset else 'übernommen'} für {len(rows)} Proben. "
                                 "„Reihe auswerten“ wertet die geänderten Methoden neu aus."))
        self.refresh()

    def export_csv(self, path: str | None = None):
        if path is None:
            path, _ = W.QFileDialog.getSaveFileName(self, "Ergebnistabelle als CSV", "vergleich.csv", "CSV (*.csv)")
            if not path:
                return
        try:
            series._csv(Path(path), series.TABLE_HEAD, series.table(self.ser))
        except OSError as exc:
            W.QMessageBox.warning(self, tr("CSV"), tr(f"Nicht gespeichert: {exc}"))
            return
        self.output.setPlainText(tr(f"Ergebnistabelle ({len(self.ser['samples'])} Proben) gespeichert: {path}"))

    def refresh(self):
        series.fill(self.ser)  # alte Sitzungen: Vorlage für neue Methoden ergänzen
        ms = series.active(self.ser)
        shown = json.loads(json.dumps(self.ser["template"]))
        if quant := shown.get("chrom", {}).get("quant"):  # Kalibrierpunkte nicht in die Kopfzeile
            shown["chrom"]["quant"] = ", ".join(s["name"] for s in quant["substances"]) + f" ({quant['unit']})"
        self.template.setText("Vorlage: " + " · ".join(
            f"{series.LABELS[m]} {json.dumps(shown.get(m, {}), ensure_ascii=False)}" for m in ms)
            + f"\nReferenz: {self.ser.get('reference') or 'keine (in der Liste wählen)'}")
        row = self.table.currentRow()
        chosen = self.selected_rows()
        self.table.setColumnCount(len(ms) + 2)
        self.table.setHorizontalHeaderLabels(translated_items(["Probe", *(series.LABELS[m] for m in ms), "Offene Prüfungen"]))
        self.table.setRowCount(len(self.ser["samples"]))
        colors = {"ok": "#1e7b34", "fehlt": "#7a7a7a"}
        for i, s in enumerate(self.ser["samples"]):
            name = s["name"] + (" ★" if s["name"] == self.ser.get("reference") else "") + \
                (" (ausgenommen)" if s.get("excluded") else "")
            if s.get("group"):
                name = f"[{s['group']}] {name}"
            cells = [name]
            for m in ms:
                f = s["files"].get(m)
                st = s.get("status", {}).get(m, "nicht ausgewertet" if f else "fehlt")
                cells.append((Path(f).name + " · " if f else "") + st)
            checks = series.checks(self.ser, s)
            cells.append("; ".join(checks) or "keine")
            for j, text in enumerate(cells):
                item = W.QTableWidgetItem(text)
                if 1 <= j <= len(ms):
                    st = s.get("status", {}).get(ms[j - 1], "")
                    kind = {"ok": "ok", "fehlt": "open"}.get(st, "bad" if st.startswith(("Fehler", "Datei")) else None)
                    item.setText(marked(text, kind))
                    item.setForeground(QtGui.QColor(colors.get(st, "#b03a2e" if st.startswith(("Fehler", "Datei"))
                                                               else "#4a4a4a")))
                    item.setToolTip(tr(s["files"].get(ms[j - 1]) or "keine Datei"))
                if j == len(ms) + 1 and checks:
                    item.setToolTip(tr("\n".join(checks)))
                self.table.setItem(i, j, item)
        if self.ser["samples"]:
            self.table.selectRow(min(max(row, 0), len(self.ser["samples"]) - 1))
            for r in chosen:  # Mehrfachauswahl überlebt das Neuzeichnen
                if r < self.table.rowCount():
                    self.table.selectionModel().select(self.table.model().index(r, 0),
                                                       QtCore.QItemSelectionModel.SelectionFlag.Select
                                                       | QtCore.QItemSelectionModel.SelectionFlag.Rows)
        self.kinetics_table.blockSignals(True)
        self.kinetics_table.setRowCount(len(self.ser["samples"]))
        for i, sample in enumerate(self.ser["samples"]):
            for j, text in enumerate((sample["name"], str(sample.get("temperature") or ""), str(sample.get("k") or ""))):
                item = W.QTableWidgetItem(text)
                if j == 0:
                    item.setFlags(item.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
                self.kinetics_table.setItem(i, j, item)
        self.kinetics_table.blockSignals(False)
        rows = series.replicates(self.ser)
        self.group_table.setRowCount(len(rows))
        for i, cells in enumerate(rows):
            for j, text in enumerate(cells):
                self.group_table.setItem(i, j, W.QTableWidgetItem(text))
        self._show_repeat()
        self.update_trend_keys()

    def _kinetics_edited(self, item):
        offset = item.column() - 1
        if offset not in (0, 1):
            return
        key = ('temperature', 'k')[offset]
        sample = self.ser['samples'][item.row()]
        try:
            value = float(item.text().replace(',', '.')) if item.text().strip() else None
            if value is not None and (not np.isfinite(value) or value <= 0):
                raise ValueError()
        except ValueError:
            self.output.setPlainText(tr('Temperatur und k müssen positiv sein.'))
            self.refresh()
            return
        sample[key] = value

    def update_trend_keys(self):
        """Kennwertliste nach Auswertung oder Dateiwechsel neu füllen; die Auswahl bleibt, solange es sie gibt."""
        old = self.trend_key.currentData()
        self.trend_key.blockSignals(True)
        self.trend_key.clear()
        for key, label in series.trend_keys(self.ser):
            self.trend_key.addItem(label, key)
        i = self.trend_key.findData(old)
        self.trend_key.setCurrentIndex(max(i, 0) if self.trend_key.count() else -1)
        self.trend_key.blockSignals(False)
        self.draw_trend()

    def draw_trend(self):
        key = self.trend_key.currentData()
        vals = series.trend(self.ser, key) if key else []
        self.trend_curve.setData(np.arange(1, len(vals) + 1, dtype=float),
                                 np.array([np.nan if v is None else v for _, v in vals], dtype=float))
        self.trend_plot.getAxis("bottom").setTicks([[(i, n) for i, (n, _) in enumerate(vals, 1)]])
        self.trend_plot.setLabel("left", tr(self.trend_key.currentText().split(": ", 1)[-1] if key else ""))

    # ------------------------------------------------------------------ Aktionen

    def scan_dialog(self):
        folder = W.QFileDialog.getExistingDirectory(self, "Ordner mit einem Unterordner je Probe")
        if folder:
            self.scan(Path(folder))

    def scan(self, folder: Path):
        known = {s["name"] for s in self.ser["samples"]}
        new = [s for s in series.scan(folder) if s["name"] not in known]
        self.ser["samples"] += new
        self.output.setPlainText(f"{len(new)} Proben aus {folder} übernommen."
                                 + (f" {len(known)} vorhandene Namen übersprungen." if known else ""))
        self.refresh()

    def take_template(self):
        nmr, ir, uv, chrom, thermal, xrd = (self.window.views[i] for i in (0, 1, 3, 4, 5, 6))
        self.ser["template"] = {"nmr": {"total_h": nmr.total_h.value()},
                                "ir": {"prom": ir.prom.value(), "baseline": ir.base.isChecked(), "atr": ir.atr.isChecked()},
                                "chrom": {"t_from": chrom.t_from.value(), "t_to": chrom.t_to.value(),
                                          "min_pct": chrom.min_pct.value(), "snr": chrom.snr.value(),
                                          "channel": chrom.column(), "dilution": chrom.dilution.value(),
                                          "istd_conc": chrom.istd_conc.value(),
                                          "quant": json.loads(json.dumps(chrom.quant))
                                          if chrom.quant["substances"] else None},
                              "uv": {"lo": uv.lo.value(), "rel": uv.rel.value()},
                              "thermal": {"kind": "auto", "min_loss": thermal.min_loss.value(),
                                          "rate": thermal.rate.value(), "mass": thermal.mass.value(),
                                          "endo_up": thermal.endo_up.isChecked(), "rel": thermal.rel.value()},
                              "xrd": {"anode": xrd.anode.currentText(), "min_rel": xrd.min_rel.value(),
                                      "instr": xrd.instr.value(), "k": xrd.k.value()}}
        self.output.setPlainText(tr("Vorlage aus den Reitern übernommen. Vor dem Auswerten mit „Vorschau“ an einer "
                                 "Probe prüfen. Geänderte Parameter werten die betroffenen Methoden neu aus."))
        self.refresh()

    def set_sample_amounts(self, _checked=False, values: tuple[float, float] | None = None):
        """Verdünnungsfaktor und ISTD-Konzentration der ausgewählten Proben (Abweichung von der Vorlage)."""
        rows = self.selected_rows()
        if not rows:
            self.output.setPlainText(tr("Keine Probe ausgewählt."))
            return
        if values is None:
            now = series.template_for(self.ser, self.ser["samples"][rows[0]])["chrom"]
            dilution, ok = W.QInputDialog.getDouble(self, tr("HPLC/GC"), tr("Verdünnungsfaktor"),
                                                    now.get("dilution", 1.0), 1e-6, 1e9, 4)
            if not ok:
                return
            conc, ok = W.QInputDialog.getDouble(self, tr("HPLC/GC"), tr("ISTD-Konzentration der Probe"),
                                                now.get("istd_conc", 0.0), 0, 1e9, 5)
            if not ok:
                return
            values = dilution, conc
        for r in rows:
            own = self.ser["samples"][r].setdefault("template", {}).setdefault("chrom", {})
            own["dilution"], own["istd_conc"] = values
        self.refresh()

    def group_selected(self, _checked=False, name: str | None = None):
        rows = self.selected_rows()
        if len(rows) < 2:
            self.output.setPlainText(tr("Zum Gruppieren mindestens zwei Proben wählen (Strg- oder Umschalt-Klick)."))
            return
        first = self.ser["samples"][rows[0]]
        name = name or ask_group(self, first.get("group") or first["name"])
        if name:
            for r in rows:
                self.ser["samples"][r]["group"] = name
            self.refresh()

    def ungroup_selected(self):
        for r in self.selected_rows():
            self.ser["samples"][r].pop("group", None)
        self.refresh()

    def suggest_groups(self):
        samples = self.ser["samples"]
        free = [i for i, s in enumerate(samples) if not s.get("group")]
        found = wiederholung.suggest([samples[i]["name"] for i in free])
        found = free_group({g: [free[i] for i in idx] for g, idx in found.items()},
                           {s.get("group") for s in samples})
        if not found:
            self.output.setPlainText(tr("Aus den Namen ist keine Wiederholung sicher zu erkennen. Bitte selbst "
                                        "gruppieren."))
        elif confirm_groups(self, [s["name"] for s in samples], found):
            for g, idx in found.items():
                for i in idx:
                    samples[i]["group"] = g
            self.refresh()

    def _show_repeat(self):
        group = (self.current() or {}).get("group", "")
        self.repeat.setEnabled(bool(group))
        self.repeat.setCurrentIndex(self.repeat.findData(self.ser.get("repeat", {}).get(group, "")) if group else 0)

    def _set_repeat(self):
        if group := (self.current() or {}).get("group"):
            self.ser.setdefault("repeat", {})[group] = self.repeat.currentData()
            self.refresh()

    def set_reference(self):
        if s := self.current():
            self.ser["reference"] = "" if self.ser.get("reference") == s["name"] else s["name"]
            self.refresh()

    def toggle_excluded(self):
        if s := self.current():
            s["excluded"] = not s.get("excluded")
            self.refresh()

    def assign_file(self, method: str | None = None, path: str | None = None):
        s = self.current()
        if not s:
            return
        if method is None:
            label, ok = W.QInputDialog.getItem(self, "Datei zuordnen", "Methode",
                                               [series.LABELS[m] for m in series.METHODS], 0, False)
            if not ok:
                return
            method = next(m for m in series.METHODS if series.LABELS[m] == label)
            if method == "nmr":
                path = W.QFileDialog.getExistingDirectory(self, "¹H-Experiment (Ordner mit acqus)")
            else:
                path, _ = W.QFileDialog.getOpenFileName(self, f"{label}-Datei", str(Path(s["files"].get(method) or "")))
            if not path:
                return
        s["files"][method] = path
        if method == "nmr" and s.get("temperature") is None:
            s["temperature"] = series.temperature(path)
        for key in ("status", "results", "stamp"):
            s.get(key, {}).pop(method, None)
        self.refresh()

    def open_sample(self):
        """Probe zum Nachbearbeiten in die Reiter laden; die Reihe bleibt unverändert."""
        from .chrom.view import ChromView
        from .ir.view import IrView
        from .nmr.view import NmrView
        from .thermal.view import ThermalView
        from .uv.view import UvView
        from .xrd.view import XrdView

        s = self.current()
        if s:
            for m, cls in (("nmr", NmrView), ("ir", IrView), ("chrom", ChromView), ("uv", UvView),
                           ("thermal", ThermalView), ("xrd", XrdView)):  # CSV ist mehrdeutig
                if s["files"].get(m) and Path(s["files"][m]).exists():
                    self.window._show(cls).open_path(Path(s["files"][m]))

    def preview(self):
        s = self.current()
        if not s:
            return
        results, status = series.evaluate(s, series.template_for(self.ser, s))
        lines = [f"Vorschau für {s['name']} mit der aktuellen Vorlage (nicht gespeichert):"]
        for m in series.active(self.ser):
            lines.append(f"\n{series.LABELS[m]}: {status[m]}")
            r = results.get(m)
            if m == "nmr" and r:
                lines.append(r["line"])
            elif m == "ir" and r:
                lines.append("Gruppen: " + (", ".join(f"{g} ({p:.2f})" for g, p in r["groups"]) or "keine"))
            elif m == "chrom" and r:
                lines.append(", ".join(f"{rt:.2f} min {pct:.1f} %" for rt, pct in r["peaks"]))
                if r.get("content"):
                    lines.append(series.content_text(r))
            elif r:
                lines.append(series.line(m, r))
        self.output.setPlainText("\n".join(lines))

    def _save(self):
        if self.window.session_path:  # Zwischenstand sichern: nach Absturz oder Abbruch fortsetzbar
            try:
                session.save(self.window, self.window.session_path)
            except OSError as exc:
                self.output.appendPlainText(f"Zwischenstand nicht gespeichert: {exc}")

    def run(self):
        todo = [s for s in self.ser["samples"] if not s.get("excluded")]
        if not todo:
            self.output.setPlainText(tr("Keine einbezogenen Proben."))
            return
        bar = W.QProgressDialog("Messreihe wird ausgewertet …", "Abbrechen", 0, len(todo), self)
        bar.setWindowModality(QtCore.Qt.WindowModality.WindowModal)
        bar.setMinimumDuration(0)

        def step(i, n, name):
            bar.setValue(i)
            bar.setLabelText(f"{name} ({i + 1} von {n})")
            W.QApplication.processEvents()
            return not bar.wasCanceled()

        done = series.run(self.ser, step, self._save)
        stopped = bar.wasCanceled()
        bar.close()
        bar.deleteLater()
        self.output.setPlainText(f"{done} Messungen neu ausgewertet."
                                 + (" Abgebrochen; „Reihe auswerten“ setzt fort." if stopped else "")
                                 + " Unveränderte Messungen wurden übersprungen.")
        self.refresh()

    def save_reports(self, folder: str | None = None, pdf=False):
        if folder is None:
            base = W.QFileDialog.getExistingDirectory(self, "Ordner für die Berichte (ein neuer Unterordner)")
            if not base:
                return
            folder = str(Path(base) / "Messreihe-Berichte")
        try:
            out = series.write_reports(self.ser, Path(folder), pdf=pdf, include_head=True)
        except OSError as exc:  # z. B. Ordner existiert schon
            W.QMessageBox.warning(self, tr("Berichte"), tr(f"Nicht gespeichert: {exc}"))
            return
        self.output.setPlainText(tr(f"{len(out)} Dateien in {folder}: Probenberichte, vergleich.csv, messdateien.csv."))
