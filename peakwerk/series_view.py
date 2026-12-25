"""Dialog „Probenübersicht“ (Roadmap X3, früher „Messreihe“): Übersicht je Probe, Messungen mit Status und offenen
Prüfungen, Referenz, Vorlage, Vorschau, fortsetzbare Auswertung im Hintergrund, Auftragung und Berichte."""

from .i18n import tr, translated_items
import json
import queue
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets as W

from . import ordner, series, session, ui, uebersicht, vorlagen, wiederholung
from .marks import marked
from .nmr.view import BLUE
from .ordner_view import Job
from .uebersicht_view import (VIEWS, AssignDialog, OverviewPage, PlotPage, open_measurement, template_from)
from .vergleich_view import ask_group, confirm_groups, free_group


class SeriesDialog(W.QDialog):
    def __init__(self, window):
        super().__init__(window, windowTitle="Probenübersicht · mehrere Proben")
        self.resize(1200, 720)
        self.window = window
        lay = W.QVBoxLayout(self)
        top = W.QHBoxLayout()
        top.addWidget(ui.button("Ordner einlesen …", self.scan_dialog, primary=True))
        top.addWidget(ui.button("Vorlage aus den Reitern übernehmen", self.take_template))
        top.addWidget(ui.button("Gespeicherte Vorlage …", self.saved_template))
        top.addStretch()
        self.run_button = ui.button("Reihe auswerten", self.run, primary=True)
        top.addWidget(self.run_button)
        top.addWidget(ui.button("Berichte speichern …", self.save_reports))
        top.addWidget(ui.button("Berichte als PDF …", lambda: self.save_reports(pdf=True)))
        top.addWidget(ui.button("Tabelle als CSV …", self.export_csv))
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
        pages = self.pages = W.QTabWidget()
        self.overview, self.plot_page = OverviewPage(self), PlotPage(self)
        pages.addTab(self.overview, tr("Übersicht"))
        measurements = W.QWidget()
        inner = W.QVBoxLayout(measurements)
        inner.setContentsMargins(0, 0, 0, 0)
        inner.addWidget(self.table, 3)
        pages.addTab(measurements, tr("Messungen"))
        pages.addTab(self.plot_page, tr("Auftragen"))
        pages.addTab(self.kinetics_table, tr("Temperatur und k"))
        self.group_table = W.QTableWidget(0, len(series.REPLICATE_HEAD))
        self.group_table.setHorizontalHeaderLabels(translated_items(series.REPLICATE_HEAD))
        self.group_table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.group_table.horizontalHeader().setSectionResizeMode(W.QHeaderView.ResizeMode.ResizeToContents)
        pages.addTab(self.group_table, tr("Wiederholungen"))
        lay.addWidget(pages, 1)
        row = W.QHBoxLayout()
        for text, slot in (("Als Referenz", self.set_reference), ("Ausnehmen / einbeziehen", self.toggle_excluded),
                           ("Datei zuordnen …", self.assign_file), ("In den Reitern öffnen", self.open_sample),
                           ("Vorschau für diese Probe", self.preview)):
            row.addWidget(ui.button(text, slot))
        row.addStretch()
        inner.addLayout(row)
        sel = W.QHBoxLayout()
        sel.addWidget(ui.button("Einstellung dieser Probe auf Auswahl anwenden", self.apply_to_selection))
        sel.addWidget(ui.button("Auswahl auf Reihen-Vorlage zurücksetzen", lambda: self.apply_to_selection(reset=True)))
        sel.addWidget(ui.button("Verdünnung / ISTD-Konzentration …", self.set_sample_amounts,
                                "HPLC/GC: Werte der ausgewählten Proben für die Quantifizierung"))
        sel.addStretch()
        inner.addLayout(sel)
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
        inner.addLayout(grp)
        low = W.QHBoxLayout()
        self.output = W.QPlainTextEdit(readOnly=True, maximumHeight=64)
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
        inner.addLayout(low, 2)
        lay.addWidget(self.output)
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
            series._csv(Path(path), series.table_head(self.ser), series.table(self.ser))
        except OSError as exc:
            W.QMessageBox.warning(self, tr("CSV"), tr(f"Nicht gespeichert: {exc}"))
            return
        self.output.setPlainText(tr(f"Ergebnistabelle ({len(self.ser['samples'])} Proben) gespeichert: {path}"))

    def refresh(self):
        series.fill(self.ser)  # alte Sitzungen: Vorlage für neue Methoden ergänzen
        uebersicht.take_choices(self.ser, self.window.vergleich)
        ms = series.active(self.ser)
        shown = json.loads(json.dumps(self.ser["template"]))
        if quant := shown.get("chrom", {}).get("quant"):  # Kalibrierpunkte nicht in die Kopfzeile
            shown["chrom"]["quant"] = ", ".join(s["name"] for s in quant["substances"]) + f" ({quant['unit']})"
        self.template.setText(tr("Einstellungen der Reihe: Mauszeiger hier halten") + " · " + tr("Referenz") + ": "
                              + (self.ser.get("reference") or tr("keine (unter „Messungen“ wählen)")))
        self.template.setToolTip("\n".join(
            f"{series.LABELS[m]}: " + ", ".join(f"{k} = {v}" for k, v in shown.get(m, {}).items()) for m in ms))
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
        self.overview.refresh()
        self.plot_page.refresh()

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
        folder = W.QFileDialog.getExistingDirectory(self, "Projektordner mit den Messdaten")
        if folder:
            self.scan(Path(folder), self._confirm_assignment)

    def _confirm_assignment(self, root: Path, proposals: list, skipped: list):
        dialog = AssignDialog(self, root, proposals, skipped)
        ok = dialog.exec() == W.QDialog.DialogCode.Accepted
        chosen, repeat = dialog.chosen(), dialog.repeat.isChecked()
        dialog.deleteLater()
        return (chosen, repeat) if ok else None

    def _background(self, title: str, total: int, fn, tick=None):
        """``fn(cancel)`` im Hintergrund, Oberfläche läuft weiter; (Ergebnis, abgebrochen). ``tick(bar)`` holt
        Zwischenstände ab."""
        bar = W.QProgressDialog(title, tr("Abbrechen"), 0, total, self)
        bar.setWindowModality(QtCore.Qt.WindowModality.WindowModal)
        bar.setMinimumDuration(300)
        bar.setAutoClose(False)
        bar.setAutoReset(False)
        job = Job(self, fn)
        job.start()
        while True:
            running = not job.wait(20)
            W.QApplication.processEvents()
            if bar.wasCanceled():
                job.cancel.set()
            if tick:
                tick(bar)
            if not running:
                break
        stopped = job.cancel.is_set()
        bar.close()
        bar.deleteLater()
        job.deleteLater()
        if job.error:
            raise OSError(job.error)
        return job.result, stopped

    def scan(self, folder: Path, confirm=None) -> int:
        """Fundliste des Ordners; ``confirm`` bestätigt die Zuordnung (ohne: Vorschlag übernehmen)."""
        from . import ordner_view

        templates = ordner_view._templates()
        try:
            found, stopped = self._background(tr("Ordner wird durchsucht …"), 0,
                                              lambda cancel: ordner.scan(folder, cancel, templates))
        except OSError as exc:
            self.output.setPlainText(str(exc))
            return 0
        if stopped:
            return 0
        proposals, skipped = uebersicht.propose(folder, found.funde)
        repeat = False
        if confirm:
            answer = confirm(folder, proposals, skipped + found.skipped)
            if answer is None:
                return 0
            proposals, repeat = answer
        added = uebersicht.assign(self.ser, proposals, repeat)
        self.output.setPlainText(tr(f"{added} Messungen aus {folder} übernommen. „Reihe auswerten“ liest sie ein."))
        self.refresh()
        return added

    def take_template(self):
        self.ser["template"] = {m: template_from(self.window, m) for m in VIEWS}
        self.output.setPlainText(tr("Vorlage aus den Reitern übernommen. Vor dem Auswerten mit „Vorschau“ an einer "
                                 "Probe prüfen. Geänderte Parameter werten die betroffenen Methoden neu aus."))
        self.refresh()

    def saved_template(self, _checked=False, choice: str | None = None):
        """Eine unter „Vorlagen …“ gespeicherte Vorlage in die Vorlage der Reihe übernehmen (gleiche Ablage)."""
        stored = vorlagen.load()["vorlagen"]
        entries = {f"{tr(series.LABELS[m])}: {n}": (m, n) for m in series.METHODS
                   for n in sorted(stored.get(m) or {}, key=str.lower)}
        if not entries:
            self.output.setPlainText(tr("Noch keine gespeicherte Vorlage (Bearbeiten → Vorlagen …)."))
            return
        if choice is None:
            choice, ok = W.QInputDialog.getItem(self, tr("Vorlagen"), tr("Vorlage"), list(entries), 0, False)
            if not ok:
                return
        method, name = entries[choice]
        settings = stored[method][name]
        own = self.ser["template"].setdefault(method, {})
        taken = vorlagen.to_series(method, settings, own)
        own.update(taken)
        rest = [k for k in settings if k not in taken and not (k == "base" and "use_base" in taken)]
        self.output.setPlainText(tr("Vorlage übernommen: {a}.").format(a=", ".join(taken) or "–")
                                 + (" " + tr("In der Messreihe nicht verwendet: {b}.").format(b=", ".join(rest))
                                    if rest else ""))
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
        s = self.current()
        if s:
            for m in series.METHODS:
                if s["files"].get(m) and Path(s["files"][m]).exists():
                    open_measurement(self.window, self.ser, s, m)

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
        series.fill(self.ser)
        uebersicht.take_choices(self.ser, self.window.vergleich)
        todo = [s for s in self.ser["samples"] if not s.get("excluded")]
        if not todo:
            self.output.setPlainText(tr("Keine einbezogenen Proben."))
            return
        methods = series.active(self.ser)
        planned = [(s, job) for s in todo for job in series.jobs(self.ser, s, methods)]
        finished: queue.SimpleQueue = queue.SimpleQueue()

        def compute(cancel):
            for s, job in planned:
                if cancel.is_set():
                    break
                finished.put((s, job, series.work(job)))

        count = [0, 0]  # erledigte Aufträge, davon ausgewertet

        def take(bar):
            last = None
            while not finished.empty():
                s, job, done = finished.get()
                if last is not None and last is not s:
                    self._save()
                count[0] += 1
                count[1] += series.apply(s, job, done)
                last = s
            if last is not None:
                bar.setValue(count[0])
                bar.setLabelText(tr(f"{last['name']} ({count[0]} von {len(planned)})"))
                self._save()

        stopped = False
        if planned:
            try:
                _, stopped = self._background(tr("Messreihe wird ausgewertet …"), len(planned), compute, take)
            except OSError as exc:
                self.output.setPlainText(str(exc))
        self.output.setPlainText(f"{count[1]} Messungen neu ausgewertet."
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
