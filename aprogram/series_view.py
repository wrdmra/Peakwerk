"""Dialog „Messreihe“ (Roadmap 2.0.0): Probenliste mit Messstatus und offenen Prüfungen, Referenz, Vorlage,
Vorschau für eine Probe, fortsetzbare Auswertung der Reihe und Berichte."""
import json
from pathlib import Path

from PySide6 import QtCore, QtGui, QtWidgets as W

from . import series, session, ui

COLS = ["Probe", "¹H-NMR", "IR", "HPLC/GC", "Offene Prüfungen"]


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
        self.table = W.QTableWidget(0, len(COLS))
        self.table.setHorizontalHeaderLabels(COLS)
        self.table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(W.QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(W.QAbstractItemView.SelectionMode.SingleSelection)
        self.table.horizontalHeader().setSectionResizeMode(W.QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.cellDoubleClicked.connect(lambda *_: self.open_sample())
        lay.addWidget(self.table, 3)
        row = W.QHBoxLayout()
        for text, slot in (("Als Referenz", self.set_reference), ("Ausnehmen / einbeziehen", self.toggle_excluded),
                           ("Datei zuordnen …", self.assign_file), ("In den Reitern öffnen", self.open_sample),
                           ("Vorschau für diese Probe", self.preview)):
            row.addWidget(ui.button(text, slot))
        row.addStretch()
        self.run_button = ui.button("Reihe auswerten", self.run, primary=True)
        row.addWidget(self.run_button)
        row.addWidget(ui.button("Berichte speichern …", self.save_reports))
        lay.addLayout(row)
        self.output = W.QPlainTextEdit(readOnly=True)
        lay.addWidget(self.output, 2)
        self.refresh()

    @property
    def ser(self) -> dict:
        return self.window.series  # nach dem Laden einer Auswertung die neue Reihe

    # ------------------------------------------------------------------ Anzeige

    def current(self):
        r = self.table.currentRow()
        return self.ser["samples"][r] if 0 <= r < len(self.ser["samples"]) else None

    def refresh(self):
        self.template.setText("Vorlage: " + " · ".join(
            f"{series.LABELS[m]} {json.dumps(self.ser['template'].get(m, {}), ensure_ascii=False)}" for m in series.METHODS)
            + f"\nReferenz: {self.ser.get('reference') or 'keine (in der Liste wählen)'}")
        row = self.table.currentRow()
        self.table.setRowCount(len(self.ser["samples"]))
        colors = {"ok": "#1e7b34", "fehlt": "#7a7a7a"}
        for i, s in enumerate(self.ser["samples"]):
            name = s["name"] + (" ★" if s["name"] == self.ser.get("reference") else "") + \
                (" (ausgenommen)" if s.get("excluded") else "")
            cells = [name]
            for m in series.METHODS:
                f = s["files"].get(m)
                st = s.get("status", {}).get(m, "nicht ausgewertet" if f else "fehlt")
                cells.append((Path(f).name + " · " if f else "") + st)
            checks = series.checks(self.ser, s)
            cells.append("; ".join(checks) or "keine")
            for j, text in enumerate(cells):
                item = W.QTableWidgetItem(text)
                if 1 <= j <= 3:
                    st = s.get("status", {}).get(series.METHODS[j - 1], "")
                    item.setForeground(QtGui.QColor(colors.get(st, "#b03a2e" if st.startswith(("Fehler", "Datei"))
                                                               else "#4a4a4a")))
                    item.setToolTip(s["files"].get(series.METHODS[j - 1]) or "keine Datei")
                if j == 4 and checks:
                    item.setToolTip("\n".join(checks))
                self.table.setItem(i, j, item)
        if self.ser["samples"]:
            self.table.selectRow(min(max(row, 0), len(self.ser["samples"]) - 1))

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
        nmr, ir = self.window.views[0], self.window.views[1]
        chrom = self.window.views[4]
        self.ser["template"] = {"nmr": {"total_h": nmr.total_h.value()},
                                "ir": {"prom": ir.prom.value(), "baseline": ir.base.isChecked(), "atr": ir.atr.isChecked()},
                                "chrom": {"t_from": chrom.t_from.value(), "t_to": chrom.t_to.value(),
                                          "min_pct": chrom.min_pct.value(), "snr": chrom.snr.value()}}
        self.output.setPlainText("Vorlage aus den Reitern übernommen. Vor dem Auswerten mit „Vorschau“ an einer "
                                 "Probe prüfen. Geänderte Parameter werten die betroffenen Methoden neu aus.")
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
        for key in ("status", "results", "stamp"):
            s.get(key, {}).pop(method, None)
        self.refresh()

    def open_sample(self):
        """Probe zum Nachbearbeiten in die Reiter laden; die Reihe bleibt unverändert."""
        from .chrom.view import ChromView
        from .ir.view import IrView
        from .nmr.view import NmrView

        s = self.current()
        if s:
            for m, cls in (("nmr", NmrView), ("ir", IrView), ("chrom", ChromView)):  # CSV ist mehrdeutig
                if s["files"].get(m) and Path(s["files"][m]).exists():
                    self.window._show(cls).open_path(Path(s["files"][m]))

    def preview(self):
        s = self.current()
        if not s:
            return
        results, status = series.evaluate(s, self.ser["template"])
        lines = [f"Vorschau für {s['name']} mit der aktuellen Vorlage (nicht gespeichert):"]
        for m in series.METHODS:
            lines.append(f"\n{series.LABELS[m]}: {status[m]}")
            r = results.get(m)
            if m == "nmr" and r:
                lines.append(r["line"])
            elif m == "ir" and r:
                lines.append("Gruppen: " + (", ".join(f"{g} ({p:.2f})" for g, p in r["groups"]) or "keine"))
            elif m == "chrom" and r:
                lines.append(", ".join(f"{rt:.2f} min {pct:.1f} %" for rt, pct in r["peaks"]))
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
            self.output.setPlainText("Keine einbezogenen Proben.")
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

    def save_reports(self, folder: str | None = None):
        if folder is None:
            base = W.QFileDialog.getExistingDirectory(self, "Ordner für die Berichte (ein neuer Unterordner)")
            if not base:
                return
            folder = str(Path(base) / "Messreihe-Berichte")
        try:
            out = series.write_reports(self.ser, Path(folder))
        except OSError as exc:  # z. B. Ordner existiert schon
            W.QMessageBox.warning(self, "Berichte", f"Nicht gespeichert: {exc}")
            return
        self.output.setPlainText(f"{len(out)} Dateien in {folder}: Probenberichte, vergleich.csv, messdateien.csv.")
