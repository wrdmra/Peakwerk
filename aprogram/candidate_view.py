"""Gemeinsamer Strukturvergleich für die aktuell ausgewählte Probe."""
from dataclasses import replace
import sqlite3

from PySide6 import QtCore, QtWidgets as W

from . import candidates, substances
from .ir import library as ir_library
from .nmr import core, library as nmr_library


def spectra(nmr):
    _, sets = nmr._sample_sets()
    one, contacts, notes = {}, [], []
    for ds in sets:
        s = ds.spec
        if not hasattr(ds, "mults"):
            if (s.nuc2 == "1H" and ((s.kind == "COSY" and s.nuc1 == "1H") or
                                    (s.kind in ("HMBC", "HSQC") and s.nuc1 == "13C")) and ds.peaks):
                contacts.extend((s.kind, p.f2, p.f1) for p in ds.peaks)
                notes.append(f"{s.kind}  {s.path} ({len(ds.peaks)} Kreuzpeaks)")
            continue
        if s.derived or s.pulprog.lower().startswith(("dept", "jmod", "apt")):
            continue
        if s.nucleus in ("1H", "13C"):
            one.setdefault(s.nucleus, []).append(ds)
    data = candidates.Measurements(contacts=contacts)
    for nucleus, options in one.items():
        ds = next((d for d in options if d is nmr.ds), None)
        if ds is None and len(options) > 1:
            notes.append(f"{nucleus} ausgelassen – mehrere Spektren. Gewünschtes Spektrum im NMR-Reiter auswählen.")
            continue
        ds = ds or options[0]
        data.spectra[nucleus] = ds.spec
        if nucleus == "1H":
            data.h = ds.mults or core.auto_analyse(ds.spec)
            if not ds.h_user:
                data.h = [replace(m, nh=None) for m in data.h]
                notes.append("¹H ohne absolute Kalibrierung – bei passender Signalzahl helfen relative Integrale.")
            count = len(data.h)
        else:
            data.c = [p.ppm for p in core.drop_solvent(ds.spec, ds.peaks or core.pick_peaks(ds.spec))]
            count = len(data.c)
        notes.append(f"{nucleus}  {ds.spec.path} ({count} Signale)")
    return data, notes


class CandidateDialog(W.QDialog):
    def __init__(self, window):
        super().__init__(window, windowTitle="Strukturaufklärung · Kandidatenvergleich")
        self.resize(990, 740)
        self.window = window
        self.nmr, self.ir, self.ms = window.views[:3]
        self.results = []
        layout = W.QVBoxLayout(self)
        sample = self.nmr._sample_sets()[0] or "keine Auswahl"
        own_ir, own_ms = window.belongs(self.ir), window.belongs(self.ms)  # Referenz/unklar nie bewerten
        note = lambda view, own: "" if own else f"  ({window.role(view)}, nicht verwendet)"  # noqa: E731
        self.use_ir = W.QCheckBox(f"IR  {self.ir.path.name if self.ir.path else 'keine Messung'}" + note(self.ir, own_ir))
        self.use_ir.setEnabled(bool(self.ir.res) and own_ir)
        self.use_ir.setChecked(bool(self.ir.res) and own_ir)
        self.use_ms = W.QCheckBox(f"MS  {self.ms.formula.text()}  {self.ms.adduct.currentText()}  {self.ms.found.text()}"
                                  + note(self.ms, own_ms))
        self.use_ms.setEnabled(own_ms)
        self.use_ms.setChecked(own_ms and bool(self.ms.formula.text().strip() or self.ms.found.text().strip()))
        bar = W.QHBoxLayout()
        own_nmr = bool(self.nmr.sets) and window.belongs(self.nmr)
        self.use_nmr = W.QCheckBox(f"NMR  {sample}" + note(self.nmr, window.belongs(self.nmr)), checked=own_nmr)
        self.use_nmr.setEnabled(own_nmr)
        bar.addWidget(self.use_nmr)
        bar.addWidget(self.use_ir)
        bar.addWidget(self.use_ms)
        layout.addLayout(bar)
        layout.addWidget(W.QLabel("Nur Messungen derselben Probe kombinieren. Eigene Kandidaten je Zeile als SMILES, optional mit Namen."))
        self.editor = W.QPlainTextEdit(placeholderText="CCO Ethanol\nCOC Dimethylether")
        self.editor.setMaximumHeight(90)
        self.editor.setPlainText(window.candidate_text)
        layout.addWidget(self.editor)
        actions = W.QHBoxLayout()
        self.examples = W.QCheckBox(f"Startauswahl ({len(candidates.EXAMPLES)})", checked=True)
        self.library = W.QCheckBox("Eigene Bibliotheken", checked=True)
        self.generate = W.QCheckBox("Isomere bis C6", checked=True)
        self.generate.setToolTip("Aus Summenformel oder m/z. Offenkettige gesättigte Alkohole, Ether, Aldehyde, Ketone, Säuren und Ester.")
        actions.addWidget(self.examples)
        actions.addWidget(self.library)
        actions.addWidget(self.generate)
        actions.addStretch()
        run = W.QPushButton("Strukturen vergleichen")
        run.clicked.connect(self.evaluate)
        actions.addWidget(run)
        layout.addLayout(actions)
        self.summary = W.QLabel(wordWrap=True, textFormat=QtCore.Qt.TextFormat.PlainText)
        layout.addWidget(self.summary)
        self.table = W.QTableWidget(0, 8)
        self.table.setHorizontalHeaderLabels(["Kandidat", "Formel", "¹H", "¹³C", "2D", "IR", "HRMS", "Abweichung"])
        self.table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(W.QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(W.QAbstractItemView.SelectionMode.SingleSelection)
        self.table.horizontalHeader().setSectionResizeMode(W.QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(0, W.QHeaderView.ResizeMode.Stretch)
        self.table.currentCellChanged.connect(self.show_row)
        layout.addWidget(self.table, 3)
        self.details = W.QPlainTextEdit(readOnly=True)
        layout.addWidget(self.details, 2)
        footer = W.QDialogButtonBox(W.QDialogButtonBox.StandardButton.Close)
        footer.button(W.QDialogButtonBox.StandardButton.Close).setText("Schließen")
        footer.rejected.connect(self.reject)
        self.visual = footer.addButton("Molekül und Signale …", W.QDialogButtonBox.ButtonRole.ActionRole)
        self.visual.clicked.connect(self.open_assignment)
        self.table.cellDoubleClicked.connect(self.open_assignment)
        self.copy = footer.addButton("Vergleich kopieren", W.QDialogButtonBox.ButtonRole.ActionRole)
        self.copy.clicked.connect(self.copy_report)
        layout.addWidget(footer)
        self.editor.textChanged.connect(self.clear)
        for option in (self.examples, self.library, self.generate, self.use_nmr, self.use_ir, self.use_ms):
            option.toggled.connect(self.clear)
        self.clear()
        self.evaluate()

    def clear(self):
        self.window.candidate_text = self.editor.toPlainText()
        self.results = []
        self.table.setRowCount(0)
        self.copy.setEnabled(False)
        self.visual.setEnabled(False)
        self.summary.setText("Eingaben geändert. Bitte erneut vergleichen.")
        self.details.clear()

    def entries(self, notes):
        entries = {}
        for line in self.editor.toPlainText().splitlines():
            if line.strip():
                smi, *name = line.split(maxsplit=1)
                entries[smi] = name[0] if name else smi
        for view, lib, label in ((self.nmr, nmr_library, "NMR"), (self.ir, ir_library, "IR")):
            active = self.use_ir if view is self.ir else self.use_nmr
            if active.isChecked() and view.smiles.text().strip():
                entries.setdefault(view.smiles.text().strip(), label + "-Eingabe")
            if self.library.isChecked():
                try:
                    for row in lib.load_library(view.lib_path):
                        smi = row.get("smiles", "").strip()
                        if smi:
                            entries.setdefault(smi, str(row.get("name") or smi))
                except (OSError, ValueError, TypeError, AttributeError) as exc:
                    notes.append(f"{label}-Bibliothek nicht vollständig lesbar ({exc})")
        if self.library.isChecked():
            try:
                for entry in substances.load(self.window.substance_path):
                    if entry.smiles:
                        entries.setdefault(entry.smiles, entry.name)
            except (OSError, sqlite3.Error, TypeError, ValueError) as exc:
                notes.append(f"Substanzdatenbank nicht lesbar ({exc})")
        if self.examples.isChecked():
            for smi, name in candidates.EXAMPLES.items():
                entries.setdefault(smi, name)
        return entries

    def evaluate(self):
        self.clear()
        try:
            data, notes = spectra(self.nmr) if self.use_nmr.isChecked() else (candidates.Measurements(), [])
            if self.use_ir.isChecked():
                data.groups = [g for g in self.ir.res["groups"] if g["p"] >= 0.5]
                notes.append(f"IR  {self.ir.path} ({len(data.groups)} Gruppen ab p = 0,5)")
                if self.ir.formula.text().strip():
                    notes.append(f"IR wurde mit Formelvorgabe {self.ir.formula.text()} ausgewertet.")
                for g in data.groups:
                    bands = ", ".join(str(e["cm-1"]) for e in g.get("evidence", []))
                    notes.append(f"{g['group']} (p = {g['p']:.2f})" + (f"  {bands} cm⁻¹" if bands else ""))
            if self.use_ms.isChecked():
                data.formula = self.ms.formula.text().strip()
                data.found = self.ms._found()
                if self.ms.found.text().strip() and data.found is None:
                    raise ValueError("Ungültiges m/z im MS-Reiter.")
                data.adduct, data.tolerance = self.ms.adduct.currentText(), self.ms.tol.value()
            entries = self.entries(notes)
            self.results, errors = candidates.rank(entries, data, generate_isomers=self.generate.isChecked())
            self.data = data
        except (ValueError, OSError, KeyError) as exc:
            self.summary.setText(str(exc))
            return
        if not data.h or not data.c:
            notes.append("Für eine bessere Unterscheidung fehlende ¹H- oder ¹³C-Spektren ergänzen.")
        if data.found is None:
            notes.append("Für den Massenabgleich gemessenes m/z und Ion im MS-Reiter angeben.")
        if not data.groups:
            notes.append("Für den Gruppenabgleich IR-Spektrum analysieren und aktivieren.")
        if data.formula:
            notes.append(f"Formelvorgabe  {data.formula}")
        if data.found is not None:
            notes.append(f"HRMS  {data.adduct}  {data.found:.6f} m/z  ±{data.tolerance:g} ppm")
        self.notes = "\n".join(notes + errors)
        self.table.setRowCount(len(self.results))
        for i, r in enumerate(self.results):
            values = [r.name, r.formula, *(r.cells.get(k, "–") for k in ("1H", "13C", "2D", "IR", "HRMS")),
                      ", ".join(r.conflicts) or "–"]
            for j, text in enumerate(values):
                item = W.QTableWidgetItem(text)
                item.setToolTip(r.smiles)
                self.table.setItem(i, j, item)
        if not self.results:
            self.summary.setText("Keine auswertbaren Kandidaten. SMILES eingeben oder eine andere Quelle aktivieren.")
            self.details.setPlainText(self.notes)
            return
        best = self.results[0]
        ties = sum(r.rank == best.rank for r in self.results)
        verdict = ("Alle Kandidaten weichen von Formel oder Masse ab." if best.conflicts else
                   f"{ties} gleichauf – weitere Daten nötig." if ties > 1 else "Keine eindeutige Identifikation.")
        self.summary.setText(f"{len(self.results)} verglichen, {len(errors)} übersprungen. {verdict} "
                             "Treffer / geprüft. Zuerst weniger Formel- und Massenabweichungen, dann höherer "
                             "mittlerer Trefferanteil aus ¹H, ¹³C und IR. – bedeutet nicht bewertet.")
        self.table.selectRow(0)
        self.show_row(0)
        self.copy.setEnabled(True)
        self.visual.setEnabled(True)

    def open_assignment(self):
        from .assignment_view import AssignmentDialog

        row = self.table.currentRow()
        if 0 <= row < len(self.results):
            dialog = AssignmentDialog(self, self.results[row].smiles, self.data, self.notes)
            dialog.exec()
            dialog.deleteLater()

    def show_row(self, row):
        if 0 <= row < len(self.results):
            self.details.setPlainText(self.results[row].report() + "\n\n" + self.notes)

    def copy_report(self):
        W.QApplication.clipboard().setText("\n\n".join([self.summary.text(), self.notes,
                                                     *(r.report() for r in self.results)]))
