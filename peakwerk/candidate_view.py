"""Gemeinsamer Strukturvergleich für die aktuell ausgewählte Probe."""

from . import i18n
from .i18n import tr, translated_items
from dataclasses import replace
import math
import sqlite3

from PySide6 import QtCore, QtGui, QtWidgets as W

from . import candidates, substances
from .ir import library as ir_library
from .ir.status import NO, YES, state
from .marks import marked
from .ms import core as mscore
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
                notes.append(tr("{k}  {p} ({n} Kreuzpeaks)").format(k=s.kind, p=s.path, n=len(ds.peaks)))
            continue
        if s.derived or s.pulprog.lower().startswith(("dept", "jmod", "apt")):
            continue
        if s.nucleus in ("1H", "13C"):
            one.setdefault(s.nucleus, []).append(ds)
    data = candidates.Measurements(contacts=contacts)
    for nucleus, options in one.items():
        ds = next((d for d in options if d is nmr.ds), None)
        if ds is None and len(options) > 1:
            notes.append(tr("{n} ausgelassen – mehrere Spektren. Gewünschtes Spektrum im NMR-Reiter auswählen.").format(n=nucleus))
            continue
        ds = ds or options[0]
        data.spectra[nucleus] = ds.spec
        if nucleus == "1H":
            data.h = ds.mults or core.auto_analyse(ds.spec)
            if not ds.h_user:
                data.h = [replace(m, nh=None) for m in data.h]
                notes.append(tr("¹H ohne absolute Kalibrierung – bei passender Signalzahl helfen relative Integrale."))
            count = len(data.h)
        else:
            data.c = [p.ppm for p in core.drop_solvent(ds.spec, ds.peaks or core.pick_peaks(ds.spec))]
            count = len(data.c)
        notes.append(tr("{n}  {p} ({c} Signale)").format(n=nucleus, p=ds.spec.path, c=count))
    return data, notes


def measurements(nmr=None, ir=None, ms=None, cif=None):
    """(Messwerte, Hinweise) aus den übergebenen Reitern; ``None``: nicht verwenden."""
    data, notes = spectra(nmr) if nmr is not None else (candidates.Measurements(), [])
    if ir is not None:
        data.groups = [g for g in ir.res["groups"] if state(g) != NO]
        found = [g for g in data.groups if state(g) == YES]
        notes.append(tr("IR  {p} ({n} Gruppen vorhanden)").format(p=ir.path, n=len(found)))
        if ir.formula.text().strip():
            notes.append(tr("IR wurde mit Formelvorgabe {f} ausgewertet.").format(f=ir.formula.text()))
        for g in found:
            bands = ", ".join(str(e["cm-1"]) for e in g.get("evidence", []))
            notes.append(f"{tr(g['group'])} (p = {g['p']:.2f})" + (f"  {bands} cm⁻¹" if bands else ""))
    if ms is not None:
        data.formula = ms.formula.text().strip()
        data.found = ms._found()
        if ms.found.text().strip() and data.found is None:
            raise ValueError("Ungültiges m/z im MS-Reiter.")
        data.adduct, data.tolerance = ms.adduct.currentText(), ms.tol.value()
    if cif is not None:
        from .cif import core as cif_core, molecules

        struct = cif_core.structure(cif.d, cif.lps)
        data.crystal = molecules.components(struct) if struct else []
        notes.append(tr("Kristall  {p} ({n} verschiedene Moleküle). Die Spezies im Kristall muss nicht die in Lösung sein.").format(
            p=cif.path, n=len(data.crystal)))
    return data, notes


class CheckDialog(W.QDialog):
    """Ergebnisblatt „Struktur prüfen“: alle Messungen der Probe gegen das Molekül."""

    COLORS = {"passt": "#1e7b34", "widerspricht": "#b03a2e", "offen": "#7a7a7a"}
    KINDS = {"passt": "ok", "widerspricht": "bad", "offen": "open"}

    def __init__(self, window, molecule):
        super().__init__(window, windowTitle=tr("Struktur prüfen"))
        self.resize(940, 620)
        self.window, self.molecule = window, molecule
        layout = W.QVBoxLayout(self)
        self.summary = W.QLabel(wordWrap=True, textFormat=QtCore.Qt.TextFormat.PlainText)
        layout.addWidget(self.summary)
        self.table = W.QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels(translated_items(["Befund", "Methode", "Begründung"]))
        self.table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(W.QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.verticalHeader().hide()
        self.table.setWordWrap(True)
        header = self.table.horizontalHeader()
        header.setSectionResizeMode(0, W.QHeaderView.ResizeMode.ResizeToContents)
        header.setSectionResizeMode(1, W.QHeaderView.ResizeMode.ResizeToContents)
        header.setSectionResizeMode(2, W.QHeaderView.ResizeMode.Stretch)
        header.sectionResized.connect(lambda *_: self.table.resizeRowsToContents())
        self.table.cellDoubleClicked.connect(self.goto)
        layout.addWidget(self.table)
        footer = W.QDialogButtonBox()
        footer.addButton(tr("Neu prüfen"), W.QDialogButtonBox.ButtonRole.ActionRole).clicked.connect(self.run)
        footer.addButton(tr("Als Text kopieren"), W.QDialogButtonBox.ButtonRole.ActionRole).clicked.connect(self.copy_report)
        footer.addButton(tr("Schließen"), W.QDialogButtonBox.ButtonRole.RejectRole).clicked.connect(self.reject)
        layout.addWidget(footer)
        self.run()

    def run(self):
        from .mol import check

        window = self.window
        nmr, ir, ms = window.views[:3]
        from .cif.view import CifView
        cif = next((v for v in window.views if isinstance(v, CifView)), None)
        self.nmr, self.findings, notes = nmr, [], []
        self.data = candidates.Measurements()
        try:
            use_ms = window.belongs(ms) and bool(ms.found.text().strip() or ms.formula.text().strip())
            self.data, notes = measurements(
                nmr if nmr.sets and window.belongs(nmr) else None,
                ir if ir.res and window.belongs(ir) else None,
                ms if use_ms else None,
                cif if cif is not None and cif.d and window.belongs(cif) else None)
            # aus dem Molekül vorbelegte Formel ist keine Messung und würde sich selbst bestätigen
            if self.data.formula == window._probe_auto.get(id(ms.formula)):
                self.data.formula = ""
            if self.data.formula:
                self.data.formula = mscore.hill(mscore.parse_formula(self.data.formula))
            if self.data.found is not None and not (math.isfinite(self.data.found) and self.data.found > 0):
                raise ValueError("Positives, endliches m/z im MS-Reiter eintragen.")
            self.findings = check.check(self.molecule, self.data)
        except (ValueError, OSError, KeyError) as exc:
            self.summary.setText(str(exc))
            self.table.setRowCount(0)
            return
        counts = {s: sum(f["status"] == s for f in self.findings) for s in check.ORDER}
        unpicked = [d.spec.kind for d in (nmr._sample_sets()[1] if window.belongs(nmr) else [])
                    if hasattr(d.spec, "kind") and d.spec.kind in ("COSY", "HSQC", "HMBC") and not d.peaks]
        if unpicked:
            notes = notes + [tr("{x}: noch keine Kreuzpeaks gepickt, daher nicht bewertet.").format(x=", ".join(unpicked))]
        excluded = window.excluded()
        self.notes = notes + ([tr("Nicht verwendet: {x}").format(x=", ".join(excluded))] if excluded else [])
        self.head = tr("{name}: {w} widerspricht · {o} offen · {p} passt").format(
            name=" · ".join(x for x in (self.molecule.name, self.molecule.formula) if x),
            w=counts["widerspricht"], o=counts["offen"], p=counts["passt"])
        self.summary.setText("\n".join([self.head, tr("Hinweise, kein Strukturbeweis. Doppelklick springt zum NMR-Signal."),
                                        *self.notes]))
        self.table.setRowCount(len(self.findings))
        for i, f in enumerate(self.findings):
            for j, text in enumerate((tr(f["status"]), f["method"], f["text"])):
                item = W.QTableWidgetItem(text)
                if j == 0:
                    item.setText(marked(item.text(), self.KINDS[f["status"]]))
                    item.setForeground(QtGui.QColor(self.COLORS[f["status"]]))
                if f["target"]:
                    item.setToolTip(tr("Doppelklick: im NMR-Reiter anzeigen"))
                self.table.setItem(i, j, item)
        self.table.resizeRowsToContents()

    def goto(self, row, _col=0):
        target = self.findings[row]["target"] if 0 <= row < len(self.findings) else None
        if target and self.nmr.goto(target, self.data.spectra.get(target[0])):
            self.window.tabs.setCurrentWidget(self.nmr)

    def report_text(self):
        lines = [self.head, *self.notes]
        for status in ("widerspricht", "offen", "passt"):
            rows = [f for f in self.findings if f["status"] == status]
            if rows:
                lines += ["", tr(status).upper(), *(f"{f['method']}\t{f['text']}" for f in rows)]
        return "\n".join(lines)

    def copy_report(self):
        if self.findings:
            W.QApplication.clipboard().setText(self.report_text())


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
        self.use_ir = W.QCheckBox(f"IR  {self.ir.path.name if self.ir.path else tr('keine Messung')}" + note(self.ir, own_ir))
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
        from .cif.view import CifView
        self.cif = next((v for v in window.views if isinstance(v, CifView)), None)
        own_cif = bool(self.cif and self.cif.d) and window.belongs(self.cif)
        self.use_cif = W.QCheckBox(f"{tr('Kristall')}  {self.cif.path.name if self.cif and self.cif.path else tr('keine Struktur')}"
                                   + (note(self.cif, own_cif) if self.cif and self.cif.d else ""), checked=own_cif)
        self.use_cif.setEnabled(own_cif)
        self.use_cif.setToolTip(tr("Schweratomformel, Konnektivität und H-Zahl des Moleküls im Kristall; Salz oder Solvat "
                                "werden genannt. Zählt nicht für die Reihenfolge."))
        bar.addWidget(self.use_cif)
        layout.addLayout(bar)
        layout.addWidget(W.QLabel("Nur Messungen derselben Probe kombinieren. Eigene Kandidaten je Zeile als SMILES, optional mit Namen."))
        self.editor = W.QPlainTextEdit(placeholderText="CCO Ethanol\nCOC Dimethylether")
        self.editor.setMaximumHeight(90)
        self.editor.setPlainText(window.candidate_text or window.probe_candidate())
        layout.addWidget(self.editor)
        actions = W.QHBoxLayout()
        self.examples = W.QCheckBox(tr("Startauswahl ({n})").format(n=len(candidates.EXAMPLES)), checked=True)
        self.library = W.QCheckBox("Eigene Bibliotheken", checked=True)
        self.generate = W.QCheckBox("Isomere bis C6", checked=True)
        self.generate.setToolTip(tr("Aus Summenformel oder m/z. Offenkettige gesättigte Alkohole, Ether, Aldehyde, Ketone, Säuren und Ester."))
        self.use_2d = W.QCheckBox("2D bewerten", checked=bool(window.candidate_choice.get("use_2d")))
        self.use_2d.setToolTip(tr("Markierte COSY-, HSQC- und HMBC-Kreuzpeaks als weiteres Kriterium. Die Spalte "
                               "„ohne 2D“ zeigt den Platz in der bisherigen Reihenfolge."))
        actions.addWidget(self.examples)
        actions.addWidget(self.library)
        actions.addWidget(self.generate)
        actions.addWidget(self.use_2d)
        actions.addStretch()
        run = W.QPushButton("Strukturen vergleichen")
        run.clicked.connect(self.evaluate)
        actions.addWidget(run)
        layout.addLayout(actions)
        self.summary = W.QLabel(wordWrap=True, textFormat=QtCore.Qt.TextFormat.PlainText)
        layout.addWidget(self.summary)
        self.table = W.QTableWidget(0, 10)
        self.table.setHorizontalHeaderLabels(translated_items(["Kandidat", "Formel", "¹H", "¹³C", "2D", "IR", "HRMS", "Kristall",
                                              "Abweichung", "ohne 2D"]))
        self.table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(W.QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(W.QAbstractItemView.SelectionMode.SingleSelection)
        self.table.horizontalHeader().setSectionResizeMode(W.QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(0, W.QHeaderView.ResizeMode.Stretch)
        self.table.currentCellChanged.connect(self.show_row)
        layout.addWidget(self.table, 3)
        self.details = W.QPlainTextEdit(readOnly=True)
        self.findings = W.QTableWidget(0, 3)
        self.findings.setHorizontalHeaderLabels(translated_items(["Befund", "Methode", "Beschreibung"]))
        self.findings.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.findings.setSelectionBehavior(W.QAbstractItemView.SelectionBehavior.SelectRows)
        self.findings.horizontalHeader().setSectionResizeMode(W.QHeaderView.ResizeMode.ResizeToContents)
        self.findings.horizontalHeader().setStretchLastSection(True)
        self.findings.cellDoubleClicked.connect(self.goto)
        self.decision = W.QLineEdit(placeholderText="Eigene Entscheidung oder Begründung zu diesem Kandidaten (im Bericht)")
        self.decision.editingFinished.connect(self.save_decision)
        tabs = W.QTabWidget()
        tabs.addTab(self.findings, "Übersicht (Doppelklick springt zum Signal)")
        tabs.addTab(self.details, "Einzelheiten")
        self.cross_label = W.QLabel(textFormat=QtCore.Qt.TextFormat.PlainText)
        self.cross_table = W.QTableWidget(0, 5)
        self.cross_table.setHorizontalHeaderLabels(translated_items(["Status", "Typ", "δ2 (ppm)", "δ1 (ppm)", "Beschreibung"]))
        self.cross_table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.cross_table.horizontalHeader().setSectionResizeMode(W.QHeaderView.ResizeMode.ResizeToContents)
        self.cross_table.horizontalHeader().setStretchLastSection(True)
        cross_tab = W.QWidget()
        cross_box = W.QVBoxLayout(cross_tab)
        cross_box.setContentsMargins(0, 0, 0, 0)
        cross_box.addWidget(self.cross_label)
        cross_box.addWidget(self.cross_table)
        tabs.addTab(cross_tab, "2D-Kreuzpeaks")
        layout.addWidget(tabs, 2)
        layout.addWidget(self.decision)
        footer = W.QDialogButtonBox(W.QDialogButtonBox.StandardButton.Close)
        footer.button(W.QDialogButtonBox.StandardButton.Close).setText(tr("Schließen"))
        footer.rejected.connect(self.reject)
        self.visual = footer.addButton("Molekül und Signale …", W.QDialogButtonBox.ButtonRole.ActionRole)
        self.visual.clicked.connect(self.open_assignment)
        self.table.cellDoubleClicked.connect(self.open_assignment)
        self.copy = footer.addButton("Vergleich kopieren", W.QDialogButtonBox.ButtonRole.ActionRole)
        self.copy.clicked.connect(self.copy_report)
        layout.addWidget(footer)
        i18n.translate_tree(self)
        self.editor.textChanged.connect(self.clear)
        for option in (self.examples, self.library, self.generate, self.use_nmr, self.use_ir, self.use_ms, self.use_2d,
                       self.use_cif):
            option.toggled.connect(self.clear)
        self.clear()
        self.evaluate()

    def clear(self):
        self.window.candidate_text = self.editor.toPlainText()
        self.window.candidate_choice["use_2d"] = self.use_2d.isChecked()
        self.results = []
        self.table.setRowCount(0)
        self.findings.setRowCount(0)
        self.decision.clear()
        self.decision.setEnabled(False)
        self.copy.setEnabled(False)
        self.visual.setEnabled(False)
        self.summary.setText(tr("Eingaben geändert. Bitte erneut vergleichen."))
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
            data, notes = measurements(self.nmr if self.use_nmr.isChecked() else None,
                                       self.ir if self.use_ir.isChecked() else None,
                                       self.ms if self.use_ms.isChecked() else None,
                                       self.cif if self.use_cif.isChecked() else None)
            entries = self.entries(notes)
            self.results, errors = candidates.rank(entries, data, generate_isomers=self.generate.isChecked(),
                                                   use_2d=self.use_2d.isChecked())
            self.data = data
        except (ValueError, OSError, KeyError) as exc:
            self.summary.setText(str(exc))
            return
        if not data.h or not data.c:
            notes.append(tr("Für eine bessere Unterscheidung fehlende ¹H- oder ¹³C-Spektren ergänzen."))
        if data.found is None:
            notes.append(tr("Für den Massenabgleich gemessenes m/z und Ion im MS-Reiter angeben."))
        if not data.groups:
            notes.append(tr("Für den Gruppenabgleich IR-Spektrum analysieren und aktivieren."))
        if data.formula:
            notes.append(tr("Formelvorgabe  {f}").format(f=data.formula))
        if data.found is not None:
            notes.append(f"HRMS  {data.adduct}  {data.found:.6f} m/z  ±{data.tolerance:g} ppm")
        self.notes = "\n".join(notes + errors)
        self.table.setRowCount(len(self.results))
        for i, r in enumerate(self.results):
            values = [tr(r.name), r.formula, *(tr(r.cells.get(k, "–")) for k in ("1H", "13C", "2D", "IR", "HRMS", "Kristall")),
                      ", ".join(map(tr, r.conflicts)) or "–", str(r.position)]
            for j, text in enumerate(values):
                item = W.QTableWidgetItem(text)
                item.setToolTip(tr(r.smiles))
                self.table.setItem(i, j, item)
        if not self.results:
            self.summary.setText(tr("Keine auswertbaren Kandidaten. SMILES eingeben oder eine andere Quelle aktivieren."))
            self.details.setPlainText(self.notes)
            return
        best = self.results[0]
        key = (lambda r: r.rank_2d) if self.use_2d.isChecked() else (lambda r: r.rank)  # noqa: E731
        ties = sum(key(r) == key(best) for r in self.results)
        verdict = (tr("Alle Kandidaten weichen von Formel oder Masse ab.") if best.conflicts else
                   tr("{n} gleichauf – weitere Daten nötig.").format(n=ties) if ties > 1 else tr("Keine eindeutige Identifikation."))
        self.summary.setText(tr("{n} verglichen, {s} übersprungen. {v} Treffer / geprüft. Zuerst weniger Formel- und "
                                "Massenabweichungen, dann höherer mittlerer Trefferanteil aus {m}. – bedeutet nicht bewertet.").format(
            n=len(self.results), s=len(errors), v=verdict,
            m=tr("¹H, ¹³C, IR und 2D" if self.use_2d.isChecked() else "¹H, ¹³C und IR")))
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
        if not 0 <= row < len(self.results):
            return
        r = self.results[row]
        self.details.setPlainText(r.report() + "\n\n" + self.notes)
        order = {"widerspricht": 0, "offen": 1, "passt": 2}
        self.shown = sorted(r.findings, key=lambda f: order[f["status"]])
        self.findings.setRowCount(len(self.shown))
        colors = {"passt": "#1e7b34", "widerspricht": "#b03a2e", "offen": "#7a7a7a"}
        for i, f in enumerate(self.shown):
            for j, text in enumerate((f["status"], f["method"], f["text"])):
                item = W.QTableWidgetItem(text)
                if j == 0:
                    item.setText(marked(item.text(), CheckDialog.KINDS[f["status"]]))
                    item.setForeground(QtGui.QColor(colors[f["status"]]))
                if f["target"]:
                    item.setToolTip(tr("Doppelklick: im NMR-Reiter anzeigen"))
                self.findings.setItem(i, j, item)
        self.show_cross(r)
        self.decision.setEnabled(True)
        self.decision.setText(self.window.candidate_choice.setdefault("notes", {}).get(r.smiles, ""))

    def show_cross(self, r):
        """2D-Auswertung des Kandidaten; Felder fehlen bei älterem candidates.py (dann leer)."""
        cross = getattr(r, "cross", None) or {}
        score = getattr(r, "cross_score", None)
        self.cross_label.setText("Keine 2D-Daten." if score is None else f"2D-Punktzahl: {score:.2f}")
        labels = (("matched", marked("Treffer", "ok"), "#1e7b34"),
                  ("unexplained", marked("Nicht erklärt", "warn"), "#c07a00"),
                  ("missing", marked("Fehlt", "bad"), "#b03a2e"))
        rows = [(label, color, p) for key, label, color in labels for p in cross.get(key) or []]
        self.cross_table.setRowCount(len(rows))
        for i, (label, color, p) in enumerate(rows):
            texts = (label, p.get("type", ""), f"{p.get('f2', float('nan')):.2f}", f"{p.get('f1', float('nan')):.2f}",
                     p.get("text", ""))
            for j, text in enumerate(texts):
                item = W.QTableWidgetItem(text)
                item.setForeground(QtGui.QColor(color))
                self.cross_table.setItem(i, j, item)

    def goto(self, row, _col=0):
        """Zum Signal oder Kreuzpeak des Befunds im NMR-Reiter springen."""
        target = self.shown[row]["target"] if 0 <= row < len(getattr(self, "shown", [])) else None
        if target and self.nmr.goto(target, self.data.spectra.get(target[0])):
            self.window.tabs.setCurrentWidget(self.nmr)

    def save_decision(self):
        row = self.table.currentRow()
        if 0 <= row < len(self.results):
            notes = self.window.candidate_choice.setdefault("notes", {})
            text = self.decision.text().strip()
            if text:
                notes[self.results[row].smiles] = text
            else:
                notes.pop(self.results[row].smiles, None)

    def report_text(self):
        notes = self.window.candidate_choice.get("notes", {})
        decisions = [f"{r.name} ({r.smiles}): {notes[r.smiles]}" for r in self.results if notes.get(r.smiles)]
        setting = ("2D-Korrelationen bewertet (Spalte „ohne 2D“: bisherige Reihenfolge)." if self.use_2d.isChecked()
                   else "2D-Korrelationen nicht bewertet.")
        return "\n\n".join([self.summary.text(), setting,
                             "Manuelle Entscheidungen:\n" + ("\n".join(decisions) or "keine"), self.notes,
                             *(r.report() for r in self.results)])

    def copy_report(self):
        W.QApplication.clipboard().setText(self.report_text())
