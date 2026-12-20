"""Gemeinsame Ansicht für Chargen, vorhandene Bibliotheken und Fremdsignale."""

from .i18n import tr, translated_items
from dataclasses import replace
import sqlite3

from PySide6 import QtCore as C, QtWidgets as W

from . import candidates, chem, probe, substances as db
from .candidate_view import spectra
from .ir import irlib, library as ir_library
from .nmr import library as nmr_library


class SubstanceDialog(W.QDialog):
    def __init__(self, window):
        super().__init__(window, windowTitle="Substanzdatenbank und Fremdsignale")
        self.resize(1040, 740)
        self.window = window
        self.nmr, self.ir = window.views[:2]
        self.data, self.notes = spectra(self.nmr)
        self.current = db.Record(window.sample_name(), h=[m.center for m in self.data.h], c=self.data.c)
        for key, spec in self.data.spectra.items():
            setattr(self.current, "solvent_h" if key == "1H" else "solvent_c", spec.solvent or "")
        self.peak_notes = db.solvent_peaks(self.data.spectra["1H"]) if "1H" in self.data.spectra else []
        if self.ir.path:
            xs, ys = self.ir.curve.getOriginalDataset()
            if xs is not None and len(xs) >= 2:
                self.current.grid = irlib.to_grid(xs.tolist(), (1-ys/100 if self.ir.trans.isChecked() else ys).tolist())
        layout = W.QVBoxLayout(self)
        sources = W.QHBoxLayout()
        self.use_nmr = W.QCheckBox(f"NMR  {self.current.name}  ·  {len(self.current.h)} × ¹H, {len(self.current.c)} × ¹³C")
        self.use_nmr.setEnabled(bool(self.data.spectra))
        self.use_nmr.setChecked(self.use_nmr.isEnabled())
        self.use_ir = W.QCheckBox(f"IR  {self.ir.path.name if self.ir.path else 'keine Messung'}")
        self.use_ir.setEnabled(bool(self.current.grid))
        self.use_ir.setChecked(self.use_ir.isEnabled())
        sources.addWidget(self.use_nmr)
        sources.addWidget(self.use_ir)
        sources.addStretch()
        add = W.QPushButton("Aktuelle Probe speichern …")
        add.clicked.connect(self.add_current)
        sources.addWidget(add)
        layout.addLayout(sources)
        layout.addWidget(W.QLabel("Nur Daten derselben Probe gemeinsam speichern. Für den Chargenvergleich unten die Probe wählen."))
        bar = W.QHBoxLayout()
        self.sample = W.QComboBox(accessibleName="Vergleichsprobe")
        self.sample.setMaximumWidth(320)
        self.search = W.QLineEdit(placeholderText="Name, Charge, Formel oder Notiz")
        self.fragment = W.QLineEdit(placeholderText="Teilstruktur als SMILES")
        self.exact = W.QCheckBox("Ganze Struktur")
        bar.addWidget(W.QLabel("Probe"))
        bar.addWidget(self.sample)
        bar.addWidget(self.search, 1)
        bar.addWidget(self.fragment, 1)
        bar.addWidget(self.exact)
        layout.addLayout(bar)
        self.status = W.QLabel(wordWrap=True, textFormat=C.Qt.TextFormat.PlainText)
        layout.addWidget(self.status)
        self.table = W.QTableWidget(0, 7)
        self.table.setHorizontalHeaderLabels(translated_items(["Referenz", "Charge", "Formel", "¹H", "¹³C", "IR · r", "Quelle"]))
        self.table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionMode(W.QAbstractItemView.SelectionMode.SingleSelection)
        self.table.setSelectionBehavior(W.QAbstractItemView.SelectionBehavior.SelectRows)
        header = self.table.horizontalHeader()
        header.setSectionResizeMode(W.QHeaderView.ResizeMode.ResizeToContents)
        header.setSectionResizeMode(0, W.QHeaderView.ResizeMode.Stretch)
        self.table.currentCellChanged.connect(self.show_record)
        layout.addWidget(self.table, 3)
        self.tabs = W.QTabWidget()
        self.details, self.foreign, self.sources = [W.QPlainTextEdit(readOnly=True) for _ in range(3)]
        self.tabs.addTab(self.details, "Vergleich")
        self.tabs.addTab(self.foreign, "Mögliche Fremdsignale")
        self.tabs.addTab(self.sources, "Datenquellen")
        layout.addWidget(self.tabs, 2)
        footer = W.QDialogButtonBox(W.QDialogButtonBox.StandardButton.Close)
        footer.button(W.QDialogButtonBox.StandardButton.Close).setText(tr("Schließen"))
        footer.rejected.connect(self.reject)
        copy = footer.addButton("Text kopieren", W.QDialogButtonBox.ButtonRole.ActionRole)
        copy.clicked.connect(lambda: W.QApplication.clipboard().setText(self.tabs.currentWidget().toPlainText()))
        layout.addWidget(footer)
        self.sample.currentIndexChanged.connect(self.refresh)
        for box in (self.exact, self.use_nmr, self.use_ir):
            box.toggled.connect(self.refresh)
        for field in (self.search, self.fragment):
            field.textChanged.connect(self.refresh)
        self.reload()

    def reload(self):
        warnings = []
        self.records = []
        try:
            self.records = db.load(self.window.substance_path)
        except (sqlite3.Error, ValueError, TypeError, OSError) as exc:
            warnings.append(f"Datenbank nicht lesbar ({exc})")
        for lib, view, label in ((nmr_library, self.nmr, "NMR"), (ir_library, self.ir, "IR")):
            try:
                for row in lib.load_library(view.lib_path):
                    try:
                        self.records.append(db.from_library(row, label))
                    except (KeyError, ValueError, TypeError, AttributeError) as exc:
                        warnings.append(f"{label}-Eintrag übersprungen ({exc})")
            except (OSError, ValueError, TypeError) as exc:
                warnings.append(f"{label}-Bibliothek nicht lesbar ({exc})")
        self.structures = []
        for record in self.records:
            try:
                mol = record.molecule()
            except ValueError:
                mol = None
                warnings.append(f"{record.title} – Struktur nicht lesbar")
            self.structures.append((mol, chem.formula(mol) if mol else ""))
        self.warning = f" · {len(warnings)} Hinweise unter Datenquellen" if warnings else ""
        self.sources.setPlainText("\n".join([*self.notes, f"IR  {self.ir.path or '–'}",
                                            str(self.window.substance_path), str(self.nmr.lib_path),
                                            str(self.ir.lib_path), *warnings]))
        with C.QSignalBlocker(self.sample):
            self.sample.clear()
            self.sample.addItem("Aktuelle Probe")
            self.sample.addItems([r.title for r in self.records])
        self.refresh()

    @staticmethod
    def _same_molecule(smiles, molecule) -> bool:
        """SMILES aus dem Eingabefeld ist dasselbe Molekül wie das Probenmolekül (gleicher InChIKey)."""
        from .mol import core as mol_core

        try:
            return bool(smiles) and mol_core.parse_local(smiles, "smiles").inchikey == molecule.inchikey
        except (ValueError, ImportError):
            return False

    def active(self):
        r = replace(self.current)
        if not self.use_ir.isChecked():
            r.grid = []
        if not self.use_nmr.isChecked():
            r.h, r.c = [], []
            r.solvent_h = r.solvent_c = ""
        return r

    def refresh(self):
        current = self.sample.currentIndex() == 0
        self.probe = self.active() if current else self.records[self.sample.currentIndex()-1]
        self.rows = []
        self.table.setRowCount(0)
        self.details.clear()
        self.foreign.clear()
        query = self.search.text().strip().casefold()
        smi = self.fragment.text().strip()
        try:
            fragment = candidates.parse_candidate(smi) if smi else None
        except ValueError as exc:
            self.status.setText(str(exc))
            return
        for record, (mol, formula) in zip(self.records, self.structures):
            if record is self.probe or query not in (record.title + " " + formula + " " + record.note).casefold():
                continue
            if fragment and not db.contains(mol, fragment, self.exact.isChecked()):
                continue
            scores, lines = db.compare(self.probe, record)
            rank = sum(scores.values()) / len(scores) if scores else -2
            self.rows.append((rank, record, formula, scores, lines))
        self.rows.sort(key=lambda x: (-x[0], -len(x[3]), x[1].name.casefold()))
        same = sum(scores.get("¹H") == scores.get("¹³C") == 1 for _, _, _, scores, _ in self.rows)
        hit = f" · {same} mit vollständig passenden ¹H- und ¹³C-Positionen" if same else ""
        self.status.setText(f"{len(self.rows)} Referenzen{hit} · Sortiert nach dem Mittel der vergleichbaren Methoden. "
                            "NMR zeigt die Signalübereinstimmung, IR die Korrelation. Kein Identitätsbeweis." + self.warning)
        self.table.setRowCount(len(self.rows))
        for i, (_, r, formula, scores, _) in enumerate(self.rows):
            cells = [r.name, r.batch, formula, *(f"{scores[k]:.0%}" if k in scores else "–" for k in ("¹H", "¹³C")),
                     f"{scores['IR']:.3f}" if "IR" in scores else "–", r.source]
            for j, value in enumerate(cells):
                self.table.setItem(i, j, W.QTableWidgetItem(value))
        if self.rows:
            self.table.selectRow(0)
        self.show_record(0 if self.rows else -1)

    def show_record(self, index):
        ref = None
        if 0 <= index < len(self.rows):
            _, ref, formula, scores, details = self.rows[index]
            lines = [f"Probe    {self.probe.title if self.sample.currentIndex() else self.probe.name}",
                     f"Referenz    {ref.title}    {formula}    {ref.smiles}", ref.note,
                     *details, f"IR-Korrelation    {scores['IR']:.3f}" if "IR" in scores else ""]
            if not scores:
                lines.append("Keine vergleichbaren Messdaten.")
            if ref.h:
                lines.append(f"Referenz ¹H  {ref.solvent_h}    {db._ppm(ref.h)}")
            if ref.c:
                lines.append(f"Referenz ¹³C  {ref.solvent_c}    {db._ppm(ref.c)}")
            self.details.setPlainText("\n".join(filter(None, lines)))
        else:
            self.details.setPlainText(tr("Keine passende Referenz. Filter prüfen oder eine Probe speichern."))
        if self.sample.currentIndex() or not self.use_nmr.isChecked():
            self.foreign.setPlainText(tr("Für die Fremdsignalprüfung die aktuelle Probe mit ¹H-NMR auswählen."))
            return
        notes = db.impurities(self.data, ref, self.records)
        notes.extend(self.peak_notes)
        if ref:
            notes.insert(0, f"Vergleich mit {ref.title} · Nur eine passende Produktreferenz verwenden.")
        ds = self.nmr.ds
        if ds and ds.spec is self.data.spectra.get("1H") and ds.calibrated and ds.mults:
            notes.extend(["", "Schätzung aus kalibrierten Integralen · Überlagerungen prüfen", self.nmr.residuals_text()])
        else:
            notes.append("Für eine Restlösungsmittelschätzung ¹H auswählen und die Integrale in der NMR-Ansicht kalibrieren.")
        self.foreign.setPlainText("\n".join(notes))

    def add_current(self):
        entry = self.active()
        dialog = W.QDialog(self, windowTitle="Neue Charge speichern")
        form = W.QFormLayout(dialog)
        name = W.QLineEdit(self.current.name)
        batch = W.QLineEdit()
        smi = W.QLineEdit()
        structures = {view.smiles.text().strip() for view, active in ((self.nmr, self.use_nmr), (self.ir, self.use_ir))
                      if active.isChecked() and view.smiles.text().strip()}
        molecule, props = self.window.probe_molecule()
        if len(structures) == 1:
            smi.setText(structures.pop())
        elif not structures and molecule:
            smi.setText(molecule.smiles)  # Probenmolekül aus dem Molekül-Reiter
        elif structures:
            form.addRow(W.QLabel("NMR und IR enthalten verschiedene Strukturen. Bitte Zuordnung prüfen."))
        note = W.QPlainTextEdit()
        form.addRow("Name", name)
        form.addRow("Charge", batch)
        form.addRow("SMILES", smi)
        form.addRow("Notiz", note)
        form.addRow(W.QLabel(f"{len(entry.h)} ¹H-Signale · {len(entry.c)} ¹³C-Signale · IR " + ("ja" if entry.grid else "nein")))
        buttons = W.QDialogButtonBox(W.QDialogButtonBox.StandardButton.Save | W.QDialogButtonBox.StandardButton.Cancel)
        buttons.button(W.QDialogButtonBox.StandardButton.Save).setText(tr("Speichern"))
        buttons.button(W.QDialogButtonBox.StandardButton.Cancel).setText(tr("Abbrechen"))
        buttons.accepted.connect(dialog.accept)
        buttons.rejected.connect(dialog.reject)
        form.addRow(buttons)
        while dialog.exec():
            entry.name, entry.batch = name.text(), batch.text()
            entry.smiles, entry.note = smi.text().strip(), note.toPlainText().strip()
            if molecule and self._same_molecule(entry.smiles, molecule):
                probe.fill_record(entry, molecule, props)
            try:
                db.save(self.window.substance_path, entry)
            except (ValueError, sqlite3.Error, OSError) as exc:
                W.QMessageBox.warning(self, tr("Charge nicht gespeichert"), tr(str(exc)))
                continue
            self.search.clear()
            self.fragment.clear()
            self.reload()
            for i, (_, r, *_) in enumerate(self.rows):
                if r == entry:
                    self.table.selectRow(i)
                    break
            break
        dialog.deleteLater()
