"""Fenster zum Datenpaket (Roadmap Z7): Struktur je Probe, Vorschau aller Dateien mit Abwahl, Schreiben im
Hintergrund mit Abbruch und Ergebnis der Kontrollsuche. Gerechnet wird in ``datenpaket``."""
from __future__ import annotations

import copy
import threading
from pathlib import Path

from PySide6 import QtCore, QtWidgets as W

from . import datenpaket, spalten, substances, ui, uebersicht
from .app_basis import settings
from .i18n import tr, translated_items

USER = QtCore.Qt.ItemDataRole.UserRole
CHECKED, UNCHECKED = QtCore.Qt.CheckState.Checked, QtCore.Qt.CheckState.Unchecked


def known_smiles(window, ser: dict, names: list[str]) -> dict[str, str]:
    """Vorschlag je Probe: eigene Spalte „SMILES“, Substanzdatenbank (gleicher Name), bei einer einzigen Probe das
    Molekül des Molekül-Reiters. Der Nutzer sieht und ändert ihn vor dem Schreiben."""
    try:
        records = {r.name.casefold(): r.smiles for r in substances.load(window.substance_path) if r.smiles}
    except Exception:  # noqa: BLE001 – ohne Datenbank bleibt das Feld leer
        records = {}
    column = next((f["name"] for f in spalten.fields(ser) if f["name"].casefold() == "smiles"), None)
    out = {}
    for name, members in uebersicht.probes(ser):
        if name in names:
            own = next((str(s["extra"][column]) for s in members if column and s.get("extra", {}).get(column)), "")
            out[name] = own or records.get(name.casefold(), "")
    molecule = window.probe_molecule()[0]
    if len(names) == 1 and not out.get(names[0]) and molecule:
        out[names[0]] = molecule.smiles
    return out


def _size(n: int) -> str:
    return f"{n / 1e6:.1f} MB" if n >= 1e6 else f"{n / 1e3:.1f} kB" if n >= 1000 else f"{n} B"


class PackageDialog(W.QDialog):
    def __init__(self, window, names: list[str] | None = None) -> None:
        super().__init__(window)
        self.window_ = window
        self.ser = copy.deepcopy(window.series)  # der Stand beim Öffnen; die Reihe bleibt unberührt
        all_names = [n for n, _ in uebersicht.probes(self.ser)]
        self.names = [n for n in all_names if not names or n in names]
        self.plan: datenpaket.Plan | None = None
        self.stop = threading.Event()
        self.step = (0, 0)
        self.busy = False
        self.written: Path | None = None
        self.setWindowTitle(tr("Datenpaket für ein Archiv"))
        self.resize(980, 660)
        lay = W.QVBoxLayout(self)
        intro = ui.muted(tr("Paket je Probe mit Rohdaten, Kurven, Struktur, Kennwerten und Prüfsummen, zum Hochladen "
                            "bei nmrXiv, Chemotion oder RADAR4Chem. Peakwerk lädt nichts hoch."))
        intro.setWordWrap(True)
        lay.addWidget(intro)

        self.structures = W.QTableWidget(len(self.names), 2)
        self.structures.setHorizontalHeaderLabels(translated_items(["Probe", "Struktur (SMILES, leer = ohne)"]))
        self.structures.horizontalHeader().setStretchLastSection(True)
        self.structures.verticalHeader().hide()
        self.structures.setMaximumHeight(min(34 + 30 * len(self.names), 130))
        smiles = known_smiles(window, self.ser, self.names)
        for row, name in enumerate(self.names):
            item = W.QTableWidgetItem(name)
            item.setFlags(QtCore.Qt.ItemFlag.ItemIsEnabled)
            self.structures.setItem(row, 0, item)
            self.structures.setItem(row, 1, W.QTableWidgetItem(smiles.get(name, "")))
        lay.addWidget(self.structures)

        self.anonymous = W.QCheckBox(tr("Persönliches entfernen (Namen, Pfade, Titel, Probennamen)"), checked=True)
        self.extra = W.QLineEdit(placeholderText=tr("Weitere Begriffe entfernen, mit Komma getrennt "
                                                    "(Namen, Laborjournal-Nummern, Kürzel)"))
        self.preview_button = ui.button("Liste neu erstellen", self.preview)
        row = W.QHBoxLayout()
        row.addWidget(self.anonymous)
        row.addWidget(self.extra, 1)
        row.addWidget(self.preview_button)
        lay.addLayout(row)
        self.anonymous.toggled.connect(lambda _: self.preview())
        self.structures.itemChanged.connect(lambda _: self._outdated())
        self.extra.textEdited.connect(lambda _: self._outdated())

        self.tree = W.QTreeWidget()
        self.tree.setHeaderLabels(translated_items(["Datei", "Größe", "Hinweis"]))
        self.tree.setRootIsDecorated(False)
        self.tree.setUniformRowHeights(True)
        self.tree.header().setSectionResizeMode(0, W.QHeaderView.ResizeMode.Interactive)
        self.tree.setColumnWidth(0, 470)
        self.tree.itemChanged.connect(self._toggled)
        lay.addWidget(self.tree, 1)

        self.info = ui.muted("")
        self.info.setWordWrap(True)
        self.info.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        lay.addWidget(self.info)
        self.progress = W.QProgressBar()
        self.progress.hide()
        lay.addWidget(self.progress)

        bottom = W.QHBoxLayout()
        self.as_zip = W.QCheckBox(tr("als ZIP-Datei"), checked=True)
        bottom.addWidget(self.as_zip)
        bottom.addStretch()
        self.write_button = ui.button("Paket schreiben …", self.save, primary=True)
        self.cancel_button = ui.button("Abbrechen", self.stop.set)
        self.cancel_button.setEnabled(False)
        bottom.addWidget(self.write_button)
        bottom.addWidget(self.cancel_button)
        bottom.addWidget(ui.button("Schließen", self.reject))
        lay.addLayout(bottom)
        self.timer = QtCore.QTimer(self, interval=100, timeout=self._tick)
        self.preview()

    # -------------------------------------------------------------- Vorschau

    def smiles(self) -> dict[str, str]:
        return {n: self.structures.item(i, 1).text() for i, n in enumerate(self.names)}

    def _busy(self, on: bool) -> None:
        self.busy = on
        for w in (self.write_button, self.preview_button, self.anonymous, self.extra, self.structures, self.tree,
                  self.as_zip):
            w.setEnabled(not on)
        self.progress.setVisible(on)

    def _outdated(self) -> None:
        if not self.busy:
            self.plan = None
            self.write_button.setEnabled(False)
            self.info.setText(tr("Angaben geändert: „Liste neu erstellen“ drücken."))

    def preview(self) -> None:
        self._busy(True)
        self.progress.setRange(0, 0)
        self.info.setText(tr("Dateien werden gelesen …"))
        args = (copy.deepcopy(self.ser), list(self.names), self.smiles(), self.anonymous.isChecked(),
                self.extra.text().split(","))
        ui.background(self, lambda: datenpaket.plan(*args), self._planned)

    def _planned(self, result) -> None:
        self._busy(False)
        self.tree.clear()
        if isinstance(result, Exception):
            self.plan = None
            self.write_button.setEnabled(False)
            self.info.setText(tr("Liste nicht erstellt") + f": {result}")
            return
        self.plan = result
        self.tree.blockSignals(True)
        for entry in result.entries:
            notes = [entry.warning] if entry.warning else []
            if entry.changed:
                notes.append(tr("verändert (Persönliches entfernt)"))
            item = W.QTreeWidgetItem([entry.path, _size(entry.size), "; ".join(notes)])
            item.setData(0, USER, entry)
            item.setCheckState(0, CHECKED if entry.selected else UNCHECKED)
            item.setToolTip(0, entry.path)
            item.setToolTip(2, "; ".join(notes))
            self.tree.addTopLevelItem(item)
        self.tree.blockSignals(False)
        self.tree.resizeColumnToContents(1)
        self._summary()

    def _toggled(self, item, column: int) -> None:
        if column == 0:
            item.data(0, USER).selected = item.checkState(0) == CHECKED
            self._summary()

    def _summary(self) -> None:
        plan = self.plan
        chosen = [e for e in plan.entries if e.selected]
        lines = [tr(f"{len(chosen)} von {len(plan.entries)} Dateien, {_size(sum(e.size for e in chosen))}")]
        if warned := sum(1 for e in plan.entries if e.warning):
            lines.append(tr(f"{warned} Dateien mit Warnung sind abgewählt"))
        if plan.anonymous:
            lines.append(tr("Entfernt wird") + ": " + (", ".join(plan.needles) or "–"))
            if plan.too_short:
                lines.append(tr("Zu kurz zum sicheren Ersetzen") + ": " + ", ".join(plan.too_short))
        lines += plan.problems
        self.info.setText(" · ".join(lines))
        self.info.setToolTip("\n".join(lines))
        self.write_button.setEnabled(bool(chosen))

    # -------------------------------------------------------------- Schreiben

    def save(self) -> None:
        as_zip = self.as_zip.isChecked()
        start = settings().value("export_dir", "") or QtCore.QStandardPaths.writableLocation(
            QtCore.QStandardPaths.StandardLocation.DocumentsLocation)
        name = "Datenpaket.zip" if as_zip else "Datenpaket"
        chosen, _ = W.QFileDialog.getSaveFileName(
            self, tr("Datenpaket schreiben") if as_zip else tr("Neuen Ordner für das Datenpaket wählen"),
            str(Path(start) / name), tr("ZIP-Datei (*.zip)") if as_zip else tr("Neuer Ordner (*)"),
            options=W.QFileDialog.Option.DontConfirmOverwrite)
        if not chosen:
            return
        target = Path(chosen)
        if as_zip and target.suffix.lower() != ".zip":
            target = target.with_name(target.name + ".zip")
        if problem := self.check_target(target):
            W.QMessageBox.warning(self, tr("Datenpaket"), problem)
            return
        settings().setValue("export_dir", str(target.parent))
        self.run(target, as_zip)

    def check_target(self, target: Path) -> str:
        if datenpaket.inside_sources(target, self.ser):
            return tr("Nicht in den Messdatenordner schreiben – bitte anderen Ordner wählen.")
        if target.exists():
            return tr("Das Ziel gibt es schon. Vorhandenes wird nicht überschrieben.")
        return ""

    def run(self, target: Path, as_zip: bool) -> None:
        self._busy(True)
        self.cancel_button.setEnabled(True)
        self.stop.clear()
        self.step, self.written = (0, 0), None
        self.timer.start()
        plan, stop = self.plan, self.stop

        def progress(done: int, total: int) -> bool:
            self.step = (done, total)
            return not stop.is_set()

        ui.background(self, lambda: datenpaket.write(plan, target, as_zip, progress),
                      lambda result: self._done(target, result))

    def _tick(self) -> None:
        done, total = self.step
        self.progress.setRange(0, total)
        self.progress.setValue(done)

    def _done(self, target: Path, result) -> None:
        self.timer.stop()
        self.cancel_button.setEnabled(False)
        self._busy(False)
        if isinstance(result, datenpaket.Cancelled):
            self.info.setText(tr("Abgebrochen, angefangene Dateien gelöscht."))
        elif isinstance(result, Exception):
            self.info.setText(tr("Nicht geschrieben") + f": {result}")
        else:
            self.written = target
            text = tr("Geschrieben") + f": {target}. "
            if not self.plan.anonymous:
                text += tr("Persönliches wurde nicht entfernt.")
            elif result:
                text += tr("ACHTUNG, Kontrollsuche fand") + ": " + "; ".join(f"{f}: {h}" for f, h in result[:20])
            else:
                text += tr(f"Kontrollsuche: keine der {len(self.plan.needles)} bekannten Zeichenketten gefunden.")
            self.info.setText(text)
            self.info.setToolTip("\n".join(f"{f}: {h}" for f, h in result))

    def reject(self) -> None:
        self.stop.set()  # ein laufendes Schreiben räumt selbst auf
        super().reject()


def open_dialog(window, names: list[str] | None = None) -> PackageDialog | None:
    if not window.series.get("samples"):
        W.QMessageBox.information(window, tr("Datenpaket"), tr("Zuerst Proben in der Probenübersicht anlegen "
                                                               "(Menü Probe → Probenübersicht → Ordner einlesen)."))
        return None
    dialog = PackageDialog(window, names)
    dialog.setAttribute(QtCore.Qt.WidgetAttribute.WA_DeleteOnClose)
    dialog.show()
    return dialog
