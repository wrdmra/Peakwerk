"""Fenster „Bekannte Proben“ des IR-Reiters."""

from __future__ import annotations

from pathlib import Path

from PySide6 import QtCore, QtWidgets

from ..i18n import tr as translate
from ..nmr.view import _fill, _table
from .. import ui
from . import proben


def _percent(v: float | None) -> str:
    return "–" if v is None else f"{100 * v:.0f} %"


class ProbenDialog(QtWidgets.QDialog):
    def __init__(self, view, store: Path) -> None:
        super().__init__(view)
        self.view, self.store = view, Path(store)
        self.setWindowTitle(translate("Bekannte Proben"))
        self.resize(820, 560)
        self.smiles = QtWidgets.QLineEdit(view.smiles.text(), placeholderText="SMILES der bekannten Struktur")
        self.info = ui.muted("")
        self.stats = _table(["Gruppe", "vorhanden (n)", "richtig", "falsch gemeldet", "übersehen",
                             "nicht entscheidbar", "Präzision", "Trefferquote"])
        self.list = _table(["Probe", "SMILES"])
        lay = QtWidgets.QVBoxLayout(self)
        top = ui.row(QtWidgets.QLabel("Struktur"), ui.button("Aus Molekül-Reiter", self.from_molecule))
        top.insertWidget(1, self.smiles, 1)
        lay.addLayout(top)
        lay.addLayout(ui.row(ui.button("Geladenes Spektrum hinzufügen", self.add_current, primary=True),
                             ui.button("Ordner importieren …", self.import_folder,
                                       "Je JCAMP-Datei ein Molfile gleichen Namens, auch in Unterordnern"),
                             ui.button("Eintrag entfernen", self.remove)))
        lay.addWidget(self.info)
        lay.addWidget(self.stats, 3)
        lay.addWidget(self.list, 2)
        lay.addWidget(ui.muted("Nur diese Proben, Grundeinstellungen ohne Summenformel. Wenige Proben ergeben unsichere "
                               "Quoten. Das Modell wird dadurch nicht verändert."))
        self.entries, self.missing = proben.load(self.store), 0
        if any(e["stand"] != proben.STAND for e in self.entries):
            self.entries, self.missing = proben.refresh(self.entries)
            proben.save(self.store, self.entries)
        self._show_entries()

    def _show_entries(self) -> None:
        rows = proben.stats(self.entries)
        _fill(self.stats, [[translate(c["group"]), str(c["n"]), str(c["tp"]), str(c["fp"]), str(c["fn"]), str(c["open"]),
                            _percent(c["precision"]), _percent(c["recall"])] for c in rows])
        _fill(self.list, [[e["name"], e["smiles"]] for e in self.entries], editable={0, 1})  # Namen nicht übersetzen
        for r in range(self.list.rowCount()):
            for c in range(2):
                item = self.list.item(r, c)
                item.setFlags(item.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
        tp, fp, n, offen = (sum(c[k] for c in rows) for k in ("tp", "fp", "n", "open"))
        text = translate("Proben: {n} · Gruppen richtig {tp} von {all} · falsch gemeldet {fp} · nicht entscheidbar {o}").format(
            n=len(self.entries) - self.missing, tp=tp, all=n, fp=fp, o=offen)
        if self.missing:
            text += " · " + translate("{n} ohne Datei, nicht mitgezählt").format(n=self.missing)
        self.info.setText(text)

    def from_molecule(self) -> None:
        from ..mol.view import MolView

        mol = next((v.molecule for v in getattr(self.view.window(), "views", []) if isinstance(v, MolView)), None)
        if mol is None:
            QtWidgets.QMessageBox.information(self, self.windowTitle(), translate("Im Molekül-Reiter ist nichts geladen."))
            return
        self.smiles.setText(mol.smiles)

    def add_current(self) -> None:
        if not self.view.path:
            QtWidgets.QMessageBox.information(self, self.windowTitle(), translate("Zuerst ein IR-Spektrum öffnen."))
            return
        try:
            new = proben.entry(self.view.path, self.smiles.text())
        except (OSError, ValueError, SystemExit) as e:
            QtWidgets.QMessageBox.warning(self, self.windowTitle(), translate(str(e)))
            return
        self._store(proben.add(self.entries, new))

    def import_folder(self, folder: str | None = None) -> None:
        folder = folder or QtWidgets.QFileDialog.getExistingDirectory(self, translate("Ordner mit JCAMP- und Molfiles"))
        if not folder:
            return
        pairs = proben.folder_pairs(Path(folder))
        progress = QtWidgets.QProgressDialog(translate("Spektren auswerten …"), translate("Abbrechen"), 0, len(pairs), self)
        progress.setWindowModality(QtCore.Qt.WindowModality.WindowModal)
        entries, bad = self.entries, []
        for i, (spectrum, molfile) in enumerate(pairs):
            progress.setValue(i)
            if progress.wasCanceled():
                break
            try:
                entries = proben.add(entries, proben.entry(spectrum, proben.smiles_of_molfile(molfile)))
            except (OSError, ValueError, SystemExit) as e:
                bad.append(f"{spectrum.name}: {translate(str(e))}")
        progress.setValue(len(pairs))
        self._store(entries)
        if not pairs:
            QtWidgets.QMessageBox.information(self, self.windowTitle(),
                                              translate("Keine JCAMP-Datei mit Molfile gleichen Namens gefunden."))
        elif bad:
            QtWidgets.QMessageBox.warning(self, self.windowTitle(),
                                          translate("Nicht übernommen:") + "\n" + "\n".join(bad[:20]))

    def remove(self) -> None:
        gone = {i.row() for i in self.list.selectedIndexes()}
        if gone:
            self._store([e for i, e in enumerate(self.entries) if i not in gone])

    def _store(self, entries: list[dict]) -> None:
        self.entries = entries
        proben.save(self.store, entries)
        self.missing = sum(e["stand"] != proben.STAND for e in entries)
        self._show_entries()
