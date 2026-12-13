"""Verfeinerungsläufe vergleichen, ohne die geöffnete Struktur zu ersetzen."""
import csv
import html
from pathlib import Path

from PySide6 import QtCore, QtWidgets

from .. import ui
from ..nmr.view import _fill, _table
from . import compare, core


def _label():
    label = QtWidgets.QLabel()
    label.setTextFormat(QtCore.Qt.TextFormat.PlainText)
    label.setWordWrap(True)
    return label


class CompareView(QtWidgets.QWidget):
    def __init__(self, owner):
        super().__init__()
        self.owner = owner
        self.reference = _label()
        self.status = _label()
        self.runs = QtWidgets.QComboBox()
        self.runs.setSizeAdjustPolicy(QtWidgets.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.runs.currentIndexChanged.connect(self.refresh)
        self.add = ui.button("Läufe hinzufügen …", self.choose, primary=True)
        self.remove = ui.button("Entfernen", lambda: self.runs.removeItem(self.runs.currentIndex()))
        self.export = ui.button("CSV speichern …", self.save)
        self.metrics = _table(compare.METRIC_HEADERS)
        self.atoms = _table(compare.ATOM_HEADERS)
        self.summary = _label()
        layout = QtWidgets.QVBoxLayout(self)
        layout.addWidget(self.reference)
        controls = QtWidgets.QHBoxLayout()
        controls.addWidget(self.add)
        controls.addWidget(QtWidgets.QLabel("B"))
        controls.addWidget(self.runs, 1)
        controls.addWidget(self.remove)
        controls.addWidget(self.export)
        layout.addLayout(controls)
        layout.addWidget(self.status)
        split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        split.addWidget(self.metrics)
        split.addWidget(ui.column(self.summary, self.atoms))
        split.setSizes([320, 200])
        layout.addWidget(split, 1)
        self.reset()

    def reset(self):
        self.runs.clear()
        source = self.owner.path
        self.reference.setText(f"A · {source}" if source else "Zuerst eine Referenzstruktur öffnen.")
        self.add.setEnabled(bool(source))
        self.refresh()

    def choose(self):
        files, _ = QtWidgets.QFileDialog.getOpenFileNames(self, "Verfeinerungen auswählen",
            str(self.owner.path.parent), "Kristallstrukturen (*.cif *.res *.ins)")
        if files:
            self.include(files)

    def include(self, files):
        last = -1
        with QtCore.QSignalBlocker(self.runs):
            for name in files:
                path = Path(name)
                if path == self.owner.path or path.suffix.lower() not in (".cif", ".res", ".ins"):
                    continue
                last = self.runs.findData(str(path))
                if last < 0:
                    last = self.runs.count()
                    self.runs.addItem(str(path), str(path))
            if last >= 0:
                self.runs.setCurrentIndex(last)
        self.refresh()

    def refresh(self):
        name = self.runs.currentData()
        self.result = None
        self.remove.setEnabled(bool(name))
        self.export.setEnabled(False)
        self.summary.clear()
        _fill(self.metrics, [])
        _fill(self.atoms, [])
        if not name:
            self.status.setText("Weitere CIF-, RES- oder INS-Dateien als Lauf B hinzufügen.")
            return
        try:
            candidate = core.read(Path(name))
            self.result = compare.compare((self.owner.d, self.owner.lps), candidate)
        except (ValueError, RuntimeError, OSError, IndexError, OverflowError) as exc:
            self.status.setText(f"Lauf B konnte nicht verglichen werden. {exc}")
            return
        notes = " ".join(self.result.notes)
        self.status.setText((f"Prüfen · {notes} " if notes else "") +
                            "Differenz B − A. Gleichen Reflexsatz und Ursprung prüfen. — bedeutet fehlend.")
        _fill(self.metrics, self.result.metrics)
        _fill(self.atoms, self.result.atoms)
        self.summary.setText(f"{len(self.result.atoms)} geänderte oder mehrdeutige Atomnamen · "
                             "Zuordnung nach Namen, einschließlich Nebenlagen")
        self.export.setEnabled(True)

    def state(self):
        return {"paths": [self.runs.itemData(i) for i in range(self.runs.count())],
                "selected": self.runs.currentIndex()}

    def restore(self, state):
        if not isinstance(state, dict) or not isinstance(state.get("paths"), list):
            return
        self.include([p for p in state["paths"] if isinstance(p, str)])
        index = state.get("selected")
        if type(index) is int and 0 <= index < self.runs.count():
            self.runs.setCurrentIndex(index)

    def report(self):
        if not self.result:
            return ""
        paths = (self.owner.path, Path(self.runs.currentData()))
        title = " · ".join(html.escape(f"{letter} · {p.parent.name}/{p.name}") for letter, p in zip("AB", paths))
        body = (f"<h3>Verfeinerungsvergleich</h3><p>{title}</p><p>{html.escape(self.status.text())}</p>"
                + ui.html_table(self.metrics) + f"<p>{html.escape(self.summary.text())}</p>")
        if self.result.atoms:
            body += ui.html_table(self.atoms, 50)
            if len(self.result.atoms) > 50:
                body += "<p>Erste 50 Einträge. Vollständige Liste im CSV-Export.</p>"
        return body

    def write_csv(self, path):
        with path.open("w", encoding="utf-8-sig", newline="") as stream:
            writer = csv.writer(stream, delimiter=";")
            writer.writerow(["A", str(self.owner.path)])
            writer.writerow(["B", self.runs.currentData()])
            writer.writerow([self.status.text()])
            writer.writerow(compare.METRIC_HEADERS)
            writer.writerows(self.result.metrics)
            writer.writerow([])
            writer.writerow(compare.ATOM_HEADERS)
            for label, *values in self.result.atoms:
                if label.lstrip().startswith(("=", "+", "-", "@")):
                    label = "'" + label
                writer.writerow([label, *values])

    def save(self):
        name, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Vergleich speichern",
            str(self.owner.path.with_suffix("")) + "-vergleich.csv", "CSV (*.csv)")
        if name:
            try:
                self.write_csv(Path(name))
            except OSError as exc:
                QtWidgets.QMessageBox.warning(self, "CSV-Export", str(exc))
