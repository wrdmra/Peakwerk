"""Dialog für automatische und manuelle Atomzuordnung."""
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from PySide6 import QtCore, QtGui, QtWidgets as W
from ..i18n import tr
from ..marks import marked
from . import core, superpose


def asym(data, loops):
    s = core.structure(data, loops, False, False)
    if s is None:
        raise ValueError("Keine Atome gefunden.")
    ids = np.flatnonzero(s.asym)
    return SimpleNamespace(labels=[s.labels[i] for i in ids], elements=[s.elements[i] for i in ids], xyz=s.xyz[ids])


class StructureComparisonDialog(W.QDialog):
    def __init__(self, owner, other: Path, refinement=False):
        super().__init__(owner)
        self.owner = owner
        self.refinement = refinement
        self.a = asym(owner.d, owner.lps)
        d, loops = core.read(other)
        self.b = asym(d, loops)
        self.esd_a, self.esd_b = core.geom_esd(owner.lps), core.geom_esd(loops)
        self.setWindowTitle(tr("Zwei Verfeinerungen vergleichen …") if refinement else tr("RMSD zu anderer Struktur"))
        self.resize(720, 600)
        layout = W.QVBoxLayout(self)
        self.mode = W.QComboBox()
        for text, value in (("Atombezeichnung", "label"), ("Bindungsgerüst", "graph"), ("Elementfolge", "element")):
            self.mode.addItem(tr(text), value)
        layout.addWidget(self.mode)
        self.inversion = W.QCheckBox(tr("Inversion erlauben"))
        self.inversion.setChecked(True)
        layout.addWidget(self.inversion)
        row = W.QHBoxLayout()
        for text, action in (("Neu zuordnen", self.automatic), ("Paar hinzufügen", self.add_pair), ("Paare löschen", self.delete_pairs),
                             ("Paare auswerten", self.manual)):
            button = W.QPushButton(tr(text))
            button.clicked.connect(action)
            row.addWidget(button)
        layout.addLayout(row)
        self.info = W.QLabel()
        self.info.setWordWrap(True)
        layout.addWidget(self.info)
        self.table = W.QTableWidget(0, 4)
        self.table.setHorizontalHeaderLabels([tr(x) for x in ("Atom A", "Atom B", "Element", "Abstand / Å")])
        self.table.setSelectionBehavior(W.QAbstractItemView.SelectionBehavior.SelectRows)
        layout.addWidget(self.table)
        self.overlay = W.QCheckBox(tr("Überlagerung anzeigen"))
        self.overlay.toggled.connect(self.update_overlay)
        layout.addWidget(self.overlay)
        self.geometry = W.QTabWidget()
        self.geometry.hide()
        if refinement:
            layout.addWidget(self.geometry)
            self.geometry.show()
        self.finished.connect(lambda _: owner.plot.set_overlay(None))
        self.automatic()

    def automatic(self):
        try:
            result = superpose.compare(self.a, self.b, by=self.mode.currentData(), allow_inversion=self.inversion.isChecked())
        except ValueError as exc:
            self.info.setText(" · ".join(tr(part) for part in str(exc).split(" · ")))
            self.overlay.setChecked(False)
            self.table.setRowCount(0)
            return
        self.render(result)

    def manual(self):
        try:
            pairs = [(self.a.labels.index(self.table.item(i, 0).text()), self.b.labels.index(self.table.item(i, 1).text()))
                     for i in range(self.table.rowCount())]
            result = superpose.compare(self.a, self.b, pairs=pairs, allow_inversion=self.inversion.isChecked())
        except (ValueError, AttributeError):
            self.info.setText(tr("Ungültige oder unvollständige Atompaare."))
            self.overlay.setChecked(False)
            return
        self.render(result)

    def add_pair(self):
        self.table.setSortingEnabled(False)
        i = self.table.rowCount()
        self.table.insertRow(i)
        for j in (0, 1):
            self.table.setItem(i, j, W.QTableWidgetItem(""))

    def delete_pairs(self):
        for i in sorted({i.row() for i in self.table.selectedIndexes()}, reverse=True):
            self.table.removeRow(i)
        self.manual()

    def render(self, result):
        self.result = self.owner._rmsd_result = result
        self.info.setText(tr("RMSD {0} Å; nicht zugeordnet A: {1}, B: {2}").format(
            f"{result.rmsd:.4f}", result.unmatched_a, result.unmatched_b) +
            (" · " + tr("Zuordnung mehrdeutig") if result.ambiguous else "") +
            (" · " + tr("Inversion") if result.inverted else "") +
            (" · " + " · ".join(tr(part) for part in result.warning.split(" · ")) if result.warning else ""))
        self.table.setSortingEnabled(False)
        self.table.setRowCount(len(result.pairs))
        worst = int(np.argmax(result.deviations))
        for r, ((i, j), dev) in enumerate(zip(result.pairs, result.deviations)):
            for c, value in enumerate((self.a.labels[i], self.b.labels[j], self.a.elements[i], float(dev))):
                item = W.QTableWidgetItem()
                item.setData(QtCore.Qt.ItemDataRole.DisplayRole, value if c < 3 else round(value, 6))
                if c >= 2:
                    item.setFlags(item.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
                if r == worst:
                    item.setBackground(QtGui.QColor("#ffe0b0"))
                    if c == 2:  # größte Abweichung: Zeichen an der (nicht editierbaren) Elementspalte
                        item.setData(QtCore.Qt.ItemDataRole.DisplayRole, marked(value, "warn"))
                self.table.setItem(r, c, item)
        self.table.resizeColumnsToContents()
        self.table.setSortingEnabled(True)
        if self.refinement:
            self.geometry.clear()
            for n, rows in superpose.refinement_differences(self.a, self.b, self.esd_a, self.esd_b, result.pairs).items():
                table = W.QTableWidget(len(rows), 5)
                table.setHorizontalHeaderLabels([tr(x) for x in ("Atome", "A", "B", "Δ", "Δ / σ")])
                for i, row in enumerate(rows):
                    for j, x in enumerate(row):
                        table.setItem(i, j, W.QTableWidgetItem(x if isinstance(x,str) else "–" if x is None else f"{x:.4f}"))
                self.geometry.addTab(table, tr("Bindungslängen" if n == 2 else "Bindungswinkel"))
        self.update_overlay()

    def update_overlay(self, *_):
        if not self.overlay.isChecked() or not hasattr(self, "result"):
            self.owner.plot.set_overlay(None)
            return
        # Kabsch bildet A auf B ab; inverse Transformation bringt B in das Bild von A.
        r = self.result
        xyz = (self.b.xyz - r.translation) @ r.rotation
        bonds = core._bond_list(self.b.elements, self.b.xyz, np.zeros(len(xyz), dtype=int))
        self.owner.tabs.setCurrentWidget(self.owner.plot)
        self.owner.plot.set_overlay(xyz, bonds)
        self.owner.plot.fit()
