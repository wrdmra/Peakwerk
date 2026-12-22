"""Oberfläche des DC-Laufmittelrechners."""
from __future__ import annotations

from ..i18n import tr, KeyComboBox

import csv
from dataclasses import asdict
from pathlib import Path

from PySide6 import QtGui, QtWidgets

from .. import ui
from ..nmr.view import _fill, _table
from ..marks import marked
from . import core


HEADERS = ["Rang", "Laufmittel A", "Laufmittel B", "A:B", "Score", "Δ Stärke", "Δ Selektivität",
           "Δ H-Brücken", "Δ Proticität", "Bewertung", "Begründung", "V(A) / mL", "V(B) / mL", "CHEM21"]


def _fmt(value, digits=3):
    return "–" if value is None else f"{value:.{digits}f}"


class DcView(QtWidgets.QWidget):
    title = "DC-Laufmittel"

    def __init__(self):
        super().__init__()
        self.path = None
        self._updating = False
        self._recipes = []
        self.phase = KeyComboBox()
        self.phase.addItems(core.PHASES)
        self.a = KeyComboBox()
        self.b = KeyComboBox()
        self.part_a = QtWidgets.QDoubleSpinBox(minimum=0, maximum=1e6, decimals=2, value=70)
        self.part_b = QtWidgets.QDoubleSpinBox(minimum=0, maximum=1e6, decimals=2, value=30)
        self.volume = QtWidgets.QDoubleSpinBox(minimum=0, maximum=1e6, decimals=2, value=10,
                                               specialValueText="–", suffix=" mL")
        self.no_chlorinated = QtWidgets.QCheckBox("Chlorierte Lösungsmittel ausschließen")
        self.exclude = []
        form = QtWidgets.QFormLayout()
        for label, widget in (("Stationäre Phase", self.phase), ("Laufmittel A", self.a),
                              ("Laufmittel B", self.b), ("Anteil A", self.part_a), ("Anteil B", self.part_b),
                              ("Gesamtvolumen", self.volume)):
            form.addRow(label, widget)
        exclusions = QtWidgets.QGridLayout()
        for i in range(8):
            combo = KeyComboBox()
            combo.addItem("")
            combo.addItems(core._database()[0].keys())
            self.exclude.append(combo)
            exclusions.addWidget(combo, i // 2, i % 2)
            combo.currentTextChanged.connect(self.analyse)
        self.exclude[0].setCurrentText("Benzol")
        self.exclude[1].setCurrentText("Tetrachlormethan")
        self.recipe = KeyComboBox()
        self.recipe.hide()
        self.recipe.currentIndexChanged.connect(self._select_recipe)
        self.status = QtWidgets.QLabel()
        self.status.setWordWrap(True)
        self.metrics = QtWidgets.QLabel()
        self.metrics.setWordWrap(True)
        self.table = _table(HEADERS)
        self.table.cellDoubleClicked.connect(self._take_alternative)
        self.table.setWordWrap(False)
        self.table.setHorizontalScrollMode(QtWidgets.QAbstractItemView.ScrollMode.ScrollPerPixel)
        self.alternatives = []
        self.hint = ui.Hint()
        self.hint.setText(tr("Rf-Werte lassen sich nicht vorhersagen. Alle Vorschläge sind experimentell zu prüfen."))
        side = ui.inspector(
            ui.column(ui.button("Rezepte öffnen …", self.open_dialog), self.recipe),
            ui.Section("Ausgangsgemisch", form), ui.Section("Ausschlussliste (bis 8)", exclusions),
            ui.column(self.no_chlorinated))
        body = ui.column(self.status, self.metrics, self.hint, self.table,
                         ui.button("Tabelle als CSV speichern …", self.save_dialog))
        split = QtWidgets.QSplitter()
        split.addWidget(body)
        split.addWidget(side)
        split.setStretchFactor(0, 1)
        layout = QtWidgets.QHBoxLayout(self)
        layout.addWidget(split)
        self.phase.currentTextChanged.connect(self._phase_changed)
        for combo in (self.a, self.b):
            combo.currentTextChanged.connect(self.analyse)
        for spin in (self.part_a, self.part_b, self.volume):
            spin.valueChanged.connect(self.analyse)
        self.no_chlorinated.toggled.connect(self.analyse)
        self.restore({"a": "n-Hexan", "b": "Ethylacetat"})

    def _phase_changed(self, *_):
        was_updating = self._updating
        self._updating = True
        names = core.solvents(self.phase.currentText())
        old = self.a.currentText(), self.b.currentText()
        for combo, name, fallback in zip((self.a, self.b), old, names[:2]):
            combo.clear()
            combo.addItems(names)
            combo.setCurrentText(name if name in names else fallback)
        self._updating = was_updating
        self.analyse()

    def query(self):
        return core.Query(self.a.currentText(), self.b.currentText(), self.part_a.value(), self.part_b.value(),
                          self.phase.currentText(), self.volume.value() or None,
                          [c.currentText() for c in self.exclude if c.currentText()], self.no_chlorinated.isChecked())

    def analyse(self, *_):
        if self._updating or not hasattr(self, "table"):
            return
        q = self.query()
        m = core.analyse(q)
        self.status.setText(tr(m.status))
        self.metrics.setText(
            tr(f"Verhältnis {m.ratio_text}  |  Elutionsstärke {_fmt(m.strength)}  |  P′ {_fmt(m.polarity_index, 2)}  |  "
            f"E_Tⁿ {_fmt(m.etn)}  |  Protisch {_fmt(None if m.protic_fraction is None else m.protic_fraction*100, 1)} %\n"
            f"α / β {_fmt(m.alpha, 2)} / {_fmt(m.beta, 2)}  |  Gruppe {m.group}  |  {m.miscibility}  |  "
            f"V(A) / V(B) {_fmt(m.volume_a, 2)} / {_fmt(m.volume_b, 2)} mL"))
        self.alternatives = core.alternatives(q)
        rows = [self._row(a) for a in self.alternatives]
        for row in rows:
            row[10] = "; ".join(tr(t) for t in row[10].split("; "))
            row[13] = " / ".join(tr(t) for t in row[13].split(" / "))
        _fill(self.table, rows)
        self.table.setColumnWidth(10, 340)
        for i, a in enumerate(self.alternatives):
            color = {"gut": "#d9ead3", "eingeschränkt": "#fff2cc", "unsicher": "#fce5cd"}[a.rating]
            item = self.table.item(i, 9)
            item.setText(marked(item.text(), {"gut": "ok", "eingeschränkt": "warn", "unsicher": "bad"}[a.rating]))
            item.setBackground(QtGui.QColor(color))
            item.setForeground(QtGui.QColor("#252525"))
            self.table.item(i, 10).setToolTip(rows[i][10])

    @staticmethod
    def _row(a):
        return [str(a.rank), a.a, a.b, a.ratio, f"{a.score:.0f}", _fmt(a.d_strength), _fmt(a.d_selectivity),
                _fmt(a.d_hbond), _fmt(a.d_protic), a.rating, a.reason, _fmt(a.volume_a, 1),
                _fmt(a.volume_b, 1), a.chem21]

    def _take_alternative(self, row, _column):
        a = self.alternatives[row]
        parts = [float(p) for p in a.ratio.split(":")]
        self.restore({**self.state(), "a": a.a, "b": a.b, "part_a": parts[0], "part_b": parts[1]})

    def state(self):
        return {**asdict(self.query()), "recipes": self._recipes}

    def restore(self, s, path=None):
        self._updating = True
        self.phase.setCurrentText(s.get("phase", "Kieselgel"))
        self._phase_changed()
        self._updating = True
        self.a.setCurrentText(s.get("a", "n-Hexan"))
        self.b.setCurrentText(s.get("b", "Ethylacetat"))
        self.part_a.setValue(s.get("part_a", 70))
        self.part_b.setValue(s.get("part_b", 30))
        self.volume.setValue(s.get("volume_ml", 10) or 0)
        self.no_chlorinated.setChecked(s.get("no_chlorinated", False))
        exclusions = s.get("exclude", ["Benzol", "Tetrachlormethan"])
        for i, combo in enumerate(self.exclude):
            combo.setCurrentText(exclusions[i] if i < len(exclusions) else "")
        self._recipes = s.get("recipes", [])
        self.recipe.blockSignals(True)
        self.recipe.clear()
        for i, r in enumerate(self._recipes, 1):
            self.recipe.addItem(f"{i}. {r['a']} / {r['b']} ({r['phase']})")
        self.recipe.setCurrentIndex(-1)
        self.recipe.setVisible(bool(self._recipes))
        self.recipe.blockSignals(False)
        self._updating = False
        self.analyse()

    def open_dialog(self):
        name, _ = QtWidgets.QFileDialog.getOpenFileName(self, "DC-Rezepte öffnen", "", "Rezepte (*.csv *.txt)")
        if name:
            self.open_path(Path(name))

    def open_path(self, path):
        try:
            with Path(path).open(encoding="utf-8-sig", newline="") as file:
                reader = csv.DictReader(file)
                if reader.fieldnames != ["A", "B", "Anteil A", "Anteil B", "Phase"]:
                    raise ValueError("Erwarteter CSV-Kopf: A,B,Anteil A,Anteil B,Phase")
                recipes = []
                for row in reader:
                    q = core.Query(row["A"], row["B"], float(row["Anteil A"]), float(row["Anteil B"]), row["Phase"])
                    if core.analyse(q).strength is None:
                        raise ValueError(core.analyse(q).status)
                    recipes.append({k: getattr(q, k) for k in ("a", "b", "part_a", "part_b", "phase")})
                if not recipes:
                    raise ValueError("Keine Rezepte gefunden.")
        except (OSError, UnicodeError, ValueError, TypeError, csv.Error) as error:
            self.status.setText(tr(f"Rezepte konnten nicht geöffnet werden: {error}"))
            return
        self.restore({**self.state(), **recipes[0], "recipes": recipes})
        self.path = Path(path)
        self.recipe.setCurrentIndex(0)

    def _select_recipe(self, index):
        if index < 0:
            return
        self.restore({**self.state(), **self._recipes[index]})
        self.recipe.blockSignals(True)
        self.recipe.setCurrentIndex(index)
        self.recipe.blockSignals(False)

    def save_dialog(self):
        name, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "DC-Alternativen speichern", str(Path.home() / "DC-Alternativen.csv"), "CSV (*.csv)")
        if not name:
            return
        path = Path(name)
        if any(part.casefold() == "messdaten" for part in path.resolve().parts) or (
                self.path and path.resolve().parent == self.path.resolve().parent):
            QtWidgets.QMessageBox.warning(self, tr("CSV speichern"), tr("Bitte einen Ordner außerhalb der Messdaten wählen."))
            return
        try:
            with path.open("w", newline="", encoding="utf-8-sig") as file:
                writer = csv.writer(file)
                writer.writerow(HEADERS)
                writer.writerows(self._row(a) for a in self.alternatives)
        except OSError as error:
            QtWidgets.QMessageBox.warning(self, tr("CSV speichern"), tr(str(error)))
