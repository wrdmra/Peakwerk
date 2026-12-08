"""Ansatzrechner: Reagenzientabelle (Äquivalente → Einwaage/Volumen), theoretische Ausbeute, Experimentalzeile."""

from __future__ import annotations

from PySide6 import QtCore, QtWidgets

from .. import ui
from ..nmr.view import _fill, _table
from . import core

INPUT = ["Name", "M / Formel / SMILES", "Äq.", "Dichte g/mL", "c mol/L", "Gehalt %", "Einwaage mg"]
OUTPUT = ["M g/mol", "mmol", "abwiegen", "Volumen"]
NUM = {2: "eq", 3: "density", 4: "conc", 5: "purity", 6: "mass_mg"}


def _num(text: str, default: float) -> float:
    try:
        return float(text.replace(",", ".")) if text.strip() else default
    except ValueError:
        return default


class AnsatzView(QtWidgets.QWidget):
    title = "Ansatz"

    def __init__(self) -> None:
        super().__init__()
        self.amounts: list[core.Amount] = []
        self.ref = 0.0
        self.table = _table(INPUT + OUTPUT)
        self.table.setToolTip("Eingaben in den ersten sieben Spalten; die Einwaage-Vorgabe einer Zeile legt die "
                              "Bezugsstoffmenge fest. Dichte → Volumen der Flüssigkeit, c → Volumen der Lösung.")
        self.table.itemChanged.connect(lambda _: self.compute())
        self.ref_mmol = QtWidgets.QDoubleSpinBox(decimals=3, maximum=1e5, value=1.0, suffix=" mmol")
        self.ref_mmol.setToolTip("1 Äq. – gilt, solange keine Zeile eine Einwaage-Vorgabe hat")
        self.ref_mmol.valueChanged.connect(lambda _: self.compute())
        self.product = QtWidgets.QLineEdit(placeholderText="Produkt: Formel, SMILES oder M")
        self.product.editingFinished.connect(self.compute)
        self.info = ui.muted("")
        self.line_edit = QtWidgets.QPlainTextEdit(readOnly=True)  # mehrere Reagenzien: lange Zeile, umbrechen
        self.line_edit.setMaximumHeight(64)
        f = QtWidgets.QFormLayout()
        f.addRow("1 Äq. =", self.ref_mmol)
        f.addRow("Produkt", self.product)
        f.addRow(self.info)
        side = ui.inspector(
            ui.Section("Ansatz", ui.column(
                ui.button("Reagenz hinzufügen", self.add_row, primary=True),
                ui.button("Zeile entfernen", self._remove),
                ui.button("Tabelle kopieren (Excel)", lambda: QtWidgets.QApplication.clipboard().setText(self.table_text())))),
            ui.Section("Bezug & Produkt", f))
        bottom = ui.column(ui.row(ui.muted("Experimentalteil:"), ui.button(
            "Kopieren", lambda: QtWidgets.QApplication.clipboard().setText(self.exp_line()))), self.line_edit)
        main = ui.column(self.table, bottom)
        main.layout().setStretch(0, 1)  # freier Platz für die Tabelle, nicht für die Zeile darunter
        split = QtWidgets.QSplitter()
        split.addWidget(main)
        split.addWidget(side)
        split.setStretchFactor(0, 1)
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(8, 6, 0, 0)
        lay.addWidget(split)
        self.set_rows([core.Reagent(), core.Reagent(eq=1.2)])

    # ------------------------------------------------------------ Tabelle

    def rows(self) -> list[core.Reagent]:
        t, out = self.table, []
        for r in range(t.rowCount()):
            cell = lambda c: t.item(r, c).text() if t.item(r, c) else ""  # noqa: E731
            d = core.Reagent(cell(0), cell(1))
            out.append(core.Reagent(cell(0), cell(1), **{k: _num(cell(c), getattr(d, k)) for c, k in NUM.items()}))
        return out

    def set_rows(self, rows: list[core.Reagent]) -> None:
        fmt = lambda v, d: "" if v == d else f"{v:g}"  # noqa: E731 – Vorgabewerte leer lassen, Tabelle bleibt ruhig
        _fill(self.table, [[r.name, r.what, f"{r.eq:g}", fmt(r.density, 0), fmt(r.conc, 0), fmt(r.purity, 100),
                            fmt(r.mass_mg, 0)] + [""] * len(OUTPUT) for r in rows], editable=set(range(len(INPUT))))
        self.compute()

    def add_row(self) -> None:
        self.set_rows(self.rows() + [core.Reagent()])

    def _remove(self) -> None:
        rows, r = self.rows(), self.table.currentRow()
        if 0 <= r < len(rows):
            del rows[r]
            self.set_rows(rows)

    def compute(self) -> None:
        rows = self.rows()
        self.ref, self.amounts = core.compute(rows, self.ref_mmol.value())
        t = self.table
        t.blockSignals(True)
        for r, a in enumerate(self.amounts):
            vals = ["–" if a.mw is None else f"{a.mw:.2f}", f"{a.mmol:.3f}",
                    "–" if a.mass_mg is None else f"{a.mass_mg:.1f} mg",
                    "" if a.volume_ml is None else f"{a.volume_ml * 1000:.0f} µL" if a.volume_ml < 1 else f"{a.volume_ml:.2f} mL"]
            for k, v in enumerate(vals):
                it = QtWidgets.QTableWidgetItem(v)
                it.setFlags(it.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
                t.setItem(r, len(INPUT) + k, it)
        t.resizeColumnsToContents()
        t.blockSignals(False)
        y = core.theoretical_yield_mg(self.ref, self.product.text())
        self.info.setText(f"1 Äq. = {self.ref:.3f} mmol" + (f"; theoretische Ausbeute {y:.1f} mg" if y else ""))
        self.line_edit.setPlainText(self.exp_line())

    def exp_line(self) -> str:
        return core.exp_line(self.rows(), self.amounts)

    def table_text(self) -> str:
        t = self.table
        lines = ["\t".join(INPUT + OUTPUT)]
        for r in range(t.rowCount()):
            lines.append("\t".join(t.item(r, c).text() if t.item(r, c) else "" for c in range(t.columnCount())))
        return "\n".join(lines)

    # ------------------------------------------------------------ Sitzung

    def state(self) -> dict:
        return {"rows": [r.to_dict() for r in self.rows()], "ref": self.ref_mmol.value(), "product": self.product.text()}

    def restore(self, s: dict) -> None:
        self.ref_mmol.blockSignals(True)
        self.ref_mmol.setValue(s.get("ref", 1.0))
        self.ref_mmol.blockSignals(False)
        self.product.setText(s.get("product", ""))
        self.set_rows([core.Reagent(**r) for r in s.get("rows", [])] or [core.Reagent(), core.Reagent(eq=1.2)])
