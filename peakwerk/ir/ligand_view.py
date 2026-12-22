"""Dialog „Ligandenaustausch“ im IR-Vergleich: erste Probe = freier Ligand, eine weitere = beladene Partikel."""

from __future__ import annotations

import csv

from PySide6 import QtWidgets

from .. import i18n, ui
from ..i18n import tr
from ..nmr.view import _fill, _table
from . import ligand


class LigandDialog(QtWidgets.QDialog):
    """``view`` ist der IR-``CompareView``; Auswahl und Δν liegen in ``view.state['ligand']`` (Sitzung)."""

    def __init__(self, view) -> None:
        super().__init__(view)
        self.view = view
        self.setWindowTitle(tr("Ligandenaustausch: gebunden oder frei?"))
        self.resize(1100, 420)
        saved = view.state.get("ligand", {})
        self.free = QtWidgets.QLabel()
        self.particles = QtWidgets.QComboBox()
        self.salt = QtWidgets.QDoubleSpinBox(decimals=0, minimum=0, maximum=500, suffix=" cm⁻¹",
                                             value=saved.get("salt", 0.0))
        self.salt.setSpecialValueText(tr("unbekannt"))
        self.salt.setToolTip(tr("Δν = ν(as) − ν(s) des ionischen Salzes des Liganden (z. B. Natriumsalz), gemessen wie "
                                "die Probe"))
        for s in view.samples[1:]:
            self.particles.addItem(s["name"], s["path"])
        self.particles.setCurrentIndex(max(0, self.particles.findData(saved.get("particles"))))
        form = QtWidgets.QFormLayout()
        form.addRow("Freier Ligand (erste Probe)", self.free)
        form.addRow("Beladene Partikel", self.particles)
        form.addRow("Δν ionisches Salz", self.salt)
        self.table = _table(list(ligand.HEAD))
        self.table.setWordWrap(True)
        self.note = ui.Hint()
        buttons = ui.row(ui.button("Kopieren", self.copy), ui.button("Als CSV …", self.export),
                         ui.button("Schließen", self.close))
        lay = QtWidgets.QVBoxLayout(self)
        lay.addLayout(form)
        lay.addWidget(self.table)
        lay.addWidget(self.note)
        lay.addLayout(buttons)
        i18n.translate_tree(self)
        self.particles.currentIndexChanged.connect(self.refresh)
        self.salt.valueChanged.connect(self.refresh)
        self.refresh()

    def rows(self) -> list[list[str]]:
        return [[self.table.item(r, c).text() for c in range(self.table.columnCount())]
                for r in range(self.table.rowCount())]

    def refresh(self) -> None:
        samples = self.view.samples
        self.free.setText(samples[0]["name"] if samples else "–")
        found, message = [], ""
        i = self.particles.currentIndex() + 1
        if len(samples) < 2 or i < 1:
            message = tr("Zwei Proben nötig: zuerst den freien Liganden, dann die beladenen Partikel.")
        else:
            self.view.state["ligand"] = {"particles": samples[i]["path"], "salt": self.salt.value()}
            a, b = self.view._raw(samples[0]), self.view._raw(samples[i])
            if bad := next((r for r in (a, b) if isinstance(r, str)), None):
                message = tr(bad)
            else:
                found = ligand.compare(a, b, self.salt.value())
                if not found:
                    message = tr("Keine Aussage: beide Spektren sind gleich.")
        _fill(self.table, [ligand.row(f) for f in found])
        widths = (150, 250, 90, 180, 90, 320)
        for c, w in enumerate(widths):
            self.table.setColumnWidth(c, w)
        self.table.resizeRowsToContents()
        self.note.setText(message or tr("Hinweise aus den Banden, kein Nachweis der Bindung."))

    def _lines(self) -> list[list[str]]:
        return [[tr(h) for h in ligand.HEAD], *self.rows()]

    def copy(self) -> None:
        QtWidgets.QApplication.clipboard().setText("\n".join("\t".join(r) for r in self._lines()))

    def export(self, path: str | None = None) -> None:
        if not path:
            path, _ = QtWidgets.QFileDialog.getSaveFileName(self, tr("Tabelle exportieren"),
                                                            ui.settings().value("last_dir", ""), "CSV (*.csv)")
            if not path:
                return
        try:
            with open(path, "w", newline="", encoding="utf-8-sig") as fh:  # BOM: Excel erkennt UTF-8
                csv.writer(fh, delimiter=";").writerows(self._lines())
        except OSError as e:
            QtWidgets.QMessageBox.warning(self, tr("Exportieren"), tr(str(e)))


def open_dialog(view) -> LigandDialog:
    d = LigandDialog(view)
    d.show()
    view._ligand = d
    return d
