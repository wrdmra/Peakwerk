"""CIF-Modul: Kristalldaten aus der Einkristallstrukturanalyse, Absatz für den Experimentalteil, Formelabgleich."""

from __future__ import annotations

from pathlib import Path
from typing import Callable

from PySide6 import QtCore, QtWidgets

from .. import ui
from ..ms import core as ms
from ..nmr.view import _fill, _table
from . import core


class CifView(QtWidgets.QWidget):
    title = "Kristall (CIF)"
    plot = None  # kein Diagramm: Probenbericht und PDF nur mit Text und Tabelle

    def __init__(self) -> None:
        super().__init__()
        self.path: Path | None = None
        self.d: dict[str, str] = {}
        self.expected: Callable[[], dict | None] = lambda: None  # setzt das Hauptfenster (MS-Formel/SMILES)
        self.to_pxrd: Callable[[Path], None] = lambda p: None  # setzt das Hauptfenster

        self.name = QtWidgets.QLabel("Keine CIF-Datei geladen.")
        self.name.setObjectName("infoCard")
        self.name.setWordWrap(True)
        self.label = QtWidgets.QLineEdit(placeholderText="z. B. 3a (sonst die Summenformel)")
        self.label.setToolTip("Bezeichnung der Verbindung im Absatz „Crystal data for …“")
        self.label.editingFinished.connect(self.analyse)
        f = QtWidgets.QFormLayout()
        f.addRow("Verbindung", self.label)
        f.addRow(ui.button("Als PXRD-Referenz verwenden", lambda: self.path and self.to_pxrd(self.path),
                           "Pulverdiagramm aus Zelle, Raumgruppe und Atomlagen berechnen und im PXRD-Reiter "
                           "mit der Messung vergleichen (Phasenreinheit)"))
        side = ui.inspector(
            ui.column(ui.button("CIF öffnen …", self.open_dialog, "CIF aus SHELXL/Olex2 (Einkristall)", primary=True),
                      self.name),
            ui.Section("Absatz", f))

        self.table = _table(["Größe", "Wert"])
        self.info = ui.muted("")
        self.info.setWordWrap(True)
        self.text = QtWidgets.QPlainTextEdit(readOnly=True)
        self.text.setMaximumHeight(130)
        main = ui.column(self.table, self.info, self.text, ui.row(ui.button(
            "Kopieren", lambda: QtWidgets.QApplication.clipboard().setText(self.exp_line()))))
        split = QtWidgets.QSplitter()
        split.addWidget(main)
        split.addWidget(side)
        split.setStretchFactor(0, 1)
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(8, 6, 0, 0)
        lay.addWidget(split)

    def open_dialog(self) -> None:
        start = QtCore.QSettings("aprogram", "aprogram").value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "CIF öffnen", start, "CIF (*.cif);;Alle (*)")
        if f:
            self.open_path(Path(f))

    def open_path(self, path: Path) -> None:
        try:
            self.d = core.load(path)
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, "CIF", str(e))
            return
        self.path = path
        self.name.setText(f"<b>{path.name}</b><br>{core.formula(self.d) or 'ohne Summenformel'}")
        self.analyse()

    def formula_check(self) -> str:
        """Vergleich mit der erwarteten Formel; Überschuss in der CIF meist Lösungsmittel im Kristall."""
        exp, f = self.expected(), core.formula(self.d)
        if not exp or not f:
            return ""
        try:
            got = ms.parse_formula(f)
        except (ValueError, KeyError):
            return ""
        z = None
        for k in (1, 2, 0.5, 4, 0.25):  # Z' ≠ 1: CIF-Formel ist ein Vielfaches
            if all(abs(got.get(e, 0) - k * n) < 1e-6 for e, n in exp.items()) and set(got) <= set(exp):
                z = k
                break
        if z == 1:
            return "Summenformel stimmt mit MS/SMILES überein"
        if z:
            return f"CIF-Formel = {z:g} × erwartete Formel (Z′ ≠ 1)"
        diff = {e: got.get(e, 0) - exp.get(e, 0) for e in set(got) | set(exp)}
        extra = ms.hill({e: n for e, n in diff.items() if n > 0})
        miss = ms.hill({e: -n for e, n in diff.items() if n < 0})
        return ("Summenformel weicht ab: CIF " + f + ", erwartet " + ms.hill(exp)
                + (f"; CIF enthält zusätzlich {extra} (Lösungsmittel? Gegenion?)" if extra else "")
                + (f"; in der CIF fehlt {miss}" if miss else ""))

    def analyse(self) -> None:
        if not self.d:
            return
        _fill(self.table, [list(r) for r in core.table(self.d)])
        info = [x for x in (self.formula_check(), *core.checks(self.d)) if x]
        self.info.setText("; ".join(info) + ("." if info else ""))
        self.text.setPlainText(self.exp_line())

    def exp_line(self) -> str:
        return core.paragraph(self.d, self.label.text().strip()) if self.d else ""

    def write_pdf(self, path: Path) -> None:
        import html

        ui.write_pdf(path, None, "".join([
            f"<h3>Experimentalteil</h3><p>{html.escape(self.exp_line())}</p>",
            f"<p>{html.escape(self.info.text())}</p>" if self.info.text() else "",
            "<h3>Kristalldaten</h3>" + ui.html_table(self.table) if self.table.rowCount() else "",
        ]), self.path.name if self.path else "CIF")

    def state(self) -> dict:
        return {"path": str(self.path) if self.path else None, "label": self.label.text()}

    def restore(self, s: dict, path: Path | None) -> None:
        self.label.setText(s.get("label", ""))
        if path:
            self.open_path(path)
        self.analyse()
