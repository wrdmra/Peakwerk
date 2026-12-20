"""Molekül-Reiter: Eingabe (SMILES, InChI, Molfile, CAS, Name, CID, InChIKey), Strukturbild und Kennungen."""
from __future__ import annotations

import re
from pathlib import Path

from PySide6 import QtCore, QtGui, QtSvg, QtSvgWidgets, QtWidgets

from .. import ui
from ..i18n import tr
from . import core

NET_HINT = ("SMILES, InChI und Molfile werden lokal gelesen. Nur CAS-Nummer, Name, CID oder InChIKey werden an "
            "pubchem.ncbi.nlm.nih.gov gesendet, sonst nichts.")
FIELDS = [("name", "Name"), ("formula", "Summenformel"), ("mass", "Molare Masse"), ("exact", "Monoisotopische Masse"),
          ("smiles", "SMILES"), ("inchi", "InChI"), ("inchikey", "InChIKey"), ("cid", "PubChem-CID"),
          ("cas", "CAS-Nummer"), ("source", "Quelle")]


def cache_dir() -> Path:
    base = QtCore.QStandardPaths.writableLocation(QtCore.QStandardPaths.StandardLocation.AppLocalDataLocation)
    return Path(base) / "pubchem"


def formula_html(f: str) -> str:
    return re.sub(r"(?<=[A-Za-z\)])(\d+)", r"<sub>\1</sub>", f)


class CopyLabel(QtWidgets.QLabel):
    """Wert in den Kennungen: passt sich der Breite an (Mitte gekürzt, voller Wert im Tooltip), Klick kopiert ihn."""

    def __init__(self, copied) -> None:
        super().__init__("–")
        self.full, self.shown, self.copied = "", "", copied
        self.setSizePolicy(QtWidgets.QSizePolicy.Policy.Ignored, QtWidgets.QSizePolicy.Policy.Preferred)
        self.setMinimumWidth(40)

    def set_value(self, full: str, shown: str = "") -> None:
        self.full, self.shown = full, shown
        self.setCursor(QtCore.Qt.CursorShape.PointingHandCursor if full else QtCore.Qt.CursorShape.ArrowCursor)
        self.setToolTip(f"{full}\n{tr('Klicken kopiert')}" if full else "")
        self._fit()

    def _fit(self) -> None:
        if not self.full:
            super().setText("–")
        elif "<" in self.shown:  # Formel mit Tiefstellung: kurz, nicht kürzen
            super().setText(self.shown)
        else:
            text = self.shown or self.full
            super().setText(self.fontMetrics().elidedText(text, QtCore.Qt.TextElideMode.ElideMiddle, max(self.width(), 40)))

    def resizeEvent(self, e) -> None:
        super().resizeEvent(e)
        self._fit()

    def mousePressEvent(self, e) -> None:
        if self.full:
            QtWidgets.QApplication.clipboard().setText(self.full)
            self.copied(self.full)


class MolView(QtWidgets.QWidget):
    title = "Molekül"

    def __init__(self, fetch=None):
        super().__init__()
        self.path = None
        self.fetch = fetch or core.fetch_text
        self.molecule: core.Molecule | None = None
        self.hits: list[core.Molecule] = []
        self.query = QtWidgets.QLineEdit(placeholderText=tr("SMILES, CAS-Nummer, Name, PubChem-CID, InChI oder InChIKey"))
        self.query.returnPressed.connect(self.search)
        self.go = ui.button("Anzeigen", self.search, primary=True)
        self.status = ui.muted(NET_HINT)
        self.status.setWordWrap(True)
        self.list = QtWidgets.QListWidget()
        self.list.setMaximumHeight(120)
        self.list.hide()
        self.list.currentRowChanged.connect(self._choose)
        self.image = QtSvgWidgets.QSvgWidget()
        self.image.renderer().setAspectRatioMode(QtCore.Qt.AspectRatioMode.KeepAspectRatio)
        self.image.setMinimumSize(320, 260)
        self.numbers = QtWidgets.QCheckBox(tr("Atomnummern"))
        self.numbers.toggled.connect(self._draw)
        self.values: dict[str, CopyLabel] = {}
        form = QtWidgets.QFormLayout()
        form.setFieldGrowthPolicy(QtWidgets.QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
        for key, label in FIELDS:
            self.values[key] = CopyLabel(lambda text, lab=label: self.status.setText(tr("{0} kopiert.").replace("{0}", tr(lab))))
            form.addRow(tr(label), self.values[key])
        self.link = QtWidgets.QLabel(openExternalLinks=True)
        form.addRow("", self.link)
        self.image.setCursor(QtCore.Qt.CursorShape.PointingHandCursor)
        self.image.setToolTip(tr("Klicken kopiert das Strukturbild."))
        self.image.mousePressEvent = lambda e: self.copy_image()
        side = ui.inspector(
            ui.column(ui.button("Aus Zwischenablage einfügen", self.paste),
                      ui.button("Molfile/SDF öffnen …", self.open_dialog),
                      ui.button("Als Molfile speichern …", self.save_dialog)),
            ui.Section("Kennungen", ui.column(ui.muted(tr("Klick auf einen Wert kopiert ihn.")), form)),
            ui.Section("Darstellung", ui.column(self.numbers)), width=340)
        line = QtWidgets.QHBoxLayout()
        line.addWidget(self.query, 1)
        line.addWidget(self.go)
        body = ui.column(line, self.status, self.list, self.image)
        body.layout().setStretchFactor(self.image, 1)
        split = QtWidgets.QSplitter()
        split.setChildrenCollapsible(False)
        split.addWidget(body)
        split.addWidget(side)
        split.setStretchFactor(0, 1)
        QtWidgets.QHBoxLayout(self).addWidget(split)
        self._show(None)

    # Eingabe
    def search(self) -> None:
        text = self.query.text().strip()
        if not text:
            return
        try:
            how = core.kind(text)
        except ImportError:
            self.status.setText(tr("RDKit fehlt; Strukturen können nicht gelesen werden."))
            return
        if how not in core.REMOTE:
            self._resolved(text, self._safe(lambda: core.resolve(text)))
            return
        self.go.setEnabled(False)
        self.status.setText(tr("Frage PubChem …"))
        ui.background(self, lambda: core.resolve(text, self.fetch, cache_dir()), lambda r: self._resolved(text, r))

    @staticmethod
    def _safe(fn):
        try:
            return fn()
        except Exception as e:  # noqa: BLE001 – wird angezeigt
            return e

    def _resolved(self, text: str, result) -> None:
        self.go.setEnabled(True)
        if isinstance(result, ConnectionError):
            self.status.setText(tr("PubChem nicht erreichbar: {0}").replace("{0}", str(result)))
            return
        if isinstance(result, Exception):
            self.status.setText(tr(str(result)))
            return
        if not result:
            self.status.setText(tr("Nichts gefunden: {0}").replace("{0}", text))
            return
        self.hits = result
        self.list.blockSignals(True)
        self.list.clear()
        self.list.addItems([f"{m.name or m.smiles} · {m.formula}" + (f" · CID {m.cid}" if m.cid else "") for m in result])
        self.list.blockSignals(False)
        self.list.setVisible(len(result) > 1)
        self.status.setText(tr("{0} Treffer bei PubChem").replace("{0}", str(len(result))) if result[0].source == "PubChem"
                            else tr("Lokal gelesen ({0}).").replace("{0}", result[0].source))
        self.list.setCurrentRow(0)
        self._show(result[0])

    def _choose(self, row: int) -> None:
        if 0 <= row < len(self.hits):
            self._show(self.hits[row])

    def paste(self) -> None:
        text = QtWidgets.QApplication.clipboard().text().strip()
        if not text:
            self.status.setText(tr("Zwischenablage enthält keinen Text."))
            return
        self.query.setText(text.splitlines()[0] if core.kind(text) != "molfile" else tr("(Molfile aus der Zwischenablage)"))
        self._resolved(tr("Zwischenablage"), self._safe(lambda: core.resolve(text)))

    # Anzeige
    def _show(self, m: core.Molecule | None) -> None:
        self.molecule = m
        for key, label in self.values.items():
            v = getattr(m, key, None) if m else None
            if v in (None, ""):
                label.set_value("")
            elif key == "formula":
                label.set_value(v, formula_html(v))
            elif key in ("mass", "exact"):
                label.set_value(f"{v:.4f}" if key == "mass" else f"{v:.6f}", f"{v:.4f} g/mol" if key == "mass" else f"{v:.6f} u")
            else:
                label.set_value(str(v))
        cid = m.cid if m else None
        self.link.setText(f'<a href="https://pubchem.ncbi.nlm.nih.gov/compound/{cid}">{tr("Auf PubChem öffnen")}</a>' if cid else "")
        self._draw()

    def _draw(self, *_) -> None:
        if self.molecule is None:
            self.image.load(QtCore.QByteArray())
            return
        self.image.load(QtCore.QByteArray(core.svg(self.molecule, numbers=self.numbers.isChecked()).encode()))
        self.image.renderer().setAspectRatioMode(QtCore.Qt.AspectRatioMode.KeepAspectRatio)

    # Ausgabe
    def image_of(self, width: int = 840, height: int = 640) -> QtGui.QImage:
        img = QtGui.QImage(width, height, QtGui.QImage.Format.Format_ARGB32)
        img.fill(QtGui.QColor("white"))
        renderer = QtSvg.QSvgRenderer(QtCore.QByteArray(core.svg(self.molecule, width, height, self.numbers.isChecked()).encode()))
        p = QtGui.QPainter(img)
        renderer.render(p)
        p.end()
        return img

    def copy_image(self) -> None:
        if self.molecule is not None:
            QtWidgets.QApplication.clipboard().setImage(self.image_of())
            self.status.setText(tr("In die Zwischenablage kopiert."))

    def save_dialog(self) -> None:
        if self.molecule is None:
            return
        name, _ = QtWidgets.QFileDialog.getSaveFileName(self, tr("Als Molfile speichern"),
                                                        (self.molecule.name or "molekuel") + ".mol", "Molfile (*.mol)")
        if name:
            try:
                Path(name).write_text(core.molblock(self.molecule), encoding="utf-8")
            except OSError as e:
                self.status.setText(tr("Speichern fehlgeschlagen: {0}").replace("{0}", str(e)))

    def open_dialog(self) -> None:
        name, _ = QtWidgets.QFileDialog.getOpenFileName(self, tr("Molfile öffnen"), "", "Molfile (*.mol *.sdf)")
        if name:
            self.open_path(Path(name))

    def open_path(self, path) -> None:
        # shortcut: aus einer SDF nur das erste Molekül; mehrere Einträge zur Auswahl bei Bedarf nachrüsten
        try:
            text = Path(path).read_bytes().decode("utf-8", errors="replace")
            m = core.parse_local(text.split("$$$$")[0], "molfile")
        except (OSError, ValueError) as e:
            self.status.setText(f"{Path(path).name}: {tr(str(e))}")
            return
        if not m.name:
            m.name = Path(path).stem
        self.path = Path(path)
        self.query.setText(m.smiles)
        self._resolved(Path(path).name, [m])

    # Projektdatei
    def state(self) -> dict:
        return {"query": self.query.text(), "numbers": self.numbers.isChecked(),
                "molecule": self.molecule.to_dict() if self.molecule else None}

    def restore(self, s: dict, path=None) -> None:
        self.query.setText(str(s.get("query", "")))
        self.numbers.setChecked(bool(s.get("numbers", False)))
        m = s.get("molecule")
        try:
            self._show(core.Molecule.from_dict(m) if isinstance(m, dict) else None)
        except (TypeError, ImportError):
            self._show(None)
        self.hits = [self.molecule] if self.molecule else []
        self.list.clear()
        self.list.hide()
