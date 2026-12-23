"""Bestätigung des Imports aus dem Laborjournal (Roadmap Y3): Reaktion → Probe, Temperatur und Zeit aus dem Freitext
nur, wenn sie hier ausgewählt werden."""
from __future__ import annotations

from pathlib import Path

from PySide6 import QtCore, QtWidgets as W

from . import eln, spalten
from .i18n import tr, translated_items

SKIP = None


def _hint_combo(hints: list, unit: str) -> W.QComboBox:
    """Jede Fundstelle mit Text daneben; vorausgewählt ist nichts. Angaben ohne einzelne Zahl sind nur zu sehen."""
    box = W.QComboBox()
    box.setSizeAdjustPolicy(W.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
    box.setMinimumContentsLength(16)
    box.addItem(tr(f"– wählen ({len(hints)})") if hints else tr("keine Angabe"), SKIP)
    for h in hints:
        head = f"{h.value:g} {unit}" if h.value is not None else h.shown
        box.addItem(f"{head}   „{h.context}“", h.value)
        item = box.model().item(box.count() - 1)
        item.setToolTip(h.context)
        if h.value is None:
            item.setEnabled(False)
    box.view().setMinimumWidth(520)
    box.setToolTip("\n".join(f"{h.shown}: {h.context}" for h in hints))
    return box


class ElnDialog(W.QDialog):
    def __init__(self, parent, reactions: list, names: list[str], errors: list[str]) -> None:
        super().__init__(parent)
        self.setWindowTitle(tr("Laborjournal übernehmen"))
        self.reactions = reactions
        lay = W.QVBoxLayout(self)
        lay.addWidget(W.QLabel(tr(
            "Zuordnung prüfen. Temperatur und Zeit stammen aus dem Freitext und werden nur übernommen, wenn sie hier "
            "ausgewählt werden. Vorhandene Werte derselben Spalten werden überschrieben (rückgängig mit Strg+Z)."),
            wordWrap=True))
        self.table = t = W.QTableWidget(len(reactions), 6)
        t.setHorizontalHeaderLabels(translated_items(["Reaktion", "Probe", "Temperatur", "Zeit", "Produkt",
                                                      "Hinweise"]))
        t.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.probe, self.temp, self.time = [], [], []
        for r, x in enumerate(reactions):
            def item(column: int, text: str, tip: str = "", r: int = r) -> None:
                cell = W.QTableWidgetItem(text)
                cell.setToolTip(tip or text)
                t.setItem(r, column, cell)

            item(0, f"{x.code}  {x.title}".strip(), f"{x.path.name}\n{x.collection}\n{x.description}")
            product = x.product
            item(4, "" if product is None else f"{product.code} · " + (
                f"{product.yield_pct:g} %" if product.yield_pct else tr("ohne Ausbeute")))
            item(5, " ".join(x.warnings))
            box = W.QComboBox()
            box.addItem(tr("– nicht übernehmen"), SKIP)
            new = (product.code if product and product.code else x.code)
            if new not in names:
                box.addItem(tr(f"neue Probe: {new}"), new)
            for name in names:
                box.addItem(name, name)
            box.setCurrentIndex(box.findData(eln.match(x, names) or new))
            temps, times = eln.suggestions(x)
            self.probe.append(box)
            self.temp.append(_hint_combo(temps, "°C"))
            self.time.append(_hint_combo(times, "h"))
            for column, widget in ((1, box), (2, self.temp[-1]), (3, self.time[-1])):
                t.setCellWidget(r, column, widget)
        header = t.horizontalHeader()
        header.setSectionResizeMode(W.QHeaderView.ResizeMode.Interactive)
        header.setStretchLastSection(True)
        for column, width in enumerate((190, 200, 210, 170, 160)):
            t.setColumnWidth(column, width)
        lay.addWidget(t, 1)
        if errors:
            listing = W.QPlainTextEdit("\n".join(errors), readOnly=True, maximumHeight=90)
            lay.addWidget(listing)
        self.problem = W.QLabel(wordWrap=True)
        lay.addWidget(self.problem)
        buttons = W.QDialogButtonBox()
        buttons.addButton(tr("Übernehmen"), W.QDialogButtonBox.ButtonRole.AcceptRole)
        buttons.addButton(tr("Abbrechen"), W.QDialogButtonBox.ButtonRole.RejectRole)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        lay.addWidget(buttons)
        self.resize(1200, 620)

    def chosen(self) -> list:
        """(Reaktion, Probe, Temperatur | None, Stunden | None) der übernommenen Zeilen."""
        return [(x, p.currentData(), c.currentData(), h.currentData())
                for x, p, c, h in zip(self.reactions, self.probe, self.temp, self.time) if p.currentData() is not SKIP]

    def accept(self) -> None:
        names = [p for _, p, _, _ in self.chosen()]
        if double := sorted({n for n in names if names.count(n) > 1}):
            self.problem.setText(tr(f"Zwei Reaktionen für dieselbe Probe: {', '.join(double)}. Bitte eine abwählen."))
            return
        super().accept()


def load(page, files: list[Path], confirm=None) -> int:
    """Dateien lesen, Zuordnung bestätigen lassen (``confirm(dialog) -> bool``), Werte übernehmen; Zahl der Proben."""
    reactions, errors = [], []
    for path in files:
        try:
            reactions.append(eln.read(path))
        except ValueError as e:
            errors.append(tr(str(e)))
    ser = page.dialog.ser
    if not reactions:
        page._say("\n".join(errors) or tr("Keine Dateien."))
        return 0
    dialog = ElnDialog(page, reactions, list(spalten.probes(ser)), errors)
    ok = confirm(dialog) if confirm else dialog.exec() == W.QDialog.DialogCode.Accepted
    chosen = dialog.chosen()
    dialog.deleteLater()
    if not ok:
        return 0
    messages = list(errors)
    for reaction, probe, temperature, hours in chosen:
        if probe not in spalten.probes(ser):
            ser["samples"].append(spalten.new_sample(probe))
        messages += spalten.take(ser, probe, eln.columns_of(reaction, temperature, hours))
        messages += [f"{reaction.code}: {w}" for w in reaction.warnings]
    page.dialog.refresh()
    page.dialog.window.history.poke()
    page._say("\n".join([tr(f"{len(chosen)} Reaktionen übernommen."), *messages]))
    return len(chosen)
