"""Fenster „Text vor der Abgabe prüfen“: Text einfügen, Befundliste, Klick markiert die Stelle.
Der Text wird nur gelesen: weder geändert noch gespeichert."""
from __future__ import annotations

from bisect import bisect_left

from PySide6 import QtCore, QtGui, QtWidgets

from . import textpruefung as tp
from . import ui
from .i18n import tr

_COLORS = {tp.ERROR: "#c0392b", tp.HINT: "#b9770e", tp.UNCHECKED: "#7f8c8d"}


class TextCheckDialog(QtWidgets.QDialog):
    def __init__(self, parent: QtWidgets.QWidget, spectrum=lambda: None):
        """``spectrum()`` liefert das im NMR-Reiter geöffnete 1D-Spektrum oder None."""
        super().__init__(parent)
        self.setWindowTitle(tr("Text vor der Abgabe prüfen"))
        self.resize(1100, 650)
        self.spectrum = spectrum
        self.result: tp.Result | None = None
        self.checked = ""  # Text, zu dem die Befunde gehören

        self.text = QtWidgets.QPlainTextEdit()
        self.text.setPlaceholderText(tr("Experimentalteil bzw. SI-Text hier einfügen (deutsch oder englisch). "
                                        "Der Text wird nicht verändert und nicht gespeichert."))
        self.list = QtWidgets.QListWidget(wordWrap=True)
        self.list.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.list.currentRowChanged.connect(self._show)
        self.detail = QtWidgets.QLabel(wordWrap=True)
        self.detail.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        self.detail.setAlignment(QtCore.Qt.AlignmentFlag.AlignTop)
        self.status = QtWidgets.QLabel(wordWrap=True)

        self.check_button = ui.button(tr("Prüfen"), self.check, primary=True)
        self.compounds = QtWidgets.QComboBox()
        self.compounds.setSizeAdjustPolicy(QtWidgets.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.compounds.setMinimumContentsLength(24)
        self.measure_button = ui.button(tr("Gegen geöffnete Messung prüfen"), self.against_measurement,
                                        "Signale der gewählten Verbindung mit dem im NMR-Reiter geöffneten 1D-Spektrum vergleichen")
        self.compounds.setEnabled(False)
        self.measure_button.setEnabled(False)

        right = QtWidgets.QWidget()
        rl = QtWidgets.QVBoxLayout(right)
        rl.setContentsMargins(0, 0, 0, 0)
        rl.addWidget(self.list, 3)
        rl.addWidget(self.detail, 1)
        split = QtWidgets.QSplitter()
        split.addWidget(self.text)
        split.addWidget(right)
        split.setChildrenCollapsible(False)
        split.setSizes([620, 480])
        row = QtWidgets.QHBoxLayout()
        row.addWidget(self.check_button)
        row.addWidget(self.status, 1)
        row.addWidget(self.compounds)
        row.addWidget(self.measure_button)
        lay = QtWidgets.QVBoxLayout(self)
        lay.addWidget(split, 1)
        lay.addLayout(row)

    def check(self) -> None:
        text = self.text.toPlainText()
        if not text.strip():
            self.status.setText(tr("Kein Text eingefügt."))
            return
        self.check_button.setEnabled(False)
        self.status.setText(tr("Prüfe …"))
        ui.background(self, lambda: tp.check(text), lambda res: self._done(text, res))

    def _done(self, text: str, res) -> None:
        self.check_button.setEnabled(True)
        if isinstance(res, BaseException):
            self.status.setText(tr(f"Prüfung fehlgeschlagen: {res}"))
            return
        self.result, self.checked = res, text
        self._astral = [i for i, ch in enumerate(text) if ord(ch) > 0xFFFF]  # Qt zählt diese doppelt
        self.list.clear()
        self.detail.clear()
        self.text.setExtraSelections([])
        for f in res.findings:
            self._add(f)
        self.compounds.clear()
        self.compounds.addItems([c.label for c in res.compounds])
        usable = bool(res.compounds) and self.spectrum() is not None
        self.compounds.setEnabled(usable)
        self.measure_button.setEnabled(usable)
        n = {s: sum(f.stage == s for f in res.findings) for s in _COLORS}
        if not res.compounds:
            self.status.setText(tr("Keine NMR-, HRMS- oder EA-Angaben erkannt."))
        else:
            self.status.setText(tr(f"Verbindungen geprüft: {len(res.compounds)} · Widersprüche: {n[tp.ERROR]} · "
                                   f"Hinweise: {n[tp.HINT]} · nicht prüfbar: {n[tp.UNCHECKED]}"))

    def _add(self, f: tp.Finding) -> None:
        item = QtWidgets.QListWidgetItem(f"{tr(f.stage)} · {f.compound}\n{f.text}")
        item.setForeground(QtGui.QColor(_COLORS[f.stage]))
        item.setData(QtCore.Qt.ItemDataRole.UserRole, f)
        self.list.addItem(item)

    def _qt(self, i: int) -> int:
        return i + bisect_left(self._astral, i)

    def _show(self, row: int) -> None:
        item = self.list.item(row)
        if item is None:
            return
        f = item.data(QtCore.Qt.ItemDataRole.UserRole)
        self.detail.setText(f"{f.text}\n\n{tr('Rechenweg')}: {f.calc}")
        if self.text.toPlainText() != self.checked:
            self.status.setText(tr("Der Text wurde seit der Prüfung geändert, bitte erneut prüfen."))
            return
        cur = QtGui.QTextCursor(self.text.document())
        cur.setPosition(self._qt(f.start))
        cur.setPosition(self._qt(f.end), QtGui.QTextCursor.MoveMode.KeepAnchor)
        mark = QtWidgets.QTextEdit.ExtraSelection()
        mark.cursor = cur
        mark.format.setBackground(QtGui.QColor(255, 214, 10, 110))
        self.text.setExtraSelections([mark])
        view = QtGui.QTextCursor(cur)
        view.setPosition(self._qt(f.start))
        self.text.setTextCursor(view)
        self.text.centerCursor()

    def against_measurement(self) -> None:
        spec, i = self.spectrum(), self.compounds.currentIndex()
        if spec is None or self.result is None or i < 0 or self.text.toPlainText() != self.checked:
            self.status.setText(tr("Erst prüfen und im NMR-Reiter ein 1D-Spektrum öffnen."))
            return
        c = self.result.compounds[i]
        lists = [n for n in c.nmr if n.nucleus == spec.nucleus]
        if not lists:
            self.status.setText(tr(f"Die Verbindung hat keine {spec.nucleus}-Liste (geöffnet: {spec.nucleus})."))
            return
        found = tp.against_spectrum(c, lists[0], spec)
        first = self.list.count()
        for f in found:
            self._add(f)
        self.status.setText(tr(f"Abgleich mit dem Spektrum: {len(found)} Abweichungen."))
        if found:
            self.list.setCurrentRow(first)
