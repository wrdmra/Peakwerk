"""Dialog zur Verdünnungsreihe: A(λex) und integrierte Emission für Probe und Standard, Geraden, Ergebnis."""

from __future__ import annotations

from pathlib import Path

import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from .. import ui
from ..i18n import tr
from ..nmr.view import BLUE, _fill, _table
from ..plot import make_plot

GROUPS = (("probe", "Probe", BLUE), ("standard", "Standard", "#d9822b"))


class SeriesDialog(QtWidgets.QDialog):
    def __init__(self, view) -> None:
        super().__init__(view)
        self.view = view
        self.setWindowTitle(tr("Verdünnungsreihe"))
        self.resize(1000, 640)
        self.tables: dict[str, QtWidgets.QTableWidget] = {}
        left = QtWidgets.QVBoxLayout()
        for key, title, _ in GROUPS:
            t = self.tables[key] = _table(["A(λex)", "F", "Datei"])
            t.itemChanged.connect(lambda item, k=key: self._edited(k, item))
            row = QtWidgets.QHBoxLayout()
            row.addWidget(ui.button("Spektren hinzufügen …", lambda k=key: self._files(k),
                                    "Je Verdünnung ein Emissionsspektrum; A(λex) danach in die Tabelle eintragen"))
            row.addWidget(ui.button("Zeile hinzufügen", lambda k=key: self._add(k), "A und F von Hand"))
            row.addWidget(ui.button("Zeile entfernen", lambda k=key: self._remove(k)))
            left.addWidget(QtWidgets.QLabel(f"<b>{tr(title)}</b>"))
            left.addWidget(t)
            left.addLayout(row)
        self.plot, _vb = make_plot("1 − 10^−A")
        _vb.invertX(False)
        self.plot.getPlotItem().showAxis("left")
        self.plot.setLabel("left", tr("Integrierte Emission F"))
        self.text = ui.Hint()
        right = QtWidgets.QVBoxLayout()
        right.addWidget(self.plot, 1)
        right.addWidget(self.text)
        right.addWidget(ui.button("Excel …", lambda: ui.save_xlsx(self, self.sheets(), "quantenausbeute.xlsx")))
        lay = QtWidgets.QHBoxLayout(self)
        lay.addLayout(left, 2)
        lay.addLayout(right, 3)

    def _files(self, key: str) -> None:
        start = ui.settings().value("last_dir", "")
        files, _ = QtWidgets.QFileDialog.getOpenFileNames(self, tr("Spektren der Reihe"), start,
                                                          "Spektrum (*.csv *.txt *.dat *.asc);;Alle (*)")
        if files:
            self.view.add_series(key, files)

    def _add(self, key: str) -> None:
        self.view.series[key].append({"a": 0.0, "f": 0.0, "path": None})
        self.view.analyse()

    def _remove(self, key: str) -> None:
        rows = {i.row() for i in self.tables[key].selectedIndexes()} or {len(self.view.series[key]) - 1}
        self.view.series[key] = [r for i, r in enumerate(self.view.series[key]) if i not in rows]
        self.view.analyse()

    def _edited(self, key: str, item: QtWidgets.QTableWidgetItem) -> None:
        try:
            value = float(item.text().strip().replace(",", ".") or 0)
        except ValueError:
            value = 0.0
        self.view.series[key][item.row()]["a" if item.column() == 0 else "f"] = value
        # erst nach dem Signal neu füllen, die Tabelle ist noch mit der Zelle beschäftigt
        QtCore.QTimer.singleShot(0, self.view.analyse)

    def refresh(self) -> None:
        self.plot.clear()
        for key, title, color in GROUPS:
            rows = self.view.series[key]
            t = self.tables[key]
            _fill(t, [[f"{r['a']:.4g}", f"{r['f']:.6g}", Path(r["path"]).name if r.get("path") else "–"] for r in rows],
                  {0, 1})
            t.blockSignals(True)  # auch setFlags meldet itemChanged und schriebe die gerundeten Werte zurück
            for i, r in enumerate(rows):
                if r.get("path"):  # Fläche stammt aus der Datei
                    item = t.item(i, 1)
                    item.setFlags(item.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
            t.blockSignals(False)
            points = [(1 - 10 ** -r["a"], r["f"], r["a"] > 0.1) for r in rows if r["a"] > 0 and r["f"] > 0]
            if not points:
                continue
            x, y, high = zip(*points)
            self.plot.plot(list(x), list(y), pen=None, name=tr(title), symbol=["x" if h else "o" for h in high],
                           symbolBrush=pg.mkBrush(color), symbolPen=pg.mkPen(color))
            if fit := self.view.series_fits.get(key):
                ends = [0.0, max(x)]
                self.plot.plot(ends, [fit.intercept + fit.slope * v for v in ends], pen=pg.mkPen(color, width=1))
        hints = self.view.series_hints() + self.view.correction_hints()
        if not self.view.result:
            hints.insert(0, tr("Für Φ: je mindestens drei Punkte für Probe und Standard, dazu Φ Standard"))
        self.text.setText("<br>".join(hints))

    def sheets(self) -> list:
        rows = [[tr(title), r["a"], float(1 - 10 ** -r["a"]), r["f"], Path(r["path"]).name if r.get("path") else ""]
                for key, title, _ in GROUPS for r in self.view.series[key]]
        out = [(tr("Reihe"), [tr("Gruppe"), "A(λex)", "1 − 10^−A", "F", tr("Datei")], rows)]
        values = []
        for key, title, _ in GROUPS:
            if fit := self.view.series_fits.get(key):
                values += [[f"{tr('Steigung')} {tr(title)}", fit.slope, fit.u],
                           [f"{tr('Achsenabschnitt')} {tr(title)}", fit.intercept, ""]]
        if r := self.view.result:
            values += [["ΦF", r.phi, r.u], [tr("ΦF: erweiterte Unsicherheit (95 %)"), r.expanded, ""]]
            values += [[f"{tr('Beitrag')} {tr(k)}", "", v] for k, v in r.budget.items()]
        values += [[tr("Φ Standard"), self.view.phi_ref.value(), self.view.u_phi_ref.value()],
                   [tr("n Probe"), self.view.n.value(), self.view.u_n.value()],
                   [tr("n Standard"), self.view.n_ref.value(), self.view.u_n.value()]]
        out.append((tr("Ergebnis"), [tr("Größe"), tr("Wert"), "u"], values))
        out.append((tr("Hinweise"), [tr("Hinweis")], [[h] for h in self.view.series_hints()
                                                      + self.view.correction_hints()]))
        return out
