"""IR-Modul: CSV/JCAMP laden, darstellen, Peaks und funktionelle Gruppen bestimmen."""

from __future__ import annotations

from pathlib import Path

import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from ..nmr.view import BLUE, RED, _fill, _table
from ..plot import make_plot
from . import irlib


class IrView(QtWidgets.QWidget):
    title = "IR"

    def __init__(self) -> None:
        super().__init__()
        self.path: Path | None = None
        self.res: dict | None = None
        self._labels: list[pg.TextItem] = []

        self.plot, self.vb = make_plot("Wellenzahl / cm⁻¹")
        self.curve = self.plot.plot([], [], pen=pg.mkPen(BLUE, width=1.2))

        side = QtWidgets.QWidget()
        v = QtWidgets.QVBoxLayout(side)
        open_btn = QtWidgets.QPushButton("IR-Spektrum öffnen (CSV, JCAMP) …")
        open_btn.clicked.connect(self.open_dialog)
        v.addWidget(open_btn)
        self.name = QtWidgets.QLabel()
        self.name.setWordWrap(True)
        v.addWidget(self.name)
        f = QtWidgets.QFormLayout()
        self.formula = QtWidgets.QLineEdit(placeholderText="z. B. C8H8O (optional)")
        self.atr = QtWidgets.QCheckBox("ATR-Korrektur")
        self.base = QtWidgets.QCheckBox("Basislinie (Gummiband)")
        self.trans = QtWidgets.QCheckBox("Als Transmission anzeigen")
        self.trans.setChecked(True)
        self.trans.toggled.connect(self.redraw)
        self.prom = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0.01, maximum=0.5, singleStep=0.01, value=0.05)
        f.addRow("Summenformel", self.formula)
        f.addRow("Mindest-Prominenz", self.prom)
        f.addRow(self.atr)
        f.addRow(self.base)
        f.addRow(self.trans)
        v.addLayout(f)
        run = QtWidgets.QPushButton("Analysieren")
        run.clicked.connect(self.analyse)
        v.addWidget(run)
        v.addWidget(QtWidgets.QLabel("Funktionelle Gruppen (Modell aus 7209 NIST-Spektren):"))
        self.groups = _table(["Gruppe", "p", "Belegbanden (cm⁻¹)"])
        v.addWidget(self.groups)
        v.addWidget(QtWidgets.QLabel("Peaks:"))
        self.peaks = _table(["cm⁻¹", "Int.", "Form", "wahrscheinlichste Zuordnung"])
        v.addWidget(self.peaks)
        self.notes = QtWidgets.QLabel()
        self.notes.setWordWrap(True)
        v.addWidget(self.notes)

        split = QtWidgets.QSplitter()
        split.addWidget(self.plot)
        split.addWidget(side)
        split.setSizes([1000, 500])
        QtWidgets.QHBoxLayout(self).addWidget(split)

    def open_dialog(self) -> None:
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "IR-Spektrum öffnen", "",
                                                     "IR-Spektren (*.csv *.txt *.dpt *.jdx *.dx *.jcamp);;Alle (*)")
        if f:
            self.open_path(Path(f))

    def open_path(self, path: Path) -> None:
        self.path, self.res = path, None
        self.name.setText(f"<b>{path.name}</b>")
        self.redraw(autorange=True)

    def _load(self):
        try:
            return irlib.load(str(self.path), baseline=self.base.isChecked(), atr=self.atr.isChecked())
        except (Exception, SystemExit) as e:  # ir.py beendet sich bei zu wenigen Punkten mit sys.exit
            QtWidgets.QMessageBox.warning(self, "Datei nicht lesbar", f"{self.path.name}: {e}")
            self.path = None
            return None

    def redraw(self, autorange: bool = False) -> None:
        for t in self._labels:
            self.plot.removeItem(t)
        self._labels = []
        if not self.path:
            return
        data = self._load()
        if data is None:
            return
        xs, ys, _ = data
        tr = self.trans.isChecked()
        y = [100 * (1 - v) for v in ys] if tr else ys  # normierte Absorbanz → „Transmission“ (Peaks nach unten)
        self.plot.setLabel("left", "T (normiert, %)" if tr else "A (normiert)")
        self.curve.setData(xs, y)
        if autorange:
            self.vb.autoRange()
        for p in (self.res or {}).get("peaks", []):
            best = p["candidates"][0]["group"] if p["candidates"] else ""
            t = pg.TextItem(f"{p['cm-1']}" + (f"\n{best}" if best and p["rel_int"] > 0.2 else ""),
                            color=RED, angle=90 if not tr else -90, anchor=(0, 0.5))
            t.setPos(p["cm-1"], 100 * (1 - p["rel_int"]) - 2 if tr else p["rel_int"] + 0.02)
            self.plot.addItem(t, ignoreBounds=True)
            self._labels.append(t)

    def analyse(self) -> None:
        if not self.path:
            return
        formula = self.formula.text().strip() or None
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        try:
            self.res = irlib.analyze(str(self.path), self.prom.value(), formula,
                                     baseline=self.base.isChecked(), atr=self.atr.isChecked())
        except (Exception, SystemExit) as e:
            QtWidgets.QMessageBox.warning(self, "Analyse fehlgeschlagen", str(e))
            return
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        r = self.res
        _fill(self.groups, [[g["group"], f"{g['p']:.2f}", ", ".join(f"{e['cm-1']} ({e['band']})" for e in g["evidence"])]
                            for g in r["groups"] if g["p"] >= 0.2])
        _fill(self.peaks, [[str(p["cm-1"]), f"{p['rel_int']:.2f}", p["shape"],
                            p["candidates"][0]["group"] if p["candidates"] else "—"] for p in r["peaks"]])
        extra = r.get("absent", []) + r.get("notes", [])
        if "DBE" in r:
            extra.insert(0, f"Doppelbindungsäquivalente (DBE): {r['DBE']:g}")
        self.notes.setText("<br>".join(f"• {n}" for n in extra))
        self.redraw()
