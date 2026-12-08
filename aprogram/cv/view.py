"""CV-Modul: Cyclovoltammogramm anzeigen, Redoxpaare (E1/2, ΔEp, ipc/ipa), Fc/Fc⁺-Bezug, HOMO/LUMO, PDF."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from .. import ui
from ..nmr.view import BLUE, PEAK_C, _fill, _table
from ..plot import make_plot
from . import core


class CvView(QtWidgets.QWidget):
    title = "CV"

    def __init__(self) -> None:
        super().__init__()
        self.path: Path | None = None
        self.e = self.i = np.zeros(0)
        self.pk: list[core.Peak] = []
        self.cs: list[core.Couple] = []
        self._items: list[pg.GraphicsObject] = []

        self.plot, self.vb = make_plot("E / V")
        self.vb.invertX(False)
        self.plot.getPlotItem().showAxis("left")
        self.plot.setLabel("left", "I")
        self.curve = self.plot.plot([], [], pen=pg.mkPen("#b8c4d6", width=1))  # alle Zyklen blass
        self.cycle_curve = self.plot.plot([], [], pen=pg.mkPen(BLUE, width=1.5))

        self.name = QtWidgets.QLabel("Kein Voltammogramm geladen.")
        self.name.setObjectName("infoCard")
        self.name.setWordWrap(True)
        self.conditions = QtWidgets.QLineEdit(placeholderText="z. B. 0.1 M nBu4NPF6, CH2Cl2")
        self.rate = QtWidgets.QDoubleSpinBox(decimals=0, minimum=1, maximum=100000, value=100, suffix=" mV/s")
        self.cycle = QtWidgets.QSpinBox(minimum=1, maximum=100, value=1)
        self.cycle.setToolTip("Ausgewerteter Zyklus (Hin- und Rücklauf)")
        self.rel = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0.01, maximum=0.9, singleStep=0.01, value=0.1)
        self.rel.setToolTip("Mindesthöhe eines Peaks (Anteil des gesamten Strombereichs)")
        self.ref = QtWidgets.QDoubleSpinBox(decimals=3, minimum=-5, maximum=5, singleStep=0.01, value=0.0, suffix=" V")
        self.ref.setToolTip("E1/2 von Ferrocen im selben Aufbau; 0 = Potentiale wie gemessen")
        self.ref_name = QtWidgets.QComboBox(editable=True)
        self.ref_name.addItems(["Fc/Fc⁺", "Ag/AgCl", "SCE", "Ag/Ag⁺", "NHE"])
        self.offset = QtWidgets.QDoubleSpinBox(decimals=2, minimum=4.0, maximum=5.5, singleStep=0.1, value=4.8,
                                               suffix=" eV")
        self.offset.setToolTip("Energieniveau von Fc/Fc⁺ gegen Vakuum (4,8 eV üblich, auch 5,1 eV)")
        for w in (self.rate, self.rel, self.ref, self.offset):
            w.valueChanged.connect(lambda _: self.analyse())
        self.cycle.valueChanged.connect(lambda _: self.analyse())
        self.conditions.editingFinished.connect(self.analyse)
        self.ref_name.currentTextChanged.connect(lambda _: self.analyse())
        f = QtWidgets.QFormLayout()
        f.addRow("Bedingungen", self.conditions)
        f.addRow("Vorschub", self.rate)
        f.addRow("Zyklus", self.cycle)
        f.addRow("Peakhöhe", self.rel)
        g = QtWidgets.QFormLayout()
        g.addRow("E1/2 (Fc)", self.ref)
        g.addRow("Bezug", self.ref_name)
        g.addRow(ui.button("Gewähltes Paar ist Ferrocen", self._pair_as_ref,
                           "Internes Ferrocen: E1/2 des markierten Paars als Bezug (0 V vs Fc/Fc⁺)"))
        g.addRow("Fc-Niveau", self.offset)
        side = ui.inspector(
            ui.column(ui.button("Voltammogramm öffnen …", self.open_dialog,
                                "CSV/TXT: Potential, Strom (Spalten über die Kopfzeile; mV wird erkannt)",
                                primary=True), self.name),
            ui.Section("Messung", f), ui.Section("Bezugselektrode & Niveaus", g))

        self.table = _table(["Epa / V", "Epc / V", "E1/2 / V", "ΔEp / mV", "ipc/ipa", "Art"])
        self.info = ui.muted("")
        self.info.setWordWrap(True)
        self.line_edit = QtWidgets.QLineEdit(readOnly=True)
        self.line_edit.setMinimumWidth(500)
        bottom = ui.column(self.table, self.info, ui.row(self.line_edit, ui.button(
            "Kopieren", lambda: QtWidgets.QApplication.clipboard().setText(self.exp_line())), stretch_last=False),
            margins=(0, 6, 0, 0))
        vsplit = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        vsplit.addWidget(self.plot)
        vsplit.addWidget(bottom)
        vsplit.setSizes([560, 260])
        split = QtWidgets.QSplitter()
        split.addWidget(vsplit)
        split.addWidget(side)
        split.setStretchFactor(0, 1)
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(8, 6, 0, 0)
        lay.addWidget(split)

    def open_dialog(self) -> None:
        start = QtCore.QSettings("aprogram", "aprogram").value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Voltammogramm öffnen", start,
                                                     "Voltammogramm (*.csv *.txt *.dat *.asc);;Alle (*)")
        if f:
            self.open_path(Path(f))

    def open_path(self, path: Path) -> None:
        try:
            self.e, self.i = core.load(path)
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, "CV", str(e))
            return
        self.path = path
        n = max(1, len(core.sweeps(self.e)) // 2)
        self.name.setText(f"<b>{path.name}</b><br>{self.e.min():.2f} bis {self.e.max():.2f} V, {n} Zyklus/Zyklen")
        self.cycle.setMaximum(n)
        self.curve.setData(self.e, self.i)
        self.analyse()
        self.vb.autoRange(padding=0.1)  # Platz für die Peakbeschriftungen

    def _pair_as_ref(self) -> None:
        r = self.table.currentRow()
        if 0 <= r < len(self.cs) and self.cs[r].e_half is not None:
            self.ref_name.setCurrentText("Fc/Fc⁺")
            self.ref.setValue(self.cs[r].e_half)
        else:
            QtWidgets.QMessageBox.information(self, "CV", "Zuerst ein reversibles Paar in der Tabelle markieren.")

    def analyse(self) -> None:
        for it in self._items:
            self.plot.removeItem(it)
        self._items = []
        if not len(self.e):
            return
        sw = core.sweeps(self.e)
        k = 2 * (self.cycle.value() - 1)
        sel = sw[k:k + 2] or sw[:2]
        idx = np.r_[sel[0].start:sel[-1].stop]
        self.cycle_curve.setData(self.e[idx], self.i[idx])
        self.pk = core.peaks(self.e, self.i, self.rel.value(), self.cycle.value())
        self.cs = core.couples(self.pk)
        ref = self.ref.value()
        v = lambda x: "–" if x is None else f"{round(x - ref, 3) + 0.0:.3f}"  # noqa: E731 – kein „-0.000“
        _fill(self.table, [[v(c.epa), v(c.epc), v(c.e_half), "–" if c.dep_mv is None else f"{c.dep_mv:.0f}",
                            "–" if c.ratio is None else f"{c.ratio:.2f}", c.kind] for c in self.cs])
        for p in self.pk:
            t = pg.TextItem(f"{p.e - ref:.2f}", color=PEAK_C, anchor=(0.5, 1.3) if p.anodic else (0.5, -0.3))
            seg = [s for s in sel if (self.e[s][-1] > self.e[s][0]) == p.anodic]
            if seg:
                es, cur = self.e[seg[0]], self.i[seg[0]]
                t.setPos(p.e, float(cur[int(np.argmin(np.abs(es - p.e)))]))
            self.plot.addItem(t)
            self._items.append(t)
        homo, lumo = core.frontier(self.pk, self.offset.value(), ref)
        info = []
        if self.ref_name.currentText().startswith("Fc"):
            if homo is not None:
                info.append(f"E_HOMO ≈ {homo:.2f} eV (Oxidationsonset)")
            if lumo is not None:
                info.append(f"E_LUMO ≈ {lumo:.2f} eV (Reduktionsonset)")
            if homo is not None and lumo is not None:
                info.append(f"elektrochemische Bandlücke {lumo - homo:.2f} eV")
        else:
            info.append("HOMO/LUMO erst mit Bezug Fc/Fc⁺")
        self.info.setText("; ".join(info) + ".")
        self.line_edit.setText(self.exp_line())

    def exp_line(self) -> str:
        return core.exp_line(self.cs, self.ref.value(), self.ref_name.currentText().strip(), self.conditions.text(),
                             self.rate.value())

    def write_pdf(self, path: Path) -> None:
        import html

        ui.write_pdf(path, self.plot, "".join([
            f"<h3>Experimentalteil</h3><p>{html.escape(self.exp_line())}</p>" if self.cs else "",
            f"<p>{html.escape(self.info.text())}</p>",
            "<h3>Redoxpaare</h3>" + ui.html_table(self.table) if self.table.rowCount() else "",
        ]), self.path.name if self.path else "CV")

    def state(self) -> dict:
        return {"path": str(self.path) if self.path else None, "conditions": self.conditions.text(),
                "rate": self.rate.value(), "cycle": self.cycle.value(), "rel": self.rel.value(),
                "ref": self.ref.value(), "ref_name": self.ref_name.currentText(), "offset": self.offset.value()}

    def restore(self, s: dict, path: Path | None) -> None:
        for w, k, d in ((self.rate, "rate", 100.0), (self.rel, "rel", 0.1), (self.ref, "ref", 0.0),
                        (self.offset, "offset", 4.8)):
            w.blockSignals(True)
            w.setValue(s.get(k, d))
            w.blockSignals(False)
        self.conditions.setText(s.get("conditions", ""))
        self.ref_name.blockSignals(True)
        self.ref_name.setCurrentText(s.get("ref_name", "Fc/Fc⁺"))
        self.ref_name.blockSignals(False)
        if path:
            self.open_path(path)
            self.cycle.setValue(s.get("cycle", 1))
        self.analyse()
