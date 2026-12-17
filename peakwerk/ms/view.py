"""MS-Modul: exakte Masse und HRMS-Zeile, Isotopenmuster, Summenformelsuche, Massenspektrum (CSV) anzeigen."""

from __future__ import annotations

import html
import warnings
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from .. import chem, ui
from ..nmr.view import BLUE, _fill, _table
from ..plot import make_plot
from . import core

ORANGE = "#e67e22"


class MsView(QtWidgets.QWidget):
    title = "MS"

    def __init__(self) -> None:
        super().__init__()
        self.path: Path | None = None
        self.x = self.y = np.zeros(0)
        self.peaks: list[tuple[float, float]] = []
        self.cands: list[core.Candidate] = []

        self.plot, self.vb = make_plot("m/z")
        self.vb.invertX(False)
        self.vb.fit_y = self._fit_y
        self.curve = self.plot.plot([], [], pen=pg.mkPen(BLUE, width=1.2))
        self.sticks = pg.BarGraphItem(x=[], height=[], width=0.02, brush=ORANGE, pen=pg.mkPen(ORANGE))
        self.plot.addItem(self.sticks)

        self.name = QtWidgets.QLabel("Kein Spektrum geladen – Berechnung geht auch ohne.")
        self.name.setObjectName("infoCard")
        self.name.setWordWrap(True)
        self.formula = QtWidgets.QLineEdit(placeholderText="Summenformel oder SMILES, z. B. C13H18O2")
        self.adduct = QtWidgets.QComboBox()
        self.adduct.addItems([a[0] for a in core.ADDUCTS])
        self.adduct.setCurrentText("[M+Na]+")
        self.method = QtWidgets.QComboBox(editable=True)
        self.method.addItems(["ESI", "APCI", "EI", "MALDI", "FD", "CI"])
        self.found = QtWidgets.QLineEdit(placeholderText="gemessen, z. B. 229.1201")
        self.result = ui.muted("")
        self.result.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        for w in (self.formula, self.found):
            w.editingFinished.connect(self.calculate)
        self.adduct.currentIndexChanged.connect(lambda _: self.calculate())
        self.method.currentTextChanged.connect(lambda _: self.calculate())
        calc = QtWidgets.QFormLayout()
        calc.addRow("Formel", self.formula)
        calc.addRow("Ion", self.adduct)
        calc.addRow("Methode", self.method)
        calc.addRow("m/z gef.", self.found)
        calc.addRow(self.result)
        calc.addRow(ui.button("HRMS-Zeile kopieren", lambda: QtWidgets.QApplication.clipboard().setText(
            self.line())))

        self.elements = QtWidgets.QLineEdit("CHNO")
        self.elements.setToolTip("Erlaubte Elemente, z. B. CHNOS, CHNOClBr, CHNOPSF")
        self.tol = QtWidgets.QDoubleSpinBox(decimals=1, minimum=0.1, maximum=50, value=5.0, suffix=" ppm")
        srch = QtWidgets.QFormLayout()
        srch.addRow("Elemente", self.elements)
        srch.addRow("Toleranz", self.tol)
        srch.addRow(ui.button("Summenformel suchen", self.search, "Formeln des neutralen M für das gemessene m/z "
                              "und das gewählte Ion; mit Spektrum auch nach Isotopenmuster sortiert", primary=True))

        # Elementaranalyse (nutzt dieselbe Formel)
        self.solvate = QtWidgets.QLineEdit(placeholderText="Solvat, z. B. 0.5 H2O (optional)")
        self.ea = {e: QtWidgets.QLineEdit(placeholderText="gef. %") for e in core.EA_ELEMENTS}
        self.ea_result = ui.muted("")
        ea = QtWidgets.QFormLayout()
        ea.addRow("Solvat", self.solvate)
        for e, w in self.ea.items():
            ea.addRow(e, w)
            w.editingFinished.connect(self.calc_ea)
        self.solvate.editingFinished.connect(self.calc_ea)
        self.formula.editingFinished.connect(self.calc_ea)
        ea.addRow(self.ea_result)
        ea.addRow(ui.button("EA-Zeile kopieren", lambda: QtWidgets.QApplication.clipboard().setText(self.ea_line())))

        side = ui.inspector(
            ui.column(ui.button("Massenspektrum öffnen …", self.open_dialog, "CSV/TXT, mzML, mzXML, MGF, JCAMP, CDF", primary=True),
                      self.name),
            ui.Section("Exakte Masse & HRMS", calc),
            ui.Section("Summenformel aus m/z", srch),
            ui.Section("Elementaranalyse (CHNS)", ea, open_=False))

        self.cand_t = _table(["Summenformel (M)", "Ion m/z", "Δ ppm", "DBE", "Isotopenmuster"])
        self.cand_t.cellDoubleClicked.connect(self._take_candidate)
        self.tol.valueChanged.connect(self.calculate)
        for signal in (self.tol.valueChanged, self.adduct.currentIndexChanged,
                       self.found.textChanged, self.elements.textChanged):
            signal.connect(self._clear_candidates)
        self.peak_t = _table(["m/z", "Int. %"])
        self.peak_t.cellDoubleClicked.connect(self._take_peak)
        self.iso_t = _table(["m/z", "rel. %"])
        self.results = QtWidgets.QTabWidget()
        self.results.setDocumentMode(True)
        self.results.setObjectName("bottomTabs")
        self.results.addTab(ui.column(ui.muted("Doppelklick übernimmt die Formel."), self.cand_t,
                                      margins=(0, 6, 0, 0)), "Kandidaten")
        self.results.addTab(ui.column(self.iso_t, margins=(0, 6, 0, 0)), "Isotopenmuster")
        self.results.addTab(ui.column(ui.muted("Doppelklick übernimmt m/z als gemessenen Wert."), self.peak_t,
                                      margins=(0, 6, 0, 0)), "Peaks")

        vsplit = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        vsplit.addWidget(self.plot)
        self.metrics = ui.Metrics()
        vsplit.addWidget(ui.column(self.metrics, self.results, margins=(0, 6, 0, 0)))
        vsplit.setSizes([540, 340])
        split = QtWidgets.QSplitter()
        split.addWidget(vsplit)
        split.addWidget(side)
        split.setStretchFactor(0, 1)
        split.setSizes([1000, 310])  # sonst bleibt rechts neben der festen Seitenleiste ein leerer Streifen
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(8, 6, 0, 0)
        lay.addWidget(split)

    # ------------------------------------------------------------ Daten

    def open_dialog(self) -> None:
        start = ui.settings().value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Massenspektrum öffnen", start,
                                                     "Massenspektren (*.csv *.txt *.xy *.mzXML *.mzML *.gz *.mgf *.jdx *.dx *.cdf);;Alle (*)")
        if f:
            self.open_path(Path(f))

    def open_path(self, path: Path) -> None:
        try:
            with warnings.catch_warnings(record=True) as notes:  # z. B. MGF mit mehreren Spektren
                warnings.simplefilter("always")
                self.x, self.y = core.read_spectrum(path)
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, "MS", str(e))
            return
        self._clear_candidates()
        self.path = path
        top = float(self.y.max()) or 1.0
        self.peaks = core.pick(self.x, self.y)
        self.name.setText(f"<b>{ui.breakable(path.name)}</b><br>{len(self.x)} Punkte, "
                          f"{'Strichspektrum' if core.is_centroid(self.x) else 'Profil'}, {len(self.peaks)} Peaks"
                          + "".join(f"<br>{html.escape(str(n.message))}" for n in notes))
        _fill(self.peak_t, [[f"{m:.4f}", f"{100 * i / top:.1f}"] for m, i in sorted(self.peaks, key=lambda p: -p[1])])
        if core.is_centroid(self.x):
            self.curve.setData([], [])
            self._stick(self.x, self.y, BLUE, own=True)
        else:
            self.curve.setData(self.x, self.y)
        if not self.found.text() and self.peaks:
            self.found.setText(f"{max(self.peaks, key=lambda p: p[1])[0]:.4f}")
        self.vb.autoRange()
        self.calculate()

    def _stick(self, x, h, color: str, own: bool = False) -> None:
        if own:  # Strichspektrum selbst als Balken, das berechnete Muster kommt dann als zweites Element dazu
            if not hasattr(self, "own_sticks"):
                self.own_sticks = pg.BarGraphItem(x=[], height=[], width=0.02, brush=color, pen=pg.mkPen(color))
                self.plot.addItem(self.own_sticks)
            self.own_sticks.setOpts(x=x, height=h)
        else:
            self.sticks.setOpts(x=x, height=h)

    def _fit_y(self) -> None:
        (a, b), _ = self.vb.viewRange()
        tops = [float(self.y[(self.x >= a) & (self.x <= b)].max(initial=0))] if len(self.x) else []
        tops.append(max(self.sticks.opts.get("height", []) or [0]))
        self.vb.setYRange(0, (max(tops) or 1.0) * 1.1, padding=0)

    # ------------------------------------------------------------ Rechnen

    def _formula(self) -> dict[str, int] | None:
        t = self.formula.text().strip()
        if not t:
            return None
        try:
            return core.parse_formula(t)
        except ValueError:
            return core.parse_formula(chem.formula(chem.parse_smiles(t)))  # kein Formeltext → als SMILES lesen

    def _found(self) -> float | None:
        try:
            value = float(self.found.text().replace(",", "."))
            return value if np.isfinite(value) and value > 0 else None
        except ValueError:
            return None

    def calculate(self) -> None:
        try:
            f = self._formula()
            if f is None:
                self.result.setText("")
                self.metrics.set([])
                self.sticks.setOpts(x=[], height=[])
                return
            name = self.adduct.currentText()
            calc = core.mz(f, name)
        except (ValueError, KeyError) as e:
            self.result.setText(f"<span style='color:#c0392b'>{e}</span>")
            self.metrics.set([])
            return
        found = self._found()
        txt = f"M = {core.hill(f)}, {core.mass(f):.4f} (DBE {core.dbe(f):g})<br>{name}: <b>{calc:.4f}</b>"
        tiles = [("Summenformel", core.hill(f)), ("M (monoisotop)", f"{core.mass(f):.4f}"), ("DBE", f"{core.dbe(f):g}"),
                 (f"{name} ber.", f"{calc:.4f}")]
        if found:
            d = core.ppm(found, calc)
            ok = "#1e8449" if abs(d) <= self.tol.value() else "#c0392b"
            txt += f"<br>gefunden {found:.4f}: <b style='color:{ok}'>{d:+.1f} ppm</b>"
            tiles += [("gefunden", f"{found:.4f}"), ("Abweichung", f"{d:+.1f} ppm", ok)]
        elif self.found.text().strip():
            txt += "<br>Ungültiges m/z. Bitte eine positive, endliche Zahl eingeben."
        self.result.setText(txt)
        self.metrics.set(tiles)
        pat = core.isotope_pattern(f, name, min_rel=1e-3)
        _fill(self.iso_t, [[f"{m:.4f}", f"{100 * p:.1f}"] for m, p in pat])
        scale = max((i for m, i in self.peaks if abs(m - calc) < 0.05), default=float(self.y.max()) if len(self.y) else 1.0)
        self.sticks.setOpts(x=[m for m, _ in pat], height=[p * scale for _, p in pat])
        if not len(self.x):
            self.vb.setXRange(calc - 2, calc + 4, padding=0)
            self._fit_y()

    def line(self) -> str:
        try:
            f = self._formula()
            return core.hrms_line(f, self.adduct.currentText(), self._found(), self.method.currentText()) if f else ""
        except (ValueError, KeyError):
            return ""  # Formel/SMILES nicht lesbar: Meldung steht schon im Ergebnisfeld

    def _ea_found(self) -> dict[str, float]:
        out = {}
        for e, w in self.ea.items():
            try:
                out[e] = float(w.text().replace(",", "."))
            except ValueError:
                pass  # leer = nicht gemessen
        return out

    def calc_ea(self) -> None:
        try:
            f = self._formula()
            if f is None:
                self.ea_result.setText("")
                return
            calc = core.composition(core.with_solvate(f, self.solvate.text()))
            chk = core.ea_check(f, self._ea_found(), self.solvate.text())
        except (ValueError, KeyError) as e:
            self.ea_result.setText(f"<span style='color:#c0392b'>{e}</span>")
            return
        rows = []
        for e in core.EA_ELEMENTS:
            if e in chk:
                c, d, ok = chk[e]
                rows.append(f"{e} {c:.2f} → <b style='color:{'#1e8449' if ok else '#c0392b'}'>{d:+.2f}</b>")
            elif calc.get(e):
                rows.append(f"{e} {calc[e]:.2f}")
        self.ea_result.setText("berechnet → Abweichung (± 0,4):<br>" + ", ".join(rows))

    def ea_line(self) -> str:
        try:
            f = self._formula()
            return core.ea_line(f, self._ea_found(), self.solvate.text()) if f else ""
        except (ValueError, KeyError):
            return ""

    def write_pdf(self, path: Path) -> None:
        """PDF-Bericht (A4): Spektrum, HRMS-Zeile, Elementaranalyse, Isotopenmuster, Kandidaten, stärkste Peaks."""
        import html

        line = self.line()
        ea = self.ea_line() if self._ea_found() else ""
        ui.write_pdf(path, self.plot, "".join([
            f"<h3>Experimentalteil</h3><p>{html.escape(line)}</p>" if line else "",
            f"<h3>Elementaranalyse</h3><p>{html.escape(ea)}</p>" if ea else "",
            "<h3>Isotopenmuster (berechnet)</h3>" + ui.html_table(self.iso_t) if self.iso_t.rowCount() else "",
            f"<h3>Summenformel-Kandidaten ({html.escape(self.elements.text())}, ± {self.tol.value():g} ppm)</h3>"
            + ui.html_table(self.cand_t, 15) if self.cand_t.rowCount() else "",
            "<h3>Stärkste Peaks</h3>" + ui.html_table(self.peak_t, 20) if self.peak_t.rowCount() else "",
        ]), self.path.name if self.path else "Massenspektrometrie")

    def search(self) -> list[core.Candidate]:
        found = self._found()
        if not found:
            QtWidgets.QMessageBox.information(self, "Summenformel", "Zuerst das gemessene m/z eintragen.")
            return []
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        try:
            self.cands = core.search(found, self.adduct.currentText(), self.tol.value(), self.elements.text() or "CHNO",
                                     observed=self.peaks or None)
        except (ValueError, KeyError) as e:
            QtWidgets.QMessageBox.warning(self, "Summenformel", str(e))
            return []
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        _fill(self.cand_t, [[c.text, f"{c.mz:.4f}", f"{c.ppm:+.1f}", f"{c.dbe:g}",
                             "" if c.iso is None else f"{100 * c.iso:.1f} % Abw."] for c in self.cands])
        self.results.setCurrentIndex(0)
        return self.cands

    def _clear_candidates(self) -> None:
        self.cands = []
        self.cand_t.setRowCount(0)

    def _take_candidate(self, row: int, _col: int = 0) -> None:
        self.formula.setText(self.cands[row].text)
        self.calculate()

    def _take_peak(self, row: int, _col: int = 0) -> None:
        self.found.setText(self.peak_t.item(row, 0).text())
        self.calculate()

    # ------------------------------------------------------------ Auswertung speichern

    def state(self) -> dict:
        return {"path": str(self.path) if self.path else None, "formula": self.formula.text(),
                "adduct": self.adduct.currentText(), "method": self.method.currentText(), "found": self.found.text(),
                "elements": self.elements.text(), "tol": self.tol.value(), "solvate": self.solvate.text(),
                "ea": {e: w.text() for e, w in self.ea.items()}}

    def restore(self, s: dict, path: Path | None) -> None:
        self.formula.setText(s.get("formula", ""))
        self.adduct.setCurrentText(s.get("adduct", "[M+Na]+"))
        self.method.setCurrentText(s.get("method", "ESI"))
        self.found.setText(s.get("found", ""))
        self.elements.setText(s.get("elements", "CHNO"))
        self.tol.setValue(s.get("tol", 5.0))
        self.solvate.setText(s.get("solvate", ""))
        for e, w in self.ea.items():
            w.setText(s.get("ea", {}).get(e, ""))
        self.calc_ea()
        if path:
            self.open_path(path)
        self.calculate()
