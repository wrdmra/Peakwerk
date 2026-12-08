"""Fluoreszenz-Modul: Emissionsspektrum (CSV/TXT), Maxima, Stokes-Verschiebung, relative Quantenausbeute, PDF."""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from .. import ui
from ..nmr.view import BLUE, PEAK_C, _fill, _table
from ..plot import make_plot
from ..uv import core as uvc
from . import core

REF_C = "#d9822b"


class PlView(QtWidgets.QWidget):
    title = "Fluoreszenz"

    def __init__(self) -> None:
        super().__init__()
        self.path: Path | None = None
        self.ref_path: Path | None = None
        self.x = self.y = np.zeros(0)
        self.ref_xy: tuple[np.ndarray, np.ndarray] | None = None
        self.ex_path: Path | None = None
        self.ex_xy: tuple[np.ndarray, np.ndarray] | None = None
        self.ex: list[uvc.Band] = []
        self.lm_data: dict = {"rows": [], "a": 5.0}  # Lippert-Mataga: (Lösungsmittel, λabs, λem) je Messung
        self.em: list[uvc.Band] = []
        self.phi: float | None = None
        self.absorption: Callable[[], tuple[np.ndarray, np.ndarray] | None] = lambda: None  # setzt das Hauptfenster
        self._marks: list[pg.GraphicsObject] = []

        self.plot, self.vb = make_plot("λ / nm")
        self.vb.invertX(False)
        self.plot.getPlotItem().showAxis("left")
        self.plot.setLabel("left", "Emission (normiert)")
        self.curve = self.plot.plot([], [], pen=pg.mkPen(BLUE, width=1.4))
        self.ref_curve = self.plot.plot([], [], pen=pg.mkPen(REF_C, width=1, style=QtCore.Qt.PenStyle.DashLine))
        self.abs_curve = self.plot.plot([], [], pen=pg.mkPen("#888888", width=1))
        self.ex_curve = self.plot.plot([], [], pen=pg.mkPen("#2a9d5c", width=1.2, style=QtCore.Qt.PenStyle.DotLine))

        self.name = QtWidgets.QLabel("Kein Emissionsspektrum geladen.")
        self.name.setObjectName("infoCard")
        self.name.setWordWrap(True)
        self.solvent = QtWidgets.QComboBox(editable=True)
        self.solvent.addItems(list(core.REFRACTIVE))
        self.solvent.setCurrentText("MeCN")
        self.n = QtWidgets.QDoubleSpinBox(decimals=3, minimum=1.0, maximum=2.0, singleStep=0.001, value=1.344)
        self.lam_ex = QtWidgets.QDoubleSpinBox(decimals=0, minimum=0, maximum=1500, value=0, suffix=" nm")
        self.lam_ex.setToolTip("Anregungswellenlänge (0 = nicht angeben)")
        self.lo = QtWidgets.QDoubleSpinBox(decimals=0, minimum=0, maximum=1500, value=0, suffix=" nm")
        self.lo.setToolTip("Maxima und Integral erst ab hier (Streulicht der Anregung ausschließen; 0 = λex + 10 nm)")
        self.rel = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0.01, maximum=0.9, singleStep=0.01, value=0.1)
        self.lam_abs = QtWidgets.QDoubleSpinBox(decimals=0, minimum=0, maximum=1500, value=0, suffix=" nm")
        self.lam_abs.setToolTip("Absorptionsmaximum für die Stokes-Verschiebung (0 = keine)")
        self.a = QtWidgets.QDoubleSpinBox(decimals=4, minimum=0, maximum=3, singleStep=0.01, value=0)
        self.a.setToolTip("Extinktion der Probe bei λex (für die Quantenausbeute; ideal ≤ 0,1)")
        f = QtWidgets.QFormLayout()
        f.addRow("Lösungsmittel", self.solvent)
        f.addRow("n", self.n)
        f.addRow("λex", self.lam_ex)
        f.addRow("Auswerten ab", self.lo)
        f.addRow("Prominenz", self.rel)
        f.addRow("λabs", self.lam_abs)
        f.addRow("A(λex)", self.a)
        f.addRow(ui.button("λabs und A(λex) aus UV/Vis-Reiter", self.take_uv,
                           "Längstwellige Bande und Extinktion bei λex aus dem geöffneten UV/Vis-Spektrum"))
        f.addRow(ui.button("Solvatochromie (Lippert-Mataga) …", self.lippert_mataga_dialog,
                           "Stokes-Verschiebung in mehreren Lösungsmitteln gegen Δf → Dipolmomentänderung Δμ"))

        self.standard = QtWidgets.QComboBox()
        self.standard.addItems(["– keine –"] + [f"{s.name} ({s.solvent}), Φ = {s.phi}" for s in core.STANDARDS])
        self.phi_ref = QtWidgets.QDoubleSpinBox(decimals=3, minimum=0, maximum=1, singleStep=0.01, value=0)
        self.n_ref = QtWidgets.QDoubleSpinBox(decimals=3, minimum=1.0, maximum=2.0, singleStep=0.001, value=1.333)
        self.a_ref = QtWidgets.QDoubleSpinBox(decimals=4, minimum=0, maximum=3, singleStep=0.01, value=0)
        self.f_ref = QtWidgets.QDoubleSpinBox(decimals=1, minimum=0, maximum=1e15, value=0)
        self.f_ref.setToolTip("Integrierte Emission des Standards (gleiche Geräteeinstellungen) – oder Spektrum laden")
        self.ref_name = ui.muted("")
        self.ex_name = ui.muted("")
        self.ex_name.setWordWrap(True)
        g = QtWidgets.QFormLayout()
        g.addRow("Standard", self.standard)
        g.addRow("Φ Standard", self.phi_ref)
        g.addRow("n Standard", self.n_ref)
        g.addRow("A Standard", self.a_ref)
        g.addRow("F Standard", self.f_ref)
        g.addRow(ui.button("Emission des Standards laden …", self.open_ref_dialog))
        g.addRow(self.ref_name)
        side = ui.inspector(
            ui.column(ui.button("Emissionsspektrum öffnen …", self.open_dialog, "CSV/TXT: Wellenlänge (nm), Intensität",
                                primary=True), self.name),
            ui.Section("Probe & Auswertung", f), ui.Section("Anregungsspektrum", ui.column(
                ui.button("Anregungsspektrum öffnen …", self.open_ex_dialog,
                          "Bei fester λem gemessenes Anregungsspektrum (CSV/TXT: Wellenlänge, Intensität)"),
                ui.button("λex = stärkstes Anregungsmaximum", self.take_ex), self.ex_name)),
            ui.Section("Quantenausbeute (relativ)", g))

        self.solvent.currentTextChanged.connect(self._solvent)
        self.standard.currentIndexChanged.connect(self._standard)
        for w in (self.n, self.lam_ex, self.lo, self.rel, self.lam_abs, self.a, self.phi_ref, self.n_ref, self.a_ref,
                  self.f_ref):
            w.valueChanged.connect(lambda _: self.analyse())

        self.table = _table(["λem / nm", "I rel. %", "FWHM / nm"])
        self.info = ui.muted("")
        self.info.setWordWrap(True)
        self.swatch = QtWidgets.QLabel()
        self.swatch.setFixedSize(28, 28)
        self.swatch.setToolTip("Emissionsfarbe aus den CIE-Koordinaten (sRGB, volle Helligkeit)")
        self.cie_xy: tuple[float, float] | None = None
        self.line_edit = QtWidgets.QLineEdit(readOnly=True)
        self.line_edit.setMinimumWidth(500)
        bottom = ui.column(self.table, ui.row(self.swatch, self.info, stretch_last=True), ui.row(self.line_edit, ui.button(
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

    # ------------------------------------------------------------ Eingaben

    def _ask(self, title: str) -> Path | None:
        start = QtCore.QSettings("aprogram", "aprogram").value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, title, start, "Spektrum (*.csv *.txt *.dat *.asc);;Alle (*)")
        return Path(f) if f else None

    def open_dialog(self) -> None:
        if p := self._ask("Emissionsspektrum öffnen"):
            self.open_path(p)

    def open_ref_dialog(self) -> None:
        if p := self._ask("Emission des Standards laden"):
            self.set_reference(p)

    def open_ex_dialog(self) -> None:
        if p := self._ask("Anregungsspektrum öffnen"):
            self.set_excitation(p)

    def set_excitation(self, path: Path | None) -> None:
        self.ex_path, self.ex_xy = path, None
        if path:
            try:
                self.ex_xy = core.load(path)
            except (OSError, ValueError) as e:
                QtWidgets.QMessageBox.warning(self, "Anregungsspektrum", str(e))
                self.ex_path = None
        self.analyse()

    def take_ex(self) -> None:
        if self.ex:
            self.lam_ex.setValue(max(self.ex, key=lambda b: b.a).nm)

    def open_path(self, path: Path) -> None:
        try:
            self.x, self.y = core.load(path)
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, "Fluoreszenz", str(e))
            return
        self.path = path
        self.name.setText(f"<b>{path.name}</b><br>{self.x.min():.0f}–{self.x.max():.0f} nm, {len(self.x)} Punkte")
        self.analyse()
        self.vb.autoRange()

    def set_reference(self, path: Path | None) -> None:
        self.ref_path, self.ref_xy = path, None
        if path:
            try:
                self.ref_xy = core.load(path)
            except (OSError, ValueError) as e:
                QtWidgets.QMessageBox.warning(self, "Fluoreszenz-Standard", str(e))
                self.ref_path = None
        self.ref_name.setText(self.ref_path.name if self.ref_path else "")
        self.analyse()

    def _solvent(self, name: str) -> None:
        if name in core.REFRACTIVE:
            self.n.setValue(core.REFRACTIVE[name])

    def _standard(self, i: int) -> None:
        if i > 0:
            s = core.STANDARDS[i - 1]
            self.phi_ref.setValue(s.phi)
            self.n_ref.setValue(s.n)

    def take_uv(self) -> None:
        xy = self.absorption()
        if xy is None:
            QtWidgets.QMessageBox.information(self, "Fluoreszenz", "Im UV/Vis-Reiter ist kein Spektrum geöffnet.")
            return
        x, y = xy
        b = uvc.bands(x, y)
        if b:
            self.lam_abs.setValue(b[-1].nm)  # längstwellige Bande: S0→S1
        if self.lam_ex.value() and x.min() <= self.lam_ex.value() <= x.max():
            self.a.setValue(float(np.interp(self.lam_ex.value(), x, y)))

    # ------------------------------------------------------------ Auswertung

    def _start(self) -> float:
        return self.lo.value() or (self.lam_ex.value() + 10 if self.lam_ex.value() else 0.0)

    def analyse(self) -> None:
        for it in self._marks:
            self.plot.removeItem(it)
        self._marks = []
        if not len(self.x):
            return
        lo = self._start()
        top = float(self.y[self.x >= lo].max()) if (self.x >= lo).any() else float(self.y.max())
        self.curve.setData(self.x, self.y / (top or 1))
        self.em = core.maxima(self.x, self.y, lo, self.rel.value())
        _fill(self.table, [[f"{b.nm:.1f}", f"{100 * b.a / top:.0f}",
                            "–" if (w := core.fwhm(self.x, self.y, b.nm)) is None else f"{w:.0f}"] for b in self.em])
        for b in self.em:
            t = pg.TextItem(f"{b.nm:.0f}", color=PEAK_C, anchor=(0.5, 1.2))
            t.setPos(b.nm, b.a / top)
            self.plot.addItem(t)
            self._marks.append(t)
        f = core.integral(self.x, self.y, lo)
        if self.ref_xy is not None:
            rx, ry = self.ref_xy
            self.f_ref.blockSignals(True)
            self.f_ref.setValue(core.integral(rx, ry, lo))
            self.f_ref.blockSignals(False)
            self.ref_curve.setData(rx, ry / (ry[rx >= lo].max() if (rx >= lo).any() else ry.max() or 1))  # nur die Form
        else:
            self.ref_curve.setData([], [])
        xy = self.absorption()
        if xy is not None:
            m = (xy[0] >= self.x.min()) & (xy[0] <= self.x.max())
            ax, ay = xy[0][m], xy[1][m]
            self.abs_curve.setData(ax, ay / (ay.max() or 1) if len(ay) else ay)
        else:
            self.abs_curve.setData([], [])
        self._excitation(xy)
        ok = all(v > 0 for v in (self.a.value(), self.a_ref.value(), self.f_ref.value(), self.phi_ref.value(), f))
        self.phi = core.quantum_yield(f, self.a.value(), self.n.value(), self.f_ref.value(), self.a_ref.value(),
                                      self.n_ref.value(), self.phi_ref.value()) if ok else None
        info = [f"Integrierte Emission ab {lo:.0f} nm: {f:.4g}"]
        if self._stokes() is not None:
            info.append(f"Stokes-Verschiebung {self._stokes():.0f} cm⁻¹ (λabs {self.lam_abs.value():.0f} nm)")
        info.append(f"ΦF = {self.phi:.3f}" if self.phi is not None else
                    "ΦF: A(λex), Standard, A und F des Standards eintragen")
        self.cie_xy = core.cie(self.x, self.y) if self.em else None
        if self.cie_xy:
            info.append("CIE 1931 (x, y) = ({:.3f}, {:.3f})".format(*self.cie_xy))
            self.swatch.setStyleSheet(f"background: {core.srgb(*self.cie_xy)}; border: 1px solid #8a94a6;")
        self.swatch.setVisible(self.cie_xy is not None)
        if max(self.a.value(), self.a_ref.value()) > 0.1:
            info.append("Achtung: A > 0,1 – Innerer-Filter-Effekt, verdünnen")
        self.info.setText(". ".join(info) + ".")
        self.line_edit.setText(self.exp_line())

    def _excitation(self, absorption: tuple[np.ndarray, np.ndarray] | None) -> None:
        self.ex = []
        if self.ex_xy is None:
            self.ex_curve.setData([], [])
            self.ex_name.setText("")
            return
        ex_x, ex_y = self.ex_xy
        self.ex_curve.setData(ex_x, ex_y / (ex_y.max() or 1))
        self.ex = core.maxima(ex_x, ex_y, float(ex_x.min()), self.rel.value())
        text = f"<b>{self.ex_path.name}</b><br>Maxima: " + (", ".join(f"{b.nm:.0f}" for b in self.ex) or "–") + " nm"
        if absorption is not None and self.ex:
            match = core.excitation_match(self.ex, uvc.bands(*absorption))
            miss = [f"{e:.0f}" for e, a in match if a is None]
            text += ("<br>Deckt sich mit der Absorption (±10 nm)." if not miss else
                     f"<br>Ohne passende Absorptionsbande: {', '.join(miss)} nm – emittierende Verunreinigung "
                     "oder Aggregate prüfen.")
        self.ex_name.setText(text)

    def _stokes(self) -> float | None:
        return core.stokes(self.lam_abs.value(), self.em[0].nm) if self.em and self.lam_abs.value() else None

    def exp_line(self) -> str:
        i = self.standard.currentIndex()
        std = core.STANDARDS[i - 1].name if i > 0 else ""
        s = core.exp_line(self.em, self.solvent.currentText().strip(), self.lam_ex.value(), self._stokes(),
                          self.phi, std, self.cie_xy, self.ex)
        return "; ".join(x for x in (s, core.lm_line(self._lm())) if x)

    def _lm(self) -> core.LippertMataga | None:
        return core.lippert_mataga([tuple(r) for r in self.lm_data["rows"]], self.lm_data["a"])

    def lippert_mataga_dialog(self) -> None:
        d = QtWidgets.QDialog(self, windowTitle="Solvatochromie (Lippert-Mataga)")
        d.resize(820, 480)
        rows = self.lm_data["rows"] or ([[self.solvent.currentText(), self.lam_abs.value(), self.em[0].nm]]
                                        if self.em and self.lam_abs.value() else [])
        t = QtWidgets.QTableWidget(12, 3)
        t.setHorizontalHeaderLabels(["Lösungsmittel", "λabs / nm", "λem / nm"])
        t.setToolTip("Lösungsmittel wie in der Auswahl links: " + ", ".join(core.DIELECTRIC))
        for r, row in enumerate(rows):
            for c, v in enumerate(row):
                t.setItem(r, c, QtWidgets.QTableWidgetItem(v if c == 0 else f"{v:g}"))
        a = QtWidgets.QDoubleSpinBox(decimals=1, minimum=1, maximum=30, singleStep=0.5, value=self.lm_data["a"],
                                     suffix=" Å")
        a.setToolTip("Onsager-Radius des Moleküls (z. B. halbe Moleküllänge oder aus dem Molvolumen)")
        plot = pg.PlotWidget()
        plot.setBackground(None)
        plot.setLabel("bottom", "Δf")
        plot.getAxis("bottom").enableAutoSIPrefix(False)
        plot.setLabel("left", "Stokes-Verschiebung / cm⁻¹")
        pts = plot.plot([], [], pen=None, symbol="o", symbolSize=7, symbolBrush=BLUE, symbolPen=None)
        fit = plot.plot([], [], pen=pg.mkPen(PEAK_C, width=1.5))
        res = ui.muted("")
        res.setWordWrap(True)

        def read() -> None:
            out = []
            for r in range(t.rowCount()):
                try:
                    name = t.item(r, 0).text().strip()
                    out.append([name] + [float(t.item(r, c).text().replace(",", ".")) for c in (1, 2)])
                except (AttributeError, ValueError):
                    continue
            self.lm_data = {"rows": out, "a": a.value()}
            lm = self._lm()
            if lm is None:
                pts.setData([], [])
                fit.setData([], [])
                res.setText("Mindestens drei Lösungsmittel mit λabs und λem eintragen.")
            else:
                pts.setData(lm.df, lm.stokes)
                xs = np.array([lm.df.min(), lm.df.max()])
                fit.setData(xs, lm.slope * xs + lm.icpt)
                res.setText(f"Steigung {lm.slope:.0f} cm⁻¹, Achsenabschnitt {lm.icpt:.0f} cm⁻¹, R² = {lm.r2:.3f}, "
                            f"Δμ = {lm.dmu:.1f} D"
                            + (f". Nicht berücksichtigt: {', '.join(lm.skipped)}" if lm.skipped else "") + ".")
            self.line_edit.setText(self.exp_line())

        t.itemChanged.connect(lambda _: read())
        a.valueChanged.connect(lambda _: read())
        lay = QtWidgets.QVBoxLayout(d)
        lay.addLayout(ui.row("Onsager-Radius a", a))
        split = QtWidgets.QSplitter()
        split.addWidget(t)
        split.addWidget(plot)
        split.setSizes([380, 440])
        lay.addWidget(split, 1)
        lay.addWidget(res)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Close)
        bb.rejected.connect(d.close)
        lay.addWidget(bb)
        read()
        self._lm_dialog = d
        d.show()

    def write_pdf(self, path: Path) -> None:
        import html

        ui.write_pdf(path, self.plot, "".join([
            f"<h3>Experimentalteil</h3><p>{html.escape(self.exp_line())}</p>" if self.em else "",
            f"<p>{html.escape(self.info.text())}</p>",
            f"<p>Standard: {html.escape(self.standard.currentText())}"
            + (f", Spektrum {html.escape(self.ref_path.name)}" if self.ref_path else "") + "</p>"
            if self.standard.currentIndex() > 0 else "",
            "<h3>Emissionsmaxima</h3>" + ui.html_table(self.table) if self.table.rowCount() else "",
        ]), self.path.name if self.path else "Fluoreszenz")

    # ------------------------------------------------------------ Sitzung

    _NUM = ("n", "lam_ex", "lo", "rel", "lam_abs", "a", "phi_ref", "n_ref", "a_ref", "f_ref")

    def state(self) -> dict:
        return {"path": str(self.path) if self.path else None, "ref": str(self.ref_path) if self.ref_path else None,
                "ex": str(self.ex_path) if self.ex_path else None, "lm": self.lm_data,
                "solvent": self.solvent.currentText(), "standard": self.standard.currentIndex(),
                **{k: getattr(self, k).value() for k in self._NUM}}

    def restore(self, s: dict, path: Path | None, ref: Path | None = None, ex: Path | None = None) -> None:
        widgets = [self.solvent, self.standard] + [getattr(self, k) for k in self._NUM]
        for w in widgets:
            w.blockSignals(True)
        self.solvent.setCurrentText(s.get("solvent", "MeCN"))
        self.standard.setCurrentIndex(s.get("standard", 0))
        self.lm_data = s.get("lm") or {"rows": [], "a": 5.0}
        for k in self._NUM:
            if k in s:
                getattr(self, k).setValue(s[k])
        for w in widgets:
            w.blockSignals(False)
        if path:
            self.open_path(path)
        if ref:
            self.set_reference(ref)
        if ex:
            self.set_excitation(ex)
        self.analyse()
