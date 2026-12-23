"""Dialog „Titration“: Konzentrationen oder Volumina und Signale → K_a (Kern: ``titration``)."""

from __future__ import annotations

import html
import re
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtGui, QtWidgets

from . import titration, ui
from .i18n import KeyComboBox, tr, translated_items
from .reaction_view import _number

KINDS = ["NMR (δ, schneller Austausch)", "UV/Vis (Absorption)", "Fluoreszenz (Intensität)"]
INPUTS = ["Konzentrationen [H]0 und [G]0", "Volumina und Stammlösungen"]
MODELS = ["1:1", "1:2 (Wirt:Gast)"]
UNITS = {"M": 1.0, "mM": 1e-3, "µM": 1e-6}
NMR, UV = 0, 1
MAX_SIGNALS = 12
COLORS = ("#2f6fb3", "#e67e22")


class TitrationDialog(QtWidgets.QDialog):
    def __init__(self, app=None):
        super().__init__(app)
        self.app = app
        self.setWindowTitle(tr("Titration und Bindungskonstante"))
        self.resize(1180, 780)
        self.result: titration.Result | None = None
        self.data: np.ndarray | None = None  # Signale × Punkte der letzten Rechnung
        self.single: titration.Result | None = None  # 1:1 zum Vergleich, wenn 1:2 gerechnet ist

        self.model = KeyComboBox()
        self.model.addItems(MODELS)
        self.kind, self.input = KeyComboBox(), KeyComboBox()
        self.kind.addItems(KINDS)
        self.input.addItems(INPUTS)
        self.unit = KeyComboBox()
        self.unit.addItems(list(UNITS))
        self.unit.setCurrentText("mM")
        self.signals = QtWidgets.QSpinBox(minimum=1, maximum=MAX_SIGNALS, value=1)
        self.guest = QtWidgets.QCheckBox("Gast trägt zum Signal bei")
        self.v0 = QtWidgets.QLineEdit(placeholderText="µL")
        self.host = QtWidgets.QLineEdit()
        self.stock = QtWidgets.QLineEdit()
        self.constant = QtWidgets.QCheckBox("Gastlösung enthält den Wirt (konstant)")
        self.temperature = QtWidgets.QDoubleSpinBox(minimum=1, maximum=2000, decimals=2, value=298.15, suffix=" K")
        self.sigma = QtWidgets.QLineEdit(placeholderText=tr("leer = gleich; z. B. 0,001; 0,01"))
        self.sigma.setToolTip(tr("Unsicherheit je Signal in dessen Einheit, durch Semikolon getrennt; Gewicht 1/σ²"))
        self.noise = QtWidgets.QCheckBox(tr("Gewichte aus dem Rauschen (Residuen)"))
        self.point_sigma = QtWidgets.QCheckBox(tr("Unsicherheit je Messpunkt (Spalten s)"))
        self.point_sigma.setToolTip(tr("Standardunsicherheit jedes eingetragenen Werts in dessen Einheit (bei Mittelwert "
                                       "aus n Wiederholungen SD/√n); Gewicht 1/s². Gewichtet wird nur, wenn jeder Punkt "
                                       "eine hat."))
        self.noise.toggled.connect(lambda _: self._layout_changed())
        self.point_sigma.toggled.connect(lambda _: self._layout_changed())
        form = QtWidgets.QFormLayout()
        form.addRow(tr("Modell"), self.model)
        form.addRow(tr("Messgröße"), self.kind)
        form.addRow(tr("Eingabe"), self.input)
        form.addRow(tr("Konzentrationseinheit"), self.unit)
        form.addRow(tr("Anzahl Signale"), self.signals)
        form.addRow("", self.guest)
        form.addRow(tr("Startvolumen"), self.v0)
        form.addRow(tr("Wirtlösung (Vorlage)"), self.host)
        form.addRow(tr("Gastlösung"), self.stock)
        form.addRow("", self.constant)
        form.addRow(tr("Temperatur"), self.temperature)
        form.addRow(tr("Unsicherheit je Signal"), self.sigma)
        form.addRow("", self.noise)
        form.addRow("", self.point_sigma)
        self.form = form

        self.where = QtWidgets.QLineEdit()
        self.import_button = ui.button("Aus Spektren übernehmen", self.import_spectra)
        self.table = QtWidgets.QTableWidget(14, 3 + 2 * MAX_SIGNALS)  # hinten s je Signal und Punkt
        self.table.horizontalHeader().setDefaultSectionSize(90)
        QtGui.QShortcut(QtGui.QKeySequence.StandardKey.Paste, self.table, self.paste)

        left = QtWidgets.QVBoxLayout()
        left.addLayout(form)
        left.addWidget(self.where)
        left.addWidget(self.import_button)
        left.addWidget(self.table, 1)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(ui.button("Einfügen", self.paste, "Spalten aus der Zwischenablage (Excel, Textdatei)"))
        row.addWidget(ui.button("Leeren", lambda: self.set_rows([])))
        left.addLayout(row)

        self.plot, self.residual_plot, self.species_plot = pg.PlotWidget(), pg.PlotWidget(), pg.PlotWidget()
        for p in (self.plot, self.residual_plot, self.species_plot):
            p.setBackground("w")
            p.showGrid(x=True, y=True, alpha=0.2)
            p.setMinimumWidth(420)
            for axis in ("left", "bottom"):
                p.getAxis(axis).enableAutoSIPrefix(False)
        self.residual_plot.setXLink(self.plot)
        self.species_plot.setXLink(self.plot)
        self.shown = QtWidgets.QComboBox()
        self.species = QtWidgets.QCheckBox("Speziesverteilung")
        self.species_plot.hide()
        self.text = QtWidgets.QTextBrowser()
        self.status = QtWidgets.QLabel()
        self.status.setWordWrap(True)
        right = QtWidgets.QVBoxLayout()
        right.addWidget(self.plot, 3)
        right.addWidget(self.residual_plot, 1)
        right.addWidget(self.species_plot, 2)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(ui.button("Berechnen", self.calculate, primary=True))
        row.addWidget(self.shown)
        row.addWidget(self.species)
        row.addStretch(1)
        row.addWidget(ui.button("Ergebnis kopieren", self.copy_result))
        row.addWidget(ui.button("CSV speichern …", self.export_csv))
        right.addLayout(row)
        right.addWidget(self.text, 3)
        right.addWidget(self.status)
        lay = QtWidgets.QHBoxLayout(self)
        lay.addLayout(left, 2)
        lay.addLayout(right, 3)

        for box in (self.kind, self.input, self.unit):
            box.currentIndexChanged.connect(self._layout_changed)
        self.signals.valueChanged.connect(self._layout_changed)
        self.shown.currentIndexChanged.connect(lambda _: self._plots())
        self.species.toggled.connect(lambda on: (self.species_plot.setVisible(on), self._plots()))
        self._layout_changed()

    # ------------------------------------------------------------- Eingabe
    def _columns(self) -> list[int]:
        """Sichtbare Tabellenspalten: 0 [H]0, 1 [G]0, 2 Volumen, ab 3 die Signale."""
        conc = [0, 1] if self.input.currentIndex() == 0 else [2]
        return conc + list(range(3, 3 + self.signals.value()))

    def _sd_columns(self) -> list[int]:
        first = 3 + MAX_SIGNALS
        return list(range(first, first + self.signals.value())) if self.point_sigma.isChecked() else []

    def _layout_changed(self, *_):
        unit = self.unit.currentText()
        heads = [f"[H]0 / {unit}", f"[G]0 / {unit}", tr("V zugegeben gesamt / µL")]
        heads += translated_items([f"Signal {i + 1}" for i in range(MAX_SIGNALS)])
        heads += [tr("s (Signal {i})").format(i=i + 1) for i in range(MAX_SIGNALS)]
        self.table.setHorizontalHeaderLabels(heads)
        point = self.point_sigma.isChecked()
        self.sigma.setEnabled(not point and not self.noise.isChecked())
        self.noise.setEnabled(not point)
        used = set(self._columns() + self._sd_columns())
        for c in range(self.table.columnCount()):
            self.table.setColumnHidden(c, c not in used)
        volumes = self.input.currentIndex() == 1
        for w in (self.v0, self.host, self.stock, self.constant):
            self.form.setRowVisible(w, volumes)
        self.host.setPlaceholderText(unit)
        self.stock.setPlaceholderText(unit)
        kind = self.kind.currentIndex()
        self.guest.setEnabled(kind != NMR)
        self.where.setVisible(kind <= UV)
        self.import_button.setVisible(kind <= UV)
        if kind == NMR:
            self.where.setPlaceholderText(tr("ppm-Fenster je Signal, z. B. 7.20-7.40; 3.10-3.30"))
            self.import_button.setText(tr("Peakpositionen aus NMR-Spektren"))
            self.import_button.setToolTip(tr("Markierte 1D-Spektren (sonst alle dieses Kerns), Reihenfolge wie in "
                                             "der Liste; Mitte der Punkte über halber Höhe im Fenster"))
        else:
            self.where.setPlaceholderText(tr("Wellenlängen in nm, z. B. 350; 420"))
            self.import_button.setText(tr("Punkt aus UV/Vis-Spektrum hinzufügen"))
            self.import_button.setToolTip(tr("Absorption des geöffneten Spektrums in die erste freie Zeile"))

    def rows(self) -> list[list[str]]:
        return [[self.table.item(r, c).text() if self.table.item(r, c) else "" for c in range(self.table.columnCount())]
                for r in range(self.table.rowCount())]

    def set_rows(self, rows) -> None:
        self.table.clearContents()
        self.table.setRowCount(max(14, len(rows) + 1))
        for r, row in enumerate(rows):
            for c, v in enumerate(row):
                if v != "" and v is not None:
                    self.table.setItem(r, c, QtWidgets.QTableWidgetItem(v if isinstance(v, str) else f"{v:.10g}"))

    def paste(self) -> None:
        """Konzentrationen und Signale (Signalzahl passt sich an) oder nur die Signale in vorhandene Zeilen."""
        parsed = []
        for line in QtWidgets.QApplication.clipboard().text().splitlines():
            parts = [p for p in re.split(r"[\t;]+|\s+", line.strip()) if p]
            try:
                nums = [_number(p) for p in parts]
            except ValueError:
                continue  # Kopfzeilen
            if nums:
                parsed.append(nums)
        if not parsed:
            return
        width, first = len(parsed[0]), len(self._columns()) - self.signals.value()
        per = 2 if self.point_sigma.isChecked() else 1  # mit s: erst alle Signale, dann alle s
        if any(len(n) != width for n in parsed):
            self.status.setText(tr("Einfügen: Die Zeilen haben verschieden viele Spalten."))
            return
        only_signals = width == per * self.signals.value()
        if not only_signals:
            if not first < width <= first + per * MAX_SIGNALS or (width - first) % per:
                self.status.setText(tr("Einfügen: erwartet werden Konzentrationen bzw. Volumen und die Signale."))
                return
            self.signals.setValue((width - first) // per)
        columns = (self._columns() + self._sd_columns())[first if only_signals else 0:]
        rows = self.rows() if only_signals else []
        rows += [[""] * self.table.columnCount() for _ in range(len(parsed) - len(rows))]
        for row, nums in zip(rows, parsed):
            for c, v in zip(columns, nums):
                row[c] = f"{v:.10g}"
        self.set_rows(rows)
        self.status.clear()

    def import_spectra(self) -> None:
        try:
            if self.kind.currentIndex() == NMR:
                self._import_nmr()
            else:
                self._import_uv()
        except ValueError as e:
            self.status.setText(tr(str(e)))

    def _view(self, index: int):
        views = getattr(self.app, "views", None)
        return views[index] if views else None

    def _import_nmr(self) -> None:
        nmr = self._view(0)
        ds = getattr(nmr, "ds", None)
        if ds is None:
            raise ValueError("Zuerst die 1D-Spektren der Titration öffnen.")
        try:
            windows = [tuple(_number(v) for v in re.split(r"(?<=\d)\s*[-–]\s*|\.\.|:", part.strip(), maxsplit=1))
                       for part in self.where.text().split(";") if part.strip()]
            if not windows or len(windows) > MAX_SIGNALS or any(len(w) != 2 for w in windows):
                raise ValueError
        except ValueError:
            raise ValueError("ppm-Fenster als „von-bis“ angeben, mehrere durch Semikolon getrennt.") from None
        chosen = [nmr.sets[i] for i in sorted(x.row() for x in nmr.list.selectedIndexes())]
        if len(chosen) < 2:
            chosen = nmr.sets
        spectra = [d.spec for d in chosen if type(d) is type(ds) and d.spec.nucleus == ds.spec.nucleus
                   and d.spec.series is None and not d.spec.derived]
        if not spectra:
            raise ValueError("Keine passenden 1D-Spektren gefunden.")
        positions = [[peak_position(s, *w) for w in windows] for s in spectra]
        self.signals.setValue(len(windows))
        rows = self.rows()
        rows += [[""] * self.table.columnCount() for _ in range(len(positions) - len(rows))]
        for r, row in enumerate(rows):
            for j in range(len(windows)):
                row[3 + j] = f"{positions[r][j]:.5f}" if r < len(positions) else ""
        self.set_rows(rows)
        self.status.setText(tr("{n} Spektren übernommen; Konzentrationen in der Reihenfolge der Liste eintragen.")
                            .format(n=len(spectra)))

    def _import_uv(self) -> None:
        uv = self._view(3)
        if uv is None or not len(uv.x):
            raise ValueError("Zuerst im UV/Vis-Reiter ein Spektrum öffnen.")
        if uv.km.isChecked():
            raise ValueError("Die Titration braucht Absorption (Kubelka-Munk ausschalten).")
        try:
            waves = [_number(v) for v in self.where.text().split(";") if v.strip()]
        except ValueError:
            waves = []
        if not waves or len(waves) > MAX_SIGNALS:
            raise ValueError("Wellenlängen in nm angeben, mehrere durch Semikolon getrennt.")
        if any(not uv.x.min() <= w <= uv.x.max() for w in waves):
            raise ValueError("Wellenlänge außerhalb des Spektrums.")
        self.signals.setValue(len(waves))
        rows = self.rows()
        free = next((i for i, r in enumerate(rows) if not any(r[3:3 + MAX_SIGNALS])), len(rows))
        if free == len(rows):
            rows.append([""] * self.table.columnCount())
        for j, w in enumerate(waves):
            rows[free][3 + j] = f"{np.interp(w, uv.x, uv.y):.6g}"
        self.set_rows(rows)
        self.status.setText(tr("{f}: Punkt in Zeile {r} übernommen.").format(f=uv.path.name, r=free + 1))

    # ------------------------------------------------------------- Rechnung
    def values(self) -> np.ndarray:
        columns = self._columns()
        data = []
        for r, row in enumerate(self.rows()):
            cells = [row[c].strip() for c in columns]
            if not any(cells):
                continue
            try:
                data.append([_number(c) for c in cells])
            except ValueError:
                raise ValueError(f"Zeile {r + 1} ist unvollständig oder keine Zahl") from None
        if not data:
            raise ValueError("Keine Messwerte")
        return np.array(data)

    def point_uncertainties(self) -> np.ndarray | None:
        """s je Signal und Punkt für die Zeilen aus ``values``; None, wenn nicht jeder Punkt eine s > 0 hat."""
        out = []
        for row in self.rows():
            if not any(row[c].strip() for c in self._columns()):
                continue
            try:
                out.append([_number(row[c].strip()) for c in self._sd_columns()])
            except ValueError:
                return None
        a = np.array(out, float)
        return a.T if a.size and np.all(np.isfinite(a) & (a > 0)) else None

    def concentrations(self, a: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """[H]0 und [G]0 in mol/L."""
        scale = UNITS[self.unit.currentText()]
        if self.input.currentIndex() == 0:
            return a[:, 0] * scale, a[:, 1] * scale
        try:
            v0, host, stock = (_number(w.text()) for w in (self.v0, self.host, self.stock))
        except ValueError:
            raise ValueError("Startvolumen und Konzentrationen der Lösungen eintragen") from None
        return titration.dilution(a[:, 0], v0, host * scale, stock * scale, self.constant.isChecked())

    def calculate(self) -> None:
        self.result = self.data = self.single = self.weights = None
        try:
            a = self.values()
            h0, g0 = self.concentrations(a)
            y = a[:, -self.signals.value():].T
            args = (h0, g0, y, "nmr" if self.kind.currentIndex() == NMR else "optisch", self.guest.isChecked(),
                    self.temperature.value())
            fit = titration.analyse_12 if self.model.currentIndex() else titration.analyse
            sigma = None
            if self.point_sigma.isChecked():
                sigma = self.point_uncertainties()
            elif self.noise.isChecked():
                sigma = titration.noise_sigma(fit, *args)
            elif self.sigma.text().strip():
                try:
                    sigma = [_number(v) for v in self.sigma.text().split(";") if v.strip()]
                except ValueError:
                    raise ValueError("Je Signal eine Unsicherheit größer als 0 angeben") from None
            self.result = fit(*args, sigma)
            if self.model.currentIndex():
                self.single = titration.analyse(*args, sigma)  # gleiche Gewichte, sonst sind die AICc nicht vergleichbar
            self.weights = sigma
            self.data = y
            self.status.clear()
        except ValueError as e:
            self.status.setText(tr(str(e)))
        keep = max(self.shown.currentIndex(), 0)
        self.shown.blockSignals(True)
        self.shown.clear()
        if self.result is not None:
            self.shown.addItems(translated_items([f"Signal {i + 1}" for i in range(len(self.data))]))
            self.shown.setCurrentIndex(min(keep, len(self.data) - 1))
        self.shown.blockSignals(False)
        self.text.setHtml(self.report())
        self._plots()

    def _plots(self) -> None:
        for p in (self.plot, self.residual_plot, self.species_plot):
            p.clear()
        res = self.result
        if res is None:
            return
        j = max(self.shown.currentIndex(), 0)
        eq = res.g0 / res.h0
        order = np.argsort(eq, kind="stable")
        dense = np.linspace(eq.min(), eq.max(), 400)
        h = np.interp(dense, eq[order], res.h0[order])
        if res.log_k2 is None:
            hg = titration.complex_conc(res.k, h, dense * h)
            fractions = (1 - hg / h, hg / h)
            if res.mode == "nmr":
                curve = res.coef[j, 0] + res.coef[j, 1] * hg / h
            else:
                parts = [h - hg, hg] + ([dense * h - hg] if len(res.names) == 3 else [])
                curve = res.coef[j] @ np.array(parts)
        else:
            free, hg, hg2, g = titration.species_12(res.k, 10.0**res.log_k2, h, dense * h)
            fractions = (free / h, hg / h, hg2 / h)
            if res.mode == "nmr":
                curve = res.coef[j, 0] + res.coef[j, 1] * hg / h + res.coef[j, 2] * hg2 / h
            else:
                curve = res.coef[j] @ np.array([free, hg, hg2] + ([g] if len(res.names) == 4 else []))
        axis = "[G]0 / [H]0"
        self.plot.setLabel("left", ["δ / ppm", tr("Absorption"), tr("Intensität")][self.kind.currentIndex()])
        self.plot.plot(eq, self.data[j], pen=None, symbol="o", symbolSize=7, symbolBrush=COLORS[0])
        self.plot.plot(dense, curve, pen=pg.mkPen(COLORS[1], width=1.5))
        self.residual_plot.setLabel("left", tr("Residuum"))
        self.residual_plot.setLabel("bottom", axis)
        self.residual_plot.addLine(y=0, pen=pg.mkPen("#888888"))
        self.residual_plot.plot(eq, res.residuals[j], pen=None, symbol="o", symbolSize=6, symbolBrush=COLORS[0])
        if self.single is not None:  # offene Kreise: Residuen des 1:1-Modells
            self.residual_plot.plot(eq, self.single.residuals[j], pen=None, symbol="s", symbolSize=6,
                                    symbolBrush=None, symbolPen=COLORS[1])
        self.species_plot.setLabel("left", tr("Anteil am Wirt (blau H, orange HG)") if res.log_k2 is None
                                   else tr("Wirtanteil"))
        self.species_plot.setTitle(None if res.log_k2 is None else tr("H blau · HG orange · HG2 grün"))
        self.species_plot.setLabel("bottom", axis)
        for frac, color in zip(fractions, (*COLORS, "#2e8b57")):
            self.species_plot.plot(dense, frac, pen=pg.mkPen(color, width=1.5))

    def report(self) -> str:
        res = self.result
        if res is None:
            return ""
        if res.log_k2 is None:
            main = _constant(res, "K_a", res.log_k, res.log_k_se, res.log_k_lo, res.log_k_hi)
        else:
            main = "<br>".join([_constant(res, "K1", res.log_k, res.log_k_se, res.log_k_lo, res.log_k_hi),
                                _constant(res, "K2", res.log_k2, res.log_k2_se, res.log_k2_lo, res.log_k2_hi)])
        parts = [f"<p><b>{main}</b><br>" + tr("T = {t} K, Standardzustand 1 M").format(t=f"{res.temperature:.2f}")
                 + "</p>"]
        parts += [f"<p><b>{html.escape(tr(t).format(**v))}</b></p>" for t, v in res.warnings]
        head = [tr("Signal"), *res.names, "R²"]
        rows = []
        for j in range(len(res.coef)):
            cells = [_pm(v, s) for v, s in zip(res.coef[j], res.coef_se[j])]
            rows.append([str(j + 1), *cells, f"{res.r2[j]:.5f}"])
        parts.append("<table border='1' cellspacing='0' cellpadding='3'>" + "".join(
            "<tr>" + "".join(f"<td>{html.escape(c)}</td>" for c in r) + "</tr>" for r in [head] + rows) + "</table>")
        unit = "ppm" if res.mode == "nmr" else tr("Signal je mol/L (Schichtdicke eingerechnet)")
        if self.single is not None:
            better = "1:2" if res.aicc < self.single.aicc else "1:1"
            parts.append("<p>" + tr("Vergleich: AICc 1:2 = {a}, 1:1 = {b}; das kleinere ({m}) ist sparsamer, beweist "
                                    "aber keine Stöchiometrie. Residuen 1:1 als Quadrate im Bild.").format(
                a=f"{res.aicc:.1f}", b=f"{self.single.aicc:.1f}", m=better) + "<br>"
                + f"RMS 1:2 = {np.sqrt(np.mean(res.residuals**2)):.3g}, 1:1 = "
                  f"{np.sqrt(np.mean(self.single.residuals**2)):.3g}</p>")
        model = (tr("1:1-Modell, {n} Punkte, {s} Signale, {f} Freiheitsgrade; Koeffizienten in {u}, ± Standardfehler. "
                    "Intervall: Profil (F-Test) in log K.") if res.log_k2 is None else
                 tr("1:2-Modell (Wirt:Gast; Thordarson, Chem. Soc. Rev. 2011), {n} Punkte, {s} Signale, {f} "
                    "Freiheitsgrade; Koeffizienten in {u}, ± Standardfehler. Intervalle: Profil (F-Test) in log K."))
        parts += [f"<p>{html.escape(t)}</p>" for t in self._weight_notes()]
        parts.append("<p>" + model.format(n=len(res.h0), s=len(res.coef), f=res.dof, u=unit)
                     + ("" if res.log_k2 is not None else f" AICc = {res.aicc:.1f}") + "</p>")
        return "".join(parts)

    def _weight_notes(self) -> list[str]:
        """Ob und womit gewichtet wurde; mit eingetragenen Unsicherheiten dazu das reduzierte χ²."""
        res = self.result
        if self.weights is None:
            why = tr("nicht jeder Punkt hat eine Unsicherheit > 0 in den Spalten s") if self.point_sigma.isChecked() \
                else tr("keine Unsicherheiten gewählt")
            return [tr("Ungewichtet ({why}).").format(why=why)]
        s = np.asarray(self.weights, float)
        if s.ndim == 2:
            out = [tr("Gewichtet mit 1/s² je Messpunkt (Spalten s). s aus nur 2–4 Wiederholungen ist selbst sehr "
                      "unsicher: mit dem ungewichteten Ergebnis vergleichen oder eine gemeinsame (gepoolte) s eintragen.")]
        else:
            out = [tr("Gewichtet mit 1/σ² je Signal, σ = {w}.").format(w="; ".join(f"{v:.3g}" for v in s))]
            if self.noise.isChecked():
                return out
            s = s[:, None]
        out.append(tr("χ²_red = {c} ({f} Freiheitsgrade); weit über 1: Streuung größer als die Unsicherheiten "
                      "erklären. Fehler und Intervalle sind mit der Streuung um die Kurve skaliert (Student t).").format(
            c=f"{np.sum((res.residuals / s) ** 2) / res.dof:.3g}", f=res.dof))
        return out

    def copy_result(self) -> None:
        if self.result is not None:
            QtWidgets.QApplication.clipboard().setText(self.text.toPlainText())

    def csv_rows(self) -> tuple[list[str], list[list[str]]]:
        res = self.result
        head = ["[H]0 / M", "[G]0 / M", "[HG] / M"] + (["[HG2] / M"] if res.hg2 is not None else [])
        for j in range(len(self.data)):
            head += [f"{tr('Signal')} {j + 1}", f"Fit {j + 1}", f"{tr('Residuum')} {j + 1}"]
        rows = []
        for i in range(len(res.h0)):
            row = [f"{v[i]:.8g}" for v in (res.h0, res.g0, res.hg, res.hg2) if v is not None]
            for j in range(len(self.data)):
                row += [f"{self.data[j, i]:.8g}", f"{res.fit[j, i]:.8g}", f"{res.residuals[j, i]:.4g}"]
            rows.append(row)
        if np.ndim(self.weights) == 2:
            head += [f"s {j + 1}" for j in range(len(self.data))]
            for i, row in enumerate(rows):
                row += [f"{v:.6g}" for v in self.weights[:, i]]
        rows.append([])
        rows += [[line] for line in self.text.toPlainText().splitlines() if line.strip()]
        return head, rows

    def write_csv(self, path: Path) -> None:
        from .series import _csv

        _csv(path, *self.csv_rows())

    def export_csv(self) -> None:
        if self.result is None:
            self.status.setText(tr("Zuerst berechnen."))
            return
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, tr("CSV speichern …"), "titration.csv", "CSV (*.csv)")
        if path:
            try:
                self.write_csv(Path(path))
            except OSError as e:
                self.status.setText(str(e))

    # ------------------------------------------------------------- Sitzung
    def state(self) -> dict:
        return {"model": "1:2" if self.model.currentIndex() else "1:1", "kind": self.kind.currentIndex(), "input": self.input.currentIndex(), "unit": self.unit.currentText(),
                "signals": self.signals.value(), "guest": self.guest.isChecked(),
                "rows": [r for r in self.rows() if any(r)], "v0": self.v0.text(), "host": self.host.text(),
                "stock": self.stock.text(), "constant": self.constant.isChecked(), "where": self.where.text(),
                "temperature": self.temperature.value(), "species": self.species.isChecked(),
                "sigma": self.sigma.text(), "noise": self.noise.isChecked(), "point_sigma": self.point_sigma.isChecked(),
                "computed": self.result is not None}

    def restore(self, state: dict) -> None:
        if not state:
            return
        self.model.setCurrentIndex(int(state.get("model") == "1:2"))
        self.kind.setCurrentIndex(state.get("kind", 0))
        self.input.setCurrentIndex(state.get("input", 0))
        self.unit.setCurrentText(state.get("unit", "mM"))
        self.signals.setValue(state.get("signals", 1))
        self.guest.setChecked(state.get("guest", False))
        self.set_rows(state.get("rows", []))
        for w, key in ((self.v0, "v0"), (self.host, "host"), (self.stock, "stock"), (self.where, "where")):
            w.setText(state.get(key, ""))
        self.constant.setChecked(state.get("constant", False))
        self.temperature.setValue(state.get("temperature", 298.15))
        self.species.setChecked(state.get("species", False))
        self.sigma.setText(state.get("sigma", ""))
        self.noise.setChecked(state.get("noise", False))
        self.point_sigma.setChecked(state.get("point_sigma", False))
        if state.get("computed"):
            self.calculate()


def _constant(res, name: str, log_k: float, se: float, lo: float, hi: float) -> str:
    """Eine Bindungskonstante samt Intervall und ΔG für den Bericht; offene Seite ohne Punktwert."""
    low, high = np.isfinite(lo), np.isfinite(hi)
    if low and high:
        return (f"{name} = {_sig(10**log_k)} M⁻¹ (95 %: {_sig(10**lo)} – {_sig(10**hi)} M⁻¹)<br>"
                f"log {name} = {log_k:.3f} (+{hi - log_k:.3f} / −{log_k - lo:.3f})"
                + (f", {tr('Standardfehler')} {se:.2g}" if np.isfinite(se) else "")
                + f"<br>ΔG = {res.dg(log_k):.2f} kJ/mol (95 %: {res.dg(hi):.2f} … {res.dg(lo):.2f} kJ/mol)")
    if not low and not high:
        return f"{name}: " + tr("nicht bestimmbar")
    sign, value = ("≥", lo) if low else ("≤", hi)
    return f"{name} {sign} {_sig(10**value)} M⁻¹ (95 %)<br>ΔG {'≤' if low else '≥'} {res.dg(value):.2f} kJ/mol"


def peak_position(spec, a: float, b: float) -> float:
    """Lage (ppm) des Signals im Fenster: intensitätsgewichtete Mitte der Punkte über halber Höhe, damit auch
    Multipletts ihre Mitte liefern. ``ValueError``, wenn dort kein Signal liegt."""
    sl = spec.window(a, b)
    x, y = np.asarray(spec.ppm[sl], float), np.asarray(spec.real[sl], float)
    if len(y) < 3 or not y.max() > 0:
        raise ValueError("Im ppm-Fenster liegt kein positives Signal.")
    top = y >= 0.5 * y.max()
    if top[0] or top[-1]:
        raise ValueError("Ein Signal ragt über den Rand des ppm-Fensters: Fenster weiter wählen.")
    return float(np.sum(x[top] * y[top]) / np.sum(y[top]))


def _sig(v: float) -> str:
    """Drei signifikante Stellen ohne Exponentialschreibweise im üblichen Bereich."""
    return f"{v:.3g}" if not 1e3 <= v < 1e7 else f"{float(f'{v:.3g}'):.0f}"


def _pm(value: float, se: float) -> str:
    """Wert ± Standardfehler, beide auf die zweite Stelle des Fehlers gerundet."""
    if not (np.isfinite(se) and se > 0):
        return f"{value:.5g}"
    digits = 1 - int(np.floor(np.log10(se)))
    if digits < 0:
        return f"{round(value, digits):.0f} ± {round(se, digits):.0f}"
    return f"{value:.{digits}f} ± {se:.{digits}f}"
