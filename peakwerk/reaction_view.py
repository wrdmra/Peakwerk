"""Dialog „Reaktionsverfolgung“: Zeiten und Integrale bzw. Werte → Umsatz, k, Halbwertszeit (Kern: ``reaction``)."""

from __future__ import annotations

import copy
import html
import re
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets

from . import reaction, ui
from .i18n import KeyComboBox, tr, translated_items

MODES = ["Umsatz aus Edukt und Produkt", "Edukt gegen internen Standard", "Produkt gegen internen Standard",
         "Werte direkt (Konzentration, Signal, Umsatz)"]
COLUMNS = {reaction.UMSATZ: (0, 1, 2), reaction.EDUKT_STD: (0, 1, 3), reaction.PRODUKT_STD: (0, 2, 3),
           reaction.DIREKT: (0, 1)}
TIME_UNITS = {"s": 1.0, "min": 60.0, "h": 3600.0}


def _number(text: str) -> float:
    return float(text.strip().replace(",", "."))


class ReactionDialog(QtWidgets.QDialog):
    def __init__(self, app=None):
        super().__init__(app)
        self.app = app
        self.setWindowTitle(tr("Reaktionsverfolgung …"))
        self.resize(1180, 760)
        self.result: reaction.Result | None = None
        self.data: tuple | None = None  # (t, y) der letzten Rechnung

        self.mode = KeyComboBox()
        self.mode.addItems(MODES)
        self.regions = [QtWidgets.QComboBox() for _ in range(3)]
        self.nh = [QtWidgets.QDoubleSpinBox(minimum=0.1, maximum=999, decimals=1, value=1, suffix=" H") for _ in range(3)]
        source = QtWidgets.QGridLayout()
        for i, name in enumerate(("Edukt", "Produkt", "Standard")):
            source.addWidget(QtWidgets.QLabel(tr(name)), i, 0)
            source.addWidget(self.regions[i], i, 1)
            source.addWidget(self.nh[i], i, 2)
        source.setColumnStretch(1, 1)
        self.import_button = ui.button("Aus NMR-Spektren übernehmen", self.import_nmr,
                                       "Markierte 1D-Spektren (sonst alle dieses Kerns) mit den Integralbereichen des "
                                       "aktuellen Spektrums; Zeiten aus den Bruker-Ordnern")

        self.table = QtWidgets.QTableWidget(12, 4)
        self.table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.Stretch)
        QtGui.QShortcut(QtGui.QKeySequence.StandardKey.Paste, self.table, self.paste)

        self.time_unit = KeyComboBox()
        self.time_unit.addItems(list(TIME_UNITS))
        self.time_unit.setCurrentText("min")
        self.offset = QtWidgets.QDoubleSpinBox(minimum=-1e7, maximum=1e7, decimals=3)
        self.offset.setToolTip(tr("Zeit zwischen Reaktionsstart und erster Zeile; wird zu allen Zeiten addiert"))
        self.conc = QtWidgets.QLineEdit(placeholderText=tr("leer = k bezogen auf [A]₀"))
        self.value_unit = KeyComboBox()
        self.value_unit.addItems(["relativ", "mol/L", "mmol/L"])
        self.y0 = QtWidgets.QLineEdit(placeholderText=tr("leer = anpassen"))
        self.plateau = QtWidgets.QLineEdit(placeholderText=tr("leer = theoretischer Wert"))
        self.fit_plateau = QtWidgets.QCheckBox("Plateau anpassen")
        form = QtWidgets.QFormLayout()
        form.addRow(tr("Zeiteinheit"), self.time_unit)
        form.addRow(tr("Zeitversatz"), self.offset)
        form.addRow(tr("c₀ bzw. c(Standard) in mol/L"), self.conc)
        form.addRow(tr("Einheit der Werte"), self.value_unit)
        form.addRow(tr("Anfangswert"), self.y0)
        form.addRow(tr("Plateau"), self.plateau)
        form.addRow("", self.fit_plateau)
        self.form = form

        left = QtWidgets.QVBoxLayout()
        left.addWidget(self.mode)
        left.addLayout(source)
        left.addWidget(self.import_button)
        left.addWidget(self.table, 1)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(ui.button("Einfügen", self.paste, "Spalten aus der Zwischenablage (Excel, Textdatei)"))
        row.addWidget(ui.button("Leeren", lambda: self.set_rows([])))
        left.addLayout(row)
        left.addLayout(form)

        self.plot, self.residual_plot = pg.PlotWidget(), pg.PlotWidget()
        for p in (self.plot, self.residual_plot):
            p.setBackground("w")
            p.showGrid(x=True, y=True, alpha=0.2)
            for axis in ("left", "bottom"):
                p.getAxis(axis).enableAutoSIPrefix(False)
        self.residual_plot.setXLink(self.plot)
        self.order = KeyComboBox()
        for o, name in ((1, "1. Ordnung"), (0, "0. Ordnung"), (2, "2. Ordnung")):
            self.order.addItem(name, o)
        self.text = QtWidgets.QTextBrowser()
        self.status = QtWidgets.QLabel()
        self.status.setWordWrap(True)
        self.temperature = QtWidgets.QDoubleSpinBox(minimum=0, maximum=2000, decimals=2, suffix=" K")
        self.temperature.setSpecialValueText(tr("unbekannt"))
        right = QtWidgets.QVBoxLayout()
        right.addWidget(self.plot, 3)
        right.addWidget(self.residual_plot, 1)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(ui.button("Berechnen", self.calculate, primary=True))
        row.addWidget(QtWidgets.QLabel(tr("Gezeigte Ordnung")))
        row.addWidget(self.order)
        row.addStretch(1)
        row.addWidget(ui.button("Ergebnis kopieren", self.copy_result))
        row.addWidget(ui.button("CSV speichern …", self.export_csv))
        right.addLayout(row)
        right.addWidget(self.text, 2)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(QtWidgets.QLabel(tr("Temperatur")))
        row.addWidget(self.temperature)
        row.addWidget(ui.button("k an Arrhenius/Eyring übergeben", self.hand_over, "Nur 1. Ordnung: k in s⁻¹"))
        row.addStretch(1)
        right.addLayout(row)
        right.addWidget(self.status)
        lay = QtWidgets.QHBoxLayout(self)
        lay.addLayout(left, 2)
        lay.addLayout(right, 3)

        self.mode.currentIndexChanged.connect(self._mode_changed)
        self.order.currentIndexChanged.connect(lambda _: self._show())
        self._mode_changed()
        self.fill_regions()

    # ------------------------------------------------------------- Eingabe
    def _mode_changed(self, *_):
        mode = self.mode.currentIndex()
        heads = ["Zeit", "Edukt", "Produkt", "Standard"]
        if mode == reaction.DIREKT:
            heads[1] = "Wert"
        self.table.setHorizontalHeaderLabels(translated_items(heads))
        for c in range(4):
            self.table.setColumnHidden(c, c not in COLUMNS[mode])
        for i in range(3):
            used = mode != reaction.DIREKT and i + 1 in COLUMNS[mode]
            self.regions[i].setEnabled(used)
            self.nh[i].setEnabled(used)
        self.form.setRowVisible(self.conc, mode != reaction.DIREKT)
        self.form.setRowVisible(self.value_unit, mode == reaction.DIREKT)

    def _nmr(self):
        views = getattr(self.app, "views", None)
        return views[0] if views else None

    def fill_regions(self):
        nmr = self._nmr()
        ds = getattr(nmr, "ds", None)
        integrals = getattr(ds, "integrals", None) or []
        texts = [f"{i + 1}: {hi:.2f}–{lo:.2f} ppm" for i, (lo, hi, _) in enumerate(integrals)]
        for i, box in enumerate(self.regions):
            if [box.itemText(k) for k in range(box.count())] != texts:
                box.clear()
                box.addItems(texts)
                box.setCurrentIndex(min(i, len(texts) - 1))

    def showEvent(self, event):
        self.fill_regions()
        super().showEvent(event)

    def rows(self) -> list[list[str]]:
        return [[self.table.item(r, c).text() if self.table.item(r, c) else "" for c in range(4)]
                for r in range(self.table.rowCount())]

    def set_rows(self, rows) -> None:
        """``rows``: je Zeile bis zu 4 Texte oder Zahlen (Zeit, Edukt, Produkt, Standard)."""
        self.table.clearContents()
        self.table.setRowCount(max(12, len(rows) + 1))
        for r, row in enumerate(rows):
            for c, v in enumerate(row):
                if v != "" and v is not None:
                    self.table.setItem(r, c, QtWidgets.QTableWidgetItem(v if isinstance(v, str) else f"{v:.10g}"))

    def paste(self) -> None:
        """Spalten in die sichtbaren Spalten; eine einzelne Spalte füllt nur die Zeiten."""
        columns = COLUMNS[self.mode.currentIndex()]
        parsed = []
        for line in QtWidgets.QApplication.clipboard().text().splitlines():
            parts = [p for p in re.split(r"[\t;]+|\s+", line.strip()) if p]
            try:
                nums = [_number(p) for p in parts]
            except ValueError:
                continue  # Kopfzeilen
            if nums:
                parsed.append(nums[:len(columns)])
        if not parsed:
            return
        times_only = all(len(n) == 1 for n in parsed)
        if not times_only and any(len(n) != len(columns) for n in parsed):
            self.status.setText(tr("Einfügen: erwartet werden {n} Spalten oder nur die Zeiten.").format(n=len(columns)))
            return
        rows = self.rows() if times_only else []
        rows += [["", "", "", ""] for _ in range(len(parsed) - len(rows))]
        for row, nums in zip(rows, parsed):
            for c, v in zip(columns, nums):
                row[c] = f"{v:.10g}"
        self.set_rows(rows)

    def import_nmr(self) -> None:
        nmr = self._nmr()
        ds = getattr(nmr, "ds", None)
        self.fill_regions()
        mode = self.mode.currentIndex()
        if ds is None or not getattr(ds, "integrals", None):
            self.status.setText(tr("Zuerst im aktuellen 1D-Spektrum die Integralbereiche setzen."))
            return
        if mode == reaction.DIREKT:
            self.status.setText(tr("Für Werte direkt gibt es keine NMR-Übernahme – andere Art der Werte wählen."))
            return
        from .nmr import core
        from .series import temperature

        picked = [self.regions[c - 1].currentIndex() for c in COLUMNS[mode][1:]]
        if len(set(picked)) != len(picked):
            self.status.setText(tr("Edukt, Produkt und Standard brauchen verschiedene Integralbereiche."))
            return
        bounds = [ds.integrals[i][:2] for i in picked]
        note = ""
        if ds.spec.series is not None:
            spectra = []
            for line in ds.spec.series:
                s = copy.copy(ds.spec)  # gleiche Phase, Pivot und Basislinie je Zeile
                s.complex_data = line
                s.update()
                spectra.append(s)
            old = [r[0] for r in self.rows() if r[0]]
            times = old if len(old) == len(spectra) else [""] * len(spectra)
            note = tr("Pseudo-2D: Die Reaktionszeiten je Zeile eintragen oder als eine Spalte einfügen.")
        else:
            chosen = [nmr.sets[i.row()] for i in nmr.list.selectedIndexes()]
            if len(chosen) < 2:
                chosen = nmr.sets
            spectra = [d.spec for d in chosen if type(d) is type(ds) and d.spec.nucleus == ds.spec.nucleus
                       and d.spec.series is None and not d.spec.derived]
            try:
                seconds, midpoint = reaction.acquisition_times([s.path for s in spectra])
                order = np.argsort(seconds, kind="stable")
                spectra = [spectra[i] for i in order]
                scale = TIME_UNITS[self.time_unit.currentText()]
                times = [(seconds[i] - seconds[order[0]]) / scale for i in order]
                note = tr("Zeiten aus der Messungsmitte (audita.txt und DATE).") if midpoint else tr(
                    "Zeiten aus DATE (Ende der Messung).")
            except (ValueError, IndexError) as e:
                times = [""] * len(spectra)
                note = tr(str(e)) if spectra else ""
        if not spectra:
            self.status.setText(tr("Keine passenden 1D-Spektren gefunden."))
            return
        rows = [[t, "", "", ""] for t in times]
        for row, spec in zip(rows, spectra):
            for c, (lo, hi) in zip(COLUMNS[mode][1:], bounds):
                row[c] = core.integrate(spec, lo, hi)
        self.set_rows(rows)
        temp = temperature(spectra[0].path)
        self.temperature.setValue(temp or 0)
        self.status.setText(tr("{n} Spektren übernommen.").format(n=len(spectra)) + " " + note)

    # ------------------------------------------------------------- Rechnung
    def series_values(self) -> tuple[np.ndarray, np.ndarray]:
        mode = self.mode.currentIndex()
        columns = COLUMNS[mode]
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
        a = np.array(data)
        t = a[:, 0] + self.offset.value()
        n = [s.value() for s in self.nh]
        if mode == reaction.UMSATZ:
            y = reaction.conversion(a[:, 1], a[:, 2], n[0], n[1])
        elif mode == reaction.EDUKT_STD:
            y = reaction.against_standard(a[:, 1], a[:, 2], n[0], n[2])
        elif mode == reaction.PRODUKT_STD:
            y = reaction.against_standard(a[:, 1], a[:, 2], n[1], n[2])
        else:
            y = a[:, 1]
        return t, y

    def _conc(self) -> tuple[float | None, str | None]:
        """(Konzentration je Einheit von y, Einheit) – (None, None): k bezogen auf [A]₀."""
        if self.mode.currentIndex() == reaction.DIREKT:
            unit = self.value_unit.currentText()
            return (None, None) if unit == "relativ" else (1.0, unit)
        if not self.conc.text().strip():
            return None, None
        try:
            c = _number(self.conc.text())
        except ValueError:
            c = 0.0
        if not (c > 0 and np.isfinite(c)):
            raise ValueError("Die Konzentration muss eine Zahl größer als 0 sein")
        return c, "mol/L"

    def calculate(self) -> None:
        self.result = self.data = None
        try:
            t, y = self.series_values()
            try:
                y0 = _number(self.y0.text()) if self.y0.text().strip() else None
                yinf = _number(self.plateau.text()) if self.plateau.text().strip() else None
            except ValueError:
                raise ValueError("Anfangswert und Plateau müssen Zahlen sein") from None
            if self.fit_plateau.isChecked():
                yinf = None
            elif yinf is None:
                yinf = reaction.default_plateau(self.mode.currentIndex(), y)
            scale, self.conc_unit = self._conc()
            self.result = reaction.analyse(t, y, y0, yinf, scale)
            self.data = t, y
            self.status.clear()
        except ValueError as e:
            self.status.setText(tr(str(e)))
        self._show()

    def _value_name(self) -> str:
        mode = self.mode.currentIndex()
        if mode == reaction.UMSATZ:
            return tr("Umsatz")
        return tr("Wert") if mode == reaction.DIREKT else tr("Verhältnis zum Standard")

    def _show(self) -> None:
        self.plot.clear()
        self.residual_plot.clear()
        self.text.clear()
        if self.result is None:
            return
        res, (t, y) = self.result, self.data
        unit = self.time_unit.currentText()
        order = self.order.currentData()
        self.plot.setLabel("left", self._value_name())
        self.residual_plot.setLabel("left", tr("Residuum"))
        self.residual_plot.setLabel("bottom", f"{tr('Zeit')} / {unit}")
        self.plot.plot(t, y, pen=None, symbol="o", symbolSize=7, symbolBrush="#2f6fb3")
        fit = res.fits.get(order)
        if fit:
            x = np.linspace(0, t[-1], 400)
            self.plot.plot(x, fit.curve(x), pen=pg.mkPen("#e67e22", width=1.5))
            self.residual_plot.addLine(y=0, pen=pg.mkPen("#888888"))
            self.residual_plot.plot(t, fit.residuals, pen=None, symbol="o", symbolSize=6, symbolBrush="#2f6fb3")
        self.text.setHtml(self.report())

    def report(self) -> str:
        res = self.result
        if res is None:
            return ""
        unit = self.time_unit.currentText()
        head = ["Ordnung", "k (95 %)", "Standardfehler", "t½ (95 %)", "R²", "AICc"]
        rows = []
        best = res.best()
        for o in reaction.ORDERS:
            f = res.fits.get(o)
            name = tr(("0. Ordnung", "1. Ordnung", "2. Ordnung")[o]) + (" *" if o == best else "")
            if f is None:
                rows.append([name, tr(res.errors[o]), "", "", "", ""])
                continue
            u = reaction.unit(o, unit, self.conc_unit)
            tq = (f.k_ci[1] - f.k_ci[0]) / 2
            th = (f.half_life_ci[1] - f.half_life_ci[0]) / 2
            rows.append([name, f"{reaction.label(o, self.conc_unit)} = {f.k:.4g} ± {tq:.2g} {u}", f"{f.k_se:.2g}",
                         f"{f.half_life:.4g} ± {th:.2g} {unit}", f"{f.r2:.5f}",
                         f"{f.aicc:.1f}" if np.isfinite(f.aicc) else "–"])
        table = "<table border='1' cellspacing='0' cellpadding='3'>" + "".join(
            "<tr>" + "".join(f"<td>{html.escape(tr(c))}</td>" for c in r) + "</tr>" for r in [head] + rows) + "</table>"
        notes = [tr("* kleinstes AICc. Intervalle: t-Verteilung; t½ bezieht sich auf die Hälfte bis zum Plateau."),
                 tr("Definition: −d[A]/dt = k (0.), k·[A] (1.), k·[A]² (2. Ordnung; gleiche Anfangskonzentrationen "
                    "bzw. 2A → P).")]
        f = res.fits.get(self.order.currentData())
        if f:
            start = tr("fest") if f.y0_se == 0 else f"± {f.y0_se:.2g}"
            end = tr("fest") if f.yinf_se == 0 else f"± {f.yinf_se:.2g}"
            notes.append(tr("Gezeigt: Anfangswert {a}, Plateau {b}, {n} Freiheitsgrade.").format(
                a=f"{f.y0:.4g} ({start})", b=f"{f.yinf:.4g} ({end})", n=f.dof))
        if res.low_conversion:
            notes.append("<b>" + tr("Umsatz im Messzeitraum nur {p} % (unter zwei Halbwertszeiten): Die Ordnungen "
                                    "lassen sich damit nicht verlässlich unterscheiden.").format(
                p=f"{100 * res.converted:.0f}") + "</b>")
        return table + "".join(f"<p>{n}</p>" for n in notes)

    def copy_result(self) -> None:
        if self.result is not None:
            QtWidgets.QApplication.clipboard().setText(self.text.toPlainText())

    def csv_rows(self) -> tuple[list[str], list[list[str]]]:
        t, y = self.data
        order = self.order.currentData()
        f = self.result.fits.get(order)
        head = [f"{tr('Zeit')} / {self.time_unit.currentText()}", self._value_name(),
                tr("Fit {o}. Ordnung").format(o=order), tr("Residuum")]
        rows = [[f"{a:.8g}", f"{b:.8g}", f"{f.curve(a):.8g}" if f else "", f"{f.residuals[i]:.4g}" if f else ""]
                for i, (a, b) in enumerate(zip(t, y))]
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
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, tr("CSV speichern …"), "reaktion.csv", "CSV (*.csv)")
        if path:
            try:
                self.write_csv(Path(path))
            except OSError as e:
                self.status.setText(str(e))

    def hand_over(self) -> None:
        order = self.order.currentData()
        f = self.result.fits.get(order) if self.result else None
        if f is None:
            self.status.setText(tr("Zuerst berechnen."))
            return
        if order != 1:
            self.status.setText(tr("Arrhenius und Eyring rechnen mit k in s⁻¹: nur k 1. Ordnung wird übergeben. "
                                   "Konstanten 0. und 2. Ordnung haben andere Einheiten."))
            return
        if self.temperature.value() <= 0:
            self.status.setText(tr("Zuerst die Temperatur in K eintragen."))
            return
        if self.app is None:
            return
        k = reaction.per_second(f.k, self.time_unit.currentText())
        self.app._tool("arrhenius_dialog")
        target = self.app._tool_dialogs["arrhenius_dialog"]
        kelvin = target.params["kelvin"]
        rows = [list(r) for r in target.values()]
        if not rows:
            kelvin.setChecked(True)
        temp = self.temperature.value() - (0 if kelvin.isChecked() else 273.15)
        target.set_rows(rows + [[temp, k]])
        self.status.setText(tr("k = {k} s⁻¹ bei {t} K übergeben.").format(k=f"{k:.4g}",
                                                                          t=f"{self.temperature.value():.2f}"))

    # ------------------------------------------------------------- Sitzung
    def state(self) -> dict:
        return {"mode": self.mode.currentIndex(), "rows": [r for r in self.rows() if any(r)],
                "nh": [s.value() for s in self.nh], "regions": [b.currentIndex() for b in self.regions],
                "time_unit": self.time_unit.currentText(), "offset": self.offset.value(), "conc": self.conc.text(),
                "value_unit": self.value_unit.currentText(), "y0": self.y0.text(), "plateau": self.plateau.text(),
                "fit_plateau": self.fit_plateau.isChecked(), "order": self.order.currentIndex(),
                "temperature": self.temperature.value(), "computed": self.result is not None}

    def restore(self, state: dict) -> None:
        if not state:
            return
        self.mode.setCurrentIndex(state.get("mode", 0))
        self.set_rows(state.get("rows", []))
        for box, v in zip(self.nh, state.get("nh", [])):
            box.setValue(v)
        for box, v in zip(self.regions, state.get("regions", [])):
            if 0 <= v < box.count():
                box.setCurrentIndex(v)
        self.time_unit.setCurrentText(state.get("time_unit", "min"))
        self.value_unit.setCurrentText(state.get("value_unit", "relativ"))
        self.offset.setValue(state.get("offset", 0))
        self.conc.setText(state.get("conc", ""))
        self.y0.setText(state.get("y0", ""))
        self.plateau.setText(state.get("plateau", ""))
        self.fit_plateau.setChecked(state.get("fit_plateau", False))
        self.order.setCurrentIndex(state.get("order", 0))
        self.temperature.setValue(state.get("temperature", 0))
        if state.get("computed"):
            self.calculate()
