"""Reiter „Kennwert gegen Größe“ im Vergleich und der Dialog zum Eintragen der Größe je Probe."""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from . import i18n, reaction, trend, ui, vergleich
from .i18n import tr
from .nmr.view import _fill, _table
from .plot import make_plot


def enter_values(parent, names: list[str], values: list, label: str, suggested: bool,
                 hint: str = "Vorschlag aus den Dateinamen: bitte prüfen, übernommen wird erst mit OK.") -> list | None:
    """Größe je Probe eintragen; Vorschläge gelten erst mit OK. None bei Abbruch, leere Zelle = keine Angabe."""
    d = QtWidgets.QDialog(parent, windowTitle=tr("Größe je Probe"))
    t = _table(["Probe", label])
    _fill(t, [[n, f"{v:g}" if isinstance(v, (int, float)) else ""] for n, v in zip(names, values)], editable={1})
    buttons = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok
                                         | QtWidgets.QDialogButtonBox.StandardButton.Cancel)
    buttons.accepted.connect(d.accept)
    buttons.rejected.connect(d.reject)
    lay = QtWidgets.QVBoxLayout(d)
    if suggested:
        note = QtWidgets.QLabel(tr(hint))
        note.setWordWrap(True)
        lay.addWidget(note)
    lay.addWidget(t)
    lay.addWidget(buttons)
    d.resize(460, 420)
    i18n.translate_tree(d)
    while True:
        if d.exec() != QtWidgets.QDialog.DialogCode.Accepted:
            d.deleteLater()
            return None
        out, bad = [], []
        for r, name in enumerate(names):
            text = t.item(r, 1).text().strip().replace(",", ".")
            try:
                v = float(text) if text else None
                if v is not None and not np.isfinite(v):
                    raise ValueError
                out.append(v)
            except ValueError:
                bad.append(name)
        if not bad:
            d.deleteLater()
            return out
        QtWidgets.QMessageBox.warning(d, tr("Größe je Probe"), tr("Keine Zahl: {a}").format(a=", ".join(bad)))


def weight_notes(points: list, mode: str, found: list) -> list[str]:
    """Ob und womit die Modelle gewichtet sind; ± bleibt das 95-%-Intervall mit Student t."""
    sigma, source = trend.uncertainties(points, mode)
    if sigma is None:
        why = (tr("abgeschaltet") if mode == "none" else
               tr("nicht jeder Punkt hat eine SD > 0 (Gruppen mit n ≥ 2)"))
        return [tr("Modelle ungewichtet auf die Mittelwerte ({why}); ± ist das 95-%-Intervall.").format(why=why)]
    notes = [tr("Modelle gewichtet (1/s²), {what}; ± ist das 95-%-Intervall (Student t, mit der Streuung um die Kurve "
                "skaliert). χ²_red weit über 1: Streuung größer als die Unsicherheiten erklären.").format(
        what=tr("s = SD/√n je Punkt") if source == "each" else tr("s = gepoolte SD/√n"))]
    few = min(p.n for p in points)
    if few < trend.MIN_OWN_SD:
        notes.append(tr("Nur n = {n} Wiederholungen: Eine SD daraus ist selbst sehr unsicher. {then}").format(
            n=few, then=tr("Deshalb gepoolt; die Gewichte unterscheiden sich nur durch n.") if source == "pooled" else
            tr("Das 95-%-Intervall ist dann deutlich zu eng; mit ungewichtet vergleichen.")))
    return notes


class ModelPanel:
    """„Modelle vergleichen“: Bedienzeile, Residuen und Modelltabelle zu ``TrendPanel``."""

    def __init__(self, panel: "TrendPanel") -> None:
        self.panel, state = panel, panel.view.state
        self.found: list[trend.Model] = []
        self.delta: dict[str, float] | None = None
        self.shown = state.get("trend_model", "")
        self.model = ui.choice(())
        self.model.currentIndexChanged.connect(lambda _: self._set("trend_model", self.model.currentData()))

        def edit(key: str, tip: str) -> QtWidgets.QLineEdit:
            e = QtWidgets.QLineEdit(str(state.get(key, "")), maximumWidth=80, toolTip=tr(tip))
            e.editingFinished.connect(lambda: self._set(key, e.text().strip()))
            return e

        self.y0 = edit("trend_y0", "Leer: mitangepasst")
        self.yinf = edit("trend_yinf", "Leer: mitangepasst")
        self.at = edit("trend_at", "Nur innerhalb des Messbereichs")
        self.temperature = QtWidgets.QDoubleSpinBox(decimals=2, maximum=5000, suffix=" K")
        self.temperature.setSpecialValueText("–")
        self.temperature.setValue(float(state.get("trend_temp", 0.0)))
        self.temperature.valueChanged.connect(lambda v: state.__setitem__("trend_temp", v))
        self.handover = ui.button("k an Arrhenius/Eyring", self.hand_over,
                                  "k 1. Ordnung in s⁻¹ mit Standardfehler und der Temperatur übergeben")
        self.weighting = ui.choice((("auto", "gewichtet (1/s²), Wahl nach n"), ("each", "gewichtet, SD je Punkt"),
                                    ("none", "ungewichtet")))
        ui.pick(self.weighting, state.get("trend_weight", "auto"))
        self.weighting.currentIndexChanged.connect(lambda _: self._set("trend_weight", self.weighting.currentData()))
        label = lambda t: QtWidgets.QLabel(tr(t))
        self.bar = ui.row(label("Kurve"), self.model, label("Anfangswert"), self.y0, label("Plateau"), self.yinf,
                          label("Wert bei t ="), self.at, label("T"), self.temperature, self.handover)
        self.bar = ui.column(self.bar, ui.row(label("Gewichte"), self.weighting))
        self.residual_plot, vb = make_plot("")
        vb.invertX(False)
        self.residual_plot.getPlotItem().showAxis("left")
        self.table = _table([""])
        self.status = ""

    def _set(self, key: str, value) -> None:
        if value is not None:
            self.panel.view.state[key] = value
        self.status = ""
        self.panel.refresh()

    def _number(self, edit: QtWidgets.QLineEdit, notes: list[str]) -> float | None:
        text = edit.text().strip().replace(",", ".")
        try:
            v = float(text) if text else None
            if v is None or np.isfinite(v):
                return v
        except ValueError:
            pass
        notes.append(tr("Keine Zahl: {a}").format(a=edit.text()))
        return None

    def refresh(self, active: bool, column: int) -> list[str]:
        """Modelle rechnen und zeichnen; gibt die Hinweise zurück."""
        p = self.panel
        self.found, self.delta = [], None
        self.bar.setVisible(active)
        self.residual_plot.setVisible(active)
        p.tabs.setTabVisible(1, active)
        self.residual_plot.clear()
        self.table.setRowCount(0)
        if not active:
            return []
        p.tabs.setCurrentIndex(1)
        q = p.view.quantity()
        if q["kind"] != "time" or not p.points:
            return [tr("Modelle brauchen die Größe Zeit mit Werten je Probe.")]
        notes = [self.status] if self.status else []
        name = vergleich.COLUMNS[p.view.method][column][0]
        unit = name.split(" / ")[1] if " / " in name else ""
        size = p.view.method == "dls" or name.startswith("Kristallit")
        y0, yinf, at = (self._number(e, notes) for e in (self.y0, self.yinf, self.at))
        mode = self.weighting.currentData()
        self.found, errors = trend.models(p.points, q["unit"], unit, y0, yinf, lsw=size, weighting=mode)
        self.delta = trend.ranking(self.found)
        x = [pt.x for pt in p.points]
        if at is not None and not x[0] <= at <= x[-1]:
            notes.append(tr("t = {t} liegt außerhalb des Messbereichs ({a} bis {b}): kein Wert.").format(
                t=f"{at:g}", a=f"{x[0]:g}", b=f"{x[-1]:g}"))
            at = None
        if self.delta:
            self.found.sort(key=lambda m: m.aicc)
            notes.append(tr("AICc vergleicht nur die angebotenen Modelle; keines gilt damit als richtig. Residuen "
                            "ansehen."))
            if len(p.points) < 10:
                notes.append(tr("Nur {n} Punkte: Unterschiede im AICc sind wenig belastbar.").format(n=len(p.points)))
        elif len(self.found) > 1:
            notes.append(tr("Zu wenige Punkte für AICc ({n}): keine Rangliste.").format(n=len(p.points)))
        notes += weight_notes(p.points, mode, self.found)
        if any(m.key == "lsw" for m in self.found):
            notes.append(tr("Ein guter LSW-Fit beweist keine Ostwald-Reifung; auch Aggregation oder andere Gesetze "
                            "können passen."))
            if p.view.method == "dls":
                notes.append(tr("DLS-Größen sind intensitätsgewichtet."))
        chi = any(m.chi2 is not None for m in self.found)
        head = ["Modell", "Parameter", "AICc", "ΔAICc"] + (["χ²_red"] if chi else []) + ([tr("Wert bei t = {t}").format(t=f"{at:g}")]
                                                           if at is not None else [])
        rows = []
        for m in self.found:
            row = [tr(m.name), m.params.replace("(fest)", f"({tr('fest')})"),
                   f"{m.aicc:.1f}" if np.isfinite(m.aicc) else "–",
                   f"{self.delta[m.key]:.1f}" if self.delta else "–"]
            if chi:
                row.append(f"{m.chi2:.3g}" if m.chi2 is not None else "–")
            if at is not None:
                row.append(f"{trend.pm(float(m.curve(at)), float(m.band(at)))} {unit}".strip())
            rows.append(row)
        rows += [[tr(n), tr(e), "–", "–"] + ([""] * (chi + (at is not None))) for n, e in errors.items()]
        self.table.setColumnCount(len(head))
        self.table.setHorizontalHeaderLabels([tr(h) for h in head])
        _fill(self.table, rows)
        self.table.resizeColumnsToContents()
        self._draw(x, unit)
        return notes

    def _draw(self, x: list[float], unit: str) -> None:
        keys = [m.key for m in self.found]
        self.model.blockSignals(True)
        self.model.clear()
        for m in self.found:
            self.model.addItem(tr(m.name), m.key)
        wanted = self.panel.view.state.get("trend_model")
        self.model.setCurrentIndex(keys.index(wanted) if wanted in keys else 0 if keys else -1)
        self.model.blockSignals(False)
        self.handover.setEnabled("o1" in keys)
        if not self.found:
            return
        m = self.found[self.model.currentIndex()]
        t = np.linspace(x[0], x[-1], 200)
        self.panel.plot.addItem(pg.PlotDataItem(t, m.curve(t), pen=pg.mkPen("#d55e00", width=1.6)))
        rp = self.residual_plot
        rp.setLabel("bottom", tr(trend.axis_label(self.panel.view.quantity())))
        rp.setLabel("left", tr("Residuum") + (f" / {unit}" if unit else ""))
        rp.addItem(pg.InfiniteLine(0, angle=0, pen=pg.mkPen("#888888")))
        rp.plot(np.array(x), m.residuals, pen=None, symbol="o", symbolSize=8, symbolBrush="#d55e00", symbolPen=None)
        rp.getPlotItem().getViewBox().autoRange(padding=0.08)

    def hand_over(self) -> None:
        m = next((m for m in self.found if m.key == "o1"), None)
        temp = self.temperature.value()
        unit = self.panel.view.quantity()["unit"]
        if m is None or unit not in ("s", "min", "h", "d"):
            self.status = tr("Kein k 1. Ordnung mit bekannter Zeiteinheit (s, min, h, d).")
        elif temp <= 0:
            self.status = tr("Zuerst die Temperatur in K eintragen.")
        else:
            k, se = reaction.per_second(m.k, unit), reaction.per_second(m.k_se, unit)
            app = self.panel.view.dialog.window_
            app._tool("arrhenius_dialog")
            target = app._tool_dialogs["arrhenius_dialog"]
            kelvin = target.params["kelvin"]
            rows = [list(r) for r in target.values()]
            if not rows:
                kelvin.setChecked(True)
            new = [float(f"{v:g}") for v in (temp - (0 if kelvin.isChecked() else 273.15), k, se)]  # wie in der Tabelle
            if new not in rows:  # zweiter Klick: derselbe Wert zählt nicht doppelt
                target.set_rows(rows + [new])
            self.status = tr("k = {k} s⁻¹ bei {t} K übergeben.").format(k=f"{k:.4g}", t=f"{temp:.2f}")
        self.panel.refresh()

    def csv_rows(self) -> list[list[str]]:
        if not self.found:
            return []
        t = self.table
        rows = [[], [t.horizontalHeaderItem(c).text() for c in range(t.columnCount())]]
        rows += [[t.item(r, c).text() for c in range(t.columnCount())] for r in range(t.rowCount())]
        rows += [[], [tr("Residuen")] + [tr(m.name) for m in self.found]]
        rows += [[pt.name] + [f"{m.residuals[i]:.4g}" for m in self.found] for i, pt in enumerate(self.panel.points)]
        return [["'" + r[0] if r and r[0].startswith(("=", "@")) else r[0], *r[1:]] if r else r for r in rows]


class TrendPanel(QtWidgets.QWidget):
    """Kennwert gegen die Größe: Gruppen als Mittelwert ± SD, auf Wunsch eine Ausgleichsgerade."""

    def __init__(self, view) -> None:
        super().__init__()
        self.view = view
        state = view.state
        self.column = ui.choice(tuple((i, c) for i, (c, _) in enumerate(vergleich.COLUMNS[view.method])))
        ui.pick(self.column, state.get("trend_column", 0))
        self.fit = ui.choice((("none", "keine Gerade"), ("plain", "Gerade, ungewichtet"),
                              ("weighted", "Gerade, gewichtet (1/SEM²)"), ("models", "Modelle vergleichen")))
        ui.pick(self.fit, state.get("trend_fit", "none"))
        self.column.currentIndexChanged.connect(lambda _: self._set("trend_column", self.column.currentData()))
        self.fit.currentIndexChanged.connect(lambda _: self._set("trend_fit", self.fit.currentData()))
        self.plot, self.vb = make_plot("")
        self.vb.invertX(False)
        self.plot.getPlotItem().showAxis("left")
        self.table = _table([""])
        self.info = ui.Hint()
        bar = ui.row(QtWidgets.QLabel(tr("Kennwert")), self.column, self.fit,
                     ui.button("Bild exportieren …", self.export_image),
                     ui.button("Tabelle exportieren (CSV) …", self.export_table))
        self.models = ModelPanel(self)
        split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        split.setChildrenCollapsible(False)
        split.addWidget(self.plot)
        split.addWidget(self.models.residual_plot)
        self.tabs = QtWidgets.QTabWidget()
        self.tabs.addTab(self.table, tr("Punkte"))
        self.tabs.addTab(self.models.table, tr("Modelle"))
        split.addWidget(ui.column(self.tabs, self.info))
        split.setSizes([360, 130, 220])
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 4, 0, 0)
        lay.addLayout(bar)
        lay.addWidget(self.models.bar)
        lay.addWidget(split, 1)
        self.points: list[trend.Point] = []
        self.line: trend.Line | None = None

    def _set(self, key: str, value) -> None:
        self.view.state[key] = value
        self.refresh()

    def refresh(self) -> None:
        v = self.view
        col = self.column.currentData()
        name = vergleich.COLUMNS[v.method][col][0]
        xlabel = trend.axis_label(v.quantity())
        self.plot.clear()
        self.plot.setLabel("bottom", tr(xlabel))
        self.plot.setLabel("left", tr(name))
        self.line, notes = None, []
        if col in v.apart():
            self.points, skipped = [], []
            notes.append(tr("Bei verschiedener Strahlung nicht vergleichbar: d auftragen."))
        else:
            self.points, skipped = trend.points(v.method, v.entries, col, v.state.get("lo", 0.0), v.apart())
        if skipped:
            notes.append(tr("Ohne Punkt (keine oder uneinheitliche Größe, Kennwert nicht bestimmbar): {a}").format(
                a=", ".join(skipped)))
        if self.points:
            x, y = np.array([p.x for p in self.points]), np.array([p.y for p in self.points])
            sd = np.array([p.sd or 0.0 for p in self.points])
            if sd.any():
                width = 0.012 * (float(np.ptp(x)) or 1.0)
                self.plot.addItem(pg.ErrorBarItem(x=x, y=y, top=sd, bottom=sd, beam=width, pen=pg.mkPen("#333333")))
                notes.append(tr("Fehlerbalken: Standardabweichung der Gruppe."))
            self.plot.plot(x, y, pen=None, symbol="o", symbolSize=9, symbolBrush="#0072b2", symbolPen=None)
        else:
            notes.append(tr("Größe je Probe eintragen (rechts), dann erscheinen hier die Punkte."))
        kind = self.fit.currentData()
        notes = self.models.refresh(kind == "models", col) + notes
        if kind not in ("none", "models") and self.points:
            fit = trend.line(self.points, kind == "weighted")
            if isinstance(fit, str):
                notes.append(tr(fit))
            else:
                self.line = fit
                ends = np.array([self.points[0].x, self.points[-1].x])
                self.plot.plot(ends, fit.slope * ends + fit.intercept, pen=pg.mkPen("#d55e00", width=1.6))
                a, b, r2 = trend.line_values(fit)
                text = tr("Gerade {kind}, n = {n}: Steigung = {a}; Achsenabschnitt = {b}; R² = {r}. ± Standardfehler "
                          "aus der Streuung um die Gerade.").format(
                    kind=tr("gewichtet (1/SEM²)" if fit.weighted else "ungewichtet"), n=fit.n, a=a, b=b, r=r2)
                notes.insert(0, text)
                from scipy.stats import t as student

                notes.insert(1, tr("95-%-Intervall: ± mal t = {t} ({f} Freiheitsgrade).").format(
                    t=f"{student.ppf(0.975, fit.n - 2):.2f}", f=fit.n - 2))
                if fit.weighted:
                    chi = sum(p.n / p.sd ** 2 * (p.y - fit.slope * p.x - fit.intercept) ** 2 for p in self.points)
                    notes.insert(2, tr("χ²_red = {c}").format(c=f"{chi / (fit.n - 2):.3g}"))
                    if min(p.n for p in self.points) < trend.MIN_OWN_SD:
                        notes.insert(3, tr("Gewichte aus weniger als 5 Wiederholungen sind sehr unsicher: Die "
                                           "Fehlerangaben sind dann zu klein; mit ungewichtet vergleichen."))
        self.info.setText(" · ".join(notes))
        head, rows = self.table_data()
        self.table.setColumnCount(len(head))
        self.table.setHorizontalHeaderLabels([tr(h) for h in head])
        _fill(self.table, rows)
        self.vb.autoRange(padding=0.08)

    def table_data(self) -> tuple[list[str], list[list[str]]]:
        name, f = vergleich.COLUMNS[self.view.method][self.column.currentData()]
        head = ["Probe", trend.axis_label(self.view.quantity()), name, "SD", "n"]
        return head, [[p.name, f"{p.x:g}", format(p.y, f), "–" if p.sd is None else f"{p.sd:.3g}", str(p.n)]
                      for p in self.points]

    def export_image(self) -> None:
        from .abbildung_view import exportieren

        exportieren(self, self.plot.getPlotItem(), tr("Vergleich"))

    def export_table(self) -> None:
        f, _ = QtWidgets.QFileDialog.getSaveFileName(self, tr("Tabelle exportieren"),
                                                     ui.settings().value("last_dir", ""), "CSV (*.csv)")
        if f:
            self.write_csv(Path(f if f.lower().endswith(".csv") else f + ".csv"))

    def write_csv(self, path: Path) -> None:
        head, rows = self.table_data()
        try:
            with open(path, "w", newline="", encoding="utf-8-sig") as fh:
                w = csv.writer(fh, delimiter=";")
                w.writerow([tr(h) for h in head])
                w.writerows([["'" + r[0] if r[0].startswith(("=", "@")) else r[0], *r[1:]] for r in rows])
                if self.line:
                    a, b, r2 = trend.line_values(self.line)
                    w.writerow([])
                    w.writerow([tr("Steigung"), a])
                    w.writerow([tr("Achsenabschnitt"), b])
                    w.writerow(["R²", r2])
                    w.writerow([tr("Gewichtung"), tr("1/SEM²" if self.line.weighted else "keine")])
                    w.writerow(["n", self.line.n])
                w.writerows(self.models.csv_rows())
        except OSError as e:
            QtWidgets.QMessageBox.warning(self, tr("Exportieren"), tr(str(e)))
