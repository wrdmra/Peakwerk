"""Reiter „Kennwert gegen Größe“ im Vergleich und der Dialog zum Eintragen der Größe je Probe."""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from . import i18n, trend, ui, vergleich
from .i18n import tr
from .nmr.view import _fill, _table
from .plot import make_plot


def enter_values(parent, names: list[str], values: list, label: str, suggested: bool) -> list | None:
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
        note = QtWidgets.QLabel(tr("Vorschlag aus den Dateinamen: bitte prüfen, übernommen wird erst mit OK."))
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


class TrendPanel(QtWidgets.QWidget):
    """Kennwert gegen die Größe: Gruppen als Mittelwert ± SD, auf Wunsch eine Ausgleichsgerade."""

    def __init__(self, view) -> None:
        super().__init__()
        self.view = view
        state = view.state
        self.column = ui.choice(tuple((i, c) for i, (c, _) in enumerate(vergleich.COLUMNS[view.method])))
        ui.pick(self.column, state.get("trend_column", 0))
        self.fit = ui.choice((("none", "keine Gerade"), ("plain", "Gerade, ungewichtet"),
                              ("weighted", "Gerade, gewichtet (1/SEM²)")))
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
        split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        split.addWidget(self.plot)
        split.addWidget(ui.column(self.table, self.info))
        split.setSizes([440, 190])
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 4, 0, 0)
        lay.addLayout(bar)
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
        if kind != "none" and self.points:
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
        except OSError as e:
            QtWidgets.QMessageBox.warning(self, tr("Exportieren"), tr(str(e)))
