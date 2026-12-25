"""Auswertedialoge für Wertepaare: DOSY, Kalibriergerade, Arrhenius/Eyring. Eine Tabelle (aus der Zwischenablage
einfügbar), Parameter, Ergebnistext und Diagramm; gerechnet wird in den Kernen `nmr.dosy`, `uv.calibration`, `kinetics`."""

from __future__ import annotations

from .i18n import tr, translated_items

import re
from collections.abc import Callable

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets

from . import ui

Plot = dict  # x, y (Punkte), fx, fy (Gerade), xlabel, ylabel
STALE = "Achtung: Die Tabelle stammt aus anderen Daten als den jetzt geöffneten – bei Bedarf neu übernehmen."


def numbers(text: str, n: int, extra: int = 0) -> list[list[float]]:
    """Zahlenzeilen mit mindestens ``n`` Werten aus eingefügtem Text (Tab, ';' oder Leerraum; Dezimalkomma); bis zu
    ``extra`` weitere Werte bleiben erhalten."""
    rows = []
    for line in text.splitlines():
        parts = re.split(r"[\t;]+|\s{2,}|\s", line.strip())
        try:
            nums = [float(p.replace(",", ".")) for p in parts if p]
        except ValueError:
            continue  # Kopfzeilen überspringen
        if len(nums) >= n:
            rows.append(nums[:n + extra])
    return rows


class TableFitDialog(QtWidgets.QDialog):
    """``compute(rows, p)`` bekommt die gültigen Zeilen (n, Spalten) und die Parameter und gibt (Text, Plot) zurück;
    ``ValueError`` wird als Meldung angezeigt. Spalten ab der dritten sind freiwillig (leer → NaN)."""

    def __init__(self, title: str, headers: list[str], params: list[tuple[str, str, QtWidgets.QWidget]],
                 compute: Callable[[np.ndarray, dict], tuple[str, Plot]], hint: str = "",
                 parent: QtWidgets.QWidget | None = None) -> None:
        super().__init__(parent)
        self.setWindowTitle(tr(title))
        self.setModal(False)
        self.resize(760, 460)
        self.compute, self.params = compute, {k: w for k, _, w in params}
        self.measurement_source = self.source_key = None
        self.origin: str | None = None  # Kennung der Daten, aus denen die Tabelle übernommen wurde (None: von Hand)
        self.hint = hint
        self.table = QtWidgets.QTableWidget(8, len(headers))
        self.headers = list(headers)
        self.table.setHorizontalHeaderLabels(translated_items(self.headers))
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.setMinimumWidth(240)
        form = QtWidgets.QFormLayout()
        for _, label, w in params:
            form.addRow(label, w)
        self.result = QtWidgets.QLabel(hint)
        self.result.setWordWrap(True)
        self.plot = pg.PlotWidget()
        self.plot.setBackground("w")
        self.plot.showGrid(x=True, y=True, alpha=0.2)
        left = QtWidgets.QVBoxLayout()
        left.addWidget(QtWidgets.QLabel("Werte eintragen oder aus Excel/Textdatei einfügen (Strg+V):"))
        left.addWidget(self.table, 1)
        left.addLayout(form)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(ui.button("Einfügen", self.paste, "Zwei Spalten aus der Zwischenablage"))
        row.addWidget(ui.button("Leeren", lambda: self.set_rows([])))
        row.addWidget(ui.button("Berechnen", self.calculate, primary=True))
        self.import_button = ui.button(tr("Aus Messdaten übernehmen"), self.import_measurements)
        self.import_button.hide()
        row.addWidget(self.import_button)
        left.addLayout(row)
        right = QtWidgets.QVBoxLayout()
        right.addWidget(self.plot, 1)
        right.addWidget(self.result)
        lay = QtWidgets.QHBoxLayout(self)
        lay.addLayout(left, 1)
        lay.addLayout(right, 2)
        QtGui.QShortcut(QtGui.QKeySequence.StandardKey.Paste, self.table, self.paste)
        self.table.itemChanged.connect(self._edited)

    def _edited(self, _item) -> None:
        self.origin = None  # von Hand geändert: ab jetzt eigene Werte des Nutzers

    def set_source(self, source, label="Aus Messdaten übernehmen", key=None):
        """``key()`` kennzeichnet die Daten hinter ``source`` (z. B. der Dateipfad)."""
        self.measurement_source, self.source_key = source, key
        self.import_button.setText(tr(label))
        self.import_button.show()

    def import_measurements(self):
        if self.measurement_source is None:
            return
        try:
            rows, params, headers = self.measurement_source()
        except ValueError as e:
            if self.origin is not None:  # übernommene Werte der vorigen Datei nicht stehen lassen
                self.set_rows([])
            else:
                self._clear_result()
            self.result.setText(tr(str(e)))
            return
        self.set_rows(rows)
        self.restore({"params": params})
        if headers:
            self.headers = list(headers)
            self.table.setHorizontalHeaderLabels(translated_items(self.headers))
        self.origin = self._current_key()

    def _current_key(self) -> str | None:
        if self.source_key is None:
            return None
        try:
            return str(self.source_key())
        except ValueError:
            return None

    def stale(self) -> bool:
        """Die Tabelle stammt aus anderen Daten als den jetzt geöffneten."""
        return self.origin is not None and self.source_key is not None and self._current_key() != self.origin

    def check_source(self) -> None:
        """Nach einem Dateiwechsel darf das alte Ergebnis nicht als gültig dastehen (die Tabelle bleibt)."""
        if self.stale():
            self._clear_result()
            self.result.setText(f"<i>{tr(STALE)}</i>")

    def changeEvent(self, event) -> None:
        if event.type() == QtCore.QEvent.Type.ActivationChange and self.isActiveWindow():
            self.check_source()
        super().changeEvent(event)

    def _clear_result(self) -> None:
        self.plot.clear()
        self.result.setText(tr(self.hint))

    def set_rows(self, rows) -> None:
        self.origin = None
        self._clear_result()
        self.table.blockSignals(True)
        self.table.clearContents()
        self.table.setRowCount(max(8, len(rows) + 1))
        for r, row in enumerate(rows):
            for c, v in enumerate(row):
                if np.isfinite(v):
                    self.table.setItem(r, c, QtWidgets.QTableWidgetItem(f"{v:g}"))
        self.table.blockSignals(False)

    def paste(self) -> None:
        rows = numbers(QtWidgets.QApplication.clipboard().text(), 2, self.table.columnCount() - 2)
        if rows:
            self.set_rows(rows)

    def values(self) -> np.ndarray:
        out = []
        n = self.table.columnCount()
        for r in range(self.table.rowCount()):
            cells = [self.table.item(r, c) for c in range(n)]
            if all(c and c.text().strip() for c in cells[:2]):
                try:
                    out.append([float(c.text().replace(",", ".")) if c and c.text().strip() else np.nan for c in cells])
                except ValueError:
                    pass
        return np.array(out, float).reshape(-1, n)

    def state(self) -> dict:
        return {"headers": self.headers, "origin": self.origin,
                "rows": [[self.table.item(r, c).text() if self.table.item(r, c) else ""
                          for c in range(self.table.columnCount())] for r in range(self.table.rowCount())],
                "params": {k: (w.value() if hasattr(w, "value") else w.isChecked()) for k, w in self.params.items()}}

    def restore(self, state: dict) -> None:
        if "headers" in state:
            self.headers = list(state["headers"]) + self.headers[len(state["headers"]):]
            self.table.setHorizontalHeaderLabels(translated_items(self.headers))
        if "rows" in state:
            self.table.blockSignals(True)
            self.table.clearContents()
            self.table.setRowCount(max(8, len(state["rows"])))
            for r, row in enumerate(state["rows"]):
                for c, text in enumerate(row[:self.table.columnCount()]):
                    if text:
                        self.table.setItem(r, c, QtWidgets.QTableWidgetItem(str(text)))
            self.table.blockSignals(False)
        if "origin" in state:
            self.origin = state["origin"]
        for k, value in state.get("params", {}).items():
            if k in self.params:
                w = self.params[k]
                if hasattr(w, "setValue"):
                    w.setValue(value)
                else:
                    w.setChecked(value)

    def calculate(self) -> None:
        p = {k: (w.value() if hasattr(w, "value") else w.isChecked()) for k, w in self.params.items()}
        try:
            text, pl = self.compute(self.values(), p)
        except ValueError as e:
            self.plot.clear()
            self.result.setText(f"<i>{tr(str(e))}</i>")
            return
        self.result.setText(f"<i>{tr(STALE)}</i><br>{text}" if self.stale() else text)
        self.plot.clear()
        self.plot.setLabel("bottom", tr(pl["xlabel"]))
        self.plot.setLabel("left", tr(pl["ylabel"]))
        self.plot.plot(pl["fx"], pl["fy"], pen=pg.mkPen("#e67e22", width=1.5))
        self.plot.plot(pl["x"], pl["y"], pen=None, symbol="o", symbolSize=7, symbolBrush="#2f6fb3")


def _spin(value: float, lo: float, hi: float, decimals: int, suffix: str = "") -> QtWidgets.QDoubleSpinBox:
    s = QtWidgets.QDoubleSpinBox(decimals=decimals, minimum=lo, maximum=hi, value=value)
    s.setSuffix(suffix)
    return s


# ------------------------------------------------------------------ DOSY
def _dosy(rows: np.ndarray, p: dict) -> tuple[str, Plot]:
    from .nmr import dosy

    g = rows[:, 0] / 100 * p["gmax"] if p["percent"] else rows[:, 0]
    shift = p.get("shift", 0.0)
    big = (p["big"] + (shift if p.get("apply") else 0.0)) / 1000
    f = dosy.fit_diffusion(g, rows[:, 1], p["delta"] / 1000, big)
    ok = rows[:, 1] > 0
    b = dosy.b_value(g[ok], p["delta"] / 1000, big)
    r = dosy.stokes_einstein_radius(f.d, p["temp"], p["eta"] / 1000)
    txt = (f"<b>D = {f.d * 1e10:.3f} ± {f.sd * 1e10:.3f} · 10⁻¹⁰ m²/s</b> (R² = {f.r2:.4f})<br>"
           f"hydrodynamischer Radius {r * 1e10:.2f} Å (Stokes-Einstein, {p['temp']:g} K, η = {p['eta']:g} mPa·s)")
    if shift:
        old = p["big"] - p["delta"] / 3
        change = (old / (old + shift) - 1) * 100
        txt += "<br>" + (tr(f"Δ-Korrektur {shift:+.4f} ms angewendet (D {change:+.2f} %).") if p.get("apply") else
                         tr(f"Δ-Korrektur {shift:+.4f} ms nicht angewendet; mit ihr änderte sich D um {change:+.2f} %."))
    return txt, dict(x=b / 1e9, y=np.log(rows[ok, 1]), fx=b / 1e9, fy=np.log(f.i0) - f.d * b,
                     xlabel="b / 10⁹ s m⁻²", ylabel="ln I")


class DosyDialog(TableFitDialog):
    def import_measurements(self):
        super().import_measurements()
        key = self._current_key()
        if self.origin is None or key is None:
            return
        from .nmr import dosy
        from .nmr.dosy_map_view import correction_note

        if dosy.is_dosy(key):
            self.result.setText(correction_note(dosy.correction(key), self.params["apply"].isChecked()))

    def check_source(self):
        super().check_source()
        if self.source_key is not None:
            self.map_panel.check_source(self._current_key())

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        from .nmr.dosy_map_view import DosyMapPanel
        single = QtWidgets.QWidget()
        single.setLayout(self.layout())
        self.map_panel = DosyMapPanel(self)
        self.tabs = QtWidgets.QTabWidget()
        self.tabs.addTab(self.map_panel, tr("Alle Signale"))
        self.tabs.addTab(single, tr("Einzelsignal"))
        QtWidgets.QVBoxLayout(self).addWidget(self.tabs)
        self.resize(1250, 730)

    def state(self):
        return super().state() | {"map": self.map_panel.state(), "tab": self.tabs.currentIndex()}

    def restore(self, state):
        super().restore(state)
        if "map" in state:
            self.map_panel.restore(state["map"])
        if "tab" in state:
            self.tabs.setCurrentIndex(state["tab"])


def dosy_dialog(parent=None) -> TableFitDialog:
    params = [("percent", "Gradient in % von g_max", QtWidgets.QCheckBox()),
              ("gmax", "g_max (T/m)", _spin(0.5, 0.001, 100, 3)), ("delta", "δ Gradientenlänge (ms)", _spin(2.0, 0.01, 100, 2)),
              ("big", "Δ Diffusionszeit (ms)", _spin(100.0, 0.1, 5000, 1)), ("temp", "Temperatur (K)", _spin(298.15, 1, 1000, 2)),
              ("eta", "Viskosität (mPa·s)", _spin(0.89, 0.001, 1000, 3)),
              ("shift", "Δ-Korrektur Pulsform/Pause (ms)", _spin(0.0, -100, 100, 4)),
              ("apply", "Δ-Korrektur anwenden", QtWidgets.QCheckBox())]
    params[0][2].setChecked(True)
    params[-1][2].setChecked(True)  # Δ-Korrektur: ohne bekannte Pulsfolge ist sie 0
    params[2][2].setToolTip(tr("Rechteckäquivalent: Scheitelwert × Integralfaktor der Pulsform (SMSQ10.100: 0,900; SINE.100: 0,637)."))
    return DosyDialog("DOSY-Auswertung …", ["Gradient", "Intensität"], params, _dosy,
                          "Signalintensität eines Peaks gegen den Gradienten (Integrale je Gradientenschritt).", parent)


# ------------------------------------------------------------------ UV-Kalibrierung
def _calib(rows: np.ndarray, p: dict) -> tuple[str, Plot]:
    from .uv.calibration import calibrate, concentration

    c = calibrate(rows[:, 0], rows[:, 1])
    txt = (f"<b>A = {c.slope:.4g}·c + {c.intercept:.4g}</b> (R² = {c.r2:.5f}, n = {c.n})<br>"
           f"Nachweisgrenze {c.lod:.3g}, Bestimmungsgrenze {c.loq:.3g} (Einheit der Konzentration); "
           "Steigung = ε·d für Konzentration in mol/L.")
    if p["unknown"] > 0:
        txt += f"<br>Probe: A = {p['unknown']:g} → c = {concentration(c, p['unknown']):.4g}"
    xs = np.array([rows[:, 0].min(), rows[:, 0].max()])
    return txt, dict(x=rows[:, 0], y=rows[:, 1], fx=xs, fy=c.slope * xs + c.intercept, xlabel="c", ylabel="A")


def calibration_dialog(parent=None) -> TableFitDialog:
    return TableFitDialog("Kalibriergerade (UV/Vis)", ["c", "A"], [("unknown", "Probe A (optional)", _spin(0.0, 0.0, 100, 4))],
                          _calib, "Konzentration (beliebige Einheit) und Absorption bei der Messwellenlänge.", parent)


# ------------------------------------------------------------------ Reaktionsverfolgung
def reaction_dialog(parent=None) -> QtWidgets.QDialog:
    from .reaction_view import ReactionDialog

    return ReactionDialog(parent)


# ------------------------------------------------------------------ NMR bei mehreren Temperaturen
def vt_dialog(parent=None) -> QtWidgets.QDialog:
    from .nmr.vt_view import VtDialog

    return VtDialog(parent)


# ------------------------------------------------------------------ Titration
def titration_dialog(parent=None) -> QtWidgets.QDialog:
    from .titration_view import TitrationDialog

    return TitrationDialog(parent)
# ------------------------------------------------------------------ Ansatzrechner
def ansatz_dialog(parent=None) -> QtWidgets.QDialog:
    from .ansatz_view import AnsatzDialog

    return AnsatzDialog(parent)


# ------------------------------------------------------------------ Arrhenius/Eyring
def _arrh(rows: np.ndarray, p: dict) -> tuple[str, Plot]:
    from . import kinetics

    t = rows[:, 0] + (0 if p["kelvin"] else 273.15)
    k, se = rows[:, 1], rows[:, 2]
    weighted = bool(p["weighted"])
    a, e = kinetics.arrhenius(t, k, se if weighted else None), kinetics.eyring(t, k, se if weighted else None)
    pm = bool(np.isfinite(se).any())  # ohne u(k)-Spalte bleibt die Ausgabe wie bisher

    def num(v: float, half: float, fmt: str) -> str:
        return f"{v:{fmt}} ± {half:{fmt}}" if pm else f"{v:{fmt}}"

    txt = (f"<b>Arrhenius:</b> Eₐ = {num(a.ea_kj, a.ea_half, '.2f')} kJ/mol, ln A = {num(a.ln_a, a.ln_a_half, '.2f')} "
           f"(R² = {a.r2:.4f})<br><b>Eyring:</b> ΔH‡ = {num(e.dh_kj, e.dh_half, '.2f')} kJ/mol, "
           f"ΔS‡ = {num(e.ds_j, e.ds_half, '.1f')} J/(mol·K), ΔG‡(298 K) = {num(e.dg_kj, e.dg_half, '.2f')} kJ/mol "
           f"(R² = {e.r2:.4f}); k in s⁻¹ vorausgesetzt")
    if pm:
        txt += "<br>± 95 %; " + ("gewichtet mit (k/u(k))²" if weighted else "ungewichtet")
    x = 1000 / t
    fx = np.array([x.min(), x.max()])
    return txt, dict(x=x, y=np.log(k), fx=fx, fy=a.ln_a - a.ea_kj * 1000 / kinetics.R * fx / 1000,
                     xlabel="1000 / T (K⁻¹)", ylabel="ln k")


def arrhenius_dialog(parent=None) -> TableFitDialog:
    return TableFitDialog("Arrhenius und Eyring", ["T", "k (1/s)", "u(k) (1/s)"],
                          [("kelvin", "T in Kelvin (sonst °C)", QtWidgets.QCheckBox()),
                           ("weighted", "Mit u(k) gewichten", QtWidgets.QCheckBox())],
                          _arrh, "Geschwindigkeitskonstanten bei mindestens drei Temperaturen. u(k) (Standardfehler) "
                          "ist freiwillig.", parent)
