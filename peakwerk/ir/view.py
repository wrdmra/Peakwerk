"""IR-Modul: CSV/JCAMP laden, darstellen, Peaks und funktionelle Gruppen bestimmen."""

from __future__ import annotations

from ..i18n import tr as translate

import datetime
import re
import tempfile
import threading
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets

from ..nmr.view import BLUE, PEAK_C, LEAD_C, _fill, _table
from .. import tabelle, ui
from ..undo import UndoStack
from ..baseline_dialog import BaselineMixin
import copy
from ..plot import label_font, make_plot, spread, text_px
from . import AUSWERTUNG, analyze, core, irlib, library, measurement, opus, status, structure
from .proben_view import ProbenDialog

BANDS = [(3200, 3650, "O–H / N–H"), (2800, 3100, "C–H"), (2100, 2270, "Dreifachbindung"),
         (1650, 1820, "C=O"), (1450, 1650, "C=C / Aromat"), (400, 1500, "Fingerprint")]


def _weak(g: dict, formula: bool) -> bool:
    """Trefferquote unter 30 % oder Cl/Br/I ohne Summenformel: allein aus dem Spektrum kaum erkennbar."""
    return g.get("test_recall", 1) < 0.3 or (not formula and g["group"] in ("C-Cl", "C-Br", "C-I"))


def _quality(g: dict, formula: bool) -> str:
    if g.get("source") == "Summenformel":
        return "aus Summenformel"
    if "test_precision" not in g:
        return "—"
    pr = f"{100 * g['test_precision']:.0f} / {100 * g['test_recall']:.0f} %"
    return f"{pr}, {translate('schwach belegt')}" if _weak(g, formula) else pr


ANSWERS = {status.YES: "vorhanden", status.NO: "nicht vorhanden", status.OPEN: "nicht entscheidbar"}


def _answer(g: dict) -> str:
    why = g.get("why")
    return translate(ANSWERS[status.state(g)]) + (f": {translate(why)}" if why else "")


def _listed(g: dict) -> bool:
    """Zeile in der Tabelle: alles außer „nicht vorhanden“ und den Gruppen, deren Fehlen nie belegbar ist."""
    return status.state(g) != status.NO and g.get("why") != status.WHY_BLIND


def _quality_tip(g: dict, formula: bool) -> str:
    tips = []
    if "test_precision" in g:
        tips.append(translate(f"Test: Präzision {100 * g['test_precision']:.0f} %, Trefferquote {100 * g['test_recall']:.0f} % "
                              "(zurückgehaltene Verbindungen ohne Summenformel, wrdmra/ir)"))
    if _weak(g, formula) and g.get("source") != "Summenformel":
        tips.append(translate("schwach belegt: Meldung an den Banden selbst prüfen"))
    if formula:
        tips.append(translate("Summenformel ist in p eingerechnet"))
    if g["group"] == "Sulfonyl (SO2)":
        tips.append(translate("Bekannte Schwäche: bei Sulfonylguanidinen und ähnlichen Sulfonamiden oft übersehen; "
                              "fehlende Meldung ist kein Ausschluss"))
    return "\n".join(tips)


class IrView(QtWidgets.QWidget, BaselineMixin):
    title = "IR"

    def __init__(self) -> None:
        super().__init__()
        self.path: Path | None = None
        self.res: dict | None = None
        self.undo_stack = UndoStack()
        self.init_baseline()
        for key, fn in (("Ctrl+Z", self.undo_stack.undo), ("Ctrl+Y", self.undo_stack.redo), ("Ctrl+Shift+Z", self.undo_stack.redo)):
            QtGui.QShortcut(QtGui.QKeySequence(key), self, activated=fn,
                            context=QtCore.Qt.ShortcutContext.WidgetWithChildrenShortcut)
        self.struct_rows: list[list[str]] = []
        self._labels: list[pg.TextItem] = []

        self.plot, self.vb = make_plot("Wellenzahl / cm⁻¹")
        self.curve = self.plot.plot([], [], pen=pg.mkPen(BLUE, width=1.2))
        self.ref_curve = self.plot.plot([], [], pen=pg.mkPen("#e67e22", width=1.2))
        self.diff_curve = self.plot.plot([], [], pen=pg.mkPen("#2e8b57", width=1.2))
        self._ann_timer = QtCore.QTimer(self, singleShot=True, interval=0)
        self._ann_timer.timeout.connect(self._annotate)
        self.vb.sigRangeChanged.connect(self._ann_timer.start)
        self.vb.sigResized.connect(self._ann_timer.start)
        self.vb.sigResized.connect(lambda _: self._fit_y())  # sonst läuft die Kurve beim Verkleinern in die Beschriftung
        self.vb.fit_y = self._fit_y
        self.ref: Path | None = None
        self._build: threading.Thread | None = None
        self.lib_path = Path(QtCore.QStandardPaths.writableLocation(QtCore.QStandardPaths.StandardLocation.AppDataLocation)) / "ir_bibliothek.json"

        QtGui.QShortcut(QtGui.QKeySequence("Ctrl+V"), self, activated=self.paste_clipboard,
                        context=QtCore.Qt.ShortcutContext.WidgetWithChildrenShortcut)
        self.regions_cb = QtWidgets.QCheckBox("Bandenbereiche anzeigen")
        self.regions_cb.setChecked(True)
        self.regions: list[pg.LinearRegionItem] = []
        for lo, hi, name in BANDS:
            r = pg.LinearRegionItem((lo, hi), movable=False, brush=pg.mkBrush(150, 150, 150, 28),
                                    pen=pg.mkPen(None))
            r.setToolTip(translate(f"{name} ({lo}–{hi} cm⁻¹)"))
            r.setZValue(-10)
            self.plot.addItem(r, ignoreBounds=True)
            self.regions.append(r)
        self.regions_cb.toggled.connect(lambda on: [r.setVisible(on) for r in self.regions])
        self.name = QtWidgets.QLabel("Kein Spektrum geladen.")
        self.name.setObjectName("infoCard")
        self.name.setWordWrap(True)
        self.formula = QtWidgets.QLineEdit(placeholderText="z. B. C8H8O (optional)")
        self.atr = QtWidgets.QCheckBox("ATR-Korrektur")
        self.base = QtWidgets.QCheckBox("Basislinie (Gummiband)")
        self.axes_by_user = False  # True: Achsen selbst gewählt, keine Vorauswahl mehr aus der Datei
        redraw = lambda: self.redraw()  # noqa: E731  Signalwert wäre sonst „autorange“
        self.y_axis = ui.axis_combo(self, {"T": "Transmission %", "A": "Absorption A"}, redraw,
                                    "Werte sind auf die stärkste Bande normiert")
        self.x_axis = ui.axis_combo(self, {"cm-1": "Wellenzahl / cm⁻¹", "um": "Wellenlänge / µm"}, redraw,
                                    "Nur die Darstellung; Banden und Tabellen bleiben in cm⁻¹")
        self._xs = np.empty(0)  # Wellenzahlen der Messkurve, unabhängig von der x-Achse
        self._x_drawn = "cm-1"
        self.diff_cb = QtWidgets.QCheckBox("Referenz abziehen (Differenz)")
        self.diff_cb.setToolTip(translate("Probe − k·Referenz (grün), z. B. Lösungsmittel- oder Hintergrundabzug; die Referenz zuerst überlagern"))
        self.diff_k = QtWidgets.QDoubleSpinBox(decimals=3, minimum=0.0, maximum=100.0, singleStep=0.05, specialValueText="automatisch")
        self.diff_k.setToolTip(translate("Faktor k der Referenz; „automatisch“: kleinste Quadrate über den gemeinsamen Bereich"))
        self.diff_cb.toggled.connect(lambda _: self.redraw())
        self.diff_k.valueChanged.connect(lambda _: self.redraw())
        self.prom = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0.01, maximum=0.5, singleStep=0.01, value=0.05)
        self.prom.setToolTip(translate("Mindest-Prominenz der Banden (Anteil der stärksten)"))
        self.smiles = QtWidgets.QLineEdit(placeholderText="Erwartete Struktur als SMILES (optional), z. B. CC(C)=O")
        self.smiles.editingFinished.connect(self._struct)
        settings = QtWidgets.QFormLayout()
        settings.addRow(self.baseline_buttons())
        settings.addRow(ui.button(translate('Entfalten …'), self.open_deconvolution))
        settings.addRow("Summenformel", self.formula)
        settings.addRow("Prominenz", self.prom)
        settings.addRow(self.diff_cb)
        settings.addRow("Faktor k", self.diff_k)
        settings.addRow(ui.button("Peakanpassung …", self.open_peakfit, "Banden mit Voigt/Gauß/Lorentz anpassen"))
        for cb in (self.atr, self.base, self.regions_cb):
            settings.addRow(cb)
        settings.addRow("y-Achse", self.y_axis)
        settings.addRow("x-Achse", self.x_axis)
        settings.addRow(ui.auto_button(self))
        self.compare = ui.muted("")
        compare = QtWidgets.QVBoxLayout()
        for text, fn, tip in (("Referenz überlagern …", self.reference_dialog,
                               "Zweites Spektrum (z. B. Edukt oder Literatur) einblenden und vergleichen"),
                              ("In NIST-Bibliothek suchen", self.library_search, ""),
                              ("In eigener Bibliothek suchen", self.own_search, ""),
                              ("Zur eigenen Bibliothek …", self.add_to_library, ""),
                              ("Bekannte Proben …", self.known_samples,
                               "Eigene Spektren mit bekannter Struktur: Trefferquote und Präzision des Modells darauf")):
            compare.addWidget(ui.button(text, fn, tip))
        compare.addWidget(self.compare)
        side = ui.inspector(
            ui.column(ui.button("IR-Spektrum öffnen …", self.open_dialog, "CSV, TXT, DPT, JCAMP-DX, SPC, OPUS", primary=True),
                      ui.button("Aus Zwischenablage einfügen (Strg+V)", lambda: self.paste_clipboard(),
                                "Zwei Spalten (Wellenzahl, Intensität) aus Excel o. ä.; Tab, ; oder , getrennt, "
                                "auch Dezimalkomma"),
                      self.name, self._measurement_button()),
            ui.Section("Einstellungen", settings),
            ui.Section("Vergleich & Bibliothek", compare))

        # unten: Ergebnisse in Reitern, Analysieren und SMILES darüber
        self.results = QtWidgets.QTabWidget()
        self.results.setDocumentMode(True)
        self.results.setObjectName("bottomTabs")
        self.groups = _table(["Gruppe", "p", "Ergebnis", "Belegbanden (cm⁻¹)", "Präzision / Trefferquote"])
        self.struct_msg = ui.muted("")
        self.struct = _table(["Gruppe (SMILES)", "Art", "Abgleich"])
        self.peaks = _table(["cm⁻¹", "Int.", "Form", "wahrscheinlichste Zuordnung"])
        self.peaks.cellDoubleClicked.connect(self._zoom_peak)
        QtGui.QShortcut(QtGui.QKeySequence("Delete"), self.peaks, activated=self._delete_peaks)
        self.notes = QtWidgets.QLabel()
        self.notes.setWordWrap(True)
        self.notes.setAlignment(QtCore.Qt.AlignmentFlag.AlignTop)
        self.results.addTab(ui.column(ui.muted("Gruppenmodell wrdmra/ir (Transmission und ATR). Kurzinfo je Zeile: Trefferquoten aus dem Test."), self.groups, margins=(0, 6, 0, 0)),
                            "Funktionelle Gruppen")
        self.results.addTab(ui.column(self.struct_msg, self.struct, margins=(0, 6, 0, 0)), "Struktur")
        self.results.addTab(ui.column(self.peaks, ui.button("Banden löschen", self._delete_peaks), margins=(0, 6, 0, 0)), "Banden")
        self.results.addTab(ui.column(self.notes, margins=(0, 6, 0, 0)), "Hinweise")
        self.metrics = ui.Metrics()
        self.line_edit = ui.exp_text()
        bottom = ui.column(ui.row(ui.button("Analysieren", self.analyse, primary=True), self.smiles,
                                  stretch_last=True), self.metrics, self.results,
                           ui.exp_card(self.line_edit, self.exp_line,
                                       ui.button("Peaks kopieren", lambda: QtWidgets.QApplication.clipboard().setText(
                                           self.peaks_text())),
                                       ui.button("Peaks als CSV …", self.export_csv)),
                           margins=(0, 6, 0, 0))

        vsplit = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        vsplit.addWidget(self.plot)
        vsplit.addWidget(bottom)
        vsplit.setStretchFactor(0, 1)
        vsplit.setStretchFactor(1, 1)
        vsplit.setSizes([480, 420])
        split = QtWidgets.QSplitter()
        split.addWidget(vsplit)
        split.addWidget(side)
        split.setStretchFactor(0, 1)
        split.setSizes([1250, 300])
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(8, 6, 0, 0)
        lay.addWidget(split)
        self.formula.textChanged.connect(self._clear_analysis)
        self.atr.toggled.connect(self._settings_changed)
        self.base.toggled.connect(self._settings_changed)
        self.prom.valueChanged.connect(self._settings_changed)

    def open_dialog(self) -> None:
        start = ui.settings().value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "IR-Spektrum öffnen", start,
                                                     "IR-Spektren (*.csv *.txt *.dpt *.jdx *.dx *.jcamp *.spc *.[0-9]*);;Alle (*)")
        if f:
            w = self.window()
            (w.open_path if hasattr(w, "open_path") else self.open_path)(Path(f))

    def open_peakfit(self) -> None:
        from ..peakfit_view import open_peakfit

        x, y = self.shown_cm()
        if x is None:
            x = y = np.empty(0)
        peaks = [{"x0": float(p["cm-1"]), "width": 20.0} for p in (self.res or {}).get("peaks", [])]
        if self.transmission():  # Transmission → Absorbanz (Peaks nach oben); Kurven zurück in Transmission
            y, back = 100 - y, lambda a: 100 - a
        else:
            back = None
        for p in peaks:  # shortcut: Startbreite fest 20 cm⁻¹, nachrüsten aus der Bandenbreite
            p["height"] = float(np.interp(p["x0"], x, y))
        open_peakfit(self, x, y, peaks, back)

    def _zoom_peak(self, row: int, _col: int = 0) -> None:
        c = float(self.peaks.item(row, 0).text())
        ends = self._x([c - 60, c + 60])
        self.vb.setXRange(float(ends.min()), float(ends.max()), padding=0)
        self._fit_y()

    def transmission(self) -> bool:
        return self.y_axis.currentData() == "T"

    def set_axes(self, x: str | None = None, y: str | None = None) -> None:
        ui.select_axes(self, x, y)

    def _x(self, cm):
        """Wellenzahl → Koordinate der x-Achse (und zurück)."""
        return core.x_from_cm(cm, self.x_axis.currentData())

    def plot_xy(self, x, y):
        """Für Peakanpassung und Entfaltung: y liegt schon in der angezeigten Größe vor."""
        return self._x(x), y

    def shown_cm(self):
        """(Wellenzahl, angezeigte y-Werte) der Messkurve; (None, None) ohne Spektrum."""
        y = self.curve.yData
        if y is None or len(y) != len(self._xs):
            return None, None
        return self._xs.copy(), np.asarray(y, float).copy()

    def paste_clipboard(self, text: str | None = None) -> None:
        """Zwei Spalten aus der Zwischenablage als CSV im Benutzerdatenordner ablegen und öffnen."""
        text = QtWidgets.QApplication.clipboard().text() if text is None else text
        rows = []
        for line in text.splitlines():
            # shortcut: ',' trennt nur, wenn weder Tab noch ';' vorkommt (dann Dezimalpunkt), sonst ist ',' Dezimalkomma
            sep = "\t" if "\t" in line else ";" if ";" in line else "," if "," in line else None
            cells = line.split(sep)
            if sep != ",":
                cells = [c.replace(",", ".") for c in cells]
            try:
                rows.append((float(cells[0]), float(cells[1])))
            except (ValueError, IndexError):
                continue  # Kopfzeile o. ä.
        if len(rows) < 10:
            QtWidgets.QMessageBox.information(self, translate("Einfügen"), translate("Keine zwei Zahlenspalten in der Zwischenablage gefunden."))
            return
        # im Benutzerdatenordner statt im Temp-Ordner: die gespeicherte Auswertung verweist auf diese Datei
        d = Path(QtCore.QStandardPaths.writableLocation(QtCore.QStandardPaths.StandardLocation.AppDataLocation)) / "eingefuegt"
        d.mkdir(parents=True, exist_ok=True)
        f = d / f"Zwischenablage_{datetime.datetime.now():%Y-%m-%d_%H%M%S_%f}.csv"
        f.write_text("x,y\n" + "\n".join(f"{a},{b}" for a, b in rows), encoding="utf-8")
        w = self.window()
        (w.open_path if hasattr(w, "open_path") else self.open_path)(f)

    def _clear_analysis(self) -> None:
        self.undo_stack.invalidate()
        self.res = None
        self.peaks.setRowCount(0)
        self.groups.setRowCount(0)
        self.notes.clear()
        self.metrics.set([])
        self.line_edit.clear()
        self._struct()
        self._annotate()

    def _settings_changed(self) -> None:
        if not self.path:
            return
        self.compare.clear()
        self.ref = None
        if self.res is not None:
            self.analyse()
        else:
            self.redraw()

    def _measurement_button(self) -> QtWidgets.QPushButton:
        self.spectrum = ""
        self.choose_button = ui.measurement_button(self, opus, "ir")
        return self.choose_button

    def open_path(self, path: Path, name: str | None = None) -> None:
        entries = opus.measurements(path)
        if name is None and entries:  # nur beim Öffnen von Hand; Sitzung und Rückgängig nennen den Namen
            name = ui.choose_measurement(self, path, entries, method="ir")
            if name is None:
                return
        self.spectrum = (name if name in [e[0] for e in entries] else entries[0][0]) if entries else ""
        opus.choose(path, self.spectrum)
        self.choose_button.setVisible(bool(entries))
        self.reset_baseline()
        self.path, self.ref = path, None
        self.compare.clear()
        self._clear_analysis()
        self.name.setText(f"<b>{ui.breakable(path.name)}</b><br>{ui.breakable(str(path.parent))}"
                          + (f"<br>{translate(h)}" if (h := core.hint(path)) else "")
                          + ui.head_note(path) + ui.measurement_note(entries, self.spectrum))
        ui.file_axes(self, *tabelle.axes("ir", tabelle.kopf(path)))
        self.redraw(autorange=True)

    def measurement_absorbance(self) -> tuple[np.ndarray, np.ndarray]:
        """Aktuell angezeigte Messkurve als normierte Absorption, unabhängig vom Darstellungsmodus."""
        x, y = self.shown_cm()
        if self.path is None or x is None:
            return np.empty(0), np.empty(0)
        return x, 1.0 - y / 100.0 if self.transmission() else y

    def baseline_input(self):
        if not self.path:
            return np.array([]),np.array([])
        xs,ys,_=irlib.load(str(self.path),baseline=False,atr=self.atr.isChecked())
        return np.asarray(xs,float),np.asarray(ys,float)

    def baseline_changed(self):
        if self.res is not None:
            self.analyse(record=False)
        else:
            self.redraw()

    def open_deconvolution(self):
        from ..deconvolution_view import open_deconvolution
        data = self._load() if self.path else None
        if data is None:  # _load meldet unlesbare Dateien selbst
            return open_deconvolution(self,[],[])
        x,y,_=data
        return open_deconvolution(self,x,y,lambda a:100*(1-a) if self.transmission() else a)

    def _load(self, atr: bool | None = None):
        try:
            xs,ys,meta=irlib.load(str(self.path), baseline=self.base.isChecked() and not self.baseline_config,
                                atr=self.atr.isChecked() if atr is None else atr)
            if self.baseline_config:
                from .. import baseline
                ys=baseline.subtract(xs,ys,**self.baseline_config)[0].tolist()
            return xs,ys,meta
        except (Exception, SystemExit) as e:  # ir.py beendet sich bei zu wenigen Punkten mit sys.exit
            name = self.path.name
            self.path = None
            self.ref = None
            self.curve.clear()
            self.ref_curve.clear()
            self.diff_curve.clear()
            self.compare.clear()
            self.name.setText(translate("Kein Spektrum geladen."))
            self._clear_analysis()
            QtWidgets.QMessageBox.warning(self, translate("Datei nicht lesbar"), f"{name}: {translate(str(e))}")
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
        tr = self.transmission()
        y = [100 * (1 - v) for v in ys] if tr else ys  # normierte Absorbanz → „Transmission“ (Peaks nach unten)
        self.plot.setLabel("left", translate("T (normiert, %)" if tr else "A (normiert)"))
        unit = self.x_axis.currentData()
        self.plot.setLabel("bottom", translate(core.X_UNITS[unit]))
        self.vb.invertX(unit == "cm-1")  # µm: Wellenlänge läuft wie üblich nach rechts
        for region, (a, b, _) in zip(self.regions, BANDS):
            region.setRegion(sorted(self._x([a, b]).tolist()))
        if unit != self._x_drawn:
            self._x_drawn, autorange = unit, True
            for dlg in (getattr(self, "_peakfit", None), getattr(self, "_deconvolution", None)):
                if dlg is not None:
                    dlg._clear_items()  # Fitkurven lägen noch in der alten Achse
        self._xs = np.asarray(xs, float)
        self.curve.setData(self._x(xs), y)
        self.ref_curve.setData([], [])
        if self.ref:
            try:
                rx, ry, _ = irlib.load(str(self.ref))  # wie die Referenz in irlib.compare
                self.ref_curve.setData(self._x(rx), [100 * (1 - v) for v in ry] if tr else ry)
            except (Exception, SystemExit):
                self.ref = None
                self.compare.clear()
        lo, hi = 0.0, (100.0 if tr else 1.0)
        self.diff_curve.setData([], [])
        if not self.diff_cb.isChecked() and f"<br><b>{translate('Differenz')}" in self.compare.text():
            self.compare.setText(self.compare.text().split(f"<br><b>{translate('Differenz')}")[0])
        if self.diff_cb.isChecked() and self.ref:
            lo, hi = self._draw_difference(xs, ys, tr, lo, hi)
        self.vb.y_base = 100.0 if tr else 0.0
        self.plot.getAxis("left").limits = (lo, hi)
        if autorange:
            self.vb.autoRange()
        else:
            self._fit_y()  # Beschriftungszeile kann sich geändert haben (Analyse, Transmission/Absorbanz)
        self._annotate()

    def _label_texts(self) -> list[tuple[dict, str]]:
        """(Peak, Text) je Bande; starke Banden (> 20 %) mit dem Kurznamen (Bindung) der wahrscheinlichsten Gruppe.
        Der volle Name steht in der Banden-Tabelle und im Tooltip."""
        out = []
        for p in (self.res or {}).get("peaks", []):
            best = p["candidates"][0]["group"] if p["candidates"] else ""
            short = translate(best).split()[0] if best and p["rel_int"] > 0.2 else ""
            out.append((p, f"{p['cm-1']}  {short}".rstrip()))
        h = self.vb.rect().height()
        if out and h and max(text_px(t) for _, t in out) + 30 > 0.4 * h:  # niedriges Bild: nur die Zahlen,
            out = [(p, str(p["cm-1"])) for p, _ in out]                    # die Kurve behält den größten Teil
        return out

    def _strip(self) -> int:
        """Höhe der Beschriftungszeile in Pixeln: längster senkrechter Text plus Platz für die Führungslinie."""
        texts = self._label_texts()
        return int(max(text_px(t) for _, t in texts)) + 30 if texts else 8

    def _fit_y(self) -> None:
        """Nach dem Zoomen: Höhe an die sichtbaren Banden anpassen, Platz für die Beschriftungszeile lassen
        (Transmission unten, Absorbanz oben)."""
        (a, b), _ = self.vb.viewRange()
        parts = []
        for curve in (self.curve, self.ref_curve, self.diff_curve):  # Referenz und Differenz dürfen nicht in die Beschriftung
            x, y = curve.getData()
            if x is not None and len(x):
                parts.append(y[(x >= min(a, b)) & (x <= max(a, b))])
        y = np.concatenate(parts) if parts else np.empty(0)
        if not len(y):
            return
        lo, hi = float(y.min()), float(y.max())
        h = max(self.vb.rect().height(), 100.0)
        strip, tr = self._strip(), self.transmission()
        r = (hi - lo or 1.0) * h / max(h - strip - 8, 40.0)
        if tr:
            self.vb.setYRange(lo - strip / h * r, hi + 8 / h * r, padding=0)
        else:
            self.vb.setYRange(lo - 8 / h * r, hi + strip / h * r, padding=0)

    def _annotate(self) -> None:
        """Bandenbeschriftung in einer eigenen Zeile (Transmission unter den Banden, Absorbanz darüber),
        senkrecht, ohne Überlappung verteilt und mit Führungslinie zur Bandenspitze – wie im NMR."""
        for t in self._labels:
            self.plot.removeItem(t)
        self._labels = []
        texts = self._label_texts()
        if not self.path or not texts:
            return
        (x0, x1), (y0, y1) = self.vb.viewRange()
        lo, hi = min(x0, x1), max(x0, x1)
        px, py = (abs(v) for v in self.vb.viewPixelSize())
        if not px or not py:
            return
        tr = self.transmission()
        inverted = self.vb.xInverted()

        def pos(p) -> float:  # Bandenlage in Plotkoordinaten
            return float(self._x(p["cm-1"]))

        def px_from_left(p) -> float:
            return (hi - pos(p) if inverted else pos(p) - lo) / px

        vis = sorted(((p, t) for p, t in texts if lo <= pos(p) <= hi), key=lambda q: px_from_left(q[0]))
        room = int((hi - lo) / px / 13)
        if len(vis) > room:  # zu viele: die stärksten beschriften
            keep = {id(p) for p, _ in sorted(vis, key=lambda q: -q[0]["rel_int"])[:room]}
            vis = [(p, t) for p, t in vis if id(p) in keep]
        width, n = (hi - lo) / px, len(vis)
        us = spread([px_from_left(p) for p, _ in vis], 13)
        us = [min(max(u, 7 + 13 * i), width - 7 - 13 * (n - 1 - i)) for i, u in enumerate(us)]  # nicht über den Rand
        xs = [hi - u * px if inverted else lo + u * px for u in us]
        strip = self._strip()
        font = label_font()
        sgn = 1 if tr else -1  # Transmission: Beschriftung unten, Text läuft nach unten
        edge = y0 if tr else y1
        top = edge + sgn * (strip - 4) * py  # Textanfang (der Bande zugewandt)
        lx, ly, conn = [], [], []
        for (p, t), x in zip(vis, xs):
            it = pg.TextItem(t, color=PEAK_C, angle=-90 if tr else 90, anchor=(0, 0.5) if tr else (1, 0.5))
            it.setFont(font)
            it.setToolTip("\n".join([f"{p['cm-1']} cm⁻¹"] + [translate(c["group"]) for c in p["candidates"][:3]]))
            it.setPos(x, top if tr else edge - 4 * py)
            self.plot.addItem(it, ignoreBounds=True)
            self._labels.append(it)
            tip = 100 * (1 - p["rel_int"]) if tr else p["rel_int"]
            foot = (top + 2 * py) if tr else (edge - (text_px(t) + 10) * py)
            knee = foot + sgn * 12 * py
            end = tip - sgn * 3 * py
            end = end if (end - knee) * sgn > 0 else knee
            lx += [x, x, pos(p), pos(p)]
            ly += [foot, foot + sgn * 4 * py, knee, end]
            conn += [1, 1, 1, 0]
        line = pg.PlotCurveItem(lx, ly, pen=pg.mkPen(LEAD_C, width=1), connect=np.array(conn))
        self.plot.addItem(line, ignoreBounds=True)
        self._labels.append(line)

    def reference_dialog(self) -> None:
        if not self.path:
            QtWidgets.QMessageBox.information(self, translate("Referenz"), translate("Zuerst die Probe öffnen."))
            return
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Referenzspektrum", str(self.path.parent),
                                                     "IR-Spektren (*.csv *.txt *.dpt *.jdx *.dx *.jcamp *.spc *.[0-9]*);;Alle (*)")
        if f:
            self.set_reference(Path(f))

    def set_reference(self, ref: Path) -> None:
        try:
            r = irlib.compare(str(self.path), str(ref), self.prom.value(),
                              baseline=self.base.isChecked(), atr=self.atr.isChecked())
        except (Exception, SystemExit) as e:
            QtWidgets.QMessageBox.warning(self, translate("Vergleich fehlgeschlagen"), translate(str(e)))
            return
        self.ref = ref
        sim = r["similarity"]
        verdict = "sehr ähnlich" if sim >= 0.9 else "ähnlich" if sim >= 0.7 else "verschieden"
        self.compare.setText(
            f"<b>Referenz (orange): {ref.name}</b><br>Korrelation r = {sim:.2f} → {verdict}; "
            f"{len(r['matched'])} gemeinsame Banden<br>"
            f"nur in der Probe: {', '.join(map(str, r['only_a'])) or '—'} cm⁻¹<br>"
            f"nur in der Referenz: {', '.join(map(str, r['only_b'])) or '—'} cm⁻¹"
            + (f"<br><i>{r['warning']}</i>" if r.get("warning") else ""))
        self.redraw()

    def _draw_difference(self, xs, ys, tr: bool, lo: float, hi: float) -> tuple[float, float]:
        """Differenz Probe − k·Referenz als grüne Kurve; gibt die (erweiterten) Achsengrenzen zurück."""
        from .difference import difference

        try:
            rx, ry, _ = irlib.load(str(self.ref))
            k = self.diff_k.value() or None
            x, d, k = difference(np.asarray(xs, float), np.asarray(ys, float), np.asarray(rx, float), np.asarray(ry, float), k=k)
        except (ValueError, Exception, SystemExit) as e:
            self.compare.setText(translate(f"<i>Differenz nicht möglich: {e}</i>"))
            return lo, hi
        d = 100 * (1 - d) if tr else d
        self.diff_curve.setData(self._x(x), d)
        self.compare.setText(self.compare.text().split(f"<br><b>{translate('Differenz')}")[0] + "<br><b>" + translate(f"Differenz (grün): Probe − {k:.3f} · Referenz") + "</b>")
        return min(lo, float(d.min())), max(hi, float(d.max()))

    def mode(self) -> str:
        """Messart der Probe (JCAMP-Kopf oder gewählte ATR-Korrektur); leer = unbekannt."""
        return measurement.mode(self.path, self.atr.isChecked()) if self.path else ""

    def library_search(self) -> None:
        if not self.path:
            return
        if self._build and self._build.is_alive():
            QtWidgets.QMessageBox.information(self, translate("Bibliothek"), translate("Die Bibliothek wird gerade aufgebaut."))
            return
        try:
            lib = irlib.library_load()
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, translate("Bibliothek nicht lesbar"), translate(str(e)))
            return
        if not lib:
            b = QtWidgets.QMessageBox.question(
                self, translate("NIST-Bibliothek fehlt"),
                translate("Die Referenzbibliothek (~500 IR-Spektren von NIST) ist noch nicht auf diesem Rechner.\n"
                "Jetzt im Hintergrund herunterladen? (einmalig ca. 20–30 min, Internet nötig, fortsetzbar)"))
            if b == QtWidgets.QMessageBox.StandardButton.Yes:
                self._start_build()
            return
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        try:
            r = irlib.search(str(self.path), 10, self.formula.text().strip() or None, lib=lib,
                             baseline=self.base.isChecked(), atr=self.atr.isChecked())
        except (Exception, SystemExit) as e:
            QtWidgets.QMessageBox.warning(self, translate("Suche fehlgeschlagen"), translate(str(e)))
            return
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        d = QtWidgets.QDialog(self)
        d.setWindowTitle(translate("Bibliothekssuche"))
        d.resize(800, 420)
        lay = QtWidgets.QVBoxLayout(d)
        lay.addWidget(QtWidgets.QLabel(f"<b>{r['verdict']}</b> · Bibliothek mit {r['library_size']} Referenzen"))
        t = _table(["Name", "CAS", "Formel", "Score", "r", "Peaks"])
        _fill(t, [[h["name"], h["cas"], h["formula"], f"{h['score']:.2f}", f"{h['similarity']:.2f}",
                   f"{h['peak_jaccard']:.2f}"] for h in r["hits"]])
        lay.addWidget(t)
        lay.addWidget(QtWidgets.QLabel("Score = Korrelation + 0,5 · Peak-Überlappung; ab 1,0 mit Abstand ≥ 0,2 "
                                       "zum Zweiten eindeutig (NIST-Blindtest)."))
        if note := measurement.phase_note(self.mode(), "Gas"):  # NIST-Referenzen: Gasphase
            lay.addWidget(QtWidgets.QLabel("NIST-Referenzen sind Gasphasenspektren. " + note))
        d.show()

    def add_to_library(self, name: str | None = None, smiles: str | None = None) -> None:
        if not self.path or (data := self._load()) is None:
            return
        if name is None:
            name, ok = QtWidgets.QInputDialog.getText(self, "Eigene Bibliothek", "Name:", text=self.path.stem)
            if not ok or not name.strip():
                return
            smiles, _ = QtWidgets.QInputDialog.getText(self, "Eigene Bibliothek", "SMILES (optional):")
        library.add_spectrum(self.lib_path, name.strip(), data[0], data[1], (smiles or "").strip(), self.mode())
        self.compare.setText(translate(f"„{name.strip()}“ in der eigenen Bibliothek gespeichert ({self.lib_path})."))

    def own_search(self) -> list[dict]:
        """Eigene Bibliothek durchsuchen; Trefferliste im Dialog, Doppelklick überlagert den Treffer als Referenz."""
        if not self.path or (data := self._load()) is None:
            return []
        hits = library.search(self.lib_path, data[0], data[1], mode=self.mode())
        if not hits:
            QtWidgets.QMessageBox.information(self, translate("Eigene Bibliothek"), translate("Die eigene Bibliothek ist leer."))
            return []
        d = QtWidgets.QDialog(self)
        d.setWindowTitle(translate("Eigene Bibliothek"))
        d.resize(600, 350)
        lay = QtWidgets.QVBoxLayout(d)
        t = _table(["Name", "SMILES", "Messart", "r"])
        mark = {True: "", None: " (?)", False: " (andere Phase)"}
        _fill(t, [[h["name"], h["smiles"], (h["mode"] or "unbekannt") + mark[h["comparable"]],
                   f"{h['similarity']:.2f}"] for h in hits])
        t.cellDoubleClicked.connect(lambda row, _c: (self.overlay_entry(hits[row]["name"]), d.close()))
        lay.addWidget(t)
        lay.addWidget(QtWidgets.QLabel(f"Messart der Probe: {self.mode() or 'unbekannt'}. Gleiche Phase zuerst; "
                                       "bei anderer Phase sind O–H, N–H und C=O nicht direkt vergleichbar.\n"
                                       "Doppelklick: als Referenz überlagern."))
        d.show()
        self._own_dialog = d
        return hits

    def known_samples(self) -> ProbenDialog:
        self._proben = ProbenDialog(self, self.lib_path.with_name("ir_proben.json"))
        self._proben.show()
        return self._proben

    def overlay_entry(self, name: str) -> None:
        """Bibliothekseintrag als temporäre CSV (System-Temp) schreiben und als Referenz überlagern."""
        xs, ys = library.entry_xy(self.lib_path, name)
        f = Path(tempfile.mkdtemp(prefix="peakwerk_ir_")) / (re.sub(r'[\\/:*?"<>|]', "_", name) + ".csv")
        f.write_text("cm-1,Absorbance\n" + "\n".join(f"{a},{b}" for a, b in zip(xs, ys)), encoding="utf-8")
        self.set_reference(f)

    def _start_build(self) -> None:
        def run() -> None:
            try:
                lib, bad = irlib.library_build()
                self._build_result = f"NIST-Bibliothek: {len(lib)} Spektren, {len(bad)} nicht verfügbar."
            except (Exception, SystemExit) as e:
                self._build_result = f"Aufbau abgebrochen: {e}"

        self._build = threading.Thread(target=run, daemon=True)
        ui.when_finished(self._build.is_alive)
        self._build.start()
        self.compare.setText(translate("NIST-Bibliothek wird im Hintergrund aufgebaut …"))
        self._timer = QtCore.QTimer(self, interval=5000)
        self._timer.timeout.connect(self._check_build)
        self._timer.start()

    def _check_build(self) -> None:
        if self._build and not self._build.is_alive():
            self._timer.stop()
            self.compare.setText(self._build_result)

    def _struct(self) -> None:
        """SMILES gegen die gefundenen Gruppen (p ≥ 0,5) abgleichen; ohne SMILES oder Analyse bleibt die Tabelle leer."""
        rows, msg = [], ""
        if self.smiles.text().strip() and self.res:
            try:
                rows = structure.compare(self.smiles.text(), self.res["groups"])
            except ValueError as e:
                msg = str(e)
            bad = [f"{translate(r['group'])} {translate(r['status'])}" for r in rows if r["status"] != "erwartet + gefunden"]
            if rows:
                msg = translate("Struktur passt zum Spektrum.") if not bad else translate("Abweichungen: {x}").format(x="; ".join(bad))
        self.struct_rows = [[r["group"], r["detail"], r["status"]] for r in rows]
        _fill(self.struct, self.struct_rows)
        self.struct_msg.setText(msg)

    def _rows(self) -> list[list[str]]:
        return [[self.peaks.item(r, c).text() for c in range(self.peaks.columnCount())] for r in range(self.peaks.rowCount())]

    def peaks_text(self) -> str:
        """Peak-Tabelle als Text mit Tabs (für Excel)."""
        return "\n".join("\t".join(r) for r in [["cm-1", "Int.", "Form", "Zuordnung"]] + self._rows())

    def export_csv(self, path: str | None = None) -> None:
        if not self.res:
            QtWidgets.QMessageBox.information(self, translate("Peaks"), translate("Zuerst analysieren."))
            return
        if path is None:
            path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Peaks als CSV", "", "CSV (*.csv)")
            if not path:
                return
        import csv
        with open(path, "w", newline="", encoding="utf-8-sig") as f:  # BOM: Excel erkennt UTF-8
            csv.writer(f, delimiter=";").writerows([["cm-1", "Int.", "Form", "Zuordnung"]] + self._rows())

    def exp_line(self) -> str:
        """Zeile für den Experimentalteil: IR (ATR): ν̃ = 2955 (m), 1710 (s), … cm⁻¹ (Peaks ab rel. Int. 0,2)."""
        # shortcut: Stärke s/m/w nur aus der relativen Intensität (≥0,6 / ≥0,3), nicht aus Bandenbreite, bei Bedarf verfeinern
        if not self.res:
            return ""
        ps = sorted((p for p in self.res["peaks"] if p["rel_int"] >= 0.2), key=lambda p: -p["cm-1"])
        s = ", ".join(f"{p['cm-1']} ({'s' if p['rel_int'] >= 0.6 else 'm' if p['rel_int'] >= 0.3 else 'w'})" for p in ps)
        return f"IR{' (ATR)' if self.atr.isChecked() else ''}: ν̃ = {s} cm⁻¹"

    def write_pdf(self, path: Path) -> None:
        """PDF-Bericht (A4): Spektrum, Experimentalzeile, Gruppen, Peaks, Hinweise."""
        import html

        from .. import abbildung

        doc = QtGui.QTextDocument()
        doc.addResource(QtGui.QTextDocument.ResourceType.ImageResource, QtCore.QUrl("spektrum.png"),
                        abbildung.bild(self.plot.getPlotItem(), 170))

        def table(head: list[str], rows: list[list[str]]) -> str:
            th = "".join(f"<th align='left'>{html.escape(translate(h))}</th>" for h in head)
            body = "".join("<tr>" + "".join(f"<td>{html.escape(translate(c))}</td>" for c in r) + "</tr>" for r in rows)
            return f"<table border='1' cellspacing='0' cellpadding='3' width='100%'><tr>{th}</tr>{body}</table>"

        g = [[self.groups.item(r, c).text() for c in range(5)] for r in range(self.groups.rowCount())]
        notes = [html.escape(translate(n)) for n in (self.res or {}).get("absent", []) + (self.res or {}).get("notes", [])]
        doc.setHtml("".join([
            f"<h2>{html.escape(self.path.name if self.path else 'IR')}</h2>",
            f"<p>{html.escape(ui.created())}</p>",
            "<p><img src='spektrum.png' width='1000'></p>",
            f"<h3>{translate('Experimentalteil')}</h3><p>{html.escape(self.exp_line())}</p>" if self.res else "",
            f"<h3>{translate('Funktionelle Gruppen')}</h3>" + table(["Gruppe", "p", "Ergebnis", "Belegbanden (cm⁻¹)", "Präzision / Trefferquote"], g) if g else "",
            f"<h3>{translate('Strukturabgleich')} ({html.escape(self.smiles.text())})</h3><p>{html.escape(translate(self.struct_msg.text()))}</p>"
            + table(["Gruppe", "Art", "Abgleich"], self.struct_rows) if self.struct_rows else "",
            f"<h3>{translate('Peaks')}</h3>" + table(["cm⁻¹", "Int.", "Form", "Zuordnung"], self._rows()) if self.peaks.rowCount() else "",
            f"<h3>{translate('Hinweise')}</h3><ul>" + "".join(f"<li>{n}</li>" for n in notes) + "</ul>" if notes else "",
        ]))
        ui.save_pdf(doc, path)

    def analyse(self, record=True) -> None:
        if not self.path:
            return
        before = copy.deepcopy(self.res)
        formula = self.formula.text().strip() or None
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        try:
            if self.baseline_config:
                from . import analyze_arrays
                if (data := self._load()) is None:  # _load hat schon gemeldet
                    return
                self.res=analyze_arrays(*data,self.prom.value(),formula)
                if self.atr.isChecked():  # Gruppen wie in analyze() ohne ATR-Korrektur
                    self.res["groups"] = analyze_arrays(*self._load(atr=False),self.prom.value(),formula)["groups"]
            else:
                self.res = analyze(str(self.path), self.prom.value(), formula,
                                     baseline=self.base.isChecked(), atr=self.atr.isChecked())
        except (Exception, SystemExit) as e:
            self._clear_analysis()
            QtWidgets.QMessageBox.warning(self, translate("Analyse fehlgeschlagen"), translate(str(e)))
            return
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        if record:
            self._record_analysis(before, "IR-Analyse")
        self._render_analysis()

    def _record_analysis(self, before, label):
        after = copy.deepcopy(self.res)
        self.undo_stack.push(lambda: self._restore_analysis(after), lambda: self._restore_analysis(before), label)

    def _restore_analysis(self, result):
        self.res = copy.deepcopy(result)
        if self.res is None:
            self.peaks.setRowCount(0)
            self.groups.setRowCount(0)
            self.notes.clear()
            self.metrics.set([])
            self.line_edit.clear()
            self._struct()
            self._annotate()
        else:
            self._render_analysis()

    def _delete_peaks(self):
        if not self.res:
            return
        selected = {i.row() for i in self.peaks.selectedIndexes()}
        if not selected:
            return
        before = copy.deepcopy(self.res)
        self.res["peaks"] = [p for i, p in enumerate(self.res["peaks"]) if i not in selected]
        self._record_analysis(before, "Banden löschen")
        self._render_analysis()

    def state(self):
        return {"baseline_config": self.baseline_config,"deconvolution": self.deconvolution_config,"path": str(self.path) if self.path else None, "spectrum": self.spectrum,
                "ref": str(self.ref) if self.ref else None,
                "formula": self.formula.text(), "smiles": self.smiles.text(), "atr": self.atr.isChecked(),
                "baseline": self.base.isChecked(), "x_axis": self.x_axis.currentData(),
                "y_axis": self.y_axis.currentData(), "axes_by_user": self.axes_by_user, "prom": self.prom.value(),
                "analysed": self.res is not None, "auswertung": AUSWERTUNG, "diff": self.diff_cb.isChecked(),
                "diff_k": self.diff_k.value(), "diff_auto": self.diff_k.value() == 0,
                "peaks": [p["cm-1"] for p in self.res["peaks"]] if self.res is not None else None}

    def restore(self, state, path=None, ref=None):
        self.formula.setText(state.get("formula", ""))
        self.smiles.setText(state.get("smiles", ""))
        self.atr.setChecked(state.get("atr", False))
        self.base.setChecked(state.get("baseline", False))
        ui.pick(self.x_axis, state.get("x_axis", "cm-1"))
        ui.pick(self.y_axis, state.get("y_axis") or ("T" if state.get("trans", True) else "A"))
        self.prom.setValue(state.get("prom", 0.05))
        self.diff_k.setValue(0 if state.get("diff_auto", False) else state.get("diff_k", 0))
        self.diff_cb.setChecked(state.get("diff", False))
        self.axes_by_user = True  # die gespeicherten Achsen gelten, nicht die der Datei
        if path:
            self.open_path(path, state.get("spectrum", ""))
            self.restore_baseline(state)
            if not state.get("analysed") and self.res is not None:  # Rückgängig vor die Auswertung
                self._clear_analysis()
            if self.path and state.get("analysed"):
                self.analyse()
                if self.res is not None and state.get("peaks") is not None:
                    keep = set(state["peaks"])
                    self.res["peaks"] = [p for p in self.res["peaks"] if p["cm-1"] in keep]
                    if state.get("auswertung") != AUSWERTUNG:
                        self.res["notes"].insert(0, "Sitzung aus einer älteren IR-Auswertung: Gruppen und Banden neu berechnet")
                    self._render_analysis()
            if self.path and ref:
                self.set_reference(ref)
        ui.set_by_user(self, state.get("axes_by_user", False))
        if self.path and self.res is None:
            self.redraw()  # Achsen wurden ohne Signal gesetzt
        self.undo_stack.clear()

    def _render_analysis(self):
        r = self.res
        shown = [g for g in r["groups"] if _listed(g)]
        _fill(self.groups, [[translate(g["group"]), f"{g['p']:.2f}", _answer(g), ", ".join(f"{e['cm-1']} ({translate(e['band'])})" for e in g["evidence"]),
                             _quality(g, "formula" in r)] for g in shown])
        for row, g in enumerate(shown):
            tip = _quality_tip(g, "formula" in r)
            for col in range(self.groups.columnCount()):
                self.groups.item(row, col).setToolTip(tip)
        _fill(self.peaks, [[str(p["cm-1"]), f"{p['rel_int']:.2f}", p["shape"],
                            translate(p["candidates"][0]["group"]) if p["candidates"] else "—"] for p in r["peaks"]])
        extra = r.get("absent", []) + r.get("notes", [])
        if blind := [translate(g["group"]) for g in r["groups"] if g.get("why") == status.WHY_BLIND]:
            extra.append(translate("Fehlen aus dem IR allein nicht belegbar: {x}").format(x=", ".join(blind)))
        for x in measurement.xh_readings(r["peaks"], self.mode()):  # alle Deutungen, keine Auswahl
            extra.append(f"Breite Bande {x['range']}, möglich: {x['reading']}"
                         + (f" · dafür: {', '.join(x['support'])}" if x["support"] else "")
                         + (f" · dagegen: {', '.join(x['against'])}" if x["against"] else ""))
        if "DBE" in r:
            extra.insert(0, f"Doppelbindungsäquivalente (DBE): {r['DBE']:g}")
        self.notes.setText("<br>".join(f"• {translate(n)}" for n in extra))
        top = sorted(r["peaks"], key=lambda p: -p["rel_int"])[:4]
        likely = [g["group"] for g in r["groups"] if g["p"] >= 0.8 and status.state(g) == status.YES]
        tiles = [("Banden", str(len(r["peaks"]))),
                 ("Stärkste", ", ".join(str(p["cm-1"]) for p in top) + " cm⁻¹" if top else "–"),
                 ("Wahrscheinliche Gruppen", ", ".join(map(translate, likely[:3])) + (" …" if len(likely) > 3 else "") if likely else "–")]
        if "DBE" in r:
            tiles.append(("DBE", f"{r['DBE']:g}"))
        self.metrics.set(tiles)
        self.line_edit.setText(self.exp_line())
        self._struct()
        self.redraw()
