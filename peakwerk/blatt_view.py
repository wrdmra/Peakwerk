"""Fenster „Nanopartikel-Blatt“: DLS, UV/Vis, Fluoreszenz, TEM, PXRD, TGA und IR-Spektren einer Probe auf einer Seite.

Jede Quelle ist der gespeicherte Zustand eines Methodenreiters (``state()``). Zum Auswerten lädt ein unsichtbares
Exemplar des Reiters diesen Zustand, so sind die Werte dieselben wie dort. Zustand: ``window.blatt`` (Sitzung)."""

from __future__ import annotations

import csv
import html
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets

from . import blatt, i18n, partikel, tabelle, ui, vergleich, xlsx
from .dls import core as dls
from .dls.view import BAR_C, BAR_EDGE, FIT_C, DlsView
from .i18n import tr, KeyComboBox
from .ir import irlib, ligand
from .ir.view import IrView
from .nmr.view import _fill, _table
from .pl import core as pl
from .pl.view import PlView
from .plot import make_plot
from .uv import core as uv
from .uv.view import UvView
from .thermal import core as thermal
from .thermal.view import ThermalView
from .vergleich_view import COLORS
from .xrd import core as xrd
from .xrd.view import XrdView

# Quelle → (Beschriftung, Reiter-Klasse, Reiterindex im Hauptfenster)
SLOTS = {"dls": ("DLS", DlsView, 14), "uv": ("UV/Vis", UvView, 3), "pl": ("Fluoreszenz", PlView, 7),
         "xrd": ("PXRD", XrdView, 6), "tga": ("TGA", ThermalView, 5),
         "ir_frei": ("IR freier Ligand", IrView, 1),
         "ir_vor": ("IR vor dem Ligandenaustausch", IrView, 1),
         "ir_nach": ("IR nach dem Ligandenaustausch", IrView, 1)}
PLOTS = (("dls", "DLS", "Partikeldurchmesser / nm"), ("uv", "UV/Vis", "λ / nm"), ("tauc", "Tauc", "hν / eV"),
         ("pl", "Fluoreszenz", "λ / nm"), ("ir", "IR", "Wellenzahl / cm⁻¹"), ("tem", "TEM", "Kerndurchmesser / nm"))


def load_view(kind: str, state: dict) -> tuple[QtWidgets.QWidget | None, str]:
    """(Reiter mit geladenem Zustand, '') oder (None, Grund). Unsichtbar, ohne Meldungsfenster."""
    path = Path(state.get("path") or "")
    if not path.is_file():
        return None, tr("Datei nicht gefunden")
    try:  # vorab lesen: die Reiter melden Lesefehler sonst als Dialog
        if kind == "dls":
            dls.load(path)
        elif kind == "uv":
            uv.load(path, state.get("spectrum"))
        elif kind == "pl":
            pl.load(path)
        elif kind == "xrd":
            xrd.read(path, xrd.wavelength_of(state.get("anode", "Cu Kα")))
        elif kind == "tga":
            thermal.load(path, state.get("segment"))
        else:
            irlib.load(str(path))
    except (OSError, ValueError, KeyError, SystemExit) as e:
        return None, tr(str(e))
    view = SLOTS[kind][1]()
    if kind == "pl":
        ref = Path(state["ref"]) if state.get("ref") else None
        view.restore(state, path, ref if ref and ref.is_file() else None)
    else:
        view.restore(state, path)
    return view, ""


class SheetDialog(QtWidgets.QDialog):
    def __init__(self, window) -> None:
        super().__init__(window)
        self.window_ = window
        self.setWindowTitle(tr("Nanopartikel-Blatt"))
        self.setWindowFlag(QtCore.Qt.WindowType.WindowMaximizeButtonHint)
        self.resize(1240, 730)
        self.views: dict[str, QtWidgets.QWidget] = {}
        self.why: dict[str, str] = {}
        self._cache: dict[str, tuple] = {}

        self.name = QtWidgets.QLineEdit(self.state.get("name", ""))
        self.name.setPlaceholderText(tr("Probenname"))
        self.name.editingFinished.connect(lambda: self.state.__setitem__("name", self.name.text()))
        self.file_labels: dict[str, QtWidgets.QLabel] = {}
        sources = []
        for kind, (title, _, _) in SLOTS.items():
            label = self.file_labels[kind] = ui.muted("")
            label.setWordWrap(True)
            buttons = QtWidgets.QHBoxLayout()
            buttons.addWidget(ui.button("Aus Reiter", lambda _=False, k=kind: self.take(k)))
            buttons.addWidget(ui.button("Datei …", lambda _=False, k=kind: self.open_dialog(k)))
            buttons.addWidget(ui.button("Leeren", lambda _=False, k=kind: self.clear(k)))
            sources.append(ui.Section(title, ui.column(label, buttons)))
        self.basis = KeyComboBox()
        self.basis.currentIndexChanged.connect(self._basis_changed)
        self.tauc = KeyComboBox()
        for key, text in ((1, "direkt"), (2, "indirekt")):
            self.tauc.addItem(text, key)
        self.tauc.setCurrentIndex(self.tauc.findData(self.state.get("tauc", 1)))
        self.tauc.currentIndexChanged.connect(lambda _: self._set("tauc", self.tauc.currentData()))
        self.material = KeyComboBox()
        for m in blatt.MATERIALS:
            self.material.addItem(m or "keins", m)
        self.material.setCurrentIndex(max(0, self.material.findData(self.state.get("material", ""))))
        self.material.currentIndexChanged.connect(lambda _: self._set("material", self.material.currentData()))
        self.exciton = QtWidgets.QDoubleSpinBox(decimals=1, minimum=0, maximum=3000, suffix=" nm",
                                                value=self.state.get("exciton", 0.0))
        self.exciton.setSpecialValueText(tr("automatisch"))
        self.exciton.setKeyboardTracking(False)
        self.exciton.setToolTip(tr("Erstes Exzitonenmaximum von Hand, z. B. wenn es nur eine Schulter ist"))
        self.exciton.valueChanged.connect(lambda v: self._set("exciton", v))
        form = QtWidgets.QFormLayout()
        form.addRow("DLS-Gewichtung", self.basis)
        form.addRow("Tauc", self.tauc)
        form.addRow("Material", self.material)
        form.addRow("1. Exziton", self.exciton)
        self.path_cm = self._spin(self.state, "path_cm", 1.0, 2, 0.01, 10, " cm")
        self.path_cm.setToolTip(tr("Schichtdicke der Küvette für die Konzentration (Yu 2003)"))
        form.addRow("Küvette", self.path_cm)

        self.tem_label = ui.muted("")
        self.tem_label.setWordWrap(True)
        self.tem_bin = QtWidgets.QDoubleSpinBox(decimals=2, maximum=1000, singleStep=0.1, suffix=" nm")
        self.tem_bin.setSpecialValueText(tr("automatisch"))
        self.tem_bin.setKeyboardTracking(False)
        self.tem_bin.setToolTip(tr("Klassenbreite; automatisch nach Freedman-Diaconis"))
        self.tem_bin.valueChanged.connect(lambda v: self._tem_set("bin", v))
        self.tem_curve = KeyComboBox()
        for key, text in (("gauss", "Gauß"), ("lognormal", "Lognormal"), ("", "keine")):
            self.tem_curve.addItem(text, key)
        self.tem_curve.currentIndexChanged.connect(lambda _: self._tem_set("curve", self.tem_curve.currentData()))
        tem_buttons = QtWidgets.QHBoxLayout()
        tem_buttons.addWidget(ui.button("Einfügen …", lambda _=False: self.paste_tem()))
        tem_buttons.addWidget(ui.button("Datei …", lambda _=False: self.open_tem()))
        tem_buttons.addWidget(ui.button("Leeren", lambda _=False: self.clear_tem()))
        tem_form = QtWidgets.QFormLayout()
        tem_form.addRow("Klassenbreite", self.tem_bin)
        tem_form.addRow("Kurve", self.tem_curve)

        cfg = self.state.get("tga") or {}
        self.ligand = QtWidgets.QLineEdit(cfg.get("ligand", ""))
        self.ligand.setPlaceholderText(tr("SMILES oder Summenformel"))
        self.ligand.editingFinished.connect(lambda: self._tga_set("ligand", self.ligand.text()))
        tga_form = QtWidgets.QFormLayout()
        tga_form.addRow("Ligand", self.ligand)
        for key, text, default, decimals, top, unit, special, tip in (
                ("lo", "ab", 150.0, 0, 2000, " °C", "", "Darunter zählt der Verlust als Lösungsmittel"),
                ("hi", "bis", 0.0, 0, 2000, " °C", "Messende", ""),
                ("rho", "Kerndichte", 0.0, 3, 30, " g/cm³", "aus Material", ""),
                ("d", "Kerndurchmesser", 0.0, 2, 10000, " nm", "automatisch", "Sonst TEM, sonst Eichkurve"),
                ("u_d", "u(d)", 0.0, 2, 1000, " nm", "automatisch", ""),
                ("u_w", "u(Anteil)", 1.0, 1, 50, " %", "", "Unsicherheit des Ligandenanteils in Prozentpunkten"),
                ("u_rho", "u(ρ)", 0.0, 3, 5, " g/cm³", "", "")):
            w = self._spin(cfg, key, default, decimals, 0, top, unit, self._tga_set)
            if special:
                w.setSpecialValueText(tr(special))
            w.setToolTip(tr(tip) if tip else "")
            tga_form.addRow(text, w)

        side = ui.inspector(
            ui.Section("Probe", ui.column(self.name, ui.button("DLS, UV/Vis, Fluoreszenz aus den Reitern",
                                                               self.take_all, primary=True))),
            ui.Section("Auswertung", form), *sources,
            ui.Section("TEM-Durchmesser", ui.column(self.tem_label, tem_buttons, tem_form)),
            ui.Section("Belegungsdichte (TGA)", tga_form),
            ui.Section("Liganden (NMR)", ui.column(ui.button("Aus dem NMR …", self.open_ligands))),
            ui.Section("Export", ui.column(ui.button("Blatt als PDF …", self.export_pdf),
                                           ui.button("Tabelle exportieren (CSV) …", self.export_table),
                                           ui.button("Excel-Datei …", self.export_excel))))

        self.table = _table(["Größe", "Wert", "Anmerkung"])
        self.table.setWordWrap(True)
        self.ir_table = _table(["vor / cm⁻¹"])
        note = ui.Hint()
        note.setText(blatt.hint())
        left = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        left.addWidget(self.table)
        left.addWidget(ui.column(self.ir_table, note))
        left.setSizes([480, 220])

        grid_host = QtWidgets.QWidget()
        grid = QtWidgets.QGridLayout(grid_host)
        grid.setContentsMargins(0, 0, 0, 0)
        self.plots: dict[str, pg.PlotWidget] = {}
        for i, (key, title, xlabel) in enumerate(PLOTS):
            plot, vb = make_plot(tr(xlabel))
            vb.invertX(key == "ir")
            plot.getPlotItem().setTitle(tr(title), size="9pt", color="#37352f")
            plot.setMinimumSize(180, 140)
            if key == "dls":
                plot.getPlotItem().getAxis("bottom").setLogMode(True)
            if key in ("dls", "uv"):
                plot.getPlotItem().showAxis("left")
                plot.setLabel("left", tr("Anteil / %" if key == "dls" else "Absorption A"))  # DLS: je Gewichtung in _draw
            self.plots[key] = plot
            grid.addWidget(plot, i // 2, i % 2, 1, 2 if key == "ir" else 1)
        self.grid = grid

        split = QtWidgets.QSplitter()
        split.addWidget(left)
        split.addWidget(grid_host)
        split.addWidget(side)
        split.setSizes([470, 450, 310])
        split.setStretchFactor(0, 1)
        split.setStretchFactor(1, 1)
        split.setChildrenCollapsible(False)
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(8, 6, 0, 0)
        lay.addWidget(split)
        self.refresh()

    @property
    def state(self) -> dict:
        return self.window_.blatt

    @property
    def slots(self) -> dict:
        return self.state.setdefault("slots", {})

    def _spin(self, data: dict, key: str, default: float, decimals: int, low: float, top: float, unit: str,
              setter=None) -> QtWidgets.QDoubleSpinBox:
        w = QtWidgets.QDoubleSpinBox(decimals=decimals, minimum=low, maximum=top, suffix=unit)
        w.setValue(data.get(key, default))
        w.setKeyboardTracking(False)
        w.valueChanged.connect(lambda v: (setter or self._set)(key, v))
        return w

    def open_ligands(self) -> None:
        from . import liganden_view

        liganden_view.show(self.window_)

    def changeEvent(self, event) -> None:
        # Spektrum im NMR-Reiter geändert? Dann gelten die übernommenen Werte als veraltet.
        if event.type() == QtCore.QEvent.Type.ActivationChange and self.isActiveWindow() and self.state.get("nmr"):
            self.refresh()
        super().changeEvent(event)

    def _tga_set(self, key: str, value) -> None:
        self.state["tga"] = {**(self.state.get("tga") or {}), key: value}
        self.refresh()

    # ------------------------------------------------------------ TEM

    def set_tem(self, text: str, name: str = "", unit: str = "nm") -> bool:
        try:
            d, info = partikel.parse_tem(text, unit)
        except ValueError as e:
            QtWidgets.QMessageBox.warning(self, tr("TEM-Durchmesser"), tr(str(e)))
            return False
        old = self.state.get("tem") or {}
        self.state["tem"] = {**info, "d": d.tolist(), "name": name, "bin": old.get("bin", 0.0),
                             "curve": old.get("curve", "gauss")}
        self.refresh()
        return True

    def paste_tem(self) -> None:
        box = QtWidgets.QDialog(self)
        box.setWindowTitle(tr("TEM-Durchmesser einfügen"))
        edit = QtWidgets.QPlainTextEdit(QtWidgets.QApplication.clipboard().text())
        unit = QtWidgets.QComboBox()
        unit.addItems(["nm", "Å", "µm"])
        buttons = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok |
                                             QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        buttons.accepted.connect(box.accept)
        buttons.rejected.connect(box.reject)
        lay = QtWidgets.QVBoxLayout(box)
        lay.addWidget(QtWidgets.QLabel(tr("Ein Wert je Zeile oder ImageJ-Tabelle mit Kopfzeile")))
        lay.addWidget(edit)
        row = QtWidgets.QFormLayout()
        row.addRow(tr("Einheit, falls der Kopf keine nennt"), unit)
        lay.addLayout(row)
        lay.addWidget(buttons)
        box.resize(420, 420)
        if box.exec():
            self.set_tem(edit.toPlainText(), unit=unit.currentText())

    def open_tem(self) -> None:
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, tr("TEM-Durchmesser"), ui.settings().value("last_dir", ""),
                                                     "Tabellen (*.csv *.txt *.tsv *.dat *.xls *.xlsx);;Alle (*)")
        if f:
            self.load_tem(Path(f))

    def load_tem(self, path: Path) -> bool:
        try:
            text = "\n".join(tabelle.lines(path))
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, tr("TEM-Durchmesser"), tr(str(e)))
            return False
        return self.set_tem(text, path.name)

    def clear_tem(self) -> None:
        self.state.pop("tem", None)
        self.refresh()

    def _tem_set(self, key: str, value) -> None:
        if self.state.get("tem"):
            self.state["tem"] = {**self.state["tem"], key: value}
            self.refresh()

    # ------------------------------------------------------------ Quellen

    def take(self, kind: str) -> bool:
        """Den im Reiter geöffneten Zustand übernehmen (Momentaufnahme)."""
        source = self.window_.views[SLOTS[kind][2]]
        state = source.state()
        if not state.get("path"):
            QtWidgets.QMessageBox.information(self, tr("Nanopartikel-Blatt"),
                                              tr("Im Reiter {r} ist keine Datei geöffnet.").format(r=tr(source.title)))
            return False
        self._put(kind, state)
        return True

    def take_all(self) -> None:
        kinds = [k for k in ("dls", "uv", "pl") if self.window_.views[SLOTS[k][2]].state().get("path")]
        for k in kinds:
            self.take(k)
        if not kinds:
            QtWidgets.QMessageBox.information(self, tr("Nanopartikel-Blatt"),
                                              tr("In den Reitern DLS, UV/Vis und Fluoreszenz ist nichts geöffnet."))

    def _put(self, kind: str, state: dict) -> None:
        state = {k: v for k, v in state.items() if k not in ("overlay", "ex")}
        if kind == "xrd":  # Referenz und Fit-Dialoge gehören nicht zum Blatt
            state = {k: v for k, v in state.items() if k not in ("phases", "pawley", "ref")}
        if kind.startswith("ir"):
            state.pop("ref", None)  # Vergleichsspektrum des Reiters gehört nicht zum Blatt
        self.slots[kind] = state
        if kind == "uv" and state.get("gap_mode"):
            self.tauc.setCurrentIndex(self.tauc.findData(state["gap_mode"]))
        self.refresh()

    def set_file(self, kind: str, path, spectrum: str | None = None) -> None:
        self._put(kind, {"path": str(path), **({"spectrum": spectrum} if spectrum else {})})
        self.window_._temp_note([Path(path)])

    def open_dialog(self, kind: str) -> None:
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, tr(SLOTS[kind][0]), ui.settings().value("last_dir", ""))
        if not f:
            return
        path, spectrum = Path(f).resolve(), None
        if kind in ("uv", "xrd") and (names := vergleich.spectrum_names(kind, path)):
            spectrum, ok = QtWidgets.QInputDialog.getItem(self, tr("Spektren wählen"), path.name, names,
                                                          names.index(uv.default_name(names)), False)
            if not ok:
                return
        self.set_file(kind, path, spectrum)

    def clear(self, kind: str) -> None:
        self.slots.pop(kind, None)
        self.refresh()

    def _set(self, key: str, value) -> None:
        self.state[key] = value
        self.refresh()

    def _basis_changed(self) -> None:
        if "dls" in self.slots and self.basis.currentData():
            self.slots["dls"] = {**self.slots["dls"], "basis": self.basis.currentData()}
            self.refresh()

    # ------------------------------------------------------------ Auswerten und Zeichnen

    def _load(self) -> None:
        self.views, self.why = {}, {}
        for kind in SLOTS:
            state = self.slots.get(kind)
            if not state:
                self.why[kind] = tr("Keine Datei gewählt")
                self._cache.pop(kind, None)
                continue
            if kind == "uv":  # Tauc-Art des Blatts; ein im Reiter gezogener Bereich gilt nur für dessen Art
                mode = self.state.get("tauc", 1)
                state = {**state, "gap_mode": mode,
                         "tauc_range": state.get("tauc_range") if state.get("gap_mode") == mode else None}
            key = repr(state)
            if self._cache.get(kind, ("",))[0] != key:
                self._cache[kind] = (key, *load_view(kind, state))
            view, why = self._cache[kind][1:]
            if view:
                self.views[kind] = view
            else:
                self.why[kind] = why

    def refresh(self) -> None:
        self._load()
        for kind, label in self.file_labels.items():
            p = (self.slots.get(kind) or {}).get("path")
            label.setText(Path(p).name + (f" – {self.why[kind]}" if kind in self.why else "") if p else tr("leer"))
            label.setToolTip(p or "")
        d = self.views.get("dls")
        self.basis.blockSignals(True)
        self.basis.clear()
        for k, text in dls.BASES.items():
            if d and k in d.data.dist:
                self.basis.addItem(text, k)
        if d:
            self.basis.setCurrentIndex(self.basis.findData(d.basis.currentData()))
        self.basis.blockSignals(False)
        state = self.state
        if state.get("nmr"):
            from . import liganden_view

            state = {**state, "nmr_stale": liganden_view.is_stale(self.window_, state["nmr"])}
        _fill(self.table, [list(r) for r in blatt.rows(self.views, self.why, self.state.get("material", ""),
                                                       self.state.get("exciton", 0.0))]
              + [list(r) for r in partikel.rows(self.views, self.why, state)] + self._ligand_rows())
        # Spalte „Anmerkung“ umbrechen statt aus dem Fenster laufen lassen
        h = self.table.horizontalHeader()
        for column in (0, 1):
            h.setSectionResizeMode(column, QtWidgets.QHeaderView.ResizeMode.ResizeToContents)
        h.setSectionResizeMode(2, QtWidgets.QHeaderView.ResizeMode.Stretch)
        for row in range(self.table.rowCount()):  # lange Anmerkungen auch als Kurzinfo lesbar
            self.table.item(row, 2).setToolTip(self.table.item(row, 2).text())
        self.table.resizeRowsToContents()
        most = 4 * self.table.fontMetrics().lineSpacing()  # lange Anmerkungen kürzen: voll in der Kurzinfo und im PDF
        for row in range(self.table.rowCount()):
            self.table.setRowHeight(row, min(self.table.rowHeight(row), most))
        self._ir_table()
        self._tem_widgets()
        self._draw()

    def _tem_widgets(self) -> None:
        tem = self.state.get("tem") or {}
        self.tem_label.setText(f"{tem['name'] or tr('eingefügt')}, n = {len(tem['d'])}" if tem else tr("leer"))
        for w, value in ((self.tem_bin, tem.get("bin", 0.0)), (self.tem_curve, tem.get("curve", "gauss"))):
            w.blockSignals(True)
            if w is self.tem_bin:
                w.setValue(value)
            else:
                w.setCurrentIndex(w.findData(value))
            w.blockSignals(False)
        # TEM-Diagramm nur mit Daten; das IR-Bild rückt dann neben TEM
        for key in ("ir", "tem"):
            self.grid.removeWidget(self.plots[key])
        self.plots["tem"].setVisible(bool(tem))
        if tem:
            self.grid.addWidget(self.plots["tem"], 2, 0)
            self.grid.addWidget(self.plots["ir"], 2, 1)
        else:
            self.grid.addWidget(self.plots["ir"], 2, 0, 1, 2)

    def _ligand_rows(self) -> list[list[str]]:
        """Freier Ligand gegen die Probe nach dem Austausch, je Aussage eine Zeile (nur mit beiden Dateien)."""
        if "ir_frei" not in self.views or "ir_nach" not in self.views:
            return []
        a, b = (vergleich.load("ir", self.slots[k]["path"]) for k in ("ir_frei", "ir_nach"))
        return [[tr("Ligand: {a}").format(a=f.feature), f"{f.band} cm⁻¹",
                 tr("{a}. Sicherheit: {b}. Beleg: {c}. {d}").format(a=f.statement, b=f.certainty, c=f.evidence,
                                                                    d=f.limit)]
                for f in ligand.compare(a, b)]

    def _ir_samples(self) -> tuple[list, list]:
        samples, peaks = [], []
        for kind, name in (("ir_vor", tr("vor")), ("ir_nach", tr("nach"))):
            v = self.views.get(kind)
            if v is None:
                continue
            x, y = vergleich.load("ir", self.slots[kind]["path"])
            samples.append((name, x, y))
            peaks.append(v.res["peaks"] if v.res else vergleich.ir_peaks(x, y))
        return samples, peaks

    def _ir_table(self) -> None:
        samples, peaks = self._ir_samples()
        head, data = vergleich.ir_table(samples, peaks=peaks) if samples else (["Banden / cm⁻¹"], [])
        if len(samples) == 1:
            head = [f"{samples[0][0]} / cm⁻¹"]
        self.ir_table.setColumnCount(len(head))
        self.ir_table.setHorizontalHeaderLabels([tr(h) for h in head])
        _fill(self.ir_table, data)

    def _draw(self) -> None:
        for plot in self.plots.values():
            plot.clear()
        pen = pg.mkPen(COLORS[0], width=1.3)
        if d := self.views.get("dls"):
            k = d.basis.currentData()
            if k in d.data.dist:
                lo, hi = dls.bins(d.data.d)
                gap = 0.05 * (hi - lo)
                m = d.data.dist[k] > 0
                self.plots["dls"].addItem(pg.BarGraphItem(x0=(lo + gap)[m], x1=(hi - gap)[m], height=d.data.dist[k][m],
                                                          brush=BAR_C, pen=pg.mkPen(BAR_EDGE, width=0.8)))
                plot, p = self.plots["dls"], d.data.dist[k]
                plot.setLabel("left", tr(dls.SHARE[k]))
                top = float(p.max())
                if k in d.data.std and d.err.isChecked():
                    s = d.data.std[k]
                    plot.addItem(pg.ErrorBarItem(x=np.log10(d.data.d)[m], y=p[m], top=s[m],
                                                 bottom=np.minimum(s[m], p[m]), beam=0.3 * float(np.median((hi - lo)[m])),
                                                 pen=pg.mkPen("#333333", width=1)))
                    top = float((p + s).max())
                if d.fitted:
                    plot.plot(*dls.fit_curve(d.fitted, d.data.d), pen=pg.mkPen(FIT_C, width=2))
                    top = max(top, d.fitted.height)
                if d.st and d.label.isChecked():
                    t = pg.TextItem(dls.mean_text(d.st.mean, i18n.LANG == "en"), color="#222222", anchor=(1, 0))
                    t.setPos(float(hi[m].max()), top)
                    plot.addItem(t, ignoreBounds=True)
        if u := self.views.get("uv"):
            self.plots["uv"].plot(u.x, u.y, pen=pen)
            if t := u.tauc_res:
                m = (t.e >= t.eg - 0.5) & (t.e <= t.hi + 0.5)
                self.plots["tauc"].plot(t.e[m], t.t[m], pen=pen)
                xs = np.array([t.eg, t.hi])
                self.plots["tauc"].plot(xs, t.slope * xs + t.icpt, pen=pg.mkPen(COLORS[1], width=1.3))
        if p := self.views.get("pl"):
            self.plots["pl"].plot(p.x, p.y, pen=pen)
        if tem := self.state.get("tem"):
            d = np.asarray(tem["d"], float)
            edges, counts = partikel.histogram(d, tem.get("bin", 0.0))
            plot, width = self.plots["tem"], edges[1] - edges[0]
            plot.addItem(pg.BarGraphItem(x0=edges[:-1], x1=edges[1:], height=counts, brush=BAR_C,
                                         pen=pg.mkPen(BAR_EDGE, width=0.8)))
            plot.getPlotItem().showAxis("left")
            plot.setLabel("left", tr("Anzahl"))
            if curve := partikel.tem_curve(d, width, tem.get("curve", "gauss")):
                plot.plot(*curve, pen=pg.mkPen(FIT_C, width=2))
        for i, (_, x, y) in enumerate(self._ir_samples()[0]):
            top = float(np.max(np.abs(y))) or 1.0
            self.plots["ir"].plot(x, y / top + (0.0 if i else 1.1), pen=pg.mkPen(COLORS[i], width=1))  # vor oben
        for plot in self.plots.values():
            plot.getPlotItem().getViewBox().autoRange()

    # ------------------------------------------------------------ Export

    def rows(self) -> list[list[str]]:
        t = self.table
        return [[t.item(r, c).text() for c in range(t.columnCount())] for r in range(t.rowCount())]

    def _files(self) -> list[tuple[str, str]]:
        out = [(tr(SLOTS[k][0]), Path(s["path"]).name) for k, s in self.slots.items() if s.get("path")]
        if tem := self.state.get("tem"):
            out.append((tr("TEM-Durchmesser"), f"{tem.get('name') or tr('eingefügt')} (n = {len(tem['d'])})"))
        return out

    def document(self) -> QtGui.QTextDocument:
        import datetime

        from . import abbildung

        doc = QtGui.QTextDocument()
        cells, wide = [], ""
        for i, (key, plot) in enumerate(self.plots.items()):
            if not plot.getPlotItem().listDataItems() and not any(
                    isinstance(it, pg.BarGraphItem) for it in plot.getPlotItem().items):
                continue
            breite, hoehe = (168, 58) if key == "ir" else (56, 45)  # wie die Spaltenbreiten unten (150 dpi)
            doc.addResource(QtGui.QTextDocument.ResourceType.ImageResource, QtCore.QUrl(f"plot{i}.png"),
                            abbildung.bild(plot.getPlotItem(), breite, hoehe))
            if key == "ir":  # eigene Zeile über die volle Breite: Banden bleiben lesbar
                wide = f"<tr><td colspan='3'><img src='plot{i}.png' width='990'></td></tr>"
            else:
                cells.append(f"<td><img src='plot{i}.png' width='330'></td>")
        images = "".join("<tr>" + "".join(cells[i:i + 3]) + "</tr>" for i in range(0, len(cells), 3)) + wide
        title = self.name.text() or tr("Nanopartikel-Blatt")
        files = "; ".join(f"{html.escape(a)}: {html.escape(b)}" for a, b in self._files())
        doc.setHtml(
            f"<h2>{html.escape(title)}</h2><p>{datetime.datetime.now():%d.%m.%Y %H:%M} · Peakwerk<br>{files}</p>"
            + ui.html_table(self.table)
            + f"<p>{html.escape(blatt.hint())}</p><table width='100%'>{images}</table>"
            + (f"<h3>{html.escape(tr('Ligandenbanden (IR)'))}</h3>" + ui.html_table(self.ir_table)
               if self.ir_table.rowCount() else ""))
        return doc

    def _save(self, title: str, filt: str, suffix: str, write) -> None:
        f, _ = QtWidgets.QFileDialog.getSaveFileName(self, tr(title), ui.settings().value("last_dir", ""), filt)
        if not f:
            return
        try:
            write(Path(f if f.lower().endswith(suffix) else f + suffix))
        except OSError as e:
            QtWidgets.QMessageBox.warning(self, tr("Exportieren"), tr(str(e)))

    def write_pdf(self, path: Path) -> None:
        ui.save_pdf(self.document(), path)

    def export_pdf(self) -> None:
        self._save("Blatt als PDF …", "PDF (*.pdf)", ".pdf", self.write_pdf)

    def excel_sheets(self) -> list[tuple[str, list[str], list[list]]]:
        sheets = []
        for name, table in (("Kennwerte", self.table), ("Ligandenbanden (IR)", self.ir_table)):
            if table.rowCount():
                head, rows, _ = ui.table_content(table, False)
                sheets.append((tr(name), *xlsx.split_pm(head, rows)))
        if len(tem := self.state.get("tem", {}).get("d", [])):
            sheets.append((tr("Einzelwerte"), [tr("Kerndurchmesser / nm")], [[float(v)] for v in tem]))
        return sheets

    def export_excel(self) -> None:
        ui.save_xlsx(self, self.excel_sheets(), "nanopartikel.xlsx")

    def write_csv(self, path: Path) -> None:
        safe = lambda c: "'" + c if c.startswith(("=", "@")) else c  # noqa: E731  sonst läse Excel eine Formel
        with open(path, "w", newline="", encoding="utf-8-sig") as fh:
            w = csv.writer(fh, delimiter=";")
            w.writerow([tr(h) for h in ("Größe", "Wert", "Anmerkung")])
            w.writerows(self.rows())
            w.writerows([[], *[[a, safe(b)] for a, b in self._files()], [blatt.hint()], []])
            t = self.ir_table
            w.writerow([t.horizontalHeaderItem(c).text() for c in range(t.columnCount())])
            w.writerows([[t.item(r, c).text() for c in range(t.columnCount())] for r in range(t.rowCount())])

    def export_table(self) -> None:
        self._save("Tabelle exportieren", "CSV (*.csv)", ".csv", self.write_csv)
