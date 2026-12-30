"""PXRD-Modul: Diffraktogramm anzeigen, Reflexe mit d-Wert und Kristallitgröße, Vergleich mit Referenz, PDF."""

from __future__ import annotations

from ..baseline_dialog import BaselineMixin
from ..i18n import tr, KeyComboBox

from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from .. import tabelle, ui
from ..nmr.view import BLUE, PEAK_C, _fill, _table
from ..plot import make_plot
from . import core, indexing

REF_C = "#d9822b"


def _attenuation_note(info: dict) -> str:
    """Was mit den Abschwächerfaktoren der Datei geschehen ist; "" ohne."""
    if "attenuation" not in info:
        return ""
    kind, top = info["attenuation"]
    return "<br>" + tr({
        "applied": "Abschwächerfaktoren bis {a} aus der Datei auf die Zählwerte angewendet.",
        "stored": "Abschwächerfaktoren bis {a}: Die Intensitäten in der Datei sind schon korrigiert, σ berücksichtigt den Faktor.",
        "unapplied": "Achtung: Die Datei nennt Abschwächerfaktoren bis {a}. Sie sind nicht angewendet, weil unklar ist, ob die Intensitäten schon korrigiert sind.",
    }[kind]).format(a=f"{top:g}")


class XrdView(QtWidgets.QWidget, BaselineMixin):
    title = "PXRD"

    def __init__(self) -> None:
        super().__init__()
        self.init_baseline()
        self.path: Path | None = None
        self.ref_path: Path | None = None
        self.tt = self.y = np.zeros(0)
        self.sigma = None
        self.refl: list[core.Reflex] = []
        self.wh_selection = None  # None: automatische Auswahl, sonst 2θ-Werte
        self.cell = None
        self.spacegroup = None
        self.ref_cell = None
        self.ref_spacegroup = None
        self._autoindex_dialog = None
        self._phase_dialog = None
        self._refine_dialog = None
        self.phase_state: dict = {}
        self.pawley_state: dict = {}
        self.ref: list[core.Reflex] = []
        self.matches: list[core.Match] = []
        self.extra: list[core.Reflex] = []
        self._items: list[pg.GraphicsObject] = []
        self.axes_by_user = False
        self._lam_assumed = False
        self._x_key = None

        self.plot, self.vb = make_plot("2θ / °")
        self.vb.invertX(False)
        self.vb.fit_y = self._fit_y
        self.plot.getPlotItem().showAxis("left")
        self.plot.setLabel("left", tr("Intensität (Referenz nach unten)"))
        self.curve = self.plot.plot([], [], pen=pg.mkPen(BLUE, width=1.2))
        self.bg_curve = self.plot.plot([], [], pen=pg.mkPen("#999999", width=1, style=QtCore.Qt.PenStyle.DashLine))

        self.name = QtWidgets.QLabel("Kein Diffraktogramm geladen.")
        self.name.setObjectName("infoCard")
        self.name.setWordWrap(True)
        self.anode = KeyComboBox()
        self.anode.addItems(list(core.ANODES))
        self.min_rel = QtWidgets.QDoubleSpinBox(decimals=1, minimum=0.1, maximum=50, value=2.0, suffix=" %")
        self.min_rel.setToolTip(tr("Schwächere Reflexe (relativ zum stärksten) werden nicht gelistet"))
        self.instr = QtWidgets.QDoubleSpinBox(decimals=3, minimum=0, maximum=1, singleStep=0.01, value=0.0, suffix=" °")
        self.instr.setToolTip(tr("Gerätebreite (FWHM eines Standards wie LaB6/Si) – wird für Scherrer abgezogen"))
        self.k = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0.5, maximum=1.5, singleStep=0.01, value=0.9)
        self.k.setToolTip(tr("Scherrer-Formfaktor (0,9 kugelähnlich)"))
        self.tol = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0.02, maximum=1, singleStep=0.05, value=0.2, suffix=" °")
        self.tol.setToolTip(tr("Referenzvergleich: höchstens so weit dürfen Reflexe auseinanderliegen"))
        for w in (self.min_rel, self.instr, self.k, self.tol):
            w.valueChanged.connect(lambda _: self.analyse())
        self.anode.currentTextChanged.connect(lambda _: self._anode_changed())
        f = QtWidgets.QFormLayout()
        self.spectrum = ""
        self.choose_button = ui.measurement_button(self, core, "xrd")
        f.addRow(self.choose_button)
        f.addRow("Strahlung", self.anode)
        f.addRow(ui.button(tr("Andere Wellenlänge …"), self.ask_wavelength,
                           tr("λ eintragen, z. B. Synchrotron, wenn die Datei sie nicht nennt")))
        f.addRow("min. Intensität", self.min_rel)
        f.addRow("Gerätebreite", self.instr)
        f.addRow("Scherrer K", self.k)
        f.addRow(ui.button("Peakanpassung …", self.open_peakfit, "Reflexe mit Voigt/Gauß/Lorentz anpassen"))
        f.addRow(self.baseline_buttons())
        f.addRow(ui.button(tr('Entfalten …'), self.open_deconvolution))
        f.addRow(ui.button("Elementarzelle …", self.cell_dialog))
        f.addRow(ui.button("Zelle bestimmen …", self.autoindex_dialog))
        f.addRow(ui.button("Phasen suchen …", self.phase_dialog, "Gegen eigene CIF-Sammlung, auch Gemische"))
        f.addRow(ui.button("Zelle verfeinern …", self.refine_dialog, "Ganzprofilanpassung (Pawley) mit Unsicherheiten"))
        self.ref_name = ui.muted("Keine Referenz.")
        self.ref_name.setWordWrap(True)
        g = QtWidgets.QFormLayout()
        g.addRow(ui.button("Referenz laden …", self.open_ref_dialog,
                           "CIF (Pulverdiagramm wird berechnet) oder gemessenes/berechnetes Diffraktogramm, zwei Spalten"))
        g.addRow(ui.button("Referenz entfernen", lambda: self.set_reference(None)))
        g.addRow("Toleranz", self.tol)
        g.addRow(self.ref_name)
        self.x_axis = ui.axis_combo(self, {"2theta": "2θ / °", "d": "d / Å", "Q": "Q / Å⁻¹"}, self._axes_changed,
                                    "d = λ/(2 sin θ), Q = 4π sin θ/λ mit der eingestellten Strahlung")
        self.y_axis = ui.axis_combo(self, {"int": "Counts", "norm": "normiert (max = 100)", "sqrt": "√Counts",
                                           "log": "logarithmisch"}, self._axes_changed)
        d = QtWidgets.QFormLayout()
        d.addRow("x-Achse", self.x_axis)
        d.addRow("y-Achse", self.y_axis)
        d.addRow(ui.auto_button(self))
        side = ui.inspector(
            ui.column(ui.button("Diffraktogramm öffnen …", self.open_dialog, "XY/CSV/TXT (2θ, Intensität), PANalytical .xrdml, Bruker .brml, Rigaku .rasx/.ras",
                                primary=True), self.name),
            ui.Section("Auswertung", f), ui.Section("Referenzvergleich", g), ui.Section("Darstellung", d))

        self.table = _table(["2θ / °", "d / Å", "I rel. %", "FWHM / °", "Kristallit / nm", "Referenz", "Williamson–Hall"])
        self.table.itemChanged.connect(self._wh_changed)
        self.table.cellDoubleClicked.connect(self._zoom)
        self.summary = ui.Hint()
        self.line_edit = ui.exp_text()
        self.metrics = ui.Metrics()
        bottom = ui.column(self.metrics, self.table, self.summary, ui.exp_card(self.line_edit, self.exp_line),
            margins=(0, 6, 0, 0))
        vsplit = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        vsplit.addWidget(self.plot)
        vsplit.addWidget(bottom)
        vsplit.setSizes([560, 280])
        split = QtWidgets.QSplitter()
        split.addWidget(vsplit)
        split.addWidget(side)
        split.setStretchFactor(0, 1)
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(8, 6, 0, 0)
        lay.addWidget(split)

    # ------------------------------------------------------------ Dateien

    def _ask(self, title: str) -> Path | None:
        start = ui.settings().value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, title, start,
                                                     "Diffraktogramm (*.xy *.csv *.txt *.dat *.asc *.xrdml *.brml *.rasx *.ras);;Alle (*)")
        return Path(f) if f else None

    def open_dialog(self) -> None:
        if p := self._ask("Diffraktogramm öffnen"):
            self.open_path(p)

    def open_peakfit(self) -> None:
        from ..peakfit_view import open_peakfit

        open_peakfit(self, self.tt, self.y, [{"x0": r.two_theta, "height": r.height, "width": r.fwhm or 0.2}
                                             for r in self.refl], self._y, sigma=self.sigma)

    def open_deconvolution(self):
        from ..deconvolution_view import open_deconvolution

        return open_deconvolution(self, self.tt, self.y, self._y)

    def open_ref_dialog(self) -> None:
        start = ui.settings().value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Referenz laden", start,
                                                     "Referenz (*.cif *.res *.ins *.xy *.csv *.txt *.dat *.asc);;Alle (*)")
        if f:
            self.set_reference(Path(f))

    def _ref_is_cif(self) -> bool:
        return bool(self.ref_path and self.ref_path.suffix.lower() in (".cif", ".res", ".ins"))

    def open_path(self, path: Path, name: str | None = None) -> None:
        entries = core.measurements(path)
        if name is None and entries:  # nur beim Öffnen von Hand; Sitzung und Rückgängig nennen den Namen
            name = ui.choose_measurement(self, path, entries, method="xrd")
            if name is None:
                return
        try:
            self.tt, self.y, info = core.read(path, core.ANODES[self.anode.currentText()], name)
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, tr("PXRD"), tr(str(e)))
            return
        if info.get("anode"):  # Strahlung aus dem Dateikopf
            self._select_anode(info["anode"])
        self._lam_assumed = info.get("assumed", False)
        self.sigma = core.counting_sigma(path, name)
        self.spectrum = info.get("scan", "")
        self.choose_button.setVisible(bool(entries))
        self.reset_baseline()
        self.path = path
        self.wh_selection = None
        # Ergebnisse der vorigen Messung nicht stehen lassen; die Sucheinstellungen bleiben
        self.phase_state = {k: v for k, v in self.phase_state.items() if k in ("folder", "cod", "tol", "shift", "min_rel")}
        self.pawley_state = {}
        self._refresh_fit_dialogs()
        self.name.setText(tr(f"<b>{ui.breakable(path.name)}</b><br>2θ {self.tt.min():.1f}–{self.tt.max():.1f}°, {len(self.tt)} Punkte") + ui.head_note(path)
                          + ("<br>" + tr("2θ aus d bzw. Q mit λ = {a} Å berechnet.").format(a=f"{info['converted_with']:.4f}")
                             if "converted_with" in info else "")
                          + ui.measurement_note(entries, self.spectrum) + _attenuation_note(info))
        ui.file_axes(self, *tabelle.axes("xrd", tabelle.kopf(path)))
        if self._ref_is_cif():
            self.set_reference(self.ref_path)  # Rechenbereich folgt der Messung
        else:
            self.analyse()
        self.vb.autoRange()

    def set_reference(self, path: Path | None) -> None:
        self.ref_path, self.ref = path, []
        self.ref_cell = None
        self.ref_spacegroup = None
        note = ""
        lam = core.ANODES[self.anode.currentText()]
        if path and path.suffix.lower() in (".cif", ".res", ".ins"):
            from ..cif import core as cif

            try:
                data, lps = cif.read(path)
                self.ref_spacegroup = cif.get(data,["_space_group_name_h-m_alt","_symmetry_space_group_name_h-m"]) or None
                reference_cell = cif.cell(data)
                try:
                    indexing.assign_hkl([], reference_cell, lam)
                except ValueError:
                    pass
                else:
                    self.ref_cell = reference_cell
                note = data.get("symmetry_note", "")
                calc = cif.powder(data, lps, lam, float(self.tt.max()) if len(self.tt) else 80.0)
            except (OSError, ValueError, np.linalg.LinAlgError) as e:
                calc, err = [], str(e)
            else:
                err = "Keine Atomlagen oder Zelle in der CIF."
            if not calc:
                QtWidgets.QMessageBox.warning(self, tr("PXRD-Referenz"), tr(err))
                self.ref_path = None
            self.ref = [core.Reflex(t, d, 0.0, rel, 0.0, None) for t, d, rel, _ in calc]
        elif path:
            try:
                tt, y = core.load(path, core.ANODES[self.anode.currentText()])
            except (OSError, ValueError) as e:
                QtWidgets.QMessageBox.warning(self, tr("PXRD-Referenz"), tr(str(e)))
                self.ref_path = None
            else:
                self.ref = core.reflexes(tt, y, lam, 1.0)
                note = ui.measurement_note(core.measurements(path), "").removeprefix("<br>")
        self.ref_name.setText(f"{path.name}: {len(self.ref)} Reflexe" + (" (aus der Struktur berechnet)" if self._ref_is_cif() else "")
                              + (f"\n{note}" if note else "") if self.ref_path else "Keine Referenz.")
        self.analyse()

    def set_cell(self, cell: tuple[float, ...] | None, spacegroup: str | None = None) -> None:
        """Elementarzelle für die hkl-Zuordnung setzen oder die Spalte entfernen."""
        if cell is not None:
            cell = tuple(cell)
            indexing.assign_hkl([], cell, core.ANODES[self.anode.currentText()],spacegroup=spacegroup)
        self.cell = cell
        self.spacegroup = (str(spacegroup).strip() or None) if cell is not None and spacegroup else None
        self._refresh_hkl()

    def cell_dialog(self) -> None:
        dialog = QtWidgets.QDialog(self)
        dialog.setWindowTitle(tr("Elementarzelle"))
        form = QtWidgets.QFormLayout(dialog)
        fields = []
        values = self.cell or self.ref_cell or (5.0, 5.0, 5.0, 90.0, 90.0, 90.0)
        for i, (label, value) in enumerate(zip(("a / Å", "b / Å", "c / Å", "α / °", "β / °", "γ / °"), values)):
            field = QtWidgets.QDoubleSpinBox(decimals=5, minimum=0.00001,
                                             maximum=100000 if i < 3 else 179.99999, value=value)
            form.addRow(label, field)
            fields.append(field)
        spacegroup = QtWidgets.QLineEdit(self.spacegroup or self.ref_spacegroup or "")
        spacegroup.setPlaceholderText("F m -3 m / 225")
        form.addRow(tr("Raumgruppe (optional)"),spacegroup)
        note = QtWidgets.QLabel(tr("Zuordnung nach 2θ-Lage; bei Raumgruppenangabe mit systematischen Auslöschungen."))
        note.setWordWrap(True)
        form.addRow(note)
        buttons = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok |
                                               QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        remove = buttons.addButton(tr("Zelle entfernen"), QtWidgets.QDialogButtonBox.ButtonRole.ResetRole)

        def accept():
            try:
                self.set_cell(tuple(field.value() for field in fields),spacegroup.text().strip() or None)
            except ValueError as error:
                QtWidgets.QMessageBox.warning(dialog, tr("Elementarzelle"), tr(str(error)))
            else:
                dialog.accept()

        def clear():
            self.set_cell(None)
            dialog.accept()

        buttons.accepted.connect(accept)
        buttons.rejected.connect(dialog.reject)
        remove.clicked.connect(clear)
        form.addRow(buttons)
        dialog.exec()

    def autoindex_dialog(self):
        from .autoindex_view import AutoIndexDialog
        if self._autoindex_dialog is None:
            self._autoindex_dialog = AutoIndexDialog(self)
        self._autoindex_dialog.show()
        self._autoindex_dialog.raise_()
        return self._autoindex_dialog

    def phase_dialog(self):
        from .fit_views import PhaseDialog
        if self._phase_dialog is None:
            self._phase_dialog = PhaseDialog(self)
        self._phase_dialog.show()
        self._phase_dialog.raise_()
        return self._phase_dialog

    def refine_dialog(self):
        from .fit_views import RefineDialog
        if self._refine_dialog is None:
            self._refine_dialog = RefineDialog(self)
        self._refine_dialog.show()
        self._refine_dialog.raise_()
        return self._refine_dialog

    def _refresh_fit_dialogs(self) -> None:
        for dialog in (self._phase_dialog, self._refine_dialog):
            if dialog is not None:
                dialog.cancel()
                dialog.show_state()

    def _refresh_hkl(self) -> None:
        with QtCore.QSignalBlocker(self.table):
            self.table.setColumnCount(7 if self.cell is None else 8)
            if self.cell is None:
                return
            self.table.setHorizontalHeaderItem(7, QtWidgets.QTableWidgetItem("hkl"))
            lam = core.ANODES[self.anode.currentText()]
            tts = [r.two_theta for r in self.refl]
            # |h| ≤ a/d gilt in jeder Zelle. shortcut: höchstens 20 (Rechenzeit), für Zellachsen über ~40 Å erhöhen
            need = max(self.cell[:3]) / core.d_spacing(max(tts, default=10.0) + 0.15, lam)
            matches = indexing.assign_hkl(tts, self.cell, lam, spacegroup=self.spacegroup,
                                          max_index=min(20, max(6, int(np.ceil(need)))))
            for row, match in enumerate(matches):
                text = "(" + "".join(str(i) for i in match.hkl) + ")" if match else ""
                item = QtWidgets.QTableWidgetItem(text)
                item.setFlags(item.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
                self.table.setItem(row, 7, item)
            self.table.resizeColumnsToContents()

    # ------------------------------------------------------------ Auswertung

    # ------------------------------------------------------------ Achsen (nur Darstellung; gerechnet wird in 2θ)

    def set_axes(self, x: str | None = None, y: str | None = None) -> None:
        ui.select_axes(self, x, y)

    def _select_anode(self, name: str) -> None:
        """Strahlung einstellen, ohne neu zu rechnen; eine eigene λ kommt dafür in die Liste."""
        core.wavelength_of(name)
        self.anode.blockSignals(True)
        if self.anode.findData(name) < 0 and name in core.ANODES:
            self.anode.addItem(name)
        self.anode.setCurrentText(name)
        self.anode.blockSignals(False)

    def ask_wavelength(self) -> None:
        lam, ok = QtWidgets.QInputDialog.getDouble(self, tr("PXRD"), tr("Wellenlänge λ / Å"),
                                                   core.ANODES[self.anode.currentText()], 0.05, 5.0, 6)
        if ok:
            self._select_anode(core.anode_name(lam, exact=True))
            self._anode_changed()

    def _anode_changed(self) -> None:
        if self._lam_assumed and self.path:  # 2θ wurde mit der eingestellten λ aus d/Q berechnet
            self.open_path(self.path)
        elif self._ref_is_cif():
            self.set_reference(self.ref_path)  # CIF-Referenz hängt von λ ab
        else:
            self.analyse()

    def _axes_changed(self) -> None:
        for dialog in (getattr(self, "_peakfit", None), getattr(self, "_deconvolution", None)):
            if dialog is not None:
                dialog._clear_items()  # Kurven stünden in der alten Achse
        self.analyse()
        if self._refine_dialog is not None:
            self._refine_dialog.show_state()

    def x_unit(self) -> str:
        return {"2theta": "2θ / °", "d": "d / Å", "Q": "Q / Å⁻¹"}[self.x_axis.currentData()]

    def _x(self, two_theta):
        return core.x_values(two_theta, self.x_unit(), core.ANODES[self.anode.currentText()])

    def _floor(self) -> float:
        """Untergrenze der logarithmischen Achse: 1 Count, bei normierten Dateien entsprechend kleiner."""
        top = float(self.y.max()) if len(self.y) else 1.0
        return 1.0 if top > 100 else max(top, 1e-12) * 1e-3

    def _y(self, v):
        mode = {"sqrt": "√Counts", "log": "logarithmisch"}.get(self.y_axis.currentData(), "Counts")
        return core.y_values(v, mode, self._floor())

    def apply_axes(self, plot) -> None:
        """Achsenbeschriftung für ``plot`` (auch die Verfeinerung nutzt sie)."""
        mode = self.y_axis.currentData()
        top = float(self.y.max()) if len(self.y) else 0.0
        plot.setLabel("bottom", self.x_unit())
        left = plot.getAxis("left")
        if left.logMode != (mode == "log"):
            left.setRange(0, 1)  # sonst rechnet pyqtgraph 10**Countbereich aus (Überlauf); danach setzt der Plot neu
        left.setLogMode(mode == "log")  # nur die Beschriftung: die Daten sind schon log10
        left.affine(100 / top if mode == "norm" and top > 0 else 1.0)
        if mode == "log":
            left.enableAutoSIPrefix(False)  # sonst Überlauf bei 10**Bereich
        left.limits = (float(np.log10(self._floor())), np.inf) if mode == "log" else None
        plot.setLabel("left", tr({"int": "Intensität / Counts", "norm": "Intensität (normiert, max = 100)",
                                  "sqrt": "√(Intensität / Counts)", "log": "Intensität / Counts (log)"}[mode]))

    def _axes(self) -> None:
        self.apply_axes(self.plot)
        if self.ref:
            self.plot.setLabel("left", self.plot.getAxis("left").labelText + tr(" – Referenz nach unten"))
        self.plot.x_map = self._x  # für Peakanpassung und Entfaltung (peakfit_view)

    def _sticks(self) -> tuple[np.ndarray, np.ndarray]:
        """Referenzreflexe als Striche unter der Nulllinie (in Plotkoordinaten)."""
        top = float(self.y.max())
        rel = np.array([r.rel / 100 for r in self.ref])
        xs = np.repeat(self._x(np.array([r.two_theta for r in self.ref])), 2)
        if self.y_axis.currentData() == "log":
            base = float(np.log10(self._floor()))
            ends = base - 0.35 * (np.log10(max(top, self._floor())) - base) * rel
        else:
            base, ends = 0.0, -self._y(0.5 * top * rel)
        return xs, np.ravel(np.column_stack([np.full(len(rel), base), ends]))

    def _fit_y(self) -> None:
        (a, b), _ = self.vb.viewRange()
        x = self._x(self.tt)
        m = (x >= min(a, b)) & (x <= max(a, b))
        if not m.any():
            return
        hi = float(self._y(float(self.y[m].max())))
        mode = self.y_axis.currentData()
        if mode == "log":
            base = float(np.log10(self._floor()))
            span = max(hi - base, 1.0)
            self.vb.setYRange(base - (0.4 * span if self.ref else 0.0), base + 1.1 * span, padding=0)
        else:
            low = -(0.75 if mode == "sqrt" else 0.6) * hi if self.ref else 0.0
            self.vb.setYRange(low, hi * 1.1, padding=0)

    def _zoom(self, row: int, _col: int = 0) -> None:
        x = self.refl[row].two_theta
        self.vb.setXRange(*sorted(self._x([max(x - 2, 0.5), x + 2])), padding=0)
        self._fit_y()

    def analyse(self) -> None:
        for it in self._items:
            self.plot.removeItem(it)
        self._items = []
        self._axes()
        if not len(self.tt):
            return
        lam = core.ANODES[self.anode.currentText()]
        self.refl = core.reflexes(self.tt, self.y, lam, self.min_rel.value(), self.instr.value(), self.k.value(),
                                   background_curve=np.zeros_like(self.y) if self.baseline_config else None)
        bg = np.zeros_like(self.y) if self.baseline_config else core.background(self.tt, self.y)
        self.curve.setData(self._x(self.tt), self._y(self.y))
        self.bg_curve.setData(self._x(self.tt), self._y(bg))
        # außerhalb des gemessenen Bereichs kann ein Referenzreflex nicht „fehlen“
        ref = [r for r in self.ref if self.tt.min() <= r.two_theta <= self.tt.max()]
        self.matches, self.extra = core.compare(self.refl, ref, self.tol.value()) if ref else ([], [])
        hit = {round(m.found, 4) for m in self.matches if m.found is not None}
        _fill(self.table, [[f"{r.two_theta:.2f}", f"{r.d:.3f}", f"{r.rel:.0f}", f"{r.fwhm:.3f}" if r.fwhm else "–",
                            "–" if r.size_nm is None else f"{r.size_nm:.0f}",
                            ("✓" if round(r.two_theta, 4) in hit else "neu" if r in self.extra else "") if self.ref else "", ""]
                           for r in self.refl])
        self.table.blockSignals(True)
        for i, r in enumerate(self.refl):
            item = self.table.item(i, 6)
            item.setFlags(item.flags() | QtCore.Qt.ItemFlag.ItemIsUserCheckable)
            checked = r.rel >= 10 and r.fwhm > 0 if self.wh_selection is None else round(r.two_theta, 4) in self.wh_selection
            item.setCheckState(QtCore.Qt.CheckState.Checked if checked else QtCore.Qt.CheckState.Unchecked)
        self.table.blockSignals(False)
        self._refresh_hkl()
        for r in self.refl:
            if r.rel >= 5:
                pos = float(self._x(r.two_theta))
                t = pg.TextItem(f"{pos:.{2 if self.x_axis.currentData() == '2theta' else 3}f}", color=PEAK_C,
                                anchor=(0.5, 1.2))
                t.setPos(pos, float(self._y(np.interp(r.two_theta, self.tt, self.y))))
                self.plot.addItem(t)
                self._items.append(t)
        if self.ref:
            xs, ys = self._sticks()
            sticks = pg.PlotCurveItem(xs, ys, connect="pairs", pen=pg.mkPen(REF_C, width=1.5))
            self.plot.addItem(sticks)
            self._items.append(sticks)
        self.summary.setText(self._summary())
        self.line_edit.setText(self.exp_line())
        key = self.x_axis.currentData(), self.anode.currentText() if self.x_axis.currentData() != "2theta" else None
        if key != self._x_key:  # andere x-Koordinaten: ganzen Bereich zeigen
            self._x_key = key
            self.vb.autoRange()
        self._fit_y()  # Platz für die Referenzstriche unter der Nulllinie

    def _wh_changed(self, item):
        if item.column() != 6:
            return
        self.wh_selection = [round(r.two_theta, 4) for i, r in enumerate(self.refl)
                             if self.table.item(i, 6).checkState() == QtCore.Qt.CheckState.Checked]
        self.summary.setText(self._summary())

    def _summary(self) -> str:
        """Kacheln setzen; zurück kommen nur die Hinweise (fehlende Reflexe, mögliche Fremdphase)."""
        sizes = [r.size_nm for r in self.refl if r.size_nm and r.rel >= 10]
        tiles = [("Reflexe", str(len(self.refl)))]
        if sizes:
            tiles.append(("Kristallitgröße (Scherrer)", f"{np.mean(sizes):.0f} nm"))
        strong = [r for r in self.refl if r.fwhm > 0 and (r.rel >= 10 if self.wh_selection is None
                  else round(r.two_theta, 4) in self.wh_selection)]
        if len(strong) >= 3:
            from .williamson_hall import williamson_hall

            try:
                wh = williamson_hall([r.two_theta for r in strong], [r.fwhm for r in strong],
                                     core.ANODES[self.anode.currentText()], self.k.value(), self.instr.value())
                tiles.append(("Williamson–Hall", (f"{wh.size_nm:.0f} nm, " if wh.size_nm else "") + f"ε = {wh.strain * 100:.2f} %"))
            except ValueError:
                pass
        out = []
        if self.ref:
            ok = sum(m.found is not None for m in self.matches)
            miss = [f"{m.two_theta:.2f}" for m in self.matches if m.found is None]
            shift = [m.found - m.two_theta for m in self.matches if m.found is not None]
            tiles.append(("Referenz gefunden", f"{ok}/{len(self.matches)}", "#346538" if not miss else "#956400"))
            if shift:
                tiles.append(("Mittlere Verschiebung", f"{np.mean(shift):+.3f}°"))
            if miss:
                out.append(tr(f"Fehlen gegenüber der Referenz: {', '.join(miss)}°"))
            if self.extra:
                out.append(tr(f"Nicht in der Referenz (Fremdphase?): {', '.join(f'{e.two_theta:.2f}' for e in self.extra)}°"))
        self.metrics.set(tiles)
        return " · ".join(out)

    def exp_line(self) -> str:
        return core.exp_line(self.refl, self.anode.currentText())

    def write_pdf(self, path: Path) -> None:
        import html

        ui.write_pdf(path, self.plot, "".join([
            f"<h3>{tr('Experimentalteil')}</h3><p>{html.escape(self.exp_line())}</p>" if self.refl else "",
            f"<p>{html.escape(self.metrics.text())}. {html.escape(self._summary())}</p>" if self.refl else "",
            f"<p>{tr('Referenz')}: {html.escape(self.ref_path.name)}</p>" if self.ref_path else "",
            f"<h3>{tr('Reflexe')}</h3>" + ui.html_table(self.table) if self.table.rowCount() else "",
        ]), self.path.name if self.path else "PXRD")

    # ------------------------------------------------------------ Sitzung

    def state(self) -> dict:
        return {"baseline_config": self.baseline_config, "deconvolution": self.deconvolution_config, "path": str(self.path) if self.path else None, "spectrum": self.spectrum, "ref": str(self.ref_path) if self.ref_path else None,
                "anode": self.anode.currentText(), "min_rel": self.min_rel.value(), "instr": self.instr.value(),
                "k": self.k.value(), "tol": self.tol.value(), "wh_selection": self.wh_selection,
                "cell": list(self.cell) if self.cell is not None else None, "spacegroup": self.spacegroup,
                "phases": self.phase_state, "pawley": self.pawley_state, "x_axis": self.x_axis.currentData(),
                "y_axis": self.y_axis.currentData(), "axes_by_user": self.axes_by_user}

    def restore(self, s: dict, path: Path | None, ref: Path | None = None) -> None:
        for w, key, default in ((self.min_rel, "min_rel", 2.0), (self.instr, "instr", 0.0), (self.k, "k", 0.9),
                                (self.tol, "tol", 0.2)):
            w.blockSignals(True)
            w.setValue(s.get(key, default))
            w.blockSignals(False)
        self._select_anode(s.get("anode", "Cu Kα"))
        if path:
            self.open_path(path, s.get("spectrum", ""))
            if s.get("anode") not in (None, self.anode.currentText()):  # von Hand gewählt, gilt vor dem Dateikopf
                self._select_anode(s["anode"])
                self._anode_changed()
        self.restore_baseline(s)
        self.wh_selection = s.get("wh_selection")
        self.set_cell(s.get("cell"),s.get("spacegroup"))
        if path:
            self.analyse()
        if ref:
            self.set_reference(ref)
        self.phase_state = dict(s.get("phases") or {})
        self.pawley_state = dict(s.get("pawley") or {})
        for combo, key in ((self.x_axis, "x_axis"), (self.y_axis, "y_axis")):
            combo.setCurrentIndex(max(0, combo.findData(s.get(key))))
        ui.set_by_user(self, s.get("axes_by_user", False))
        self._axes_changed()
        self._refresh_fit_dialogs()
