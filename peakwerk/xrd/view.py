"""PXRD-Modul: Diffraktogramm anzeigen, Reflexe mit d-Wert und Kristallitgröße, Vergleich mit Referenz, PDF."""

from __future__ import annotations

from ..baseline_dialog import BaselineMixin
from ..i18n import tr, KeyComboBox

from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from .. import ui
from ..nmr.view import BLUE, PEAK_C, _fill, _table
from ..plot import make_plot
from . import core, indexing

REF_C = "#d9822b"


class XrdView(QtWidgets.QWidget, BaselineMixin):
    title = "PXRD"

    def __init__(self) -> None:
        super().__init__()
        self.init_baseline()
        self.path: Path | None = None
        self.ref_path: Path | None = None
        self.tt = self.y = np.zeros(0)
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
        self.anode.currentTextChanged.connect(lambda _: self.set_reference(self.ref_path) if self._ref_is_cif()
                                              else self.analyse())  # CIF-Referenz hängt von λ ab
        f = QtWidgets.QFormLayout()
        f.addRow("Strahlung", self.anode)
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
        side = ui.inspector(
            ui.column(ui.button("Diffraktogramm öffnen …", self.open_dialog, "XY/CSV/TXT (2θ, Intensität), PANalytical .xrdml, Bruker .brml, Rigaku .rasx/.ras",
                                primary=True), self.name),
            ui.Section("Auswertung", f), ui.Section("Referenzvergleich", g))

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
                                             for r in self.refl])

    def open_ref_dialog(self) -> None:
        start = ui.settings().value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Referenz laden", start,
                                                     "Referenz (*.cif *.res *.ins *.xy *.csv *.txt *.dat *.asc);;Alle (*)")
        if f:
            self.set_reference(Path(f))

    def _ref_is_cif(self) -> bool:
        return bool(self.ref_path and self.ref_path.suffix.lower() in (".cif", ".res", ".ins"))

    def open_path(self, path: Path) -> None:
        try:
            self.tt, self.y, info = core.read(path)
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, tr("PXRD"), tr(str(e)))
            return
        if info.get("anode"):  # Strahlung aus dem Dateikopf (Gerätedateien)
            self.anode.setCurrentText(info["anode"])
        self.reset_baseline()
        self.path = path
        self.wh_selection = None
        # Ergebnisse der vorigen Messung nicht stehen lassen; die Sucheinstellungen bleiben
        self.phase_state = {k: v for k, v in self.phase_state.items() if k in ("folder", "cod", "tol", "shift", "min_rel")}
        self.pawley_state = {}
        self._refresh_fit_dialogs()
        self.name.setText(tr(f"<b>{ui.breakable(path.name)}</b><br>2θ {self.tt.min():.1f}–{self.tt.max():.1f}°, {len(self.tt)} Punkte"))
        self.curve.setData(self.tt, self.y)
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
                tt, y = core.load(path)
            except (OSError, ValueError) as e:
                QtWidgets.QMessageBox.warning(self, tr("PXRD-Referenz"), tr(str(e)))
                self.ref_path = None
            else:
                self.ref = core.reflexes(tt, y, lam, 1.0)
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

    def _fit_y(self) -> None:
        (a, b), _ = self.vb.viewRange()
        m = (self.tt >= a) & (self.tt <= b)
        if m.any():
            hi = float(self.y[m].max())
            self.vb.setYRange(-0.6 * hi if self.ref else 0.0, hi * 1.1, padding=0)

    def _zoom(self, row: int, _col: int = 0) -> None:
        x = self.refl[row].two_theta
        self.vb.setXRange(x - 2, x + 2, padding=0)
        self._fit_y()

    def analyse(self) -> None:
        for it in self._items:
            self.plot.removeItem(it)
        self._items = []
        if not len(self.tt):
            return
        lam = core.ANODES[self.anode.currentText()]
        self.refl = core.reflexes(self.tt, self.y, lam, self.min_rel.value(), self.instr.value(), self.k.value(),
                                   background_curve=np.zeros_like(self.y) if self.baseline_config else None)
        self.bg_curve.setData(self.tt, np.zeros_like(self.y) if self.baseline_config else core.background(self.tt, self.y))
        # außerhalb des gemessenen Bereichs kann ein Referenzreflex nicht „fehlen“
        ref = [r for r in self.ref if self.tt.min() <= r.two_theta <= self.tt.max()]
        self.matches, self.extra = core.compare(self.refl, ref, self.tol.value()) if ref else ([], [])
        hit = {round(m.found, 4) for m in self.matches if m.found is not None}
        _fill(self.table, [[f"{r.two_theta:.2f}", f"{r.d:.3f}", f"{r.rel:.0f}", f"{r.fwhm:.3f}",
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
                t = pg.TextItem(f"{r.two_theta:.2f}", color=PEAK_C, anchor=(0.5, 1.2))
                t.setPos(r.two_theta, float(np.interp(r.two_theta, self.tt, self.y)))
                self.plot.addItem(t)
                self._items.append(t)
        if self.ref:
            top = float(self.y.max())
            xs = np.repeat([r.two_theta for r in self.ref], 2)
            ys = np.ravel([[0, -0.5 * top * r.rel / 100] for r in self.ref])
            sticks = pg.PlotCurveItem(xs, ys, connect="pairs", pen=pg.mkPen(REF_C, width=1.5))
            self.plot.addItem(sticks)
            self._items.append(sticks)
        self.summary.setText(self._summary())
        self.line_edit.setText(self.exp_line())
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
        return {"baseline_config": self.baseline_config, "deconvolution": self.deconvolution_config, "path": str(self.path) if self.path else None, "ref": str(self.ref_path) if self.ref_path else None,
                "anode": self.anode.currentText(), "min_rel": self.min_rel.value(), "instr": self.instr.value(),
                "k": self.k.value(), "tol": self.tol.value(), "wh_selection": self.wh_selection,
                "cell": list(self.cell) if self.cell is not None else None, "spacegroup": self.spacegroup,
                "phases": self.phase_state, "pawley": self.pawley_state}

    def restore(self, s: dict, path: Path | None, ref: Path | None = None) -> None:
        for w, key, default in ((self.min_rel, "min_rel", 2.0), (self.instr, "instr", 0.0), (self.k, "k", 0.9),
                                (self.tol, "tol", 0.2)):
            w.blockSignals(True)
            w.setValue(s.get(key, default))
            w.blockSignals(False)
        self.anode.blockSignals(True)
        self.anode.setCurrentText(s.get("anode", "Cu Kα"))
        self.anode.blockSignals(False)
        if path:
            self.open_path(path)
        self.restore_baseline(s)
        self.wh_selection = s.get("wh_selection")
        self.set_cell(s.get("cell"),s.get("spacegroup"))
        if path:
            self.analyse()
        if ref:
            self.set_reference(ref)
        self.phase_state = dict(s.get("phases") or {})
        self.pawley_state = dict(s.get("pawley") or {})
        self._refresh_fit_dialogs()
