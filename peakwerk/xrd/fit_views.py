"""Dialoge „Phasen suchen“ und „Zelle verfeinern“ (PXRD). Gerechnet wird in einem Thread; die Ergebnisse liegen als
Zeichenketten und Listen in der Ansicht (``phase_state``, ``pawley_state``) und damit in der Sitzung."""

from __future__ import annotations

import html
import threading
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from .. import ui
from ..i18n import tr
from ..nmr.view import BLUE, _fill, _table
from ..plot import make_plot
from . import core, pawley, phases

# Vorschläge: symmetrieärmste Gruppe je System und Zentrierung (nur Zentrierungsauslöschungen), dazu häufige
SPACEGROUPS = ["P 2 3", "I 2 3", "F 2 3", "F m -3 m", "F d -3 m", "I m -3 m", "P m -3 m", "P 4", "I 4", "P 6",
               "P 63 m c", "P 3", "R 3", "P 31 2 1", "P 2 2 2", "C 2 2 2", "I 2 2 2", "F 2 2 2", "P n m a",
               "P 1 2 1", "P 1 21/c 1", "C 1 2 1", "P 1"]
CELL_LABELS = ("a / Å", "b / Å", "c / Å", "α / °", "β / °", "γ / °")


def data_dir(name: str) -> Path:
    base = QtCore.QStandardPaths.writableLocation(QtCore.QStandardPaths.StandardLocation.AppLocalDataLocation)
    return Path(base) / name


def _spin(value, lo, hi, decimals=2, suffix=""):
    s = QtWidgets.QDoubleSpinBox(decimals=decimals, minimum=lo, maximum=hi, suffix=suffix)
    s.setValue(value)
    return s


def _tsv(table: QtWidgets.QTableWidget) -> str:
    rows = [[table.horizontalHeaderItem(c).text() for c in range(table.columnCount())]]
    rows += [[table.item(r, c).text() if table.item(r, c) else "" for c in range(table.columnCount())]
             for r in range(table.rowCount())]
    return "\n".join("\t".join(r) for r in rows)


class _Dialog(QtWidgets.QDialog):
    """Gemeinsames: Start/Abbrechen, Fortschritt aus dem Thread, Kopieren und PDF."""

    progressed = QtCore.Signal(str)

    def __init__(self, view, title: str) -> None:
        super().__init__(view)
        self.view = view
        self.setWindowTitle(title)
        self.cancel_event: threading.Event | None = None
        self.status = QtWidgets.QLabel()
        self.status.setWordWrap(True)
        self.bar = QtWidgets.QProgressBar()
        self.bar.setRange(0, 0)
        self.bar.hide()
        self.start_button = ui.button(tr("Starten"), self.start, primary=True)
        self.cancel_button = ui.button(tr("Abbrechen"), self.cancel)
        self.cancel_button.setEnabled(False)
        self.progressed.connect(self._progress)

    def run_row(self) -> list:
        return [ui.row(self.start_button, self.cancel_button, ui.button(tr("Kopieren"), self.copy),
                       ui.button(tr("Bericht (PDF) …"), self.save_report)), self.bar, self.status]

    @property
    def running(self) -> bool:
        return self.cancel_event is not None

    def _progress(self, text: str) -> None:
        if self.running:
            self.status.setText(text)

    def run(self, work, done) -> None:
        """``work(cancel, progress)`` im Thread; ``done(Ergebnis)`` nur, wenn weder abgebrochen noch die Datei gewechselt."""
        event = self.cancel_event = threading.Event()
        path, y = self.view.path, self.view.y
        self.start_button.setEnabled(False)
        self.cancel_button.setEnabled(True)
        self.bar.show()
        self.status.setText(tr("Rechnung läuft …"))

        def finished(result):
            if event is not self.cancel_event:
                return
            self.cancel_event = None
            self.start_button.setEnabled(True)
            self.cancel_button.setEnabled(False)
            self.bar.hide()
            if event.is_set() or result is None or isinstance(result, pawley.Cancelled):
                self.status.setText(tr("Abgebrochen."))
            elif isinstance(result, Exception):
                self.status.setText(tr(str(result)))
            elif self.view.path != path or self.view.y is not y:
                self.status.setText(tr("Messdaten haben sich geändert. Bitte neu starten."))
            else:
                done(result)

        ui.background(self, lambda: work(event.is_set, self.progressed.emit), finished)

    def cancel(self) -> None:
        if self.cancel_event:
            self.cancel_event.set()
            self.status.setText(tr("Wird abgebrochen …"))

    def reject(self) -> None:  # auch Esc und Fenster schließen
        self.cancel()
        super().reject()

    def copy(self) -> None:
        QtWidgets.QApplication.clipboard().setText(self.text())

    def save_report(self) -> None:
        name = f"{self.view.path.stem if self.view.path else 'PXRD'}_{self.suffix}.pdf"
        f, _ = QtWidgets.QFileDialog.getSaveFileName(self, tr("Bericht speichern"),
                                                     str(Path(ui.settings().value("last_dir", "")) / name), "PDF (*.pdf)")
        if f:
            self.write_pdf(Path(f))


# ------------------------------------------------------------------ Phasensuche

PHASE_HEADERS = ["Phase", "Datei", "Punkte", "starke Linien", "erklärt / %", "Referenzanteil / %", "Versatz / °",
                 "Skala (nicht quantitativ)"]


def _hit_row(h: phases.Hit) -> list[str]:
    return [h.label, h.path.name, f"{h.score:.0f}", f"{h.found}/{h.total}", f"{100 * h.explained:.0f}",
            f"{100 * h.ref_fraction:.0f}", f"{h.shift:+.3f}", f"{h.scale:.3g}"]


class PhaseDialog(_Dialog):
    suffix = "Phasen"

    def __init__(self, view) -> None:
        super().__init__(view, tr("PXRD: Phasen suchen"))
        self.folder = QtWidgets.QLineEdit()
        self.folder.setReadOnly(True)
        self.folder.setPlaceholderText(tr("Ordner mit CIF-Dateien (wird nur gelesen)"))
        self.cod = QtWidgets.QCheckBox(tr("Gespeicherte COD-Dateien einbeziehen"))
        self.cod.setChecked(True)
        self.tol = _spin(0.15, 0.03, 0.5, 2, " °")
        self.shift = _spin(0.2, 0.0, 0.5, 2, " °")
        self.min_rel = _spin(3.0, 1.0, 30.0, 1, " %")
        form = QtWidgets.QFormLayout()
        form.addRow(tr("Sammlung"), ui.row(self.folder, ui.button(tr("Ordner wählen …"), self.choose)))
        form.addRow("", self.cod)
        form.addRow(tr("Toleranz in 2θ"), self.tol)
        form.addRow(tr("max. Nullpunktversatz"), self.shift)
        form.addRow(tr("min. Intensität"), self.min_rel)
        self.found = _table(PHASE_HEADERS)
        self.ranking = _table(PHASE_HEADERS)
        self.note = QtWidgets.QLabel()
        self.note.setWordWrap(True)
        self.note.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        explain = ui.muted(tr("Punkte = 100·√(Referenzanteil · erklärter Anteil). Kein Wahrscheinlichkeitswert und "
                              "keine Gewichtsanteile; Treffer chemisch prüfen."))
        explain.setWordWrap(True)
        lay = QtWidgets.QVBoxLayout(self)
        lay.addLayout(form)
        for w in self.run_row():
            lay.addWidget(w) if isinstance(w, QtWidgets.QWidget) else lay.addLayout(w)
        lay.addWidget(QtWidgets.QLabel(tr("Gefundene Phasen")))
        lay.addWidget(self.found, 1)
        lay.addWidget(QtWidgets.QLabel(tr("Alle Kandidaten (erster Durchgang)")))
        lay.addWidget(self.ranking, 2)
        lay.addWidget(self.note)
        lay.addWidget(explain)
        lay.addLayout(ui.row(ui.button(tr("Als Referenz übernehmen"), self.use_reference),
                             ui.button(tr("Zelle mit dieser CIF verfeinern …"), self.use_refine)))
        for a, b in ((self.found, self.ranking), (self.ranking, self.found)):
            a.itemSelectionChanged.connect(lambda a=a, b=b: a.selectedItems() and b.clearSelection())
        self.resize(900, 650)
        self.show_state()

    def show_state(self) -> None:
        s = self.view.phase_state
        self.folder.setText(s.get("folder", ui.settings().value("xrd_cif_dir", "")))
        self.cod.setChecked(s.get("cod", True))
        self.tol.setValue(s.get("tol", 0.15))
        self.shift.setValue(s.get("shift", 0.2))
        self.min_rel.setValue(s.get("min_rel", 3.0))
        _fill(self.found, s.get("found", []))
        _fill(self.ranking, s.get("ranking", []))
        self.note.setText(s.get("note", ""))

    def choose(self) -> None:
        d = QtWidgets.QFileDialog.getExistingDirectory(self, tr("Ordner mit CIF-Dateien"), self.folder.text())
        if d:
            self.folder.setText(d)
            ui.settings().setValue("xrd_cif_dir", d)

    def start(self) -> None:
        if self.running:
            return
        if not len(self.view.tt):
            self.status.setText(tr("Erst ein Diffraktogramm öffnen."))
            return
        folders = [f for f in (self.folder.text(),) if f] + ([data_dir("cod")] if self.cod.isChecked() else [])
        settings = {"folder": self.folder.text(), "cod": self.cod.isChecked(), "tol": self.tol.value(),
                    "shift": self.shift.value(), "min_rel": self.min_rel.value()}
        tt, y = self.view.tt, self.view.y
        lam = core.ANODES[self.view.anode.currentText()]
        cache = data_dir("xrd_cache")

        def work(cancel, progress):
            files = phases.cif_files(folders)
            return phases.search(tt, y, lam, files, cache_dir=cache, tol=settings["tol"],
                                 max_shift=settings["shift"], min_rel=settings["min_rel"], cancel=cancel,
                                 progress=lambda i, n, name: progress(f"{i + 1}/{n}: {name}"))

        self.run(work, lambda r: self._done(r, settings, lam))

    def _done(self, r: phases.Result, settings: dict, lam: float) -> None:
        note = []
        if not r.phases:
            note.append(tr("Keine Phase erfüllt die Mindestkriterien."))
        if r.unexplained:
            note.append(tr("Nicht erklärte Reflexe (2θ): {0}").format(
                ", ".join(f"{p.two_theta:.2f}" for p in r.unexplained)))
        if r.skipped:
            note.append(tr("{0} Dateien übersprungen: {1}").format(len(r.skipped), "; ".join(r.skipped[:5])))
        shown = r.ranking[:20]
        self.view.phase_state = settings | {
            "found": [_hit_row(h) for h in r.phases], "found_paths": [str(h.path) for h in r.phases],
            "ranking": [_hit_row(h) for h in shown], "ranking_paths": [str(h.path) for h in shown],
            "note": "\n".join(note), "wavelength": lam}
        self.show_state()
        self.status.setText(tr("{0} Phasen, {1} Kandidaten.").format(len(r.phases), len(r.ranking)))

    def selected_path(self) -> Path | None:
        s = self.view.phase_state
        for table, key in ((self.found, "found_paths"), (self.ranking, "ranking_paths")):
            rows = table.selectionModel().selectedRows()
            if rows and rows[0].row() < len(s.get(key, [])):
                return Path(s[key][rows[0].row()])
        paths = s.get("found_paths") or s.get("ranking_paths")
        return Path(paths[0]) if paths else None

    def use_reference(self) -> None:
        if (p := self.selected_path()) and p.is_file():
            self.view.set_reference(p)
        else:
            self.status.setText(tr("Keine CIF-Datei ausgewählt."))

    def use_refine(self) -> None:
        if (p := self.selected_path()) and p.is_file():
            self.view.refine_dialog().load_cif(p)
        else:
            self.status.setText(tr("Keine CIF-Datei ausgewählt."))

    def text(self) -> str:
        return "\n\n".join([tr("Gefundene Phasen"), _tsv(self.found), tr("Alle Kandidaten (erster Durchgang)"),
                            _tsv(self.ranking), self.note.text()])

    def write_pdf(self, path: Path) -> None:
        ui.write_pdf(path, self.view.plot, "".join([
            f"<h3>{tr('Gefundene Phasen')}</h3>", ui.html_table(self.found),
            f"<h3>{tr('Alle Kandidaten (erster Durchgang)')}</h3>", ui.html_table(self.ranking),
            f"<p>{html.escape(self.note.text())}</p>",
            "<p>" + tr("Punkte = 100·√(Referenzanteil · erklärter Anteil). Kein Wahrscheinlichkeitswert und "
                       "keine Gewichtsanteile; Treffer chemisch prüfen.") + "</p>"]),
            self.view.path.name if self.view.path else "PXRD")


# ------------------------------------------------------------------ Verfeinerung

class RefineDialog(_Dialog):
    suffix = "Zelle"

    def __init__(self, view) -> None:
        super().__init__(view, tr("PXRD: Zelle verfeinern (Pawley)"))
        self.spacegroup = QtWidgets.QComboBox(editable=True)
        self.spacegroup.addItems(SPACEGROUPS)
        self.cell = [_spin(5.0 if i < 3 else 90.0, 0.5 if i < 3 else 10, 200 if i < 3 else 170, 4)
                     for i in range(6)]
        self.mode = QtWidgets.QComboBox()
        for label, key in ((tr("Nullpunkt"), "zero"), (tr("Probenhöhe"), "height"), (tr("keine"), "none")):
            self.mode.addItem(label, key)
        self.ka2 = QtWidgets.QCheckBox(tr("Kα2 mitrechnen (Verhältnis 0,5)"))
        self.ka2.setChecked(True)
        self.terms = QtWidgets.QSpinBox(minimum=1, maximum=20, value=6)
        self.lo = _spin(0, 0, 180, 2, " °")
        self.hi = _spin(180, 0, 180, 2, " °")
        form = QtWidgets.QFormLayout()
        form.addRow(tr("Raumgruppe / Auslöschungen"), self.spacegroup)
        for label, w in zip(CELL_LABELS, self.cell):
            form.addRow(label, w)
        self.mode.setToolTip(tr("Bei kalibriertem Gerät „keine“ wählen: Nullpunkt bzw. Probenhöhe und Gitterkonstante "
                                "korrelieren stark."))
        form.addRow(tr("Verschiebung"), self.mode)
        form.addRow("", self.ka2)
        form.addRow(tr("Untergrund (Chebyshev-Terme)"), self.terms)
        form.addRow(tr("2θ von"), self.lo)
        form.addRow(tr("2θ bis"), self.hi)
        side = QtWidgets.QVBoxLayout()
        side.addLayout(form)
        side.addLayout(ui.row(ui.button(tr("Startwerte übernehmen"), self.take_start,
                                        tr("Aus Zellbestimmung, Elementarzelle oder CIF-Referenz")),
                              ui.button(tr("CIF laden …"), self.open_cif)))
        for w in self.run_row():
            side.addWidget(w) if isinstance(w, QtWidgets.QWidget) else side.addLayout(w)
        side.addWidget(ui.button(tr("Zelle für hkl-Zuordnung übernehmen"), self.use_cell))
        side.addStretch(1)

        self.plot, vb = make_plot("2θ / °")
        vb.invertX(False)
        vb.fit_y = None
        self.plot.getPlotItem().showAxis("left")
        self.plot.setMinimumSize(520, 300)
        self.plot.addLegend(offset=(-10, 10))
        self.items = [
            self.plot.plot([], [], pen=None, symbol="o", symbolSize=3, symbolPen=None, symbolBrush="#444444",
                           name=tr("gemessen")),
            self.plot.plot([], [], pen=pg.mkPen(BLUE, width=1.2), name=tr("berechnet")),
            self.plot.plot([], [], pen=pg.mkPen("#999999", style=QtCore.Qt.PenStyle.DashLine), name=tr("Untergrund")),
            self.plot.plot([], [], pen=pg.mkPen("#956400"), name=tr("Differenz")),
            self.plot.plot([], [], pen=pg.mkPen("#346538"), connect="pairs", name="hkl")]
        self.params = _table(["Größe", "Wert"])
        self.refl = _table(["h", "k", "l", "2θ / °", "d / Å"])
        tables = QtWidgets.QSplitter()
        tables.addWidget(self.params)
        tables.addWidget(self.refl)
        right = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        right.addWidget(self.plot)
        right.addWidget(tables)
        right.setSizes([440, 220])
        lay = QtWidgets.QHBoxLayout(self)
        lay.addLayout(side)
        lay.addWidget(right, 1)
        self.resize(1100, 700)
        self.show_state()

    # -------- Startwerte

    def take_start(self) -> None:
        v = self.view
        cell = v.cell or v.ref_cell
        if not cell:
            self.status.setText(tr("Keine Zelle vorhanden: erst Zelle bestimmen, Referenz-CIF laden oder CIF laden."))
            return
        self._set_cell(cell, v.spacegroup if v.cell else v.ref_spacegroup)

    def _set_cell(self, cell, spacegroup) -> None:
        for w, value in zip(self.cell, cell):
            w.setValue(value)
        if spacegroup:
            self.spacegroup.setCurrentText(str(spacegroup).strip("'\" "))

    def open_cif(self) -> None:
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, tr("CIF laden"), ui.settings().value("last_dir", ""),
                                                     "CIF (*.cif)")
        if f:
            self.load_cif(Path(f))

    def load_cif(self, path: Path) -> None:
        from ..cif import core as cif

        try:
            data, _ = cif.read(path)
            cell = cif.cell(data)
            if min(cell[:3]) <= 0:
                raise ValueError("Keine Zelle in der CIF.")
        except (OSError, ValueError) as e:
            self.status.setText(tr(str(e)))
            return
        sg = cif.get(data, ["_space_group_name_h-m_alt", "_symmetry_space_group_name_h-m"])
        self._set_cell([x or 90.0 for x in cell], sg)
        text = tr("Startwerte aus {0}").format(path.name)
        if not sg:
            text += " · " + tr("keine Raumgruppe in der CIF, bitte wählen")
        self.status.setText(text)

    # -------- Rechnung

    def start(self) -> None:
        if self.running:
            return
        v = self.view
        if not len(v.tt):
            self.status.setText(tr("Erst ein Diffraktogramm öffnen."))
            return
        lam = core.ANODES[v.anode.currentText()]
        settings = {"cell": [w.value() for w in self.cell], "spacegroup": self.spacegroup.currentText(),
                    "mode": self.mode.currentData(), "ka2": self.ka2.isChecked(), "terms": self.terms.value(),
                    "range": [self.lo.value(), self.hi.value()]}
        tt, y = v.tt, v.y
        lam2 = phases.kalpha2(lam) if settings["ka2"] else None

        def work(cancel, progress):
            return pawley.refine(tt, y, settings["cell"], settings["spacegroup"], lam, lam2=lam2,
                                 shift=settings["mode"], bg_terms=settings["terms"], tt_range=settings["range"],
                                 progress=progress, cancel=cancel)

        self.run(work, lambda r: self._done(r, settings))

    def _done(self, r: pawley.Result, settings: dict) -> None:
        rows = [[name, pawley.with_esd(r.cell[i], r.cell_esd[i])] for i, name in enumerate(CELL_LABELS)]
        rows.append(["V / Å³", pawley.with_esd(r.volume, r.volume_esd, 2)])
        if r.shift_mode != "none":
            rows.append(["Verschiebung / °", pawley.with_esd(r.shift, r.shift_esd)])
        rows += [["U / V / W / °²", f"{r.u:.4f} / {r.v:.4f} / {r.w:.4f}"], ["η", f"{r.eta:.2f}"],
                 ["R_wp / %", f"{r.rwp:.2f}"],
                 ["R_exp / %", f"{r.rexp:.2f}" if r.rexp else "– (keine Zählraten)"],
                 ["GoF", f"{r.gof:.2f}" if r.gof else "–"], ["Bérar-Lelann-Faktor", f"{r.bl_factor:.2f}"]]
        d = [r.wavelength / (2 * np.sin(np.radians(t / 2))) for *_, t in r.reflections]
        self.view.pawley_state = settings | {"result": {
            "report": pawley.report(r), "params": rows, "cell": r.cell, "spacegroup": r.spacegroup,
            "refl": [[str(h), str(k), str(l), f"{t:.3f}", f"{di:.4f}"] for (h, k, l, t), di in zip(r.reflections, d)],
            "warnings": r.warnings, "first": float(r.tt[0]), "n": len(r.tt),
            "calc": np.round(r.calc, 2).tolist(), "bg": np.round(r.background, 2).tolist()}}
        self.show_state()
        self.status.setText(" · ".join([tr("Fertig nach {0} s.").format(f"{r.seconds:.1f}"),
                                        *(tr(w) for w in r.warnings)]))

    def show_state(self) -> None:
        s = self.view.pawley_state
        tt = self.view.tt
        if "cell" in s:
            self._set_cell(s["cell"], s["spacegroup"])
            self.mode.setCurrentIndex(max(0, self.mode.findData(s["mode"])))
            self.ka2.setChecked(s["ka2"])
            self.terms.setValue(s["terms"])
            self.lo.setValue(s["range"][0])
            self.hi.setValue(s["range"][1])
        else:
            if self.view.cell or self.view.ref_cell:
                self.take_start()
            if len(tt):
                self.lo.setValue(float(tt.min()))
                self.hi.setValue(float(np.ceil(tt.max() * 100) / 100))
        res = s.get("result")
        _fill(self.params, res["params"] if res else [])
        _fill(self.refl, res["refl"] if res else [])
        for item in self.items:
            item.setData([], [])
        self.view.apply_axes(self.plot)
        if not res:
            return
        start = int(np.searchsorted(tt, res["first"] - 1e-9))
        x, y = tt[start:start + res["n"]], self.view.y[start:start + res["n"]]
        if len(x) != res["n"] or not len(x) or abs(x[0] - res["first"]) > 1e-6:
            self.status.setText(tr("Messdaten haben sich geändert. Bitte neu starten."))
            return
        view = self.view
        x, y = view._x(x), view._y(y)  # Achsen wie im Reiter, die Differenz im selben Maßstab
        calc, bg = view._y(res["calc"]), view._y(res["bg"])
        self.plot.getAxis("left").limits = None
        span = float(y.max() - min(y.min(), 0)) or 1.0
        base = min(float(y.min()), 0.0) - 0.04 * span
        ticks = np.repeat(view._x([float(row[3]) for row in res["refl"]]), 2)
        self.items[0].setData(x, y)
        self.items[1].setData(x, calc)
        self.items[2].setData(x, bg)
        diff = y - calc
        self.items[3].setData(x, diff - diff.max() + base - 0.06 * span)
        self.items[4].setData(ticks, np.tile([base, base - 0.04 * span], len(ticks) // 2), connect="pairs")
        self.plot.getViewBox().autoRange()

    def use_cell(self) -> None:
        res = self.view.pawley_state.get("result")
        if not res:
            self.status.setText(tr("Noch kein Ergebnis."))
            return
        try:
            self.view.set_cell(res["cell"], res["spacegroup"])
        except ValueError as e:
            self.status.setText(tr(str(e)))

    def text(self) -> str:
        res = self.view.pawley_state.get("result")
        return "\n\n".join([res["report"], _tsv(self.refl)]) if res else ""

    def write_pdf(self, path: Path) -> None:
        res = self.view.pawley_state.get("result")
        if not res:
            self.status.setText(tr("Noch kein Ergebnis."))
            return
        ui.write_pdf(path, self.plot, "".join([
            "<p>" + "<br>".join(html.escape(tr(line)) for line in res["report"].splitlines()) + "</p>",
            "".join(f"<p>{html.escape(tr(w))}</p>" for w in res["warnings"]),
            f"<h3>{tr('Reflexe')}</h3>", ui.html_table(self.refl)]),
            self.view.path.name if self.view.path else "PXRD")
