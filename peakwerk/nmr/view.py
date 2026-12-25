"""NMR-Modul: Bruker-Daten öffnen, verarbeiten und auswerten."""

from __future__ import annotations

from ..i18n import tr, KeyComboBox, translated_items

import contextlib
import copy
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets

from .. import chem, display, ui
from ..marks import marked
from ..undo import UndoStack
from ..plot import label_font, make_plot, spread, text_px
from . import core
from . import simulate as simmod
from . import assign2d, core2d, dosy, fragments, gruppen, library, purity, relax, structure
from .assign_view import AssignDialog
from . import literature as lit
from .view2d import Dataset2D, Nmr2DPanel
from .view_basis import BLUE, RED, GREEN, GREY, PEAK_C, MULT_C, INT_C, HL_C, LEAD_C, Dataset, SI_K, _table, _fill
from .view_seiten import SeitenMixin
from .view_tabellen import TabellenMixin
from .view_prozess import ProzessMixin
from .view_auswertung import AuswertungMixin


class NmrView(QtWidgets.QWidget, SeitenMixin, TabellenMixin, ProzessMixin, AuswertungMixin):
    title = "NMR"

    def __init__(self) -> None:
        super().__init__()
        self.sets: list[Dataset | Dataset2D] = []
        self.ds: Dataset | None = None
        self.lib_path = Path(QtCore.QStandardPaths.writableLocation(
            QtCore.QStandardPaths.StandardLocation.AppDataLocation)) / "nmr_bibliothek.json"
        self._overlay: list[pg.GraphicsObject] = []
        self.hit_lines: tuple[str, list[float]] | None = None  # Treffer der Substanzsuche: (Quelle, ¹³C-ppm)
        self._ann: list[pg.GraphicsObject] = []  # Beschriftung, nach jedem Zoom in Pixeln neu gesetzt
        self._ann_timer = QtCore.QTimer(self, singleShot=True, interval=0)
        self._ann_timer.timeout.connect(self._annotate)
        self.disp = display.get("nmr")  # Anzeigeeinstellungen (Menü „Anzeige dieser Methode“)

        # links: Proben und Experimente; leer: große Ablagefläche für Bruker-Ordner
        self.list = QtWidgets.QListWidget()
        self.list.currentRowChanged.connect(self._select)
        self.list.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.ExtendedSelection)
        self.list.itemSelectionChanged.connect(lambda: self.ds and self.redraw(keep=True))
        self.list.setTextElideMode(QtCore.Qt.TextElideMode.ElideMiddle)
        self.list.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.list.setToolTip(tr("Strg/Umschalt-Klick: mehrere 1D-Spektren gleichen Kerns übereinander zeigen"))
        self.list_stack = QtWidgets.QStackedWidget()
        self.list_stack.addWidget(ui.drop_hint("NMR-Ordner hierher ziehen", self.open_dialog))
        self.list_stack.addWidget(self.list)
        head = QtWidgets.QLabel("Spektren")
        head.setObjectName("paneTitle")
        left = ui.column(
            head,  # eigene Zeile: neben den Knöpfen war die Spalte zu breit für 1280 px
            ui.row(ui.button("Datei …", self.open_file_dialog, "JEOL (.jdf), NMRPipe (.fid/.ft/.ft1) oder JCAMP-DX öffnen"),
                   ui.button("Öffnen …", self.open_dialog, "Bruker-Probenordner oder Experiment, Varian-/Agilent-Ordner öffnen",
                             primary=True)),
            self.list_stack,
            ui.button("Probe zuordnen (1D + 2D) …", self.assign_sample,
                      "1H, 13C, DEPT, HSQC, HMBC und COSY der Probe des gewählten Experiments kombinieren"),
            margins=(8, 6, 4, 8))

        # Mitte oben: Werkzeugleiste, Spektrum, Befehlszeile
        self.plot, self.vb = make_plot("δ / ppm")
        self.curve = self.plot.plot([], [], pen=pg.mkPen(BLUE, width=1))
        self.plot.scene().sigMouseMoved.connect(self._sim_hover)
        self.vb.on_range = self._range
        self.vb.on_click = self._click
        self.vb.sigRangeChanged.connect(self._ann_timer.start)
        self.vb.sigResized.connect(self._ann_timer.start)
        self.vb.fit_y = self._fit_y
        bar = QtWidgets.QToolBar()
        self.modes = QtGui.QActionGroup(self)
        for key, text, tip in [
            ("zoom", "Zoom", "Bereich ziehen: hineinzoomen (Höhe passt sich an) · Doppelklick: ganzes Spektrum · "
                             "Mausrad: Intensität · Strg+Mausrad: Zoom in x · Esc: zurück zum Zoom"),
            ("integral", "Integral", "Bereiche nacheinander ziehen: je ein Integral · Esc: zurück zum Zoom"),
            ("mult", "Multiplett", "Bereiche nacheinander ziehen: Multiplett (Typ, J, H) · Esc: zurück zum Zoom"),
            ("ref", "Referenz", "Auf einen Peak klicken und den ppm-Wert eingeben · Esc: zurück zum Zoom"),
        ]:
            a = bar.addAction(text)
            a.setCheckable(True)
            a.setToolTip(tr(tip))
            a.setData(key)
            a.setChecked(key == "zoom")
            self.modes.addAction(a)
        self.modes.triggered.connect(lambda a: self._set_mode(a.data()))
        QtGui.QShortcut(QtGui.QKeySequence("Esc"), self, activated=lambda: self._set_mode("zoom"),
                        context=QtCore.Qt.ShortcutContext.WidgetWithChildrenShortcut)
        self.undo_stack = UndoStack()
        for keys, fn in (("Ctrl+Z", self._undo), ("Ctrl+Y", self._redo), ("Ctrl+Shift+Z", self._redo)):
            QtGui.QShortcut(QtGui.QKeySequence(keys), self, activated=fn,
                            context=QtCore.Qt.ShortcutContext.WidgetWithChildrenShortcut)
        bar.addSeparator()
        bar.addAction("Ganzes Spektrum", self.vb.autoRange)
        self.stack = QtWidgets.QCheckBox("Gestapelt")  # Schalter, kein Werkzeug: sieht anders aus als die Modi
        self.stack.setChecked(True)
        self.stack.setToolTip(tr("Mehrere ausgewählte Spektren versetzt (an) oder direkt übereinander (aus)"))
        self.stack.toggled.connect(lambda: self.redraw(keep=True))
        bar.addWidget(self.stack)
        diff = bar.addAction("Differenz", self._difference)
        diff.setToolTip(tr("Aktuelles Spektrum minus das zweite ausgewählte (Strg-Klick), automatisch skaliert – "
                        "z. B. Produkt − Edukt"))
        # Befehlszeile wie in TopSpin, rechts neben den Tabellenreitern: keine eigene Zeile, mehr Platz für Tabellen;
        # die Antwort steht in der Statuszeile und im Tooltip
        self.cmd = QtWidgets.QLineEdit()
        self.cmd.setPlaceholderText(tr("Befehl, z. B. lb 1"))
        self.cmd.setFixedWidth(150)
        self.cmd.setToolTip(tr("TopSpin-Befehle wie lb 1, efp, si 64k; help listet alle"))
        self.cmd.returnPressed.connect(lambda: self._cmd_done(self.run_command(self.cmd.text())))
        page1d = ui.column(bar, self.plot)
        page1d.layout().setSpacing(4)

        # Mitte unten: Signale & Zuordnung (Hauptansicht) und die übrigen Tabellen
        self.tabs = QtWidgets.QTabWidget()
        self.tabs.setDocumentMode(True)
        self.tabs.setObjectName("bottomTabs")
        self.tabs.addTab(self._signal_page(), "Signale && Zuordnung")
        self.tabs.addTab(self._peak_page(), "Peaks")
        self.tabs.addTab(self._int_page(), "Integrale")
        self.tabs.addTab(self._lit_page(), "Literatur && Bibliothek")
        self.tabs.addTab(self._detail_page(), "Struktur-Details")
        self.tabs.addTab(self._param_page(), "Parameter")
        # in einer Hülle: QTabWidget reserviert für die Ecke nur die Wunschbreite des Feldes (124 statt 150 px) –
        # das Feld ragte rechts hinaus; der Rand unten hält es über der Trennlinie
        corner = QtWidgets.QWidget()
        lay = QtWidgets.QHBoxLayout(corner)
        lay.setContentsMargins(0, 0, 0, 3)
        lay.addWidget(self.cmd)
        self.tabs.setCornerWidget(corner, QtCore.Qt.Corner.TopRightCorner)
        for t, col, editable in ((self.peak_table, 0, ()), (self.int_table, None, (2,)), (self.mult_table, 0, (3,)),
                                 (self.lit_table, 1, ()), (self.assign_table, 0, ())):
            t.cellDoubleClicked.connect(lambda r, c, t=t, col=col, ed=editable: c not in ed and self._zoom_row(t, r, col))
            t.setToolTip(tr("Doppelklick: zum Signal springen"))

        vsplit = self.vsplit = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        vsplit.addWidget(page1d)
        vsplit.addWidget(self.tabs)
        vsplit.setStretchFactor(0, 5)  # Spektrum groß wie in den anderen Reitern; Tabellen darunter ziehbar
        vsplit.setStretchFactor(1, 2)
        vsplit.setSizes([640, 260])
        vsplit.setChildrenCollapsible(False)  # Spektrum klein ziehen, um die Gruppen zu sehen – nie ganz weg
        self._spec_h = 0  # Spektrumhöhe vor dem Verkleinern per Mausrad
        self._glide = QtCore.QVariantAnimation(self, duration=150, easingCurve=QtCore.QEasingCurve.Type.OutCubic)
        self._glide.valueChanged.connect(self._glide_step)
        self._glide.finished.connect(self._glide_done)
        self.sig_table.viewport().installEventFilter(self)

        # rechts: schmaler Inspektor
        self.right_1d = ui.inspector(
            self._info_section(),
            ui.Section("Verarbeitung", self._proc_form(), open_=False),
            ui.Section("Experimentalteil", self._report_box()),
            ui.Section("Werkzeuge", self._tools_box(), open_=False),
            ui.Section("qNMR (interner Standard)", self._qnmr_box(), open_=False))
        self.cmd.setCompleter(QtWidgets.QCompleter(sorted(self._commands()) + ["help"]))  # braucht die Felder des Inspektors

        self.panel2d = Nmr2DPanel()
        self.panel2d.reprocessed = self._replace
        self.panel2d.assignment = self._assignment
        self.center = QtWidgets.QStackedWidget()
        self.center.addWidget(vsplit)
        self.center.addWidget(self.panel2d.center)
        self.right = QtWidgets.QStackedWidget()
        self.right.addWidget(self.right_1d)
        self.right.addWidget(self.panel2d.side)

        split = QtWidgets.QSplitter()
        for w in (left, self.center, self.right):
            split.addWidget(w)
        split.setStretchFactor(1, 1)
        split.setSizes([200, 1050, 300])  # Liste schmal: meist nur wenige Spektren; ziehbar
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(split)
        self.setEnabled(True)

    SPEC_MIN = 180  # so klein wird das Spektrum beim Scrollen in der Signaltabelle höchstens

    def _slide(self, height: int) -> None:
        """Spektrumhöhe weich zum Ziel gleiten lassen; ein neuer Radschritt setzt das Ziel einfach weiter."""
        if self._glide.state() != QtCore.QAbstractAnimation.State.Running:
            # breite Linien zeichnet Qt ~10 ms langsamer je Bild: beim Gleiten 1 px, am Ende wieder wie eingestellt
            self._pen = self.curve.opts["pen"]
            self.curve.setPen(pg.mkPen(self._pen.color(), width=1))
        self._glide.stop()
        self._glide.setStartValue(self.vsplit.sizes()[0])
        self._glide.setEndValue(int(height))
        self._glide.start()

    def _glide_done(self) -> None:
        self.curve.setPen(self._pen)
        self._ann_timer.start()  # Beschriftung erst am Ende neu setzen

    def _glide_step(self, height) -> None:
        total = sum(self.vsplit.sizes())
        self.vsplit.setSizes([int(height), total - int(height)])

    def eventFilter(self, obj, ev) -> bool:  # noqa: N802
        """Mausrad über der Signaltabelle: erst das Spektrum verkleinern (mehr Signale sichtbar), dann scrollen;
        zurück nach oben wächst das Spektrum wieder auf die alte Höhe."""
        if ev.type() == QtCore.QEvent.Type.Wheel and obj is self.sig_table.viewport():
            gliding = self._glide.state() == QtCore.QAbstractAnimation.State.Running
            spec = self._glide.endValue() if gliding else self.vsplit.sizes()[0]  # Ziel zählt, nicht Zwischenstand
            dy = ev.angleDelta().y()
            bar = self.sig_table.verticalScrollBar()
            move = max(1, abs(dy) * 2 // 3)  # eine Raste (120) = 80 px; Touchpad: viele kleine Schritte statt Sprünge
            if dy < 0 and spec > self.SPEC_MIN:
                self._spec_h = max(self._spec_h, spec)
                self._slide(max(self.SPEC_MIN, spec - move))
                return True
            if dy > 0 and bar.value() == bar.minimum() and spec < self._spec_h:
                self._slide(min(self._spec_h, spec + move))
                return True
        return super().eventFilter(obj, ev)

    def _cmd_done(self, text: str) -> None:
        """Antwort im Tooltip der Befehlszeile und in der Statuszeile."""
        self.cmd.setToolTip(tr(text))
        w = self.window()
        if isinstance(w, QtWidgets.QMainWindow) and text:
            w.statusBar().showMessage(tr(text.splitlines()[0]), 8000)
        self.cmd.clear()

    def _set_mode(self, mode: str) -> None:
        """Werkzeug wie in TopSpin: Zoom, Integral, Multiplett oder Referenz; Mauszeiger zeigt den Modus."""
        self.vb.mode = mode
        for a in self.modes.actions():
            a.setChecked(a.data() == mode)
        cur = {"zoom": QtCore.Qt.CursorShape.ArrowCursor, "ref": QtCore.Qt.CursorShape.PointingHandCursor}
        self.plot.setCursor(cur.get(mode, QtCore.Qt.CursorShape.SplitHCursor))

    # ------------------------------------------------------------ Laden

    def open_dialog(self) -> None:
        start = ui.settings().value("last_dir", "")
        d = QtWidgets.QFileDialog.getExistingDirectory(self, "Bruker- oder Varian-Ordner (Probe oder Experiment) wählen", start)
        if d:
            w = self.window()  # Hauptfenster merkt sich den Ordner; hier immer alle NMR-Messungen, ohne Fundliste
            w.open_path(Path(d), nmr=True) if hasattr(w, "open_path") else self.open_path(Path(d))

    def open_file_dialog(self) -> None:
        start = ui.settings().value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getOpenFileName(
            self, "NMR-Datei öffnen", start,
            "NMR-Dateien (*.jdf *.fid *.ft *.ft1 *.ft2 *.jdx *.dx *.jcamp);;JEOL Delta (*.jdf);;NMRPipe (*.fid *.ft *.ft1);;"
            "JCAMP-DX (*.jdx *.dx *.jcamp);;Alle (*)")
        if f:
            w = self.window()
            (w.open_path if hasattr(w, "open_path") else self.open_path)(Path(f))

    def open_path(self, path: Path) -> None:
        if core.is_nmr_jcamp(path) or core.sniff(path):  # JCAMP, JEOL, Varian oder NMRPipe: eine Datei, ein Spektrum
            try:
                self.add(Dataset(core.read_jcamp(path) if core.is_nmr_jcamp(path) else core.load(path)))
            except Exception as e:
                QtWidgets.QMessageBox.warning(self, tr("NMR-Datei"), f"{path.name}: {tr(str(e))}")
                return
            self.list.setCurrentRow(len(self.sets) - 1)
            return
        exps = core.experiments(path)
        if not exps:
            QtWidgets.QMessageBox.warning(self, tr("Nichts gefunden"),
                                          tr(f"In {path} wurde kein Bruker-Experiment gefunden (acqus fehlt)."))
            return
        self.open_experiments(exps)

    def open_experiments(self, exps: list[Path]) -> None:
        """Bruker-Experimente an die Liste anhängen; bei vielen mit Fortschritt, Abbrechen behält die geladenen."""
        errors, first = [], len(self.sets)
        bar = QtWidgets.QProgressDialog(tr("NMR-Spektren werden geladen …"), tr("Abbrechen"), 0, len(exps), self)
        bar.setWindowModality(QtCore.Qt.WindowModality.WindowModal)
        bar.setMinimumDuration(1000)
        for k, p in enumerate(exps):
            if bar.wasCanceled():
                break
            bar.setValue(k)
            try:
                if dosy.is_dosy(p):
                    ds = Dataset(dosy.load(p))
                elif relax.is_relaxation(p):  # Pseudo-2D mit vdlist: T1-Serie, angezeigt als 1D
                    ds = Dataset(relax.load(p))
                else:
                    ds = Dataset2D(core2d.load(p)) if core.is_2d(p) else Dataset(core.load(p))
            except Exception as e:  # ein defektes Experiment soll die anderen nicht blockieren
                errors.append(f"{p.name}: {e}")
                continue
            self.add(ds)
        bar.reset()
        bar.deleteLater()
        if errors:
            QtWidgets.QMessageBox.warning(self, tr("Nicht alle Experimente geladen"), tr("\n".join(errors)))
        if len(self.sets) > first:  # sonst bleibt die Auswahl, wie sie war
            self.list.setCurrentRow(first)

    def add(self, ds: Dataset | Dataset2D) -> None:
        self.undo_stack.clear()  # Schnappschüsse gehören zu den bisherigen Daten
        self.panel2d.undo_stack.clear()
        self.sets.append(ds)
        self.list.addItem(ds.name)
        self.list_stack.setCurrentIndex(1)

    def clear(self) -> None:
        self.sets, self.ds = [], None
        self.undo_stack.clear()
        self.list.clear()
        self.list_stack.setCurrentIndex(0)
        self.redraw()

    def _select(self, row: int) -> None:
        sel = self.sets[row] if 0 <= row < len(self.sets) else None
        is2d = isinstance(sel, Dataset2D)
        self.center.setCurrentIndex(int(is2d))
        self.right.setCurrentIndex(int(is2d))
        self.ds = None if is2d else sel
        if is2d:
            s2 = sel.spec
            self.panel2d.show(sel, self._projection(s2.path.parent, s2.nuc2), self._projection(s2.path.parent, s2.nuc1))
        if not self.ds:
            return
        s = self.ds.spec
        self.info.setText(f"<b>{ui.breakable(s.path.parent.name + " / " + s.path.name)}</b><br>{s.nucleus}, {s.mhz:.2f} MHz, "
                          f"{s.solvent or tr('Lösungsmittel unbekannt')}, {tr('Pulsprogramm')} {s.pulprog}<br>"
                          f"{tr('Quelle')}: {tr('aus FID verarbeitet') if s.from_fid else 'pdata/1 (TopSpin)'}"
                          + (f"<br>{s.title}" if s.title else ""))
        if s.pulprog.lower().startswith(("jmod", "apt")) and s.nucleus == "13C":
            sign = core.jmod_sign(s)
            self.info.setText(self.info.text() + "<br>" + (
                tr("J-moduliert: C und CH2 zeigen nach {a} (wie das Lösungsmittel), CH und CH3 nach {b}.")
                .format(a=tr("oben") if sign > 0 else tr("unten"), b=tr("unten") if sign > 0 else tr("oben"))
                if sign else
                tr("J-moduliert: kein Lösungsmittelsignal, die Vorzeichen (CH/CH3 gegen CH2/C) sind nicht zugeordnet.")))
        for sb, val in ((self.ph0, s.ph0), (self.ph1, s.ph1)):
            sb.blockSignals(True)
            sb.setValue(val)
            sb.blockSignals(False)
        self._sync_slider()
        self.snr.setText("")  # S/N gehört zum vorigen Spektrum
        self.bl.blockSignals(True)
        self.bl.setChecked(s.baseline)
        self.bl.blockSignals(False)
        p = s.proc  # Vorgabe wie in TopSpin aus procs
        self.wdw.setCurrentIndex(min(int(p.get("WDW", 1)), len(core.WINDOWS) - 1))
        self.lb.setValue(p.get("LB", 0.3 if s.nucleus == "1H" else 1.0))
        self.gb.setValue(p.get("GB", 0.0))
        self.ssb.setValue(p.get("SSB", 0.0))
        k = int(p.get("SI", 0)) // 1024
        self.si.setCurrentIndex(SI_K.index(k) + 1 if k in SI_K else 0)
        self.psign.setCurrentIndex(core.default_psign(s))
        self.lit_tol.setValue(0.03 if s.nucleus == "1H" else 0.5)
        self.lit_text.setPlainText(self.ds.lit_text)
        h = s.nucleus == "1H"
        self._rep_h.setVisible(h)
        self._rep_p.setVisible(not h)
        for col in (1, 2, 3, 4):  # Typ, J, H, Fragment gibt es nur bei 1H-Multipletts
            self.sig_table.setColumnHidden(col, not h)
        self.total_h.setVisible(h)
        self.sim.setVisible(h)
        self.sim_struct.setVisible(h)
        self._sig_hint.setVisible(h)
        self.cal_btn.setVisible(h)
        self._param_show()
        self.redraw(autorange=True)

    def _projection(self, sample: Path, nucleus: str) -> tuple[np.ndarray, np.ndarray] | None:
        """1D-Spektrum derselben Probe als Projektion (zg/zgpg bevorzugt, nicht DEPT)."""
        cands = [d.spec for d in self.sets if isinstance(d, Dataset) and d.spec.path.parent == sample
                 and d.spec.nucleus == nucleus and not d.spec.pulprog.lower().startswith(("dept", "jmod", "apt"))]
        cands.sort(key=lambda s: not s.pulprog.lower().startswith("zg"))
        return (cands[0].ppm, np.clip(cands[0].real, 0, None)) if cands else None

    def _assignment(self, ds) -> tuple[str, list]:
        """1H-Zuordnung derselben Probe (SMILES, gefundene Zeilen) für die NOESY-Auswertung."""
        for d in self.sets:
            if isinstance(d, Dataset) and d.spec.path.parent == ds.spec.path.parent and d.spec.nucleus == "1H":
                res = self._struct_result(d, later=False)[0]
                if res:
                    return self.smiles.text().strip(), [r for r in res.rows if r.ppm is not None]
        return "", []

    def _difference(self) -> None:
        others = [self.sets[i.row()] for i in self.list.selectedIndexes()]
        others = [d for d in others if isinstance(d, Dataset) and d is not self.ds]
        if not self.ds or len(others) != 1:
            QtWidgets.QMessageBox.information(self, tr("Differenz"), tr("Genau zwei 1D-Spektren auswählen (Strg-Klick): "
                                              "das aktuelle minus das andere."))
            return
        try:
            spec, k = core.difference(self.ds.spec, others[0].spec)
        except ValueError as e:
            QtWidgets.QMessageBox.warning(self, tr("Differenz"), tr(str(e)))
            return
        self.add(Dataset(spec, diff=(self.ds, others[0], k)))
        self.list.setCurrentRow(len(self.sets) - 1)

    def _replace(self, new) -> None:  # neu verarbeitetes 2D-Spektrum (panel2d)
        row = self.list.currentRow()
        self.sets[row] = new
        self._select(row)

    # ------------------------------------------------------------ Zeichnen

    def redraw(self, autorange: bool = False, keep: bool = False) -> None:
        for it in self._overlay:
            self.plot.removeItem(it)
        self._overlay = []
        ds = self.ds
        if ds is None:
            self.curve.setData([], [])
            return
        s = ds.spec
        self.curve.setData(s.ppm, s.real)
        top = float(s.real.max()) or 1.0
        self._overlays(top)
        if self.hit_lines and s.nucleus == "13C":  # gemessene Liste eines Treffers: gestrichelte Striche
            label, ppms = self.hit_lines
            sticks = pg.PlotDataItem(np.repeat(ppms, 2), np.tile([0.0, 0.7 * top], len(ppms)), connect="pairs",
                                     pen=pg.mkPen(HL_C, width=1.5, style=QtCore.Qt.PenStyle.DashLine))
            text = pg.TextItem(label, color=HL_C, anchor=(0, 0.5))
            text.setPos(max(ppms), 0.7 * top)
            for it in (sticks, text):
                self.plot.addItem(it, ignoreBounds=True)
                self._overlay.append(it)
        if autorange:
            self.vb.autoRange()

        def add(item: pg.GraphicsObject) -> None:
            self.plot.addItem(item, ignoreBounds=True)
            self._overlay.append(item)

        for ln in ds.decon:  # Linienzerlegung: Einzellinien grau, Summe grün gestrichelt
            x = np.linspace(ln.ppm - 8 * ln.fwhm_hz / s.mhz, ln.ppm + 8 * ln.fwhm_hz / s.mhz, 400)
            add(pg.PlotDataItem(x, core._pvoigt(x * s.mhz, ln.ppm * s.mhz, ln.height, ln.fwhm_hz / 2, ln.eta),
                                pen=pg.mkPen("#7f8c8d", width=1)))
        if ds.decon:
            lo = min(l.ppm for l in ds.decon) - 8 * max(l.fwhm_hz for l in ds.decon) / s.mhz
            hi = max(l.ppm for l in ds.decon) + 8 * max(l.fwhm_hz for l in ds.decon) / s.mhz
            x = np.linspace(lo, hi, 1500)
            y = sum(core._pvoigt(x * s.mhz, l.ppm * s.mhz, l.height, l.fwhm_hz / 2, l.eta) for l in ds.decon)
            add(pg.PlotDataItem(x, y, pen=pg.mkPen(GREEN, width=1.5, style=QtCore.Qt.PenStyle.DashLine)))
        if self.sim.isChecked() and ds.mults:  # Simulation 1. Ordnung, Linienbreite je Multiplett wie gemessen
            widths = []
            for m in ds.mults:
                ws = [w for p in core.pick_peaks(s, m.lo, m.hi, snr=5) if np.isfinite(w := core.fwhm(s, p.ppm))]
                widths.append(float(np.median(ws)) if ws else 1.0)
            add(pg.PlotDataItem(s.ppm, core.simulate(s, ds.mults, widths), pen=pg.mkPen("#8e44ad", width=1.2)))
        if (sim := self._struct_sim()) is not None:  # Simulation aus der Struktur, auf das Spektrum skaliert
            add(pg.PlotDataItem(sim[0].ppm, sim[0].y * sim[1], pen=pg.mkPen("#e67e22", width=1.4)))
        # hervorgehobene Fragmente und Literaturabgleich: Fläche unter dem Signal, statt Balken über die ganze Höhe
        fills = []
        if ds.match:
            fills += [((g.lo - 0.01, g.hi + 0.01), (52, 101, 56, 70) if g.found else (159, 47, 45, 70))
                      for g in ds.match.signals]
            for x in ds.match.extra:
                add(pg.InfiniteLine(x, pen=pg.mkPen(PEAK_C, style=QtCore.Qt.PenStyle.DashLine)))
        for (a, b), c in fills:
            sl = s.window(a, b)
            add(pg.PlotDataItem(s.ppm[sl], s.real[sl], fillLevel=0, brush=c, pen=pg.mkPen(None)))
        if self._strips() != getattr(self, "_last_strips", None):  # neue Beschriftungszeilen brauchen Platz
            self._last_strips = self._strips()
            self._fit_y()
        self._ann_timer.start()
        self._tables()

    def _struct_sim(self) -> tuple[simmod.Simulation, float] | None:
        """Simulation aus dem SMILES für das aktuelle 1H-Spektrum (nur bei gesetztem Schalter), zwischengespeichert."""
        ds = self.ds
        if not (self.sim_struct.isChecked() and ds and ds.spec.nucleus == "1H"):
            return None
        s, text = ds.spec, self.smiles.text().strip()
        c = self._sim_cache
        if c and c[0] == text and c[1] is s.real and c[2] == s.mhz:
            return c[3]
        try:
            mol = chem.parse_smiles(text)
        except ValueError:
            return None
        solv = core.solvent_key(s.solvent)
        sim = simmod.simulate(mol, s.mhz, 1.0, s.ppm, exchange=solv in ("d2o", "cd3od"))
        res = (sim, simmod.fit_scale(s, ds.mults))
        self._sim_cache = (text, s.real, s.mhz, res)
        return res

    def _sim_ok(self) -> None:
        """Schalter nur bei gültigem SMILES und 1H-Spektrum bedienbar."""
        try:
            ok = bool(self.smiles.text().strip()) and bool(chem.parse_smiles(self.smiles.text()))
        except ValueError:
            ok = False
        self.sim_struct.setEnabled(ok)
        if not ok and self.sim_struct.isChecked():
            self.sim_struct.setChecked(False)

    def _sim_hover(self, pos) -> None:
        """Maus über einem simulierten Multiplett: Umgebung, δ, Multiplizität und H im Tooltip."""
        sim = self._struct_sim()
        if sim is None or not self.plot.sceneBoundingRect().contains(pos):
            return
        e = sim[0].env_at(self.vb.mapSceneToView(pos).x())
        if e is None:
            QtWidgets.QToolTip.hideText()
            return
        QtWidgets.QToolTip.showText(QtGui.QCursor.pos(), f"{e.label}: δ {e.delta:.2f} ppm, {e.n} H, {e.text}"
                                    + (f"\n{e.note}" if e.note else "") + "\nSimulation, 1. Ordnung", self.plot)

    PEAK_H, MULT_H, INT_H = 60, 44, 36  # Höhe der Beschriftungszeilen in Pixeln

    def apply_display(self, values: dict) -> None:
        self.disp = values
        self._last_strips = None  # Zeilen können wegfallen: Höhe neu einpassen
        self.redraw()

    def _rows(self) -> tuple[bool, bool, bool]:
        """Welche Beschriftungszeilen gezeigt werden: Peakwerte, Multipletts/Gruppen, Integrale."""
        ds, d = self.ds, self.disp
        return (bool(ds and ds.peaks and d["peaks"]), bool(ds and ds.mults and (d["mults"] or d["groups"])),
                bool(ds and (ds.integrals or ds.mults) and d["int_values"]))

    def _strips(self) -> tuple[int, int]:
        """Platz oben (Peak- und Multiplettzeile) und unten (Integralzeile) in Pixeln."""
        peaks, mults, ints = self._rows()
        return 10 + (self.PEAK_H if peaks else 0) + (self.MULT_H if mults else 0), 6 + (self.INT_H if ints else 0)

    def _fit_y(self) -> None:
        """Höhe nach dem Zoomen wie in TopSpin: größtes sichtbares Signal reicht bis unter die Beschriftung,
        die Basislinie sitzt über der Integralzeile."""
        if not self.ds:
            return
        lo, hi = self._visible()
        ys = []
        for it in [self.curve] + [o for o in self._overlay if isinstance(o, pg.PlotDataItem)]:
            x, y = it.getData()
            if x is not None and len(x):
                ys.append(y[(x >= lo) & (x <= hi)])
        ys = [y for y in ys if len(y)]
        if not ys:
            return
        ymax, ymin = max(float(y.max()) for y in ys), min(0.0, min(float(y.min()) for y in ys))
        h = max(self.vb.rect().height(), 100.0)
        top, bottom = self._strips()
        r = (ymax - ymin or 1.0) * h / max(h - top - bottom, 40.0)
        self.vb.setYRange(ymin - bottom / h * r, ymax + top / h * r, padding=0)

    def _annotate(self) -> None:
        """Beschriftung in festen Zeilen wie MestReNova: oben Peak-Werte (senkrecht, Führungslinien zum Peak),
        darunter Multipletts (Klammer über dem Signal, „δ Typ“, Fragment), unten Integrale (Klammer + Wert)."""
        for it in self._ann:
            self.plot.removeItem(it)
        self._ann = []
        glide = getattr(self, "_glide", None)
        if glide is not None and glide.state() == QtCore.QAbstractAnimation.State.Running:
            return  # während des Gleitens nicht neu beschriften (~20 ms je Bild); danach einmal
        ds = self.ds
        if ds is None:
            return
        s = ds.spec
        (x0, x1), (y0, y1) = self.vb.viewRange()
        lo, hi = min(x0, x1), max(x0, x1)
        px, py = (abs(v) for v in self.vb.viewPixelSize())
        if not px or not py:
            return
        font = label_font()
        lines: dict[str, list[list]] = {}  # Farbe -> [xs, ys, verbinden?] aller Linienzüge

        def add(it):
            self.plot.addItem(it, ignoreBounds=True)
            self._ann.append(it)

        def text(t, color, x, y, anchor, angle=0):
            it = pg.TextItem(t, color=color, anchor=anchor, angle=angle)
            it.setFont(font)
            it.setPos(x, y)
            add(it)

        def line(color, xs, ys):
            xy = lines.setdefault(color, [[], [], []])
            xy[0] += list(xs)
            xy[1] += list(ys)
            xy[2] += [1] * (len(xs) - 1) + [0]  # letzter Punkt nicht mit dem nächsten Zug verbinden

        def bracket(color, a, b, y, up):  # waagrechte Klammer mit kurzen Enden (up: Enden nach oben)
            d = (4 if up else -4) * py
            line(color, [a, a, b, b], [y + d, y, y, y + d])

        def place(xs, gap):  # Wunsch-x (ppm) -> x in einer Zeile ohne Überlappung
            us = spread([(hi - x) / px for x in xs], gap)
            return [hi - u * px for u in us]

        def place_w(xs, widths):  # wie place, aber Abstand nach der eigenen Breite jeder Beschriftung (Pixel)
            offs, o = [], 0.0
            for i, w_ in enumerate(widths):
                o += (widths[i - 1] + w_) / 2 + 10 if i else 0
                offs.append(o)
            us = spread([(hi - x) / px - o_ for x, o_ in zip(xs, offs)], 0)  # Abstand steckt in offs
            return [hi - (u + o_) * px for u, o_ in zip(us, offs)]

        d = self.disp
        show_peaks, show_mults, show_ints = self._rows()
        peak_c, int_c = d["peak_color"], d["int_color"]
        row = y1 - 4 * py
        if show_peaks:
            vis = sorted((p for p in ds.peaks if lo <= p.ppm <= hi), key=lambda p: -p.ppm)
            room = int((hi - lo) / px / 12)
            if len(vis) > room:  # zu viele: die höchsten beschriften
                keep = set(id(p) for p in sorted(vis, key=lambda p: -abs(p.height))[:room])
                vis = [p for p in vis if id(p) in keep]
            foot = row - 44 * py  # Unterkante der senkrechten Werte
            # die Multiplettzeile darunter bleibt frei: Führungslinie dort unterbrochen
            gap_top, gap_bot = row - self.PEAK_H * py, row - (self.PEAK_H + self.MULT_H) * py
            for p, x in zip(vis, place([p.ppm for p in vis], 12)):
                text(f"{p.ppm:.{3 if s.nucleus == '1H' else 1}f}", peak_c, x, row, (1, 0.5), 90)
                knee = foot - 12 * py
                end = p.height + 3 * py if 0 < p.height < knee else knee
                if not show_mults or end >= gap_top:
                    line(LEAD_C, [x, x, p.ppm, p.ppm], [foot, foot - 4 * py, knee, end])
                    continue
                line(LEAD_C, [x, x, p.ppm, p.ppm], [foot, foot - 4 * py, knee, gap_top])
                if end < gap_bot:
                    line(LEAD_C, [p.ppm, p.ppm], [gap_bot, end])
            row -= self.PEAK_H * py
        if show_mults:
            frags = self._fragments()
            names: dict[int, list[str]] = {}
            for f in frags:
                for i in f.mult_indices:
                    names.setdefault(i, []).append(self._short(f))
            ks = sorted((k for k in range(len(ds.mults)) if ds.mults[k].lo <= hi and ds.mults[k].hi >= lo),
                        key=lambda k: -ds.mults[k].center)
            ybr = row - (self.MULT_H - 6) * py
            tight = False
            if d["mults"]:
                labels = [f"{ds.mults[k].center:.2f} {ds.mults[k].kind}"
                          + ("".join(f"\n{n}" for n in names.get(k, [])) if d["groups"] else "") for k in ks]
                gap = 10 + max((text_px(t) for t in labels), default=20)
                if len(ks) * gap > 0.8 * (hi - lo) / px:  # zu eng: Gruppennamen je Fragment statt je Signal
                    labels = [t.split("\n")[0] for t in labels]
                    gap = 10 + max((text_px(t) for t in labels), default=20)
                    tight = True
                for k, t, x in zip(ks, labels, place([ds.mults[k].center for k in ks], gap)):
                    m, c = ds.mults[k], HL_C if k in ds.frag_hl else MULT_C
                    text(t, c, x, row, (0.5, 0))
                    bracket(c, m.lo, m.hi, ybr, False)
                    tb = row - (14 * (1 + t.count("\n")) + 1) * py
                    # bei der Namenszeile darunter keine Schräglinie, sie liefe quer durch die Namen
                    if abs(x - m.center) > 3 * px and tb > ybr and not (tight and d["groups"]):
                        line(c, [x, m.center], [tb, ybr])
            if d["groups"] and (tight or not d["mults"]):
                # im ganzen Spektrum: ein Name je Block benachbarter Signale derselben Gruppe, wie die Gruppen im IR.
                # Nicht je Fragment über alle Signale: liegen andere dazwischen, stünde der Name über fremden Signalen
                spans, last = [], None
                for k in ks:
                    n, m = (names.get(k) or [None])[0], ds.mults[k]
                    if n is not None and n == last:
                        spans[-1] = (n, min(spans[-1][1], m.lo), max(spans[-1][2], m.hi), spans[-1][3] + 1)
                    elif n is not None:
                        spans.append((n, m.lo, m.hi, 1))
                    last = n
                if spans:
                    y = row - (15 if d["mults"] else 0) * py  # unter den Werten „δ Typ“
                    xs = place_w([(a + b) / 2 for _n, a, b, _c in spans], [text_px(n) for n, *_ in spans])
                    for (n, a, b, count), x in zip(spans, xs):
                        text(n, MULT_C, x, y, (0.5, 0))
                        if not d["mults"] or count > 1:  # eine Klammer über den ganzen Block: gehört zusammen
                            bracket(MULT_C, a, b, ybr, False)
        regs = ([(lo_, hi_, self._int_text(raw)) for lo_, hi_, raw in ds.integrals] if ds.integrals else
                [(m.lo, m.hi, f"{m.nh:.1f} H" if m.nh is not None else "") for m in ds.mults])
        regs = sorted((r for r in regs if r[0] <= hi and r[1] >= lo), key=lambda r: -(r[0] + r[1]))
        if regs and show_ints:
            ybr = y0 + (self.INT_H - 2) * py
            gap = 10 + max(text_px(r[2]) for r in regs)
            for (a, b, t), x in zip(regs, place([(r[0] + r[1]) / 2 for r in regs], gap)):
                bracket(int_c, a, b, ybr, True)
                text(t, int_c, x, ybr - 3 * py, (0.5, 0))
                if abs(x - (a + b) / 2) > 3 * px:
                    line(int_c, [x, (a + b) / 2], [ybr - 3 * py, ybr])
        # Integralkurven wie in TopSpin: laufende Summe über jedem Bereich, knapp über dem Signal; gemeinsamer
        # Maßstab, damit die Stufenhöhen die Flächen vergleichbar zeigen
        cums = []
        for a, b, _t in regs:
            sl = s.window(a, b)
            x, y = s.ppm[sl], s.real[sl]
            if len(x) > 1:
                order = np.argsort(-x)  # von hohem zu niedrigem δ, wie gelesen
                cums.append((x[order], np.cumsum(y[order]), float(y.max())))
        if cums and d["int_curves"]:
            big = max(c[-1] for _x, c, _m in cums) or 1.0
            step = 0.25 * (y1 - y0)  # größte Stufe: ein Viertel der Höhe
            for x, c, peak in cums:
                base = min(peak + 0.04 * (y1 - y0), y1 - step - (self._strips()[0] + 4) * py)  # unter den Namen
                add(pg.PlotCurveItem(x, base + c / big * step, pen=pg.mkPen(int_c, width=1.3)))
        for k in ds.frag_hl:  # markierte Signale (Tabelle/Fragment): Fläche unter dem Signal
            if k < len(ds.mults):
                sl = s.window(ds.mults[k].lo, ds.mults[k].hi)
                add(pg.PlotDataItem(s.ppm[sl], s.real[sl], fillLevel=0, brush=(31, 108, 159, 70), pen=pg.mkPen(None)))
        for c, (xs, ys, conn) in lines.items():
            add(pg.PlotCurveItem(np.array(xs), np.array(ys), pen=pg.mkPen(c, width=1), connect=np.array(conn)))

    OVERLAY_COLORS = ["#c0392b", "#1e8449", "#8e44ad", "#d35400", "#16a085", "#7f8c8d"]

    def _overlays(self, top: float) -> None:
        """Weitere ausgewählte 1D-Spektren gleichen Kerns, auf dieselbe Höhe skaliert, ggf. versetzt."""
        def add_item(item: pg.GraphicsObject) -> None:  # mit Bounds: „Ganzes Spektrum“ zeigt den Stapel
            self.plot.addItem(item)
            self._overlay.append(item)

        others = [self.sets[i.row()] for i in self.list.selectedIndexes()]
        others = [d for d in others if isinstance(d, Dataset) and d is not self.ds
                  and d.spec.nucleus == self.ds.spec.nucleus]
        for k, d in enumerate(others, 1):
            y = d.spec.real / (float(d.spec.real.max()) or 1.0) * top
            off = 0.35 * top * k if self.stack.isChecked() else 0.0
            c = self.OVERLAY_COLORS[(k - 1) % len(self.OVERLAY_COLORS)]
            add_item(pg.PlotDataItem(d.spec.ppm, y + off, pen=pg.mkPen(c, width=1)))
            t = pg.TextItem(f"{d.spec.path.parent.name}/{d.spec.path.name} {d.spec.pulprog}", color=c, anchor=(0, 1))
            t.setPos(float(d.spec.ppm[0]), off + 0.1 * top)
            self.plot.addItem(t, ignoreBounds=True)
            self._overlay.append(t)

    def _zoom_row(self, table: QtWidgets.QTableWidget, row: int, col: int | None) -> None:
        """Zum Signal einer Tabellenzeile zoomen (ppm aus Spalte col, bei Integralen der Bereich)."""
        if not self.ds:
            return
        try:
            if col is None:
                lo, hi = sorted(float(table.item(row, c).text()) for c in (0, 1))
            else:
                txt = table.item(row, col).text().replace("–", " ")  # „hi–lo“; „-62.30“ behält das Vorzeichen
                xs = [float(x) for x in re.findall(r"-?\d+(?:\.\d+)?", txt)]
                lo, hi = min(xs), max(xs)
        except (ValueError, AttributeError):
            return
        w = 0.15 if self.ds.spec.nucleus == "1H" else 3.0
        self.vb.setXRange(lo - w, hi + w, padding=0)
        self._fit_y()

    def _struct_changed(self) -> None:
        self._h_from_smiles()
        self._sim_ok()
        if self.sim_struct.isChecked():
            self.redraw(keep=True)
        if self.ds:
            self._tables()

    _auto_h = 0  # zuletzt aus dem SMILES eingetragene H-Zahl; eine Zahl von Hand wird nicht überschrieben

    def _h_from_smiles(self) -> None:
        """Gesamt-H aus dem SMILES vorbelegen (in D2O/CD3OD ohne OH, NH, SH), solange keine Zahl von Hand steht."""
        if self.total_h.value() not in (0, self._auto_h):
            return
        try:
            mol = chem.parse_smiles(self.smiles.text()) if self.smiles.text().strip() else None
        except ValueError:
            mol = None
        solv = core.solvent_key(self.ds.spec.solvent) if self.ds else None
        n = chem.visible_h(mol, solv in ("d2o", "cd3od")) if mol else 0
        self._auto_h = n
        self.total_h.setValue(n)
        self.total_h.setToolTip(tr("Gesamtzahl H laut Summenformel (0: aus den Integralen bestimmen)"
                                + (f"; aus dem SMILES: {n} H" + (" ohne OH/NH/SH (austauschend)" if solv in ("d2o", "cd3od") else "")
                                   if mol else "")))

    def evaluate(self) -> None:
        """Ein Klick für das gewählte Spektrum: 1H → Multipletts, Integrale, Fragmente; sonst Peaks.
        Danach typische Gruppen und – mit SMILES – der Strukturabgleich, alles in der Signaltabelle."""
        if not self.ds:
            return
        if self.ds.spec.nucleus == "1H":
            self._auto()
            self._auto_integrals()
        else:
            self.vb.autoRange()
            self._pick()
        self._assign()
        self.tabs.setCurrentIndex(0)

    def show_assignment(self) -> None:
        from ..assignment_view import AssignmentDialog
        from ..candidate_view import spectra

        try:
            data, notes = spectra(self)
            dialog = AssignmentDialog(self, self.smiles.text().strip(), data, "\n".join(notes))
        except ValueError as exc:
            QtWidgets.QMessageBox.warning(self, tr("Struktur prüfen"), tr(f"Bitte ein gültiges SMILES eingeben.\n{exc}"))
            return
        dialog.exec()
        dialog.deleteLater()

    def _struct(self) -> None:
        """Strukturabgleich des aktuellen 1H- bzw. 13C-Spektrums mit dem SMILES-Feld."""
        res, msg = self._struct_result(self.ds, lambda work: ui.background(self, work, lambda _: self._struct()))
        self.struct_sum.setText(msg)
        rows = []
        for r in (res.rows if res else []):
            e = r.env
            rows.append([f"{e.label} ({e.n}{'H' if e.nucleus == '1H' else ' C'})", f"{e.lo:.1f}–{e.hi:.1f}",
                         "—" if r.ppm is None else f"{r.ppm:.2f}" + ("" if r.nh is None else f" ({r.nh:.1f} H)"),
                         ("passt" if r.ok else "passt nicht" if r.ok is False else "") + "".join(f" {t}" for t in (r.note, r.info) if t)])
        _fill(self.struct_table, rows)
        for k, r in enumerate(res.rows if res else []):
            if r.ok is not None:
                it = self.struct_table.item(k, 3)
                it.setText(marked(it.text(), "ok" if r.ok else "bad"))
                it.setToolTip(it.text())
                it.setBackground(QtGui.QColor("#d5f5e3" if r.ok else "#fadbd8"))

    def _struct_result(self, ds: Dataset | None, later=None) -> tuple[structure.Result | None, str]:
        """Strukturabgleich von ``ds`` mit dem SMILES-Feld: (Ergebnis, Kurztext)."""
        text = self.smiles.text().strip()
        res, msg = None, ""
        if text and ds:
            try:
                mol = chem.parse_smiles(text)
                if ds.spec.nucleus == "1H":
                    res = structure.match_h(mol, ds.mults, ds.spec, later)
                elif ds.spec.nucleus == "13C":
                    res = structure.match_c(mol, [p.ppm for p in core.drop_solvent(ds.spec, ds.peaks)])
                else:
                    msg = "Strukturabgleich nur für 1H und 13C."
                if res:
                    msg = f"{chem.formula(mol)}, DBE {chem.dbe(mol):g}. {res.summary()}" + "".join(f" · {h}" for h in mol.hints)
            except ValueError as e:
                msg = str(e)
        return res, msg

    def _fragments(self) -> list[fragments.Fragment]:
        ds = self.ds
        if not ds or ds.spec.nucleus != "1H":
            return []
        frags = self._blocks(ds)
        # COSY derselben Probe offen? Dann Kopplungspaare an den Kreuzpeaks prüfen
        cosy = next((d for d in self.sets if isinstance(d, Dataset2D) and d.spec.kind == "COSY"
                     and d.spec.path.parent == ds.spec.path.parent), None)
        if cosy and frags:
            # eigene Kreuzpeaks (zwischengespeichert), die Peakliste der 2D-Ansicht bleibt unberührt
            cache = self.__dict__.setdefault("_cosy_peaks", {})
            key = (id(cosy.spec), cosy.level)
            if key not in cache:
                cache[key] = cosy.peaks or core2d.pick_peaks(
                    cosy.spec, max(cosy.level, 0.02 * float(np.abs(cosy.spec.data).max())))
            frags = fragments.cosy_check(frags, ds.mults, cache[key])
        return frags

    def _blocks(self, ds: Dataset) -> list[fragments.Fragment]:
        """Bausteine mit 1H-Beleg (dieselbe Auswertung wie „Fragmente aus NMR und IR“, hier ohne IR)."""
        formula = ""
        if text := self.smiles.text().strip():
            try:
                formula = chem.formula(chem.parse_smiles(text))
            except ValueError:
                pass
        res = gruppen.sample(self._sample_sets()[1], ds, formula) if ds.mults else None
        if res is None or res.h_spec is not ds.spec:
            return []
        return [fragments.Fragment(gruppen.text(g.name), tuple(res.index[i] for i in g.h),
                                   "; ".join(gruppen.text(e) for e in g.evidence)
                                   + (f" ({tr('möglich')})" if g.confidence == "possible" else ""))
                for g in res.found if g.h]

    @staticmethod
    def _short(f: fragments.Fragment) -> str:
        return gruppen.short(f.name, f.evidence.endswith(f"({tr('möglich')})"))

    def _frag_mark(self, item: QtWidgets.QTableWidgetItem) -> None:
        if self.ds and item.row() < len(self._frags):
            self.ds.frag_hl = list(self._frags[item.row()].mult_indices)
            self.redraw()

    def _set(self, **kw) -> None:
        text = kw.pop("text", "Änderung")
        if self.ds:
            with self._edit(text):
                for k, v in kw.items():
                    setattr(self.ds, k, v)
                self.redraw()

    # Rückgängig/Wiederholen: Schnappschuss der bearbeitbaren Felder vor und nach jeder Änderung
    # shortcut: nur 1D-Ansicht und nur diese Felder (kein Phasen-/Basislinienzustand), andere Ansichten später
    _UNDO_FIELDS = ("integrals", "int_ref", "peaks", "mults", "assigned", "match", "h_user", "calibrated", "frag_hl",
                    "decon")

    @staticmethod
    def _snapshot(ds: Dataset) -> dict:
        return {k: (v if k == "match" else copy.deepcopy(v)) for k in NmrView._UNDO_FIELDS for v in [getattr(ds, k)]}

    @contextlib.contextmanager
    def _edit(self, text: str, spec: bool = False):
        """``spec``: auch das Spektrum selbst wird ersetzt (neu aus der FID) und gehört zum Schnappschuss."""
        ds = self.ds
        before = self._snapshot(ds) if ds else None
        if ds and spec:
            before["spec"] = ds.spec  # ohne Kopie: das Objekt wird ersetzt, nicht verändert
        yield
        if ds is None:
            return
        after = self._snapshot(ds)
        if spec:
            after["spec"] = ds.spec

        def restore(snap: dict) -> None:
            if ds in self.sets:
                for k, v in snap.items():
                    setattr(ds, k, v if k in ("match", "spec") else copy.deepcopy(v))
                if ds is self.ds:
                    self._select(self.list.currentRow()) if spec else self.redraw()
        self.undo_stack.push(lambda: restore(after), lambda: restore(before), text)

    def _undo(self) -> None:
        if self.center.currentIndex() == 1:
            self.panel2d.undo_stack.undo()
            return
        if self.undo_stack.can_undo:
            self._say(f"Rückgängig: {self.undo_stack.undo()}")

    def _redo(self) -> None:
        if self.center.currentIndex() == 1:
            self.panel2d.undo_stack.redo()
            return
        if self.undo_stack.can_redo:
            self._say(f"Wiederholt: {self.undo_stack.redo()}")

    def _say(self, msg: str) -> None:
        w = self.window()
        if isinstance(w, QtWidgets.QMainWindow):
            w.statusBar().showMessage(tr(msg), 4000)

    # ------------------------------------------------------------ Aktionen

    def _visible(self) -> tuple[float, float]:
        (a, b), _ = self.vb.viewRange()
        return min(a, b), max(a, b)
