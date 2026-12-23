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

BLUE, RED, GREEN, GREY = "#1f4e9c", "#c0392b", "#1e8449", "#787774"
# Beschriftung wie MestReNova/TopSpin: gedämpfte Farben, nur zur Unterscheidung
PEAK_C, MULT_C, INT_C, HL_C = "#9f2f2d", "#956400", "#346538", "#1f6c9f"
LEAD_C = "#d9a9a8"  # Führungslinien der Peak-Werte, blass, damit sie das Spektrum nicht überdecken


@dataclass(eq=False)  # Vergleich nach Identität: Feldvergleich scheitert an den numpy-Arrays gleicher Experimente
class Dataset:
    spec: core.Spectrum
    peaks: list[core.Peak] = field(default_factory=list)
    integrals: list[list[float]] = field(default_factory=list)  # [lo, hi, Rohwert]
    int_ref: float | None = None  # Rohwert, der 1 entspricht
    mults: list[core.Multiplet] = field(default_factory=list)
    match: lit.MatchResult | None = None
    assigned: list[tuple[float, list[str]]] = field(default_factory=list)
    h_user: bool = False  # Protonenzahl von Hand gesetzt
    calibrated: float | None = None  # von Hand kalibriert: Rohintegral pro H, bleibt beim Neuauswerten
    lit_text: str = ""
    decon: list[core.Line] = field(default_factory=list)  # Linienzerlegung
    frag_hl: list[int] = field(default_factory=list)  # Multiplett-Indizes des markierten Fragments
    diff: tuple | None = None  # Rezept einer Differenz: (Dataset a, Dataset b, k); die Sitzung speichert nur das

    @property
    def name(self) -> str:
        p = self.spec.path
        if self.spec.derived:
            return f"{self.spec.title}  –  {self.spec.nucleus}"
        return f"{p.parent.name} / {p.name}  –  {self.spec.nucleus}  {self.spec.pulprog}"


SI_K = [8, 16, 32, 64, 128, 256]  # wählbare SI in k-Punkten (Obergrenze wie in core.load: 256k)


def _table(headers: list[str]) -> QtWidgets.QTableWidget:
    t = QtWidgets.QTableWidget(0, len(headers))
    t.setHorizontalHeaderLabels(translated_items(headers))
    # Der Windows-11-Stil malt Zellen mit Innenrand, den die Breitenmessung nicht kennt → Zahlen wurden zu „0....“;
    # mit Rand im Stylesheet misst Qt ihn mit
    t.setStyleSheet("QTableView::item { padding: 0px 6px; }")
    t.horizontalHeader().setStretchLastSection(True)
    t.verticalHeader().hide()
    t.resizeColumnsToContents()  # Überschriften auch bei leerer Tabelle ganz lesbar
    t.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
    return t


def _fill(t: QtWidgets.QTableWidget, rows: list[list[str]], editable: set[int] = frozenset()) -> None:
    t.blockSignals(True)
    t.setRowCount(len(rows))
    for r, row in enumerate(rows):
        for c, v in enumerate(row):
            it = QtWidgets.QTableWidgetItem(v if c in editable else tr(v))
            if c not in editable:
                it.setFlags(it.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
            t.setItem(r, c, it)
    t.resizeColumnsToContents()
    h = t.horizontalHeader()  # nach dem Anpassen wieder bis zum Rand dehnen
    h.setStretchLastSection(False)
    h.setStretchLastSection(True)
    t.blockSignals(False)


class NmrView(QtWidgets.QWidget):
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
        # nur so viele Punkte wie Pixel zeichnen („peak“ behält jede Spitze): sonst ~0,5 s je Bild beim Größeändern
        self.curve.setDownsampling(auto=True, method="peak")
        self.curve.setClipToView(True)
        self.curve.opts["autoDownsampleFactor"] = 1.0  # ein Bereich je Pixel (Vorgabe 5 lässt bei 1,3 px ~40 ms je Bild)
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

    # ------------------------------------------------------------ Seiten unten

    def _signal_page(self) -> QtWidgets.QWidget:
        """Hauptansicht: je Signal Lage, Aufspaltung, H und alle Zuordnungen (Fragment, Struktur, Literatur, Gruppe)."""
        self.smiles = QtWidgets.QLineEdit()
        self.smiles.setPlaceholderText(tr("Struktur als SMILES, z. B. CC(C)Cc1ccc(cc1)C(C)C(=O)O"))
        self.smiles.editingFinished.connect(self._struct_changed)
        self.total_h = QtWidgets.QSpinBox(minimum=0, maximum=500, specialValueText="H aus Integralen")
        self.total_h.setToolTip(tr("Gesamtzahl H laut Summenformel (0: aus den Integralen bestimmen)"))
        self.struct_sum = ui.muted("")
        self.struct_sum.setMinimumHeight(34)  # zwei Zeilen: Umbruch zählt sonst nicht zur Mindesthöhe
        self.mult_table = self.sig_table = _table(
            ["δ (ppm)", "Typ", "J (Hz)", "H", "Fragment", "Strukturumgebung", "Literatur", "typische Gruppe"])
        self.sig_table.itemChanged.connect(self._mult_edited)
        self.sig_table.itemSelectionChanged.connect(self._signal_selected)
        self.sig_table.setAlternatingRowColors(True)
        self.sig_table.setMinimumHeight(80)  # im niedrigen Fenster sonst nur die Kopfzeile
        self.sim = QtWidgets.QCheckBox("Simulation 1. Ordnung")
        self.sim.setToolTip(tr("Spektrum aus δ, J und H der Tabelle (Lorentzlinien) violett überlagern"))
        self.sim.toggled.connect(lambda: self.redraw())
        self.sim_struct = QtWidgets.QCheckBox("Simulation aus Struktur")
        self.sim_struct.setToolTip(tr("1H-Spektrum aus dem SMILES berechnen (1. Ordnung, δ aus den Bereichen, typische J) "
                                   "und orange über das gemessene Spektrum legen; Maus über einem Multiplett zeigt Umgebung"))
        self.sim_struct.setEnabled(False)
        self.sim_struct.toggled.connect(lambda: self.redraw(keep=True))
        self._sim_cache = None
        self._sig_hint = ui.muted("H ändern = kalibrieren · Klick markiert · Doppelklick zoomt")
        self.cal_btn = ui.button("Integral kalibrieren …", lambda: self.calibrate_dialog(),
                                 "Gewähltes Signal auf eine H-Zahl setzen, alle anderen Integrale folgen. "
                                 "Im Modus „Integral“ geht das auch per Klick auf ein Integral im Spektrum.")
        return ui.column(
            ui.row(ui.button("Automatisch auswerten", self.evaluate, "Signale, Multipletts, Integrale, Fragmente, "
                             "Strukturabgleich und typische Gruppen für dieses Spektrum", primary=True),
                   ui.button("Ganze Probe auswerten", self.auto_all, "Phase, Basislinie, Referenz, Multipletts, "
                             "Integrale, Fragmente, Strukturabgleich und Bibliothekssuche für 1H und 13C der Probe "
                             "in einem Schritt"),
                   self.smiles, stretch_last=True),
            ui.row(self.total_h, self.cal_btn, ui.button("Molekül und Signale …", self.show_assignment,
                   "SMILES als nummerierte Struktur mit NMR-Zuordnungen öffnen")),
            self.struct_sum,
            self.sig_table,
            ui.row(ui.button("Ausgewählte entfernen", lambda: self._remove(
                self.sig_table, (self.ds.mults or self.ds.peaks) if self.ds else [])), self.sim, self.sim_struct),
            self._sig_hint,  # eigene Zeile: passt so auf 1280 px
            margins=(0, 6, 0, 0))

    def _peak_page(self) -> QtWidgets.QWidget:
        self.peak_min = QtWidgets.QDoubleSpinBox(decimals=1, minimum=0.1, maximum=100, value=2.0, suffix=" %")
        self.peak_min.setToolTip(tr("Mindesthöhe relativ zum größten Peak im sichtbaren Bereich"))
        self.psign = KeyComboBox()
        self.psign.addItems(core.PEAK_SIGNS)
        self.psign.setToolTip(tr("Vorzeichen wie TopSpin PSIGN (DEPT/APT: beide)"))
        self.no_solvent = QtWidgets.QCheckBox("Lösungsmittel, Wasser, TMS auslassen")
        self.no_solvent.setChecked(True)
        self.peak_table = _table(["δ (ppm)", "Hz", "rel. Höhe", "Breite ½ (Hz)"])
        return ui.column(
            ui.row(ui.button("Peaks picken", self._pick, "Im sichtbaren Bereich"), "min.", self.peak_min,
                   self.psign),
            ui.row(self.no_solvent),
            self.peak_table,
            ui.row(ui.button("Löschen", lambda: self._set(peaks=[])), ui.button("Peakliste kopieren", self._copy_peaks),
                   ui.button("Aus TopSpin", self._peaks_from_topspin, "Peaks aus pdata/1/peaklist.xml übernehmen"),
                   ui.button("Als peaklist.xml …", self._save_peaklist, "Peakliste im TopSpin-Format speichern")),
            margins=(0, 6, 0, 0))

    def _int_page(self) -> QtWidgets.QWidget:
        self.int_table = _table(["von", "bis", "Integral"])
        self.int_table.itemChanged.connect(self._int_edited)
        self.decon_table = _table(["δ (ppm)", "Breite (Hz)", "Lorentz", "Integral"])
        tables = QtWidgets.QHBoxLayout()
        tables.addWidget(self.int_table, 3)
        tables.addWidget(self.decon_table, 2)
        return ui.column(
            ui.row(ui.button("Automatisch", lambda: self._auto_integrals(), "Alle Signalbereiche integrieren, normiert "
                             "auf ganze H"),
                   ui.button("Aus TopSpin", lambda: self._auto_integrals(
                       core.read_intrng(self.ds.spec.path) if self.ds else []), "Bereiche aus pdata/1/intrng"),
                   ui.button("Als intrng …", self._save_intrng, "Integralbereiche im TopSpin-Format speichern"),
                   ui.button("Ausgewählte entfernen", lambda: self._remove(
                       self.int_table, self.ds.integrals if self.ds else []))),
            ui.row(ui.muted("Wert ändern = normieren · rechts: Linienzerlegung")),
            tables, margins=(0, 6, 0, 0))

    def _lit_page(self) -> QtWidgets.QWidget:
        self.lit_text = QtWidgets.QPlainTextEdit()
        self.lit_text.setPlaceholderText(tr("Literaturdaten einfügen, z. B.\nδ 7.21 (d, J = 8.1 Hz, 2H), 3.70 (q, J = 7.2 Hz, 1H), …"))
        self.lit_tol = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0.01, maximum=5, value=0.03, suffix=" ppm")
        self.verdict = QtWidgets.QLabel()
        self.verdict.setWordWrap(True)
        self.lit_table = _table(["Literatur", "gefunden bei", "H/C lit.", "H gemessen"])
        left = ui.column(
            self.lit_text,
            ui.row(ui.button("Abgleichen", self._match, primary=True), "Toleranz", self.lit_tol),
            ui.row(ui.button("In Bibliothek aufnehmen", lambda: self.add_to_library()),
                   ui.button("In Bibliothek suchen", self.library_search),
                   ui.button("Import …", lambda: self.library_import(), "Textdatei: eine Verbindung pro Absatz, "
                             "erste Zeile = Name")))
        right = ui.column(self.verdict, self.lit_table)
        page = QtWidgets.QWidget()
        h = QtWidgets.QHBoxLayout(page)
        h.setContentsMargins(0, 6, 0, 0)
        h.addWidget(left, 2)
        h.addWidget(right, 3)
        return page

    def _detail_page(self) -> QtWidgets.QWidget:
        self.struct_table = _table(["Umgebung", "erwartet (ppm)", "gemessen", "passt"])
        self.frag_table = _table(["Fragment", "Signale (δ)", "Beleg"])
        self.frag_table.itemDoubleClicked.connect(self._frag_mark)
        self._frags: list[fragments.Fragment] = []
        self.assign_table = _table(["δ (ppm)", "mögliche Gruppen"])
        page = QtWidgets.QWidget()
        h = QtWidgets.QHBoxLayout(page)
        h.setContentsMargins(0, 6, 0, 0)
        for title, t, k in (("Struktur (SMILES) gegen Spektrum", self.struct_table, 3),
                            ("Fragmente aus ¹H (mit ¹³C)", self.frag_table, 2),
                            ("Typische Gruppen nach Verschiebung", self.assign_table, 2)):
            h.addWidget(ui.column(ui.muted(title), t), k)
        return page

    def _param_page(self) -> QtWidgets.QWidget:
        self.param_filter = QtWidgets.QLineEdit()
        self.param_filter.setPlaceholderText(tr("Filter, z. B. NS, SW, P oder procs"))
        self.param_filter.setClearButtonEnabled(True)
        self.param_filter.textChanged.connect(self._param_show)
        self.param_table = _table(["Datei", "Name", "Wert"])
        self._params: list[tuple[str, str, str]] = []
        self._param_path = None
        return ui.column(self.param_filter, self.param_table, margins=(0, 6, 0, 0))

    # ------------------------------------------------------------ Inspektor rechts

    def _info_section(self) -> QtWidgets.QWidget:
        self.info = QtWidgets.QLabel("Kein Spektrum geladen.")
        self.info.setObjectName("infoCard")
        self.info.setWordWrap(True)
        return self.info

    def _proc_form(self) -> QtWidgets.QFormLayout:
        f = QtWidgets.QFormLayout()
        f.setLabelAlignment(QtCore.Qt.AlignmentFlag.AlignLeft)
        self.lb = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0, maximum=50, singleStep=0.1, value=0.3)
        self.lb.setMinimum(-50)  # GM braucht LB < 0
        self.wdw = KeyComboBox()
        self.wdw.addItems(core.WINDOWS)
        self.gb = QtWidgets.QDoubleSpinBox(decimals=3, minimum=0, maximum=1, singleStep=0.05)
        self.ssb = QtWidgets.QDoubleSpinBox(decimals=1, minimum=0, maximum=64, singleStep=1)
        self.si = KeyComboBox()  # Zero-Filling wie TopSpins SI; 0 = doppelte FID-Länge
        self.si.addItems(["automatisch"] + [f"{k}k" for k in SI_K])
        self.si.setToolTip(tr("Spektrumgröße SI (Zero-Filling); automatisch = 2 × Zahl der FID-Punkte"))
        f.addRow("Fenster (WDW)", self.wdw)
        f.addRow("LB (Hz)", self.lb)
        f.addRow("GB", self.gb)
        f.addRow("SSB", self.ssb)
        f.addRow("SI", self.si)
        f.addRow(ui.button("Aus FID neu verarbeiten", self._reprocess, "wie TopSpin ef/efp"))
        self.ph0 = QtWidgets.QDoubleSpinBox(decimals=1, minimum=-720, maximum=720, singleStep=1, wrapping=False)
        self.ph1 = QtWidgets.QDoubleSpinBox(decimals=1, minimum=-7200, maximum=7200, singleStep=5)
        self.ph0_slider = QtWidgets.QSlider(QtCore.Qt.Orientation.Horizontal, minimum=-1800, maximum=1800)
        self.ph0_slider.valueChanged.connect(lambda v: self.ph0.setValue(v / 10))
        for sb in (self.ph0, self.ph1):
            sb.valueChanged.connect(self._phase_changed)
        self.ph1.setToolTip(tr("Pivot für die 1. Ordnung: größter Peak des Spektrums"))
        f.addRow("Phase 0 (°)", self.ph0)
        f.addRow(self.ph0_slider)
        f.addRow("Phase 1 (°)", self.ph1)
        f.addRow(ui.button("Automatische Phase", self._autophase, "wie TopSpin apk"))
        f.addRow(ui.button("TopSpin-Phase", self._topspin_phase, "Phase aus TopSpin wiederherstellen"))
        self.bl = QtWidgets.QCheckBox("Basislinienkorrektur")
        self.bl.toggled.connect(self._baseline)
        f.addRow(self.bl)
        f.addRow(ui.button("Auf Lösungsmittel referenzieren", self._ref_solvent, "Mitte des Restsignals, "
                           "Werte nach Fulmer 2010"))
        f.addRow(ui.button("Signal/Rauschen (sino)", self._sino, "Im sichtbaren Bereich"))
        self.snr = ui.muted("")
        f.addRow(self.snr)
        return f

    def _report_box(self) -> QtWidgets.QVBoxLayout:
        """Fertige Zeilen für den Experimentalteil: 1H aus den Multipletts, 13C/19F/31P aus der Peakliste."""
        v = QtWidgets.QVBoxLayout()
        self.report = QtWidgets.QPlainTextEdit(readOnly=True)
        self.report.setPlaceholderText(tr("1H: erst auswerten"))
        self.report.setMaximumHeight(120)
        self.peak_report = QtWidgets.QPlainTextEdit(readOnly=True)
        self.peak_report.setPlaceholderText(tr("13C, 19F, 31P: erst Peaks picken"))
        self.peak_report.setMaximumHeight(70)
        # je Kern nur das passende Feld (umgeschaltet in _select)
        self._rep_h = ui.column(self.report, ui.button("Kopieren", lambda: QtWidgets.QApplication.clipboard().setText(
            self.report.toPlainText())))
        self._rep_p = ui.column(self.peak_report, ui.button("Kopieren", lambda: QtWidgets.QApplication.clipboard().setText(
            self.peak_report.toPlainText())))
        v.addWidget(self._rep_h)
        v.addWidget(self._rep_p)
        return v

    def _tools_box(self) -> QtWidgets.QVBoxLayout:
        v = QtWidgets.QVBoxLayout()
        for text, fn, tip in (
                ("Linienzerlegung (sichtbarer Bereich)", self._deconvolve,
                 "Wie TopSpin dcon: überlappende Signale als Lorentz/Gauß-Linien anpassen → Fläche je Linie"),
                ("Serie: Integrale in allen Spektren", self._series,
                 "Gleiche Integralbereiche in allen 1D-Spektren dieses Kerns, je Spektrum relativ zu Bereich 1"),
                ("Reaktionsverfolgung …", lambda: self.window()._tool("reaction_dialog"),
                 "Umsatz gegen Zeit aus der Serie: k, Halbwertszeit, Ordnung"),
                ("T1/T2 aus der Serie", self._t1,
                 "T1 (vdlist): I0·(1 − 2A·exp(−t/T1)); T2 (vclist): I0·exp(−t/T2) – je Integralbereich"),
                ("Liganden: frei/gebunden, Belegung …", self._ligands,
                 "Breite und schmale Signale trennen; Liganden je Partikel und je nm² fürs Nanopartikel-Blatt"),
                ("Restlösungsmittel quantifizieren", self._residuals,
                 "Erkannte Fremdsignale gegen das Produkt: mol-% und mit SMILES Gew.-%")):
            v.addWidget(ui.button(text, fn, tip))
        return v

    def _qnmr_box(self) -> QtWidgets.QGridLayout:
        """qNMR mit internem Standard: Integral-Nr. aus der Tabelle, H-Zahl, Molmasse, Einwaage."""
        g = QtWidgets.QGridLayout()
        g.addWidget(QtWidgets.QLabel("Analyt"), 0, 1)
        g.addWidget(QtWidgets.QLabel("Standard"), 0, 2)
        self.q = {}
        rows = (("nr", "Integral Nr.", lambda: QtWidgets.QSpinBox(minimum=1, maximum=999)),
                ("n", "H im Signal", lambda: QtWidgets.QSpinBox(minimum=1, maximum=99)),
                ("mw", "M (g/mol)", lambda: QtWidgets.QDoubleSpinBox(decimals=2, maximum=1e5, value=100)),
                ("w", "Einwaage (mg)", lambda: QtWidgets.QDoubleSpinBox(decimals=3, maximum=1e5, value=10)))
        for r, (key, label, make) in enumerate(rows, 1):
            g.addWidget(QtWidgets.QLabel(label), r, 0)
            for c, side in enumerate(("a", "s"), 1):
                sb = make()
                if key + side == "nrs":
                    sb.setValue(2)  # Vorgabe: Analyt Zeile 1, Standard Zeile 2
                sb.valueChanged.connect(self._qnmr)
                self.q[key + side] = sb
                g.addWidget(sb, r, c)
        self.q_purity = QtWidgets.QDoubleSpinBox(decimals=2, maximum=100, value=100, suffix=" %")
        self.q_purity.valueChanged.connect(self._qnmr)
        g.addWidget(QtWidgets.QLabel("Reinheit Std."), 5, 0)
        g.addWidget(self.q_purity, 5, 2)
        for r, (key, label) in enumerate((("ui", "u Integral (rel.)"), ("uw", "u Einwaage (rel.)")), 6):
            g.addWidget(QtWidgets.QLabel(label), r, 0)
            for c, side in enumerate(("a", "s"), 1):
                sb = QtWidgets.QDoubleSpinBox(decimals=2, maximum=100, suffix=" %", singleStep=0.1)
                sb.valueChanged.connect(self._qnmr)
                self.q[key + side] = sb  # landet damit auch in der Sitzung
                g.addWidget(sb, r, c)
        self.q_up = QtWidgets.QDoubleSpinBox(decimals=3, maximum=100, suffix=" %", singleStep=0.1)
        self.q_up.valueChanged.connect(self._qnmr)
        g.addWidget(QtWidgets.QLabel("u Reinheit Std. (rel.)"), 8, 0)
        g.addWidget(self.q_up, 8, 2)
        self.q_result = ui.muted("")
        g.addWidget(self.q_result, 9, 0, 1, 3)
        return g

    def _qnmr(self) -> None:
        ints = self.ds.integrals if self.ds else []
        q = {k: sb.value() for k, sb in self.q.items()}
        if not (1 <= q["nra"] <= len(ints) and 1 <= q["nrs"] <= len(ints)) or q["nra"] == q["nrs"]:
            self.q_result.setText(tr("Zwei verschiedene Integrale aus der Tabelle wählen (Nr. = Zeile)."))
            return
        from .qnmr import qnmr_uncertainty
        NAMES = {"i_a": "Integral Analyt", "i_s": "Integral Standard", "w_a": "Einwaage Analyt", "w_s": "Einwaage Standard",
                 "p_s": "Reinheit Standard", "mw_a": "Molmasse Analyt", "mw_s": "Molmasse Standard"}

        try:
            r = qnmr_uncertainty(ints[q["nra"] - 1][2], q["na"], q["mwa"], q["wa"],
                                 ints[q["nrs"] - 1][2], q["ns"], q["mws"], q["ws"], self.q_purity.value(),
                                 u_i_a=q["uia"] / 100, u_i_s=q["uis"] / 100, u_w_a=q["uwa"] / 100, u_w_s=q["uws"] / 100,
                                 u_p_s=self.q_up.value() / 100)  # Molmassen: u = 0 (shortcut: bei Bedarf Felder ergänzen)
        except ValueError as e:
            self.q_result.setText(str(e))
            return
        if r.u == 0:
            self.q_result.setText(tr(f"<b>Gehalt Analyt: {r.content:.1f} %</b>"))
            return
        top = max(r.shares, key=r.shares.get)
        self.q_result.setText(tr(f"<b>Gehalt Analyt: {r.content:.1f} ± {r.expanded:.1f} %</b> (k = {r.k:g}); "
                              f"größter Beitrag: {NAMES[top]} ({r.shares[top]:.0%})"))

    def _param_show(self, *_) -> None:
        """Parameter des gewählten Experiments (nur lesen); lädt neu, wenn ein anderes Experiment gewählt ist."""
        path = None if self.ds is None or self.ds.spec.derived else self.ds.spec.path
        if path != self._param_path:
            self._param_path, self._params = path, core.parameters(path) if path else []
        f = self.param_filter.text().strip().lower()
        _fill(self.param_table, [list(r) for r in self._params
                                 if not f or f in r[1].lower() or f == r[0].lower()])

    # ------------------------------------------------------------ Laden

    def open_dialog(self) -> None:
        start = ui.settings().value("last_dir", "")
        d = QtWidgets.QFileDialog.getExistingDirectory(self, "Bruker- oder Varian-Ordner (Probe oder Experiment) wählen", start)
        if d:
            w = self.window()
            (w.open_path if hasattr(w, "open_path") else self.open_path)(Path(d))  # Hauptfenster merkt sich den Ordner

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
        errors = []
        for p in exps:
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
        if errors:
            QtWidgets.QMessageBox.warning(self, tr("Nicht alle Experimente geladen"), tr("\n".join(errors)))
        if self.sets and len(errors) < len(exps):  # sonst bleibt die Auswahl, wie sie war
            self.list.setCurrentRow(len(self.sets) - len(exps) + len(errors))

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
        # clipToView setzt aufsteigendes x voraus, die ppm-Achse fällt: sonst blieben nach dem Zoomen zwei Punkte (Video 18.12.2026)
        self.curve.setData(s.ppm[::-1], s.real[::-1])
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

    def _auto_integrals(self, regs: list[tuple[float, float]] | None = None) -> None:
        if not self.ds:
            return
        regs_given = regs is not None
        if regs is not None and not regs:
            QtWidgets.QMessageBox.information(self, tr("Integrale"), tr("Keine TopSpin-Integralbereiche (pdata/1/intrng)."))
            return
        ms = [m for m in self.ds.mults if m.nh]
        # gleiche Bereiche und gleiche H-Einheit wie die Multipletts, damit Tabelle und Spektrum übereinstimmen
        auto = regs or [(m.lo, m.hi) for m in self.ds.mults] or core.signal_regions(self.ds.spec)
        regs = regs or core.integration_bounds(self.ds.spec, auto)
        with self._edit("Integrale automatisch"):
            ints = [[lo, hi, core.signal_integral(self.ds.spec, lo, hi)] for lo, hi in regs]
            self.ds.integrals = ints
            if ms and not regs_given:
                self.ds.int_ref = self._unit()
            else:
                self.ds.int_ref = core.proton_unit([r[2] for r in ints], self.total_h.value() or None) if ints else None
            self.redraw()

    def _unit(self) -> float | None:
        return self._unit_of(self.ds) if self.ds else None

    @staticmethod
    def _unit_of(ds: Dataset) -> float | None:
        """Integral pro H: die Kalibrierung von Hand, sonst die der Multiplett-Auswertung (Median, nicht ein
        gerundetes Signal), sonst die der Integraltabelle; ohne Auswertung None."""
        if ds.calibrated:
            return ds.calibrated
        units = [m.integral / m.nh for m in ds.mults if m.nh and m.integral > 0]
        return float(np.median(units)) if units else ds.int_ref

    def _calibrate(self, raw: float, val: float) -> None:
        """Ein Integral (Rohwert ``raw``) soll ``val`` H sein: Integrale und H-Zahlen aller Signale folgen."""
        if not self.ds or val <= 0 or raw <= 0:
            return self.redraw()
        unit = raw / val
        with self._edit("Kalibrierung"):
            self.ds.int_ref = self.ds.calibrated = unit
            for m in self.ds.mults:
                m.nh = round(m.integral / unit, 2)
            self.ds.h_user = True
            self.redraw()

    def calibrate_dialog(self, raw: float | None = None, where: str = "") -> None:
        """H-Zahl für ein Integral eingeben; ohne ``raw`` das in der Signaltabelle gewählte Signal."""
        ds = self.ds
        if not ds:
            return
        if raw is None:
            r = self.sig_table.currentRow()
            if not (ds.mults and 0 <= r < len(ds.mults)):
                QtWidgets.QMessageBox.information(self, tr("Integral kalibrieren"), tr("Zuerst ein Signal in der Tabelle "
                                                  "wählen oder im Modus „Integral“ auf ein Integral klicken."))
                return
            raw, where = ds.mults[r].integral, f"{ds.mults[r].center:.2f} ppm"
        now = raw / ds.int_ref if ds.int_ref else 1.0
        val, ok = QtWidgets.QInputDialog.getDouble(self, "Integral kalibrieren",
                                                   f"Signal {where}: Anzahl H (alle anderen Integrale folgen)",
                                                   round(now), 0.01, 1000, 2)
        if ok:
            self._calibrate(raw, val)

    def _int_text(self, raw: float) -> str:
        ref = self.ds.int_ref if self.ds and self.ds.int_ref else None
        return f"{raw / ref:.2f}" if ref else "1.00"

    def _tables(self) -> None:
        ds = self.ds
        s = ds.spec
        top = max((abs(p.height) for p in ds.peaks), default=1.0)
        _fill(self.peak_table, [[f"{p.ppm:.4f}", f"{p.ppm * s.mhz:.1f}", f"{p.height / top:.3f}",
                                 f"{w:.2f}" if np.isfinite(w := core.fwhm(s, p.ppm)) else "–"] for p in ds.peaks])
        self.peak_report.setPlainText(core.peak_report(s, ds.peaks) if ds.peaks else "")
        if ds.integrals and not ds.int_ref:
            # nach Löschen/Phase dieselbe H-Einheit wie die Multipletts, sonst Bereich 1 = 1
            ds.int_ref = self._unit_of(ds) or ds.integrals[0][2]
        _fill(self.int_table, [[f"{hi:.3f}", f"{lo:.3f}", self._int_text(raw)] for lo, hi, raw in ds.integrals], {2})
        self._qnmr()
        _fill(self.decon_table, [[f"{l.ppm:.4f}", f"{l.fwhm_hz:.2f}", f"{l.eta:.2f}", self._int_text(l.area)]
                                 for l in ds.decon])
        self.report.setPlainText(core.report(s, ds.mults) if ds.mults else "")
        if ds.match:
            r = ds.match
            color = GREEN if r.verdict.startswith("Verbindung") else ("#b9770e" if r.verdict.startswith("Wahr") else RED)
            self.verdict.setText(tr(f"<b style='color:{color};font-size:14px'>{r.verdict}</b><br>{r.detail}"))
            _fill(self.lit_table, [[sg.label(), f"{sg.found_ppm:.3f}" if sg.found_ppm is not None else "—",
                                    f"{sg.n:g}" if sg.n else "", f"{sg.measured_n:.2f}" if sg.measured_n else ""]
                                   for sg in r.signals])
            for row, sg in enumerate(r.signals):
                it = self.lit_table.item(row, 0)
                it.setText(marked(it.text(), "ok" if sg.found else "bad"))
                it.setBackground(QtGui.QColor("#d5f5e3" if sg.found else "#fadbd8"))
        else:
            self.verdict.setText("")
            _fill(self.lit_table, [])
        _fill(self.assign_table, [[f"{x:.2f}", "; ".join(map(tr, g)) or "—"] for x, g in ds.assigned])
        self._frags = self._fragments()
        _fill(self.frag_table, [[tr(f.name), ", ".join(f"{ds.mults[i].center:.2f}" for i in f.mult_indices), f.evidence]
                                for f in self._frags])
        self._struct()
        self._fill_signals()

    def _fill_signals(self) -> None:
        """Signaltabelle: je Multiplett (13C u. a.: je Peak) Lage, Aufspaltung, H und alle Zuordnungen."""
        ds, s = self.ds, self.ds.spec
        res, _ = self._struct_result(ds, False)
        envs = [r for r in (res.rows if res else []) if r.ppm is not None]
        hits = [g for g in (ds.match.signals if ds.match else []) if g.found_ppm is not None]
        names: dict[int, list[str]] = {}
        for f in self._frags:
            for i in f.mult_indices:
                names.setdefault(i, []).append(self._short(f))
        foreign = core.impurities(s, ds.mults) if ds.mults else {}
        tol = 0.02 if s.nucleus == "1H" else 0.3
        if ds.mults:
            sig = [(m.center, m.lo, m.hi, f"{m.center:.3f}" if m.kind != "m" else f"{m.hi:.2f}–{m.lo:.2f}", m.kind,
                    ", ".join(f"{j:.1f}" for j in m.js), "" if m.nh is None else f"{m.nh:.2f}") for m in ds.mults]
        else:
            sig = [(p.ppm, p.ppm, p.ppm, f"{p.ppm:.2f}", "", "", "") for p in ds.peaks]
        rows, colors = [], []
        for k, (x, lo, hi, d, kind, js, nh) in enumerate(sig):
            e = [r for r in envs if abs(r.ppm - x) < 1e-6]
            lits = [g for g in hits if lo - tol <= g.found_ppm <= hi + tol]
            grp = next((g for y, g in ds.assigned if lo - tol <= y <= hi + tol), [])
            env_txt = "; ".join(f"{r.env.label} ({r.env.n}{'H' if r.env.nucleus == '1H' else ' C'})" for r in e)
            frag = ", ".join(names.get(k, [])) or ("Fremdsignal? " + " / ".join(foreign[k]) if k in foreign else "")
            rows.append([d, kind, js, nh, frag, env_txt or ("—" if res else ""),
                         ", ".join(g.label() for g in lits) or ("—" if ds.match else ""), "; ".join(map(tr, grp))])
            # nicht erklärt: kein Fragment, kein Fremdsignal und – falls geprüft – weder Struktur noch Literatur
            checked = res or ds.match
            loose = checked and not names.get(k) and not e and not lits
            colors.append((None if not e else GREEN if all(r.ok for r in e) else RED,
                           None if not ds.match else GREEN if lits else GREY,
                           GREY if k in foreign and not names.get(k) else None, loose))
        _fill(self.sig_table, rows, {3} if ds.mults else set())
        water = core.suppressed_water(s)
        self.sig_table.blockSignals(True)  # Farbe/Tooltip sind keine Änderung der H-Zahl
        unit = self._unit_of(ds)
        for k, (narrow, usual, wide) in (core.bound_variants(s, ds.mults, unit) if ds.mults and unit else {}).items():
            if wide - narrow >= 0.3:  # H-Zahl hängt merklich an der Grenze zum Nachbarsignal
                it = self.sig_table.item(k, 3)
                it.setBackground(QtGui.QColor("#e8eefa"))
                it.setForeground(QtGui.QColor("#1b2a4a"))
                it.setToolTip(tr(f"Überlagert: {narrow:.2f} H (nur Signalbereich) · {usual:.2f} H (übliche Grenzen) · "
                              f"{wide:.2f} H (volle Flanke, in den Nachbarn hinein). Grenzen prüfen und das "
                              "Multiplett bei Bedarf von Hand setzen; es bleibt beim Neuauswerten erhalten."))
        for k, m in enumerate(ds.mults):
            if m.manual:
                it = self.sig_table.item(k, 1)  # Spalte 0 bleibt eine reine ppm-Angabe (Zoom liest sie)
                it.setText(it.text() + " ✎")
                it.setToolTip(tr("Grenzen von Hand gesetzt; bleiben beim erneuten Auswerten erhalten."))
        for k, m in enumerate(ds.mults if water is not None else []):
            if abs(m.center - water) <= core.WATER_WINDOW:  # Integral wahrscheinlich zu klein
                it = self.sig_table.item(k, 3)
                it.setBackground(QtGui.QColor("#fdebd0"))
                it.setForeground(QtGui.QColor("#5a3a00"))  # dunkle Schrift: sonst weiß auf Hellorange (dunkles Design)
                it.setToolTip(tr(f"Nahe am unterdrückten Wasser ({water:.2f} ppm, Pulsprogramm {s.pulprog}): das Signal "
                              "wird mit gesättigt, das Integral ist oft zu klein. Mit einem Signal weiter weg "
                              "kalibrieren."))
        self.sig_table.blockSignals(False)
        for k, (ce, cl, cf, loose) in enumerate(colors):
            for col, c in ((5, ce), (6, cl), (4, cf)):
                if c:
                    it = self.sig_table.item(k, col)
                    it.setForeground(QtGui.QColor(c))
                    if it.text() != "—":
                        it.setText(marked(it.text(), {GREEN: "ok", RED: "bad", GREY: "open"}[c]))
            if loose:  # auffällig: Verunreinigung oder fehlt in der Struktur
                if not colors[k][2]:  # Spalte 0 bleibt eine reine ppm-Angabe, das Zeichen steht beim Fragment
                    cell = self.sig_table.item(k, 4)
                    cell.setText(marked(cell.text() or tr("nicht zugeordnet"), "open"))
                it = self.sig_table.item(k, 0)
                it.setBackground(QtGui.QColor("#fbf3db"))
                it.setForeground(QtGui.QColor("#4a3b00"))
                it.setToolTip(tr("Signal ist keinem Fragment, keiner Strukturumgebung und keiner Literaturangabe "
                              "zugeordnet – Verunreinigung oder fehlt in der Struktur?"))

    def _signal_selected(self) -> None:
        """Gewählte Zeilen der Signaltabelle im Spektrum farbig hinterlegen."""
        if self.ds and self.ds.mults:
            self.ds.frag_hl = sorted({i.row() for i in self.sig_table.selectedIndexes()})
            self._ann_timer.start()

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

    def _range(self, lo: float, hi: float) -> None:
        if not self.ds:
            return
        if self.vb.mode not in ("integral", "mult"):
            return self.redraw()
        with self._edit("Integral anlegen" if self.vb.mode == "integral" else "Multiplett anlegen"):
            if self.vb.mode == "integral":
                self.ds.integrals.append([lo, hi, core.signal_integral(self.ds.spec, lo, hi)])
                self.ds.integrals.sort(key=lambda r: -r[0])
            else:
                m = core.analyse_multiplet(self.ds.spec, lo, hi)
                m.manual = True
                unit = self._unit()
                self.ds.mults.append(m)
                if unit:  # vorhandene Auswertung oder Kalibrierung gilt weiter, nur das neue Signal bekommt H
                    m.nh = round(m.integral / unit, 2)
                else:  # bis der Nutzer eine Zahl einträgt: kleinstes Multiplett = 1 H
                    core.normalise(self.ds.mults, min(self.ds.mults, key=lambda x: x.integral), 1)
                self.ds.mults.sort(key=lambda x: -x.center)
            self.redraw()

    def _click(self, x: float) -> None:
        if self.ds and self.vb.mode in ("integral", "mult"):  # Klick auf ein Integral: kalibrieren
            hit = [(lo, hi, raw) for lo, hi, raw in self.ds.integrals if lo <= x <= hi] or                   [(m.lo, m.hi, m.integral) for m in self.ds.mults if m.lo <= x <= m.hi]
            if hit:
                lo, hi, raw = hit[0]
                self.calibrate_dialog(raw, f"{hi:.2f}–{lo:.2f} ppm")
            return
        if not self.ds or self.vb.mode != "ref":
            return
        s = self.ds.spec
        near = core.pick_peaks(s, x - 0.05 * (1 if s.nucleus == "1H" else 10), x + 0.05 * (1 if s.nucleus == "1H" else 10),
                               snr=5)
        if near:
            x = min(near, key=lambda p: abs(p.ppm - x)).ppm
        key = core.solvent_key(s.solvent)
        default = core.SOLVENTS[key][s.nucleus][0] if key and core.SOLVENTS[key].get(s.nucleus) else 0.0
        val, ok = QtWidgets.QInputDialog.getDouble(self, "Referenz setzen", f"Peak bei {x:.4f} ppm soll sein:",
                                                   default, -1000, 1000, 4)
        if ok:
            self._shift(val - x)

    def _shift(self, d: float) -> None:
        """Referenz um d verschieben – auch bei allen anderen Spektren derselben Probe mit diesem Kern
        (DEPT, 2D-Achsen), damit 1D und 2D zusammenpassen."""
        nuc, sample = self.ds.spec.nucleus, self.ds.spec.path.parent
        n = 0
        for ds in self.sets:
            if ds.spec.path.parent != sample:
                continue
            if isinstance(ds, Dataset2D):
                d2, d1 = (d if ds.spec.nuc2 == nuc else 0.0), (d if ds.spec.nuc1 == nuc else 0.0)
                if d1 or d2:
                    ds.spec.shift(d1, d2)
                    for p in ds.peaks:
                        p.f1, p.f2 = p.f1 + d1, p.f2 + d2
                    for r in ds.regions:  # [f2a, f2b, f1a, f1b, Integral]
                        r[:4] = r[0] + d2, r[1] + d2, r[2] + d1, r[3] + d1
                    n += 1
            elif ds.spec.nucleus == nuc:
                ds.spec.ppm = ds.spec.ppm + d
                for p in ds.peaks:
                    p.ppm += d
                for r in ds.integrals:
                    r[0] += d
                    r[1] += d
                for m in ds.mults:
                    m.lo, m.hi, m.center = m.lo + d, m.hi + d, m.center + d
                for line in ds.decon:
                    line.ppm += d
                ds.match, ds.assigned = None, []
                n += 1
        self.window().statusBar().showMessage(
            tr(f"Referenz um {d:+.4f} ppm verschoben ({n} Spektren der Probe mit {nuc})"), 6000) \
            if isinstance(self.window(), QtWidgets.QMainWindow) else None
        self.undo_stack.invalidate()  # Schnappschüsse tragen die alten ppm-Werte
        self.panel2d.undo_stack.invalidate()
        self.redraw()

    def _ref_solvent(self) -> None:
        if not self.ds:
            return
        s = self.ds.spec
        old = s.ppm.copy()
        d = core.reference_to_solvent(s)
        s.ppm = old
        if d is None:
            QtWidgets.QMessageBox.information(self, tr("Referenz"), tr("Lösungsmittel unbekannt oder kein Signal gefunden."))
            return
        self._shift(d)

    def _phase_changed(self) -> None:
        if not self.ds:
            return
        s = self.ds.spec
        s.ph0, s.ph1 = self.ph0.value(), self.ph1.value()
        self._sync_slider()
        s.update()
        self._refresh_values()

    def _sync_slider(self) -> None:
        self.ph0_slider.blockSignals(True)
        self.ph0_slider.setValue(int(round(self.ph0.value() * 10)) if abs(self.ph0.value()) <= 180 else 0)
        self.ph0_slider.blockSignals(False)

    def _autophase(self) -> str:
        if not self.ds:
            return ""
        spec = copy.copy(self.ds.spec)  # das alte Objekt bleibt für „Rückgängig“ unverändert
        if spec.autophase():
            self._set_phase(spec, "Automatische Phase")
            msg = "automatisch gephast"
        elif spec.pulprog.lower().startswith(core.EDITED):
            msg = "DEPT/APT: Phase nicht geändert"
        else:
            msg = "Phase war schon besser, nicht geändert"
        self._say(msg)
        return msg

    def _topspin_phase(self) -> None:
        if not self.ds:
            return
        spec = copy.copy(self.ds.spec)
        if not spec.restore_topspin_phase():
            return self._say("Keine TopSpin-Phase vorhanden")
        self._set_phase(spec, "TopSpin-Phase")
        self._say("TopSpin-Phase wiederhergestellt")

    def _set_phase(self, spec: core.Spectrum, text: str) -> None:
        with self._edit(text, spec=True):
            self.ds.spec = spec
            self._select(self.list.currentRow())  # Drehfelder nachführen
            self._refresh_values()

    def _baseline(self, on: bool) -> None:
        if self.ds:
            self.ds.spec.baseline = on
            self.ds.spec.update()
            self._refresh_values()

    def _refresh_values(self) -> None:
        """Nach Phase/Basislinie: Integrale neu berechnen, Kurve neu zeichnen."""
        self._reintegrate(self.ds)
        self.undo_stack.invalidate()  # Schnappschüsse tragen Integrale der alten Phase/Basislinie
        self.redraw()

    @staticmethod
    def _reintegrate(ds: Dataset, rescale: bool = False) -> None:
        """Alle Bereiche auf ``ds.spec`` neu integrieren. Von Hand kalibriert gilt die Kalibrierung weiter (mit
        ``rescale``, d. h. neuer Verarbeitung mit anderer Rohskala, im Verhältnis der Gesamtflächen mitskaliert);
        sonst bleibt die Gesamtzahl der H erhalten und verteilt sich nach den neuen Integralen."""
        def raws() -> list[float]:
            return [r[2] for r in ds.integrals] + [m.integral for m in ds.mults]

        old, old_int = raws(), sum(r[2] for r in ds.integrals)
        for r in ds.integrals:
            r[2] = core.signal_integral(ds.spec, r[0], r[1])
        for m, (lo, hi) in zip(ds.mults, core.integration_bounds(ds.spec, [(m.lo, m.hi) for m in ds.mults])):
            m.integral = core.signal_integral(ds.spec, lo, hi)
        if ds.calibrated:
            new = raws()
            # Das kalibrierte Signal ist das, dessen altes Integral eine glatte Eingabe (2 Stellen) ergibt: sein H
            # bleibt exakt. shortcut: nach einer Phasenänderung nicht mehr erkennbar, dann Faktor aus der
            # Gesamtfläche; nachrüsten, wenn die Kalibrierung ihr Signal in der Sitzung mitführt
            hit = [(a, b) for a, b in zip(old, new)
                   if abs(a / ds.calibrated - round(a / ds.calibrated, 2)) < 1e-9 * abs(a / ds.calibrated)]
            a, b = hit[0] if hit else (sum(old), sum(new))
            if rescale and a > 0 and b > 0:
                k = b / a
                ds.calibrated *= k
                for line in ds.decon:
                    line.area *= k
            ds.int_ref = ds.calibrated
            for m in ds.mults:
                m.nh = round(m.integral / ds.calibrated, 2)
            return
        with_h = [m for m in ds.mults if m.nh and m.nh > 0]
        area, n = sum(m.integral for m in with_h), sum(m.nh for m in with_h)
        new_int = sum(r[2] for r in ds.integrals)
        k = None
        if area > 0 and n > 0:
            unit = area / n
            k = unit / ds.int_ref if ds.int_ref else None
            ds.int_ref = unit
            for m in ds.mults:
                m.nh = m.integral / unit  # ungerundet, sonst summiert sich beim Phasenregler der Rundungsfehler
        elif ds.int_ref and old_int > 0 and new_int > 0:
            k = new_int / old_int
            ds.int_ref *= k
        if rescale and k and k > 0:
            for line in ds.decon:
                line.area *= k

    def _reprocess(self) -> None:
        ds = self.ds
        if not ds:
            return
        if ds.spec.derived or ds.spec.series is not None:  # sonst ersetzt das FID-Spektrum die Differenz bzw. Serie
            QtWidgets.QMessageBox.information(self, tr("FID"), tr("Differenzen und Pseudo-2D-Serien lassen sich "
                                              "nicht aus der FID neu verarbeiten."))
            return
        try:
            proc = {"WDW": self.wdw.currentIndex(), "GB": self.gb.value(), "SSB": self.ssb.value(),
                    "SI": 1024 * SI_K[self.si.currentIndex() - 1] if self.si.currentIndex() else 0}
            new = core.load(ds.spec.path, from_fid=True, lb=self.lb.value(), proc=proc)
            if not (np.isfinite(new.real).all() and np.any(new.real)):
                raise ValueError("Die FID enthält keine verwertbaren Daten.")
            # Referenzierung: um so viel ist die jetzige Achse gegenüber ihrer Quelle verschoben
            old = ds.spec
            base = core.load(old.path, from_fid=old.from_fid, lb=old.lb, proc=old.proc)
            new.ppm = new.ppm + (old.ppm[0] - base.ppm[0])
        except Exception as e:
            QtWidgets.QMessageBox.warning(self, tr("FID"), tr(str(e)))
            return
        with self._edit("Aus FID neu verarbeitet", spec=True):
            ds.spec = new
            self._reintegrate(ds, rescale=True)
            for p in ds.peaks:  # Lage bleibt, Höhe vom neuen Spektrum
                p.height = float(np.interp(p.ppm, new.ppm[::-1], new.real[::-1]))
            if ds.match and ds.lit_text:
                ds.match = lit.match(new, lit.parse(ds.lit_text))
            self._select(self.list.currentRow())

    # ------------------------------------------------------------ Kommandozeile (TopSpin-Namen)

    def _commands(self) -> dict:
        """Befehl -> (Funktion(arg), Hilfe). Werte setzen die Felder im Tab Verarbeitung."""
        def num(box):
            def f(a):
                if a is None:
                    return f"= {box.value():g}"
                box.setValue(float(a.replace(",", ".")))
                return f"= {box.value():g}"
            return f

        def si(a):
            if a is None:
                return f"= {self.si.currentText()}"
            k = int(float(a.lower().rstrip("k")) * (1 if a.lower().endswith("k") else 1 / 1024))
            if k not in SI_K:
                raise ValueError(f"SI {a}: möglich sind {', '.join(f'{x}k' for x in SI_K)}")
            self.si.setCurrentIndex(SI_K.index(k) + 1)
            return f"= {k}k"

        def wdw(a):
            if a is None:
                return f"= {self.wdw.currentText()}"
            names = [w.lower() for w in core.WINDOWS]
            a = "keine" if a.lower() in ("no", "none") else a.lower()
            if a not in names:
                raise ValueError(f"WDW {a}: möglich sind no, em, gm, sine, qsine, trap")
            self.wdw.setCurrentIndex(names.index(a))
            return f"= {self.wdw.currentText()}"

        def ft(phase):
            def f(_):
                self._reprocess()  # phast dabei schon; ein zweites Autophasen löschte nur das Rückgängig
                return "aus FID verarbeitet" + (" und gephast" if phase else "")
            return f

        def do(fn, text):
            return lambda _: (fn(), text)[1]

        return {
            "lb": (num(self.lb), "Linienverbreiterung in Hz"), "gb": (num(self.gb), "Gauß-Anteil (GM)"),
            "ssb": (num(self.ssb), "Sinus-Verschiebung"), "si": (si, "Spektrumgröße, z. B. si 64k"),
            "wdw": (wdw, "Fensterfunktion: no, em, gm, sine, qsine, trap"),
            "ph0": (num(self.ph0), "Phase 0. Ordnung (°)"), "ph1": (num(self.ph1), "Phase 1. Ordnung (°)"),
            "ef": (ft(False), "Fenster + FT"), "ft": (ft(False), "Fenster + FT"), "em": (ft(False), "Fenster + FT"),
            "efp": (ft(True), "Fenster + FT + Autophase"), "fp": (ft(True), "Fenster + FT + Autophase"),
            "apk": (lambda _: self._autophase(), "automatische Phase"),
            "abs": (do(lambda: self.bl.setChecked(True), "Basislinie korrigiert"), "Basislinienkorrektur"),
            "sref": (do(self._ref_solvent, "auf Lösungsmittel referenziert"), "Referenz auf Lösungsmittel"),
            "pp": (do(self._pick, "Peaks gepickt"), "Peakpicking im sichtbaren Bereich"),
            "int": (do(self._auto_integrals, "Integrale gesetzt"), "automatische Integrale"),
            "mana": (do(self._auto, "Multipletts bestimmt"), "Multiplettanalyse"),
            "sino": (do(self._sino, "S/N im Tab Verarbeitung"), "Signal/Rauschen"),
            ".all": (do(self.vb.autoRange, "ganzes Spektrum"), "ganzes Spektrum zeigen"),
        }

    def run_command(self, text: str) -> str:
        """Führt einen TopSpin-artigen Befehl aus („lb 1“, „efp“, „si 64k“). Unbekannte Namen werden als Parameter
        des Experiments gesucht und angezeigt (nur lesen). Gibt die Rückmeldung als Text zurück."""
        parts = text.strip().split()
        if not parts:
            return ""
        name, arg = parts[0].lower(), (parts[1] if len(parts) > 1 else None)
        cmds = self._commands()
        if name in ("help", "?"):
            return "Befehle: " + ", ".join(sorted(cmds))
        if not self.ds:
            return "Zuerst ein 1D-Spektrum öffnen."
        if name in cmds:
            try:
                return f"{name} {cmds[name][0](arg)}"
            except ValueError as e:
                return str(e)
        hits = [r for r in self._params if r[1].lower() == name]
        m = re.fullmatch(r"([a-z]+)(\d+)", name)
        if not hits and m:  # d1 = D[1], p1 = P[1] wie in TopSpin
            hits = [(f, f"{n}{m[2]}", (re.search(rf"\[{m[2]}\]=(\S+)", v) or [0, "0"])[1])
                    for f, n, v in self._params if n.lower() == m[1] and v.startswith(("[", "–"))]
        if hits:
            return "  ·  ".join(f"{n} = {v} ({f})" for f, n, v in hits)
        return f"Unbekannt: {name} (help zeigt alle Befehle)"

    def _pick(self) -> None:
        if not self.ds:
            return
        lo, hi = self._visible()
        peaks = core.pick_peaks(self.ds.spec, lo, hi, snr=5, min_rel=self.peak_min.value() / 100,
                                psign=self.psign.currentIndex())
        self._set(peaks=core.drop_solvent(self.ds.spec, peaks) if self.no_solvent.isChecked() else peaks)

    def write_pdf(self, path: Path) -> None:
        """Bericht für das aktuelle 1D-Spektrum als PDF (A4): Kopfdaten, Spektrum, Zeile für den Experimentalteil,
        Integrale, Multipletts und Peaks."""
        import html

        from .. import abbildung

        ds = self.ds
        s = ds.spec
        img = abbildung.bild(self.plot.getPlotItem(), 170)
        doc = QtGui.QTextDocument()
        doc.addResource(QtGui.QTextDocument.ResourceType.ImageResource, QtCore.QUrl("spektrum.png"), img)

        def table(head: list[str], rows: list[list[str]]) -> str:
            if not rows:
                return ""
            th = "".join(f"<th align='left'>{html.escape(tr(h))}</th>" for h in head)
            body = "".join("<tr>" + "".join(f"<td>{html.escape(tr(c))}</td>" for c in r) + "</tr>" for r in rows)
            return f"<table border='1' cellspacing='0' cellpadding='3' width='100%'><tr>{th}</tr>{body}</table>"

        top = max((abs(p.height) for p in ds.peaks), default=1.0)
        line = self.report.toPlainText() or self.peak_report.toPlainText()
        frags = self._fragments()
        sres, smsg = self._struct_result(ds)
        parts = [
            f"<h2>{html.escape(ds.name)}</h2>",
            f"<p>{html.escape(s.nucleus)}, {s.mhz:.2f} MHz, {html.escape(s.solvent or tr('Lösungsmittel unbekannt'))}, "
            f"{tr('Pulsprogramm')} {html.escape(s.pulprog)}<br>" + (f"{html.escape(s.title)}<br>" if s.title else "")
            + f"{html.escape(ui.created())}</p>",
            "<p><img src='spektrum.png' width='1000'></p>",
            f"<h3>{tr('Experimentalteil')}</h3><p>{html.escape(line)}</p>" if line else "",
            f"<h3>{tr('Integrale')}</h3>" + table(["von", "bis", "Integral"],
                                         [[f"{hi:.3f}", f"{lo:.3f}", self._int_text(raw)] for lo, hi, raw in ds.integrals])
            if ds.integrals else "",
            f"<h3>{tr('Multipletts')}</h3>" + table(["δ", "Typ", "J (Hz)", "H"], [
                [f"{m.center:.3f}" if m.kind != "m" else f"{m.hi:.2f}–{m.lo:.2f}", m.kind,
                 ", ".join(f"{j:.1f}" for j in m.js), "" if m.nh is None else f"{m.nh:.2f}"] for m in ds.mults])
            if ds.mults else "",
            f"<h3>{tr('Peaks')}</h3>" + table(["δ (ppm)", "rel. Höhe"], [[f"{p.ppm:.4f}", f"{p.height / top:.3f}"]
                                                              for p in ds.peaks[:200]]) if ds.peaks else "",
            f"<h3>{tr('Fragmente')}</h3>" + table(["Fragment", "Signale (δ)", "Beleg"], [
                [f.name, ", ".join(f"{ds.mults[i].center:.2f}" for i in f.mult_indices), f.evidence]
                for f in frags]) if frags else "",
            f"<h3>{tr('Strukturabgleich')}</h3><p>{html.escape(tr(smsg))}</p>" + table(["Umgebung", "erwartet (ppm)", "gemessen", "passt"], [
                [f"{r.env.label} ({r.env.n}{'H' if r.env.nucleus == '1H' else ' C'})", f"{r.env.lo:.1f}–{r.env.hi:.1f}",
                 "—" if r.ppm is None else f"{r.ppm:.2f}",
                 "passt" if r.ok else "passt nicht" if r.ok is False else ""] for r in (sres.rows if sres else [])]) if smsg else "",
        ]
        self.report_html = "".join(parts)  # auch für Tests
        doc.setHtml(self.report_html)
        ui.save_pdf(doc, path)

    def residuals_text(self) -> str:
        """Restlösungsmittel des gewählten 1H-Spektrums (nach „Automatisch auswerten“)."""
        ds = self.ds
        if ds is None or ds.spec.nucleus != "1H" or not getattr(ds, "mults", None):
            return "Zuerst ein 1H-Spektrum wählen und automatisch auswerten."
        mw = None
        if self.smiles.text().strip():
            from ..ms import core as ms
            try:
                mw = ms.average_mass(ms.parse_formula(chem.formula(chem.parse_smiles(self.smiles.text()))))
            except ValueError:
                mw = None
        res = purity.quantify(ds.spec, ds.mults, mw)
        tail = "" if mw or not any(not r.doubtful for r in res) else "\n\nFür Gew.-% das SMILES des Produkts eintragen."
        return purity.report(res) + tail

    def _residuals(self) -> None:
        QtWidgets.QMessageBox.information(self, tr("Restlösungsmittel"), tr(self.residuals_text()))

    def dosy_map_source(self):
        ds = self.ds
        if ds is None or not dosy.is_dosy(ds.spec.path):
            raise ValueError("Kein DOSY-Experiment mit difflist geladen.")
        _, delta, big = dosy.parameters(ds.spec.path)
        return ds.spec, ds.peaks or None, delta, big

    def dosy_rows(self):
        ds = self.ds
        if ds is None or not dosy.is_dosy(ds.spec.path):
            raise ValueError("Kein DOSY-Experiment mit difflist geladen.")
        integral = self.int_table.currentRow()
        peak = self.peak_table.currentRow()
        if 0 <= peak < len(ds.peaks) and self.peak_table.isVisibleTo(self):
            return dosy.spectrum_rows(ds.spec, ds.peaks[peak].ppm)
        if 0 <= integral < len(ds.integrals):
            lo, hi, _ = ds.integrals[integral]
            return dosy.spectrum_rows(ds.spec, lo, hi)
        if 0 <= peak < len(ds.peaks):
            return dosy.spectrum_rows(ds.spec, ds.peaks[peak].ppm)
        if len(ds.integrals) == 1:
            lo, hi, _ = ds.integrals[0]
            return dosy.spectrum_rows(ds.spec, lo, hi)
        raise ValueError("Bitte einen Peak oder Integralbereich auswählen.")

    def _t1(self) -> None:
        s = self.ds.spec if self.ds else None
        if s is None or s.series is None or not relax.is_relaxation(s.path) or not self.ds.integrals:
            QtWidgets.QMessageBox.information(self, tr("T1/T2"), tr("Eine T1- oder T2-Messung (Pseudo-2D mit vdlist bzw. vclist) öffnen und "
                                              "Integralbereiche setzen (z. B. „Automatisch“)."))
            return
        fits = relax.t1_regions(s, [(lo, hi) for lo, hi, _ in self.ds.integrals])
        kind = relax.kind(s.path)
        dlg = QtWidgets.QDialog(self, windowTitle="T1 (Inversion Recovery)" if kind == "T1" else "T2 (CPMG)")
        lay = QtWidgets.QVBoxLayout(dlg)
        head = ["Bereich (ppm)", f"{kind} (s)"] + (["A (Inversion)"] if kind == "T1" else [])
        t = _table(head)
        rows = [[f"{f.hi:.2f}–{f.lo:.2f}", f"{f.t1:.3f}"] + ([f"{f.a:.2f}"] if kind == "T1" else []) for f in fits]
        _fill(t, rows)
        t.setMinimumHeight(160)
        lay.addWidget(t)
        plot = pg.PlotWidget()
        plot.setLabel("bottom", tr("Wartezeit t / s" if kind == "T1" else "Echozeit t / s"))
        plot.setLabel("left", tr("I / I0"))
        plot.addLegend()
        tt = np.linspace(0, float(s.delays.max()), 300)
        for k, f in enumerate(fits):
            c = self.OVERLAY_COLORS[k % len(self.OVERLAY_COLORS)]
            plot.plot(s.delays, f.ints / f.i0, pen=None, symbol="o", symbolBrush=c, name=f"{f.hi:.2f}–{f.lo:.2f}")
            plot.plot(tt, relax.curve(f, tt, kind), pen=pg.mkPen(c))
        lay.addWidget(plot)
        copy = QtWidgets.QPushButton("Tabelle kopieren")
        copy.clicked.connect(lambda: QtWidgets.QApplication.clipboard().setText(
            "\n".join("\t".join(r) for r in [head] + rows)))
        lay.addWidget(copy)
        dlg.resize(650, 550)
        self._t1_dialog = dlg  # nicht modal
        dlg.show()

    def _series(self) -> None:
        if not self.ds or not self.ds.integrals:
            QtWidgets.QMessageBox.information(self, tr("Serie"), tr("Zuerst im aktuellen Spektrum Integralbereiche setzen."))
            return
        nuc = self.ds.spec.nucleus
        sets = [d for d in self.sets if isinstance(d, Dataset) and d.spec.nucleus == nuc]
        regs = [(lo, hi) for lo, hi, _ in self.ds.integrals]
        rows = core.series_table([d.spec for d in sets], regs)
        head = ["Spektrum"] + [f"{hi:.2f}–{lo:.2f}" for lo, hi in regs]
        body = [[d.name] + [f"{x:.3f}" for x in r] for d, r in zip(sets, rows)]
        dlg = QtWidgets.QDialog(self, windowTitle=f"Serie ({nuc}): Integrale relativ zu Bereich 1")
        lay = QtWidgets.QVBoxLayout(dlg)
        t = _table(head)
        _fill(t, body)
        lay.addWidget(t)
        copy = QtWidgets.QPushButton("Tabelle kopieren (für Excel)")
        copy.clicked.connect(lambda: QtWidgets.QApplication.clipboard().setText(
            "\n".join("\t".join(r) for r in [head] + body)))
        lay.addWidget(copy)
        dlg.resize(700, 300)
        self._series_dialog = dlg  # nicht modal, neben den Spektren offen lassen
        dlg.show()

    def _sino(self) -> None:
        if not self.ds:
            return
        lo, hi = self._visible()
        snr, nl, nh = core.sino(self.ds.spec, lo, hi)
        self.snr.setText(tr(f"<b>S/N = {snr:.1f}</b> (Signal {hi:.2f} – {lo:.2f} ppm, Rauschen {nh:.2f} – {nl:.2f} ppm)"))

    def _deconvolve(self) -> None:
        if not self.ds:
            return
        lines, _ = core.deconvolve(self.ds.spec, *self._visible())
        if not lines:
            QtWidgets.QMessageBox.information(self, tr("Linienzerlegung"), tr("Im sichtbaren Bereich keine Signale gefunden."))
            return
        self._set(decon=lines)

    def _ligands(self) -> None:
        from .. import liganden_view

        liganden_view.show(self.window())

    def _peaks_from_topspin(self) -> None:
        if not self.ds:
            return
        peaks = core.read_peaklist(self.ds.spec.path)
        if not peaks:
            QtWidgets.QMessageBox.information(self, tr("Peaks"), tr("Keine TopSpin-Peakliste (pdata/1/peaklist.xml)."))
            return
        self._set(peaks=peaks)

    def _save_peaklist(self) -> None:
        if not self.ds or not self.ds.peaks:
            QtWidgets.QMessageBox.information(self, tr("Peaks"), tr("Zuerst Peaks picken."))
            return
        start = ui.settings().value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Peakliste speichern", str(Path(start) / "peaklist.xml"),
                                                     "TopSpin-Peakliste (*.xml)")
        if f:
            core.write_peaklist(self.ds.spec, self.ds.peaks, Path(f))

    def _save_intrng(self) -> None:
        if not self.ds or not self.ds.integrals:
            QtWidgets.QMessageBox.information(self, tr("Integrale"), tr("Zuerst Integralbereiche setzen."))
            return
        start = ui.settings().value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Integralbereiche speichern", str(Path(start) / "intrng"),
                                                     "TopSpin-Integralbereiche (intrng*)")
        if f:
            core.write_intrng([(lo, hi) for lo, hi, _ in self.ds.integrals], Path(f))

    def _copy_peaks(self) -> None:
        if self.ds:
            QtWidgets.QApplication.clipboard().setText(
                "\n".join(f"{p.ppm:.4f}\t{p.height:.0f}" for p in self.ds.peaks))

    def _remove(self, table: QtWidgets.QTableWidget, items: list) -> None:
        with self._edit("Löschen"):
            for r in sorted({i.row() for i in table.selectedIndexes()}, reverse=True):
                del items[r]
            if self.ds and table is self.int_table:
                self.ds.int_ref = None
            self.redraw()

    def _int_edited(self, item: QtWidgets.QTableWidgetItem) -> None:
        try:
            val = float(item.text().replace(",", "."))
        except ValueError:
            return self.redraw()
        self._calibrate(self.ds.integrals[item.row()][2], val)

    def _mult_edited(self, item: QtWidgets.QTableWidgetItem) -> None:
        if not self.ds or item.column() != 3 or item.row() >= len(self.ds.mults):
            return
        try:
            val = float(item.text().replace(",", "."))
        except ValueError:
            return self.redraw()
        self._calibrate(self.ds.mults[item.row()].integral, val)

    def _auto(self) -> None:
        if not self.ds:
            return
        with self._edit("Multipletts automatisch"):
            self._analyse(self.ds)
            self.redraw()

    def _analyse(self, ds: Dataset) -> None:
        """Multipletts automatisch; eine Kalibrierung von Hand gilt weiter (außer „H aus Integralen“ ist gesetzt).
        Von Hand gesetzte Multipletts bleiben mit ihren Grenzen und ersetzen überlappende automatische."""
        manual = [core.analyse_multiplet(ds.spec, m.lo, m.hi) for m in ds.mults if m.manual]
        ds.mults = [m for m in core.auto_analyse(ds.spec, self.total_h.value() or None)
                    if not any(m.lo <= k.hi and m.hi >= k.lo for k in manual)]
        ds.h_user = bool(self.total_h.value())
        if ds.calibrated and not self.total_h.value():
            for m in ds.mults:
                m.nh = round(m.integral / ds.calibrated, 2)
            ds.h_user = True
        if manual:
            unit = self._unit_of(ds)
            for m in manual:
                m.manual = True
                m.nh = round(m.integral / unit, 2) if unit else None
            ds.mults = sorted(ds.mults + manual, key=lambda m: -m.center)

    def auto_all(self, *_) -> str:
        """Komplettauswertung der Probe des gewählten Experiments: für jedes 1H- und 13C-Spektrum Phase (nur aus FID),
        Basislinie, Referenz, Multipletts+Integrale (1H) bzw. Peaks (13C), dazu Fragmente, Strukturabgleich und
        Bibliothekssuche. Zeigt die Übersicht und gibt sie als Text zurück."""
        _, sets = self._sample_sets()
        todo = [d for d in sets if isinstance(d, Dataset) and d.spec.nucleus in ("1H", "13C")
                and not d.spec.pulprog.lower().startswith(("dept", "apt", "jmod")) and d.spec.series is None]
        todo = sorted({d.spec.nucleus: d for d in reversed(todo)}.values(), key=lambda d: d.spec.nucleus)  # je Kern das erste, 1H vor 13C
        if not todo:
            QtWidgets.QMessageBox.information(self, tr("Alles automatisch"), tr("Zuerst ein 1H- oder 13C-Spektrum öffnen."))
            return ""
        back = self.list.currentRow()
        out = []
        for ds in todo:
            self.list.setCurrentRow(next(i for i, d in enumerate(self.sets) if d is ds))
            s = ds.spec
            if s.from_fid and not s.use_topspin_phase():
                s.autophase()
            s.baseline = True
            s.update()
            old = s.ppm.copy()
            d = core.reference_to_solvent(s)  # verschiebt s.ppm; _shift macht das für die ganze Probe
            s.ppm = old
            if d is not None:
                self._shift(d)
            self._refresh_values()
            if s.nucleus == "1H":
                self._analyse(ds)
                self._auto_integrals()
                line = core.report(s, ds.mults) if ds.mults else ""
                frags = [f"{f.name} ({f.evidence})" for f in self._fragments()]
            else:
                ds.peaks = core.drop_solvent(s, core.pick_peaks(s, snr=8, min_rel=0.02))
                line, frags = core.peak_report(s, ds.peaks), []
            self._assign()  # typische Gruppen je Signal für die Signaltabelle (ruft redraw)
            res, msg = self._struct_result(ds)
            hits = library.search(self.lib_path, s, top=1)
            hint = core.quant_hint(s)
            if s.nucleus == "1H" and ds.mults and self._unit_of(ds):
                spread = [f"{ds.mults[k].center:.2f} ppm {a:.1f}–{c:.1f} H"
                          for k, (a, _, c) in core.bound_variants(s, ds.mults, self._unit_of(ds)).items() if c - a >= 0.3]
                if spread:
                    hint = ((hint + " ") if hint else "") + "Überlagert, H-Zahl hängt an den Grenzen: " + "; ".join(spread) + "."
            out.append(f"{s.nucleus}: {line}" + ("\n" + tr("Fragmente") + f": {'; '.join(map(tr, frags)) or tr('keine eindeutigen erkannt')}" if s.nucleus == "1H" else "")
                       + ("\n" + tr("Hinweis") + f": {tr(hint)}" if hint else "")
                       + ("\n" + tr("Strukturabgleich") + f": {msg}" if msg else "")
                       + ("\n" + tr("Bibliothek") + f": {hits[0]['name']} – {tr(hits[0]['verdict'])}" if hits else ""))
        self.list.setCurrentRow(back)
        self.auto_text = "\n\n".join(out)
        dlg = QtWidgets.QDialog(self)
        dlg.setWindowTitle(tr("Alles automatisch – Übersicht"))
        dlg.resize(700, 400)
        box = QtWidgets.QPlainTextEdit(self.auto_text, readOnly=True)
        QtWidgets.QVBoxLayout(dlg).addWidget(box)
        dlg.show()
        self._auto_dialog = dlg
        return self.auto_text

    def goto(self, target: tuple, spec: core.Spectrum | None = None) -> bool:
        """Zum Signal (Kern, ppm) oder Kreuzpeak (Art, F2, F1) springen, z. B. aus dem Kandidatenvergleich.
        ``spec``: das ausgewertete 1D-Spektrum; ohne es das erste passende der gewählten Probe."""
        _, sets = self._sample_sets()
        if len(target) == 2:
            nuc, x = target
            ds = next((d for d in self.sets if isinstance(d, Dataset) and d.spec is spec), None) or next(
                (d for d in sets if isinstance(d, Dataset) and d.spec.nucleus == nuc), None)
        else:
            kind, f2, f1 = target
            ds = next((d for d in sets if isinstance(d, Dataset2D) and d.spec.kind == kind), None)
        if ds is None:
            return False
        self.list.setCurrentRow(self.sets.index(ds))
        if len(target) == 2:
            w = 0.15 if nuc == "1H" else 3.0
            self.vb.setXRange(x - w, x + w, padding=0)
            self._fit_y()
        else:
            s = ds.spec
            w2, w1 = 0.05 * abs(s.f2[0] - s.f2[-1]), 0.05 * abs(s.f1[0] - s.f1[-1])
            self.panel2d.vb.setRange(xRange=(f2 - w2, f2 + w2), yRange=(f1 - w1, f1 + w1), padding=0)
        return True

    def _sample_sets(self) -> tuple[str, list]:
        row = self.list.currentRow()
        if not 0 <= row < len(self.sets):
            return "", []
        sample = self.sets[row].spec.path.parent
        return sample.name, [d for d in self.sets if d.spec.path.parent == sample]

    def assign_sample(self) -> None:
        name, sets = self._sample_sets()
        if not sets:
            QtWidgets.QMessageBox.information(self, tr("Zuordnung"), tr("Zuerst eine Probe öffnen."))
            return
        one = {}
        for d in sets:
            if isinstance(d, Dataset2D):
                one.setdefault(d.spec.kind, d)
            else:
                pp = d.spec.pulprog.lower()
                key = "dept135" if "dept135" in pp else "dept90" if "dept90" in pp else (
                    "skip" if pp.startswith(("dept", "apt", "jmod")) else d.spec.nucleus)
                one.setdefault(key, d)
        h1 = one.get("1H")
        spec = lambda k: one[k].spec if k in one else None  # noqa: E731
        levels = {id(d.spec): d.level for d in sets if isinstance(d, Dataset2D)}
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        try:
            r = assign2d.assign(spec("1H"), spec("13C"), spec("dept135"), spec("dept90"), spec("HSQC"), spec("HMBC"),
                                spec("COSY"), mults=h1.mults if h1 and h1.mults else None, levels=levels)
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        self._dialog = AssignDialog(self, name, r)  # nicht modal: neben den Spektren offen lassen
        self._dialog.show()

    def _match(self) -> None:
        if not self.ds:
            return
        self.ds.lit_text = self.lit_text.toPlainText()
        sigs = lit.parse(self.ds.lit_text)
        self._set(match=lit.match(self.ds.spec, sigs, self.lit_tol.value()) if sigs else None)
        if not sigs:
            self.verdict.setText(tr("Keine Verschiebungen im Text gefunden."))

    def add_to_library(self, name: str | None = None) -> None:
        """Signale des aktuellen Spektrums (Multipletts bzw. Peakliste) mit Lösungsmittel und SMILES ablegen."""
        text = self.report.toPlainText() or self.peak_report.toPlainText()
        if not self.ds or not text:
            QtWidgets.QMessageBox.information(self, tr("Eigene Bibliothek"), tr("Erst Multipletts bzw. Peaks bestimmen."))
            return
        if name is None:
            name, ok = QtWidgets.QInputDialog.getText(self, "Eigene Bibliothek", "Name:", text=self.ds.spec.path.parent.name)
            if not ok or not name.strip():
                return
        s = self.ds.spec
        library.add_entry(self.lib_path, name.strip(), text, s.nucleus, s.solvent or "", self.smiles.text().strip())
        self.verdict.setText(tr(f"„{name.strip()}“ in der eigenen Bibliothek gespeichert ({self.lib_path})."))

    def library_search(self) -> list[dict]:
        """Aktuelles Spektrum gegen alle Einträge desselben Kerns; Doppelklick lädt den Eintrag als Literaturtext."""
        if not self.ds:
            return []
        hits = library.search(self.lib_path, self.ds.spec)
        if not hits:
            QtWidgets.QMessageBox.information(self, tr("Eigene Bibliothek"), tr(f"Keine {self.ds.spec.nucleus}-Einträge vorhanden."))
            return []
        d = QtWidgets.QDialog(self)
        d.setWindowTitle(tr("Eigene Bibliothek"))
        d.resize(650, 350)
        lay = QtWidgets.QVBoxLayout(d)
        t = _table(["Name", "Bewertung", "Signale", "SMILES"])
        _fill(t, [[h["name"], h["verdict"], f"{h['found']} von {h['total']}", h["smiles"]] for h in hits])
        t.cellDoubleClicked.connect(lambda row, _c: (self.load_entry(hits[row]), d.close()))
        lay.addWidget(t)
        lay.addWidget(QtWidgets.QLabel("Doppelklick: als Literaturtext laden und abgleichen."))
        d.show()
        self._lib_dialog = d
        return hits

    def load_entry(self, entry: dict) -> None:
        self.lit_text.setPlainText(entry["text"])
        self._match()

    def library_import(self, f: str | None = None) -> None:
        if f is None:
            f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Literaturzeilen importieren", "", "Text (*.txt);;Alle (*)")
        if not f:
            return
        n = library.import_text(self.lib_path, Path(f).read_text(encoding="utf-8-sig", errors="replace"))
        self.verdict.setText(tr(f"{n} Einträge in die eigene Bibliothek übernommen."))

    def _assign(self) -> None:
        if not self.ds:
            return
        s = self.ds.spec
        if self.ds.mults:
            xs = [m.center for m in self.ds.mults]
        else:
            peaks = self.ds.peaks or core.pick_peaks(s, snr=8, min_rel=0.02)
            xs = lit._cluster([p.ppm for p in peaks], 0.08 if s.nucleus == "1H" else 0.2)
        self._set(assigned=lit.assign(s, xs), text="Zuordnung")
