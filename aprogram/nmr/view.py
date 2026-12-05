"""NMR-Modul: Bruker-Daten öffnen, verarbeiten und auswerten."""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets

from .. import chem
from ..plot import label_font, make_plot, spread, text_px
from . import core
from . import assign2d, core2d, fragments, library, relax, structure
from .assign_view import AssignDialog
from . import literature as lit
from .view2d import Dataset2D, Nmr2DPanel

BLUE, RED, GREEN, GREY = "#1f4e9c", "#c0392b", "#1e8449", "#787774"
# Beschriftung wie MestReNova/TopSpin: gedämpfte Farben, nur zur Unterscheidung
PEAK_C, MULT_C, INT_C, HL_C = "#9f2f2d", "#956400", "#346538", "#1f6c9f"
LEAD_C = "#d9a9a8"  # Führungslinien der Peak-Werte, blass, damit sie das Spektrum nicht überdecken


@dataclass
class Dataset:
    spec: core.Spectrum
    peaks: list[core.Peak] = field(default_factory=list)
    integrals: list[list[float]] = field(default_factory=list)  # [lo, hi, Rohwert]
    int_ref: float | None = None  # Rohwert, der 1 entspricht
    mults: list[core.Multiplet] = field(default_factory=list)
    match: lit.MatchResult | None = None
    assigned: list[tuple[float, list[str]]] = field(default_factory=list)
    h_user: bool = False  # Protonenzahl von Hand gesetzt
    lit_text: str = ""
    decon: list[core.Line] = field(default_factory=list)  # Linienzerlegung
    frag_hl: list[int] = field(default_factory=list)  # Multiplett-Indizes des markierten Fragments

    @property
    def name(self) -> str:
        p = self.spec.path
        if self.spec.derived:
            return f"{self.spec.title}  –  {self.spec.nucleus}"
        return f"{p.parent.name} / {p.name}  –  {self.spec.nucleus}  {self.spec.pulprog}"


SI_K = [8, 16, 32, 64, 128, 256]  # wählbare SI in k-Punkten (Obergrenze wie in core.load: 256k)


def _table(headers: list[str]) -> QtWidgets.QTableWidget:
    t = QtWidgets.QTableWidget(0, len(headers))
    t.setHorizontalHeaderLabels(headers)
    # Der Windows-11-Stil malt Zellen mit Innenrand, den die Breitenmessung nicht kennt → Zahlen wurden zu „0....“;
    # mit Rand im Stylesheet misst Qt ihn mit
    t.setStyleSheet("QTableView::item { padding: 0px 6px; }")
    t.horizontalHeader().setStretchLastSection(True)
    t.verticalHeader().hide()
    t.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
    return t


def _fill(t: QtWidgets.QTableWidget, rows: list[list[str]], editable: set[int] = frozenset()) -> None:
    t.blockSignals(True)
    t.setRowCount(len(rows))
    for r, row in enumerate(rows):
        for c, v in enumerate(row):
            it = QtWidgets.QTableWidgetItem(v)
            if c not in editable:
                it.setFlags(it.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
            t.setItem(r, c, it)
    t.resizeColumnsToContents()
    t.blockSignals(False)


class NmrView(QtWidgets.QWidget):
    title = "NMR"

    def __init__(self) -> None:
        super().__init__()
        self.sets: list[Dataset | Dataset2D] = []
        self.changed = False
        self.ds: Dataset | None = None
        self.lib_path = Path(QtCore.QStandardPaths.writableLocation(
            QtCore.QStandardPaths.StandardLocation.AppDataLocation)) / "nmr_bibliothek.json"
        self._overlay: list[pg.GraphicsObject] = []
        self._ann: list[pg.GraphicsObject] = []  # Beschriftung, nach jedem Zoom in Pixeln neu gesetzt
        self._ann_timer = QtCore.QTimer(self, singleShot=True, interval=0)
        self._ann_timer.timeout.connect(self._annotate)

        # links: geladene Experimente
        self.list = QtWidgets.QListWidget()
        self.list.currentRowChanged.connect(self._select)
        self.list.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.ExtendedSelection)
        self.list.itemSelectionChanged.connect(lambda: self.ds and self.redraw(keep=True))
        self.list.setTextElideMode(QtCore.Qt.TextElideMode.ElideMiddle)
        self.list.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.list.setToolTip("Strg/Umschalt-Klick: mehrere 1D-Spektren gleichen Kerns übereinander zeigen")
        open_btn = QtWidgets.QPushButton("Bruker-Ordner öffnen …")
        open_btn.setProperty("primary", True)
        open_btn.clicked.connect(self.open_dialog)
        left = QtWidgets.QWidget()
        ll = QtWidgets.QVBoxLayout(left)
        ll.setContentsMargins(0, 0, 0, 0)
        ll.addWidget(open_btn)
        ll.addWidget(self.list)
        sample_btn = QtWidgets.QPushButton("Probe zuordnen (1D + 2D) …")
        sample_btn.setToolTip("1H, 13C, DEPT, HSQC, HMBC und COSY der Probe des gewählten Experiments kombinieren")
        sample_btn.clicked.connect(self.assign_sample)
        ll.addWidget(sample_btn)

        # Mitte: Werkzeugleiste und Plot
        self.plot, self.vb = make_plot("δ / ppm")
        self.curve = self.plot.plot([], [], pen=pg.mkPen(BLUE, width=1))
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
            a.setToolTip(tip)
            a.setData(key)
            a.setChecked(key == "zoom")
            self.modes.addAction(a)
        self.modes.triggered.connect(lambda a: self._set_mode(a.data()))
        QtGui.QShortcut(QtGui.QKeySequence("Esc"), self, activated=lambda: self._set_mode("zoom"),
                        context=QtCore.Qt.ShortcutContext.WidgetWithChildrenShortcut)
        bar.addSeparator()
        bar.addAction("Ganzes Spektrum", self.vb.autoRange)
        self.stack = bar.addAction("Gestapelt")
        self.stack.setCheckable(True)
        self.stack.setChecked(True)
        self.stack.setToolTip("Mehrere ausgewählte Spektren versetzt (an) oder direkt übereinander (aus)")
        self.stack.toggled.connect(lambda: self.redraw(keep=True))
        diff = bar.addAction("Differenz", self._difference)
        diff.setToolTip("Aktuelles Spektrum minus das zweite ausgewählte (Strg-Klick), automatisch skaliert – "
                        "z. B. Produkt − Edukt")
        bar.addSeparator()
        allauto = bar.addAction("Alles automatisch", self.auto_all)  # Knopf in der eigenen Leiste (app.py bleibt unberührt)
        allauto.setToolTip("Phase, Basislinie, Referenz, Multipletts, Integrale, Fragmente, Strukturabgleich und "
                           "Bibliothekssuche für 1H und 13C der Probe in einem Schritt")
        # Befehlszeile unter dem Spektrum wie in TopSpin
        self.cmd = QtWidgets.QLineEdit()
        self.cmd.setPlaceholderText("Befehl, z. B. lb 1 · efp · si 64k · help")
        self.cmd.setFixedWidth(300)
        self.cmd.returnPressed.connect(lambda: self.cmd_out.setText(self.run_command(self.cmd.text())) or self.cmd.clear())
        self.cmd_out = QtWidgets.QLabel()
        self.cmd_out.setStyleSheet(f"color:{GREY}")
        cmd_row = QtWidgets.QHBoxLayout()
        cmd_row.addWidget(self.cmd)
        cmd_row.addWidget(self.cmd_out, 1)
        page1d = QtWidgets.QWidget()
        cl = QtWidgets.QVBoxLayout(page1d)
        cl.setContentsMargins(0, 0, 0, 0)
        cl.addWidget(bar)
        cl.addWidget(self.plot)
        cl.addLayout(cmd_row)

        # rechts: Werkzeuge
        self.tabs = QtWidgets.QTabWidget()
        self.tabs.setDocumentMode(True)
        self.tabs.setUsesScrollButtons(False)  # sieben Reiter: Text kürzen statt Pfeile, alle bleiben sichtbar
        self.tabs.setElideMode(QtCore.Qt.TextElideMode.ElideRight)
        self.tabs.addTab(self._proc_tab(), "Verarbeitung")
        self.tabs.addTab(self._peak_tab(), "Peaks")
        self.tabs.addTab(self._int_tab(), "Integrale")
        self.tabs.addTab(self._mult_tab(), "Multipletts")
        self.tabs.addTab(self._lit_tab(), "Literatur")
        self.tabs.addTab(self._assign_tab(), "Zuordnung")
        self.tabs.addTab(self._param_tab(), "Parameter")
        self.cmd.setCompleter(QtWidgets.QCompleter(sorted(self._commands()) + ["help"]))  # braucht die Felder der Tabs
        for t, col, editable in ((self.peak_table, 0, ()), (self.int_table, None, (2,)), (self.mult_table, 0, (3,)),
                                 (self.lit_table, 1, ()), (self.assign_table, 0, ())):
            t.cellDoubleClicked.connect(lambda r, c, t=t, col=col, ed=editable: c not in ed and self._zoom_row(t, r, col))
            t.setToolTip("Doppelklick: zum Signal springen")

        self.panel2d = Nmr2DPanel()
        self.panel2d.reprocessed = self._replace
        self.center = QtWidgets.QStackedWidget()
        self.center.addWidget(page1d)
        self.center.addWidget(self.panel2d.center)
        self.right = QtWidgets.QStackedWidget()
        self.right.addWidget(self.tabs)
        self.right.addWidget(self.panel2d.side)

        split = QtWidgets.QSplitter()
        for w in (left, self.center, self.right):
            split.addWidget(w)
        split.setSizes([240, 840, 480])
        lay = QtWidgets.QHBoxLayout(self)
        lay.addWidget(split)
        self.setEnabled(True)

    def _set_mode(self, mode: str) -> None:
        """Werkzeug wie in TopSpin: Zoom, Integral, Multiplett oder Referenz; Mauszeiger zeigt den Modus."""
        self.vb.mode = mode
        for a in self.modes.actions():
            a.setChecked(a.data() == mode)
        cur = {"zoom": QtCore.Qt.CursorShape.ArrowCursor, "ref": QtCore.Qt.CursorShape.PointingHandCursor}
        self.plot.setCursor(cur.get(mode, QtCore.Qt.CursorShape.SplitHCursor))

    # ------------------------------------------------------------ Tabs

    def _proc_tab(self) -> QtWidgets.QWidget:
        w = QtWidgets.QWidget()
        f = QtWidgets.QFormLayout(w)
        self.info = QtWidgets.QLabel("Kein Spektrum geladen.")
        self.info.setWordWrap(True)
        f.addRow(self.info)
        self.lb = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0, maximum=50, singleStep=0.1, value=0.3)
        self.lb.setMinimum(-50)  # GM braucht LB < 0
        self.wdw = QtWidgets.QComboBox()
        self.wdw.addItems(core.WINDOWS)
        self.gb = QtWidgets.QDoubleSpinBox(decimals=3, minimum=0, maximum=1, singleStep=0.05)
        self.ssb = QtWidgets.QDoubleSpinBox(decimals=1, minimum=0, maximum=64, singleStep=1)
        self.si = QtWidgets.QComboBox()  # Zero-Filling wie TopSpins SI; 0 = doppelte FID-Länge
        self.si.addItems(["automatisch"] + [f"{k}k" for k in SI_K])
        self.si.setToolTip("Spektrumgröße SI (Zero-Filling); automatisch = 2 × Zahl der FID-Punkte")
        refid = QtWidgets.QPushButton("Aus FID neu verarbeiten")
        refid.clicked.connect(self._reprocess)
        f.addRow("Fensterfunktion (WDW)", self.wdw)
        f.addRow("Linienverbreiterung LB (Hz)", self.lb)
        f.addRow("Gauß-Anteil GB (GM)", self.gb)
        f.addRow("Sinus-Verschiebung SSB", self.ssb)
        f.addRow("Größe SI (Zero-Filling)", self.si)
        f.addRow(refid)
        self.ph0 = QtWidgets.QDoubleSpinBox(decimals=1, minimum=-720, maximum=720, singleStep=1, wrapping=False)
        self.ph1 = QtWidgets.QDoubleSpinBox(decimals=1, minimum=-7200, maximum=7200, singleStep=5)
        self.ph0_slider = QtWidgets.QSlider(QtCore.Qt.Orientation.Horizontal, minimum=-1800, maximum=1800)
        self.ph0_slider.valueChanged.connect(lambda v: self.ph0.setValue(v / 10))
        for sb in (self.ph0, self.ph1):
            sb.valueChanged.connect(self._phase_changed)
        f.addRow("Phase 0. Ordnung (°)", self.ph0)
        f.addRow(self.ph0_slider)
        f.addRow("Phase 1. Ordnung (°)", self.ph1)
        hint = QtWidgets.QLabel("Pivot für die 1. Ordnung: größter Peak des Spektrums.")
        hint.setStyleSheet(f"color:{GREY}")
        f.addRow(hint)
        auto = QtWidgets.QPushButton("Automatische Phasenkorrektur")
        auto.clicked.connect(self._autophase)
        f.addRow(auto)
        self.bl = QtWidgets.QCheckBox("Basislinienkorrektur (Polynom)")
        self.bl.toggled.connect(self._baseline)
        f.addRow(self.bl)
        solv = QtWidgets.QPushButton("Auf Lösungsmittelsignal referenzieren")
        solv.clicked.connect(self._ref_solvent)
        f.addRow(solv)
        snr = QtWidgets.QPushButton("Signal/Rauschen im sichtbaren Bereich (sino)")
        snr.clicked.connect(self._sino)
        f.addRow(snr)
        self.snr = QtWidgets.QLabel("")
        self.snr.setWordWrap(True)
        f.addRow(self.snr)
        return w

    def _peak_tab(self) -> QtWidgets.QWidget:
        w = QtWidgets.QWidget()
        v = QtWidgets.QVBoxLayout(w)
        row = QtWidgets.QHBoxLayout()
        self.peak_min = QtWidgets.QDoubleSpinBox(decimals=1, minimum=0.1, maximum=100, value=2.0, suffix=" %")
        self.peak_min.setToolTip("Mindesthöhe relativ zum größten Peak im sichtbaren Bereich")
        self.psign = QtWidgets.QComboBox()
        self.psign.addItems(core.PEAK_SIGNS)
        self.psign.setToolTip("Vorzeichen wie TopSpin PSIGN (DEPT/APT: beide)")
        btn = QtWidgets.QPushButton("Peaks im sichtbaren Bereich picken")
        btn.clicked.connect(self._pick)
        clear = QtWidgets.QPushButton("Löschen")
        clear.clicked.connect(lambda: self._set(peaks=[]))
        row.addWidget(QtWidgets.QLabel("min."))
        row.addWidget(self.peak_min)
        row.addWidget(self.psign)
        row.addWidget(btn)
        row.addWidget(clear)
        v.addLayout(row)
        self.no_solvent = QtWidgets.QCheckBox("Lösungsmittel, Wasser und TMS auslassen")
        self.no_solvent.setChecked(True)
        v.addWidget(self.no_solvent)
        self.peak_table = _table(["δ (ppm)", "Hz", "rel. Höhe", "Breite ½ (Hz)"])
        v.addWidget(self.peak_table)
        row2 = QtWidgets.QHBoxLayout()
        copy = QtWidgets.QPushButton("Peakliste kopieren")
        copy.clicked.connect(self._copy_peaks)
        ts_in = QtWidgets.QPushButton("Aus TopSpin")
        ts_in.setToolTip("Peaks aus pdata/1/peaklist.xml übernehmen")
        ts_in.clicked.connect(self._peaks_from_topspin)
        ts_out = QtWidgets.QPushButton("Als peaklist.xml …")
        ts_out.setToolTip("Peakliste im TopSpin-Format speichern")
        ts_out.clicked.connect(self._save_peaklist)
        for b in (copy, ts_in, ts_out):
            row2.addWidget(b)
        v.addLayout(row2)
        v.addWidget(QtWidgets.QLabel("Für den Experimentalteil (13C, 19F, 31P …):"))
        self.peak_report = QtWidgets.QPlainTextEdit(readOnly=True)
        self.peak_report.setMaximumHeight(80)
        v.addWidget(self.peak_report)
        copy2 = QtWidgets.QPushButton("Kopieren")
        copy2.clicked.connect(lambda: QtWidgets.QApplication.clipboard().setText(self.peak_report.toPlainText()))
        v.addWidget(copy2)
        return w

    def _int_tab(self) -> QtWidgets.QWidget:
        w = QtWidgets.QWidget()
        v = QtWidgets.QVBoxLayout(w)
        v.addWidget(QtWidgets.QLabel("Modus „Integral“ wählen und Bereich im Spektrum ziehen.\n"
                                     "Wert in der Spalte „Integral“ ändern, um darauf zu normieren."))
        self.int_table = _table(["von", "bis", "Integral"])
        self.int_table.itemChanged.connect(self._int_edited)
        v.addWidget(self.int_table)
        row = QtWidgets.QHBoxLayout()
        auto = QtWidgets.QPushButton("Automatisch")
        auto.setToolTip("Alle Signalbereiche integrieren, normiert auf ganze H")
        auto.clicked.connect(lambda: self._auto_integrals())
        topspin = QtWidgets.QPushButton("Aus TopSpin")
        topspin.setToolTip("Integralbereiche aus pdata/1/intrng übernehmen, normiert auf ganze H")
        topspin.clicked.connect(lambda: self._auto_integrals(core.read_intrng(self.ds.spec.path) if self.ds else []))
        row.addWidget(topspin)
        save = QtWidgets.QPushButton("Als intrng …")
        save.setToolTip("Integralbereiche im TopSpin-Format speichern")
        save.clicked.connect(self._save_intrng)
        row.addWidget(save)
        rm = QtWidgets.QPushButton("Ausgewählte entfernen")
        rm.clicked.connect(lambda: self._remove(self.int_table, self.ds.integrals if self.ds else []))
        row.addWidget(auto)
        row.addWidget(rm)
        v.addLayout(row)
        t1 = QtWidgets.QPushButton("T1/T2 aus der Serie (Integralbereiche)")
        t1.setToolTip("T1 (Pseudo-2D mit vdlist): I(t) = I0·(1 − 2A·exp(−t/T1)); "
                      "T2 (CPMG mit vclist): I(t) = I0·exp(−t/T2) – je Integralbereich")
        t1.clicked.connect(self._t1)
        v.addWidget(t1)
        series = QtWidgets.QPushButton("Serie: diese Bereiche in allen Spektren")
        series.setToolTip("Gleiche Integralbereiche in allen 1D-Spektren dieses Kerns, je Spektrum relativ zu Bereich 1")
        series.clicked.connect(self._series)
        v.addWidget(series)
        dbtn = QtWidgets.QPushButton("Linienzerlegung im sichtbaren Bereich")
        dbtn.setToolTip("Wie TopSpin dcon: überlappende Signale als Lorentz/Gauß-Linien anpassen → Fläche je Linie")
        dbtn.clicked.connect(self._deconvolve)
        v.addWidget(dbtn)
        self.decon_table = _table(["δ (ppm)", "Breite (Hz)", "Lorentz", "Integral"])
        self.decon_table.setMaximumHeight(140)
        v.addWidget(self.decon_table)
        v.addWidget(self._qnmr_box())
        return w

    def _qnmr_box(self) -> QtWidgets.QGroupBox:
        """qNMR mit internem Standard: Integral-Nr. aus der Tabelle, H-Zahl, Molmasse, Einwaage."""
        box = QtWidgets.QGroupBox("qNMR (interner Standard)")
        g = QtWidgets.QGridLayout(box)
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
        g.addWidget(QtWidgets.QLabel("Reinheit Standard"), 5, 0)
        g.addWidget(self.q_purity, 5, 2)
        self.q_result = QtWidgets.QLabel("")
        self.q_result.setWordWrap(True)
        g.addWidget(self.q_result, 6, 0, 1, 3)
        return box

    def _qnmr(self) -> None:
        ints = self.ds.integrals if self.ds else []
        q = {k: sb.value() for k, sb in self.q.items()}
        if not (1 <= q["nra"] <= len(ints) and 1 <= q["nrs"] <= len(ints)) or q["nra"] == q["nrs"]:
            self.q_result.setText("Zwei verschiedene Integrale aus der Tabelle wählen (Nr. = Zeile).")
            return
        try:
            p = core.qnmr_content(ints[q["nra"] - 1][2], q["na"], q["mwa"], q["wa"],
                                  ints[q["nrs"] - 1][2], q["ns"], q["mws"], q["ws"], self.q_purity.value())
        except ValueError as e:
            self.q_result.setText(str(e))
            return
        self.q_result.setText(f"<b>Gehalt Analyt: {p:.1f} %</b>")

    def _mult_tab(self) -> QtWidgets.QWidget:
        w = QtWidgets.QWidget()
        v = QtWidgets.QVBoxLayout(w)
        v.addWidget(QtWidgets.QLabel("Modus „Multiplett“ wählen und ein Signal umziehen – oder alles automatisch.\n"
                                     "In der Spalte „H“ eine Protonenzahl eintragen, um zu normieren."))
        row = QtWidgets.QHBoxLayout()
        self.total_h = QtWidgets.QSpinBox(minimum=0, maximum=500, specialValueText="automatisch")
        self.total_h.setToolTip("Gesamtzahl H laut Summenformel (0: aus den Integralen bestimmen)")
        auto = QtWidgets.QPushButton("Automatisch analysieren")
        auto.clicked.connect(self._auto)
        row.addWidget(QtWidgets.QLabel("H gesamt"))
        row.addWidget(self.total_h)
        row.addWidget(auto)
        v.addLayout(row)
        self.mult_table = _table(["δ (ppm)", "Typ", "J (Hz)", "H"])
        self.mult_table.itemChanged.connect(self._mult_edited)
        v.addWidget(self.mult_table)
        rm = QtWidgets.QPushButton("Ausgewählte entfernen")
        rm.clicked.connect(lambda: self._remove(self.mult_table, self.ds.mults if self.ds else []))
        v.addWidget(rm)
        self.sim = QtWidgets.QCheckBox("Simulation 1. Ordnung einblenden (aus δ, J und H der Tabelle)")
        self.sim.toggled.connect(lambda: self.redraw())
        v.addWidget(self.sim)
        self.report = QtWidgets.QPlainTextEdit(readOnly=True)
        self.report.setMaximumHeight(110)
        v.addWidget(QtWidgets.QLabel("Für den Experimentalteil:"))
        v.addWidget(self.report)
        copy = QtWidgets.QPushButton("Kopieren")
        copy.clicked.connect(lambda: QtWidgets.QApplication.clipboard().setText(self.report.toPlainText()))
        v.addWidget(copy)
        return w

    def _lit_tab(self) -> QtWidgets.QWidget:
        w = QtWidgets.QWidget()
        v = QtWidgets.QVBoxLayout(w)
        v.addWidget(QtWidgets.QLabel("Literaturdaten einfügen, z. B.\n"
                                     "δ 7.21 (d, J = 8.1 Hz, 2H), 3.70 (q, J = 7.2 Hz, 1H), …"))
        self.lit_text = QtWidgets.QPlainTextEdit()
        self.lit_text.setMaximumHeight(120)
        v.addWidget(self.lit_text)
        row = QtWidgets.QHBoxLayout()
        self.lit_tol = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0.01, maximum=5, value=0.03, suffix=" ppm")
        row.addWidget(QtWidgets.QLabel("Toleranz"))
        row.addWidget(self.lit_tol)
        btn = QtWidgets.QPushButton("Abgleichen")
        btn.clicked.connect(self._match)
        row.addWidget(btn)
        v.addLayout(row)
        row = QtWidgets.QHBoxLayout()
        for text, fn in [("In Bibliothek aufnehmen", self.add_to_library), ("In Bibliothek suchen", self.library_search),
                         ("Import aus Textdatei …", self.library_import)]:
            b = QtWidgets.QPushButton(text)
            b.clicked.connect(lambda _=False, fn=fn: fn())
            row.addWidget(b)
        v.addLayout(row)
        self.verdict = QtWidgets.QLabel()
        self.verdict.setWordWrap(True)
        v.addWidget(self.verdict)
        self.lit_table = _table(["Literatur", "gefunden bei", "H/C lit.", "H gemessen"])
        v.addWidget(self.lit_table)
        return w

    def _assign_tab(self) -> QtWidgets.QWidget:
        w = QtWidgets.QWidget()
        v = QtWidgets.QVBoxLayout(w)
        v.addWidget(QtWidgets.QLabel("Ordnet Multipletts (sonst gepickte Peaks) typischen Strukturgruppen\n"
                                     "nach ihrer Verschiebung zu. Hinweise, keine Beweise."))
        btn = QtWidgets.QPushButton("Automatisch zuordnen")
        btn.clicked.connect(self._assign)
        v.addWidget(btn)
        self.assign_table = _table(["δ (ppm)", "mögliche Gruppen"])
        v.addWidget(self.assign_table)
        v.addWidget(QtWidgets.QLabel("Fragmente aus Kopplungspartnern (1H-Multipletts; Doppelklick markiert):"))
        self.frag_table = _table(["Fragment", "Signale (δ)", "Beleg"])
        self.frag_table.itemDoubleClicked.connect(self._frag_mark)
        v.addWidget(self.frag_table)
        self._frags: list[fragments.Fragment] = []
        row = QtWidgets.QHBoxLayout()
        row.addWidget(QtWidgets.QLabel("Struktur (SMILES)"))
        self.smiles = QtWidgets.QLineEdit()
        self.smiles.setPlaceholderText("z. B. CC(C)Cc1ccc(cc1)C(C)C(=O)O")
        self.smiles.editingFinished.connect(self._struct)
        row.addWidget(self.smiles)
        v.addLayout(row)
        self.struct_sum = QtWidgets.QLabel()
        self.struct_sum.setWordWrap(True)
        v.addWidget(self.struct_sum)
        self.struct_table = _table(["Umgebung", "erwartet (ppm)", "gemessen", "passt"])
        v.addWidget(self.struct_table)
        return w

    def _param_tab(self) -> QtWidgets.QWidget:
        w = QtWidgets.QWidget()
        v = QtWidgets.QVBoxLayout(w)
        self.param_filter = QtWidgets.QLineEdit()
        self.param_filter.setPlaceholderText("Filter, z. B. NS, SW, P oder procs")
        self.param_filter.setClearButtonEnabled(True)
        self.param_filter.textChanged.connect(self._param_show)
        v.addWidget(self.param_filter)
        self.param_table = _table(["Datei", "Name", "Wert"])
        v.addWidget(self.param_table)
        self._params: list[tuple[str, str, str]] = []
        self._param_path = None
        return w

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
        start = QtCore.QSettings("aprogram", "aprogram").value("last_dir", "")
        d = QtWidgets.QFileDialog.getExistingDirectory(self, "Bruker-Ordner (Probe oder Experiment) wählen", start)
        if d:
            w = self.window()
            (w.open_path if hasattr(w, "open_path") else self.open_path)(Path(d))  # Hauptfenster merkt sich den Ordner

    def open_path(self, path: Path) -> None:
        if core.is_nmr_jcamp(path):
            try:
                self.add(Dataset(core.read_jcamp(path)))
            except Exception as e:
                QtWidgets.QMessageBox.warning(self, "JCAMP-DX", f"{path.name}: {e}")
                return
            self.list.setCurrentRow(len(self.sets) - 1)
            return
        exps = core.experiments(path)
        if not exps:
            QtWidgets.QMessageBox.warning(self, "Nichts gefunden",
                                          f"In {path} wurde kein Bruker-Experiment gefunden (acqus fehlt).")
            return
        errors = []
        for p in exps:
            try:
                if relax.is_relaxation(p):  # Pseudo-2D mit vdlist: T1-Serie, angezeigt als 1D
                    ds = Dataset(relax.load(p))
                else:
                    ds = Dataset2D(core2d.load(p)) if core.is_2d(p) else Dataset(core.load(p))
            except Exception as e:  # ein defektes Experiment soll die anderen nicht blockieren
                errors.append(f"{p.name}: {e}")
                continue
            self.add(ds)
        if errors:
            QtWidgets.QMessageBox.warning(self, "Nicht alle Experimente geladen", "\n".join(errors))
        if self.sets:
            self.list.setCurrentRow(len(self.sets) - len(exps) + len(errors))

    def add(self, ds: Dataset | Dataset2D) -> None:
        self.sets.append(ds)
        self.list.addItem(ds.name)

    def clear(self) -> None:
        self.sets, self.ds = [], None
        self.list.clear()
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
        self.info.setText(f"<b>{s.path.parent.name} / {s.path.name}</b><br>{s.nucleus}, {s.mhz:.2f} MHz, "
                          f"{s.solvent or 'Lösungsmittel unbekannt'}, Pulsprogramm {s.pulprog}<br>"
                          f"Quelle: {'aus FID verarbeitet' if s.from_fid else 'pdata/1 (TopSpin)'}"
                          + (f"<br>{s.title}" if s.title else ""))
        for sb, val in ((self.ph0, s.ph0), (self.ph1, s.ph1)):
            sb.blockSignals(True)
            sb.setValue(val)
            sb.blockSignals(False)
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
            QtWidgets.QMessageBox.information(self, "Differenz", "Genau zwei 1D-Spektren auswählen (Strg-Klick): "
                                              "das aktuelle minus das andere.")
            return
        try:
            spec, _ = core.difference(self.ds.spec, others[0].spec)
        except ValueError as e:
            QtWidgets.QMessageBox.warning(self, "Differenz", str(e))
            return
        self.add(Dataset(spec))
        self.list.setCurrentRow(len(self.sets) - 1)

    def _replace(self, new) -> None:
        row = self.list.currentRow()
        self.sets[row] = new
        self._select(row)

    # ------------------------------------------------------------ Zeichnen

    def redraw(self, autorange: bool = False, keep: bool = False) -> None:
        for it in self._overlay:
            self.plot.removeItem(it)
        self._overlay = []
        ds = self.ds
        if not autorange and not keep:
            self.changed = True  # für die Rückfrage beim Schließen
        if ds is None:
            self.curve.setData([], [])
            return
        s = ds.spec
        self.curve.setData(s.ppm, s.real)
        top = float(s.real.max()) or 1.0
        self._overlays(top)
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
        # hervorgehobene Fragmente und Literaturabgleich: Fläche unter dem Signal, statt Balken über die ganze Höhe
        fills = [((m.lo, m.hi), (31, 108, 159, 70)) for k, m in enumerate(ds.mults) if k in ds.frag_hl]
        if ds.match:
            fills += [((g.lo - 0.01, g.hi + 0.01), (52, 101, 56, 70) if g.found else (159, 47, 45, 70))
                      for g in ds.match.signals]
            for x in ds.match.extra:
                add(pg.InfiniteLine(x, pen=pg.mkPen(PEAK_C, style=QtCore.Qt.PenStyle.DashLine)))
        for (a, b), c in fills:
            sl = s.window(a, b)
            add(pg.PlotDataItem(s.ppm[sl], s.real[sl], fillLevel=0, brush=c, pen=pg.mkPen(None)))
        self._ann_timer.start()
        self._tables()

    PEAK_H, MULT_H, INT_H = 60, 40, 36  # Höhe der Beschriftungszeilen in Pixeln

    def _strips(self) -> tuple[int, int]:
        """Platz oben (Peak- und Multiplettzeile) und unten (Integralzeile) in Pixeln."""
        ds = self.ds
        top = 10 + (self.PEAK_H if ds and ds.peaks else 0) + (self.MULT_H if ds and ds.mults else 0)
        return top, 6 + (self.INT_H if ds and (ds.integrals or ds.mults) else 0)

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

        row = y1 - 4 * py
        if ds.peaks:
            vis = sorted((p for p in ds.peaks if lo <= p.ppm <= hi), key=lambda p: -p.ppm)
            room = int((hi - lo) / px / 12)
            if len(vis) > room:  # zu viele: die höchsten beschriften
                keep = set(id(p) for p in sorted(vis, key=lambda p: -abs(p.height))[:room])
                vis = [p for p in vis if id(p) in keep]
            foot = row - 44 * py  # Unterkante der senkrechten Werte
            # die Multiplettzeile darunter bleibt frei: Führungslinie dort unterbrochen
            gap_top, gap_bot = row - self.PEAK_H * py, row - (self.PEAK_H + self.MULT_H) * py
            for p, x in zip(vis, place([p.ppm for p in vis], 12)):
                text(f"{p.ppm:.{3 if s.nucleus == '1H' else 1}f}", PEAK_C, x, row, (1, 0.5), 90)
                knee = foot - 12 * py
                end = p.height + 3 * py if 0 < p.height < knee else knee
                if not ds.mults or end >= gap_top:
                    line(LEAD_C, [x, x, p.ppm, p.ppm], [foot, foot - 4 * py, knee, end])
                    continue
                line(LEAD_C, [x, x, p.ppm, p.ppm], [foot, foot - 4 * py, knee, gap_top])
                if end < gap_bot:
                    line(LEAD_C, [p.ppm, p.ppm], [gap_bot, end])
            row -= self.PEAK_H * py
        if ds.mults:
            names: dict[int, list[str]] = {}
            for f in self._fragments():
                for i in f.mult_indices:
                    names.setdefault(i, []).append(f.name)
            ks = sorted((k for k in range(len(ds.mults)) if ds.mults[k].lo <= hi and ds.mults[k].hi >= lo),
                        key=lambda k: -ds.mults[k].center)
            labels = [f"{ds.mults[k].center:.2f} {ds.mults[k].kind}" + "".join(f"\n{n}" for n in names.get(k, []))
                      for k in ks]
            gap = 10 + max((text_px(t) for t in labels), default=20)
            if len(ks) * gap > 0.8 * (hi - lo) / px:  # zu eng: Fragmentnamen erst beim Hineinzoomen zeigen
                labels = [t.split("\n")[0] for t in labels]
                gap = 10 + max((text_px(t) for t in labels), default=20)
            ybr = row - (self.MULT_H - 6) * py
            for k, t, x in zip(ks, labels, place([ds.mults[k].center for k in ks], gap)):
                m, c = ds.mults[k], HL_C if k in ds.frag_hl else MULT_C
                text(t, c, x, row, (0.5, 0))
                bracket(c, m.lo, m.hi, ybr, False)
                tb = row - (14 * (1 + t.count("\n")) + 1) * py
                if abs(x - m.center) > 3 * px and tb > ybr:
                    line(c, [x, m.center], [tb, ybr])
        regs = ([(lo_, hi_, self._int_text(raw)) for lo_, hi_, raw in ds.integrals] if ds.integrals else
                [(m.lo, m.hi, f"{m.nh:.1f} H" if m.nh is not None else "") for m in ds.mults])
        regs = sorted((r for r in regs if r[0] <= hi and r[1] >= lo), key=lambda r: -(r[0] + r[1]))
        if regs:
            ybr = y0 + (self.INT_H - 2) * py
            gap = 10 + max(text_px(r[2]) for r in regs)
            for (a, b, t), x in zip(regs, place([(r[0] + r[1]) / 2 for r in regs], gap)):
                bracket(INT_C, a, b, ybr, True)
                text(t, INT_C, x, ybr - 3 * py, (0.5, 0))
                if abs(x - (a + b) / 2) > 3 * px:
                    line(INT_C, [x, (a + b) / 2], [ybr - 3 * py, ybr])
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
                txt = table.item(row, col).text().replace("–", "-")
                xs = [float(x) for x in txt.split("-") if x.strip() and x.strip() != "—"]
                lo, hi = min(xs), max(xs)
        except (ValueError, AttributeError):
            return
        w = 0.15 if self.ds.spec.nucleus == "1H" else 3.0
        self.vb.setXRange(lo - w, hi + w, padding=0)
        self._fit_y()

    def _auto_integrals(self, regs: list[tuple[float, float]] | None = None) -> None:
        if not self.ds:
            return
        if regs is not None and not regs:
            QtWidgets.QMessageBox.information(self, "Integrale", "Keine TopSpin-Integralbereiche (pdata/1/intrng).")
            return
        regs = regs or core.signal_regions(self.ds.spec)
        ints = [[lo, hi, core.integrate(self.ds.spec, lo, hi)] for lo, hi in regs]
        self.ds.integrals = ints
        self.ds.int_ref = core.proton_unit([r[2] for r in ints], self.total_h.value() or None) if ints else None
        self.redraw()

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
            ds.int_ref = ds.integrals[0][2]
        _fill(self.int_table, [[f"{hi:.3f}", f"{lo:.3f}", self._int_text(raw)] for lo, hi, raw in ds.integrals], {2})
        self._qnmr()
        _fill(self.decon_table, [[f"{l.ppm:.4f}", f"{l.fwhm_hz:.2f}", f"{l.eta:.2f}", self._int_text(l.area)]
                                 for l in ds.decon])
        _fill(self.mult_table, [[f"{m.center:.3f}" if m.kind != "m" else f"{m.hi:.2f}–{m.lo:.2f}", m.kind,
                                 ", ".join(f"{j:.1f}" for j in m.js), "" if m.nh is None else f"{m.nh:.2f}"]
                                for m in ds.mults], {3})
        self.report.setPlainText(core.report(s, ds.mults) if ds.mults else "")
        if ds.match:
            r = ds.match
            color = GREEN if r.verdict.startswith("Verbindung") else ("#b9770e" if r.verdict.startswith("Wahr") else RED)
            self.verdict.setText(f"<b style='color:{color};font-size:14px'>{r.verdict}</b><br>{r.detail}")
            _fill(self.lit_table, [[sg.label(), f"{sg.found_ppm:.3f}" if sg.found_ppm is not None else "—",
                                    f"{sg.n:g}" if sg.n else "", f"{sg.measured_n:.2f}" if sg.measured_n else ""]
                                   for sg in r.signals])
            for row, sg in enumerate(r.signals):
                self.lit_table.item(row, 0).setBackground(QtGui.QColor("#d5f5e3" if sg.found else "#fadbd8"))
        else:
            self.verdict.setText("")
            _fill(self.lit_table, [])
        _fill(self.assign_table, [[f"{x:.2f}", "; ".join(g) or "—"] for x, g in ds.assigned])
        self._frags = self._fragments()
        _fill(self.frag_table, [[f.name, ", ".join(f"{ds.mults[i].center:.2f}" for i in f.mult_indices), f.evidence]
                                for f in self._frags])
        self._struct()

    def _struct(self) -> None:
        """Strukturabgleich des aktuellen 1H- bzw. 13C-Spektrums mit dem SMILES-Feld."""
        res, msg = self._struct_result(self.ds)
        self.struct_sum.setText(msg)
        rows = []
        for r in (res.rows if res else []):
            e = r.env
            rows.append([f"{e.label} ({e.n}{'H' if e.nucleus == '1H' else ' C'})", f"{e.lo:.1f}–{e.hi:.1f}",
                         "—" if r.ppm is None else f"{r.ppm:.2f}" + ("" if r.nh is None else f" ({r.nh:.1f} H)"),
                         ("passt" if r.ok else "passt nicht" if r.ok is False else "") + (f" {r.note}" if r.note else "")])
        _fill(self.struct_table, rows)
        for k, r in enumerate(res.rows if res else []):
            if r.ok is not None:
                self.struct_table.item(k, 3).setBackground(QtGui.QColor("#d5f5e3" if r.ok else "#fadbd8"))

    def _struct_result(self, ds: Dataset | None) -> tuple[structure.Result | None, str]:
        """Strukturabgleich von ``ds`` mit dem SMILES-Feld: (Ergebnis, Kurztext)."""
        text = self.smiles.text().strip()
        res, msg = None, ""
        if text and ds:
            try:
                mol = chem.parse_smiles(text)
                if ds.spec.nucleus == "1H":
                    res = structure.match_h(mol, ds.mults)
                elif ds.spec.nucleus == "13C":
                    res = structure.match_c(mol, [p.ppm for p in core.drop_solvent(ds.spec, ds.peaks)])
                else:
                    msg = "Strukturabgleich nur für 1H und 13C."
                if res:
                    msg = f"{chem.formula(mol)}, DBE {chem.dbe(mol):g}. {res.summary()}"
            except ValueError as e:
                msg = str(e)
        return res, msg

    def _fragments(self) -> list[fragments.Fragment]:
        ds = self.ds
        return fragments.find_fragments(ds.mults, ds.spec) if ds and ds.spec.nucleus == "1H" else []

    def _frag_mark(self, item: QtWidgets.QTableWidgetItem) -> None:
        if self.ds and item.row() < len(self._frags):
            self.ds.frag_hl = list(self._frags[item.row()].mult_indices)
            self.redraw()

    def _set(self, **kw) -> None:
        if self.ds:
            for k, v in kw.items():
                setattr(self.ds, k, v)
            self.redraw()

    # ------------------------------------------------------------ Aktionen

    def _visible(self) -> tuple[float, float]:
        (a, b), _ = self.vb.viewRange()
        return min(a, b), max(a, b)

    def _range(self, lo: float, hi: float) -> None:
        if not self.ds:
            return
        if self.vb.mode == "integral":
            self.ds.integrals.append([lo, hi, core.integrate(self.ds.spec, lo, hi)])
            self.ds.integrals.sort(key=lambda r: -r[0])
        elif self.vb.mode == "mult":
            m = core.analyse_multiplet(self.ds.spec, lo, hi)
            self.ds.mults.append(m)
            ref = next((x for x in self.ds.mults if x.nh), None) if self.ds.h_user else None
            if ref:
                m.nh = round(m.integral / ref.integral * ref.nh, 2)
            else:  # bis der Nutzer eine Zahl einträgt: kleinstes Multiplett = 1 H
                core.normalise(self.ds.mults, min(self.ds.mults, key=lambda x: x.integral), 1)
            self.ds.mults.sort(key=lambda x: -x.center)
        self.redraw()

    def _click(self, x: float) -> None:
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
                ds.match, ds.assigned = None, []
                n += 1
        self.window().statusBar().showMessage(
            f"Referenz um {d:+.4f} ppm verschoben ({n} Spektren der Probe mit {nuc})", 6000) \
            if isinstance(self.window(), QtWidgets.QMainWindow) else None
        self.redraw()

    def _ref_solvent(self) -> None:
        if not self.ds:
            return
        s = self.ds.spec
        old = s.ppm.copy()
        d = core.reference_to_solvent(s)
        s.ppm = old
        if d is None:
            QtWidgets.QMessageBox.information(self, "Referenz", "Lösungsmittel unbekannt oder kein Signal gefunden.")
            return
        self._shift(d)

    def _phase_changed(self) -> None:
        if not self.ds:
            return
        s = self.ds.spec
        s.ph0, s.ph1 = self.ph0.value(), self.ph1.value()
        self.ph0_slider.blockSignals(True)
        self.ph0_slider.setValue(int(round(self.ph0.value() * 10)) if abs(self.ph0.value()) <= 180 else 0)
        self.ph0_slider.blockSignals(False)
        s.update()
        self._refresh_values()

    def _autophase(self) -> None:
        if self.ds:
            self.ds.spec.autophase()
            self._select(self.list.currentRow())
            self._refresh_values()

    def _baseline(self, on: bool) -> None:
        if self.ds:
            self.ds.spec.baseline = on
            self.ds.spec.update()
            self._refresh_values()

    def _refresh_values(self) -> None:
        """Nach Phase/Basislinie: Integrale neu berechnen, Kurve neu zeichnen."""
        ds = self.ds
        for r in ds.integrals:
            r[2] = core.integrate(ds.spec, r[0], r[1])
        if ds.integrals:
            ds.int_ref = None
        for m in ds.mults:
            m.integral = core.integrate(ds.spec, m.lo, m.hi)
        self.redraw()

    def _reprocess(self) -> None:
        ds = self.ds
        if not ds:
            return
        try:
            proc = {"WDW": self.wdw.currentIndex(), "GB": self.gb.value(), "SSB": self.ssb.value(),
                    "SI": 1024 * SI_K[self.si.currentIndex() - 1] if self.si.currentIndex() else 0}
            new = core.load(ds.spec.path, from_fid=True, lb=self.lb.value(), proc=proc)
        except Exception as e:
            QtWidgets.QMessageBox.warning(self, "FID", str(e))
            return
        self._replace(Dataset(new))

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
                self._reprocess()
                if phase:
                    self._autophase()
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
            "apk": (do(self._autophase, "automatisch gephast"), "automatische Phase"),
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
        import datetime
        import html

        import pyqtgraph.exporters as ex

        ds = self.ds
        s = ds.spec
        e = ex.ImageExporter(self.plot.getPlotItem())
        e.parameters()["width"] = 1800
        img = e.export(toBytes=True)
        doc = QtGui.QTextDocument()
        doc.addResource(QtGui.QTextDocument.ResourceType.ImageResource, QtCore.QUrl("spektrum.png"), img)

        def table(head: list[str], rows: list[list[str]]) -> str:
            if not rows:
                return ""
            th = "".join(f"<th align='left'>{html.escape(h)}</th>" for h in head)
            tr = "".join("<tr>" + "".join(f"<td>{html.escape(c)}</td>" for c in r) + "</tr>" for r in rows)
            return f"<table border='1' cellspacing='0' cellpadding='3' width='100%'><tr>{th}</tr>{tr}</table>"

        top = max((abs(p.height) for p in ds.peaks), default=1.0)
        line = self.report.toPlainText() or self.peak_report.toPlainText()
        frags = self._fragments()
        sres, smsg = self._struct_result(ds)
        parts = [
            f"<h2>{html.escape(ds.name)}</h2>",
            f"<p>{html.escape(s.nucleus)}, {s.mhz:.2f} MHz, {html.escape(s.solvent or 'Lösungsmittel unbekannt')}, "
            f"Pulsprogramm {html.escape(s.pulprog)}<br>" + (f"{html.escape(s.title)}<br>" if s.title else "")
            + f"Erstellt {datetime.datetime.now():%d.%m.%Y %H:%M} mit aprogram</p>",
            "<p><img src='spektrum.png' width='1000'></p>",
            f"<h3>Experimentalteil</h3><p>{html.escape(line)}</p>" if line else "",
            "<h3>Integrale</h3>" + table(["von", "bis", "Integral"],
                                         [[f"{hi:.3f}", f"{lo:.3f}", self._int_text(raw)] for lo, hi, raw in ds.integrals])
            if ds.integrals else "",
            "<h3>Multipletts</h3>" + table(["δ", "Typ", "J (Hz)", "H"], [
                [f"{m.center:.3f}" if m.kind != "m" else f"{m.hi:.2f}–{m.lo:.2f}", m.kind,
                 ", ".join(f"{j:.1f}" for j in m.js), "" if m.nh is None else f"{m.nh:.2f}"] for m in ds.mults])
            if ds.mults else "",
            "<h3>Peaks</h3>" + table(["δ (ppm)", "rel. Höhe"], [[f"{p.ppm:.4f}", f"{p.height / top:.3f}"]
                                                              for p in ds.peaks[:200]]) if ds.peaks else "",
            "<h3>Fragmente</h3>" + table(["Fragment", "Signale (δ)", "Beleg"], [
                [f.name, ", ".join(f"{ds.mults[i].center:.2f}" for i in f.mult_indices), f.evidence]
                for f in frags]) if frags else "",
            f"<h3>Strukturabgleich</h3><p>{html.escape(smsg)}</p>" + table(["Umgebung", "erwartet (ppm)", "gemessen", "passt"], [
                [f"{r.env.label} ({r.env.n}{'H' if r.env.nucleus == '1H' else ' C'})", f"{r.env.lo:.1f}–{r.env.hi:.1f}",
                 "—" if r.ppm is None else f"{r.ppm:.2f}",
                 "passt" if r.ok else "passt nicht" if r.ok is False else ""] for r in (sres.rows if sres else [])]) if smsg else "",
        ]
        self.report_html = "".join(parts)  # auch für Tests
        doc.setHtml(self.report_html)
        w = QtGui.QPdfWriter(str(path))
        w.setPageSize(QtGui.QPageSize(QtGui.QPageSize.PageSizeId.A4))
        w.setResolution(150)
        w.setPageMargins(QtCore.QMarginsF(15, 15, 15, 15), QtGui.QPageLayout.Unit.Millimeter)
        doc.setPageSize(QtCore.QSizeF(w.width(), w.height()))  # sonst wird die Seite winzig skaliert
        doc.print_(w)

    def _t1(self) -> None:
        s = self.ds.spec if self.ds else None
        if s is None or s.series is None or not self.ds.integrals:
            QtWidgets.QMessageBox.information(self, "T1/T2", "Eine T1- oder T2-Messung (Pseudo-2D mit vdlist bzw. vclist) öffnen und "
                                              "Integralbereiche setzen (z. B. „Automatisch“).")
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
        plot.setLabel("bottom", "Wartezeit t / s" if kind == "T1" else "Echozeit t / s")
        plot.setLabel("left", "I / I0")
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
            QtWidgets.QMessageBox.information(self, "Serie", "Zuerst im aktuellen Spektrum Integralbereiche setzen.")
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
        self.snr.setText(f"<b>S/N = {snr:.1f}</b> (Signal {hi:.2f} – {lo:.2f} ppm, Rauschen {nh:.2f} – {nl:.2f} ppm)")

    def _deconvolve(self) -> None:
        if not self.ds:
            return
        lines, _ = core.deconvolve(self.ds.spec, *self._visible())
        if not lines:
            QtWidgets.QMessageBox.information(self, "Linienzerlegung", "Im sichtbaren Bereich keine Signale gefunden.")
            return
        self._set(decon=lines)

    def _peaks_from_topspin(self) -> None:
        if not self.ds:
            return
        peaks = core.read_peaklist(self.ds.spec.path)
        if not peaks:
            QtWidgets.QMessageBox.information(self, "Peaks", "Keine TopSpin-Peakliste (pdata/1/peaklist.xml).")
            return
        self._set(peaks=peaks)

    def _save_peaklist(self) -> None:
        if not self.ds or not self.ds.peaks:
            QtWidgets.QMessageBox.information(self, "Peaks", "Zuerst Peaks picken.")
            return
        start = QtCore.QSettings("aprogram", "aprogram").value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Peakliste speichern", str(Path(start) / "peaklist.xml"),
                                                     "TopSpin-Peakliste (*.xml)")
        if f:
            core.write_peaklist(self.ds.spec, self.ds.peaks, Path(f))

    def _save_intrng(self) -> None:
        if not self.ds or not self.ds.integrals:
            QtWidgets.QMessageBox.information(self, "Integrale", "Zuerst Integralbereiche setzen.")
            return
        start = QtCore.QSettings("aprogram", "aprogram").value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Integralbereiche speichern", str(Path(start) / "intrng"),
                                                     "TopSpin-Integralbereiche (intrng*)")
        if f:
            core.write_intrng([(lo, hi) for lo, hi, _ in self.ds.integrals], Path(f))

    def _copy_peaks(self) -> None:
        if self.ds:
            QtWidgets.QApplication.clipboard().setText(
                "\n".join(f"{p.ppm:.4f}\t{p.height:.0f}" for p in self.ds.peaks))

    def _remove(self, table: QtWidgets.QTableWidget, items: list) -> None:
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
        raw = self.ds.integrals[item.row()][2]
        if val > 0:
            self.ds.int_ref = raw / val
        self.redraw()

    def _mult_edited(self, item: QtWidgets.QTableWidgetItem) -> None:
        try:
            val = float(item.text().replace(",", "."))
        except ValueError:
            return self.redraw()
        core.normalise(self.ds.mults, self.ds.mults[item.row()], val)
        self.ds.h_user = True
        self.redraw()

    def _auto(self) -> None:
        if not self.ds:
            return
        ms = core.auto_analyse(self.ds.spec, self.total_h.value() or None)
        self.ds.h_user = bool(self.total_h.value())
        self._set(mults=ms)

    def auto_all(self, *_) -> str:
        """Komplettauswertung der Probe des gewählten Experiments: für jedes 1H- und 13C-Spektrum Phase (nur aus FID),
        Basislinie, Referenz, Multipletts+Integrale (1H) bzw. Peaks (13C), dazu Fragmente, Strukturabgleich und
        Bibliothekssuche. Zeigt die Übersicht und gibt sie als Text zurück."""
        _, sets = self._sample_sets()
        todo = [d for d in sets if isinstance(d, Dataset) and d.spec.nucleus in ("1H", "13C")
                and not d.spec.pulprog.lower().startswith(("dept", "apt", "jmod")) and d.spec.series is None]
        todo = sorted({d.spec.nucleus: d for d in reversed(todo)}.values(), key=lambda d: d.spec.nucleus)  # je Kern das erste, 1H vor 13C
        if not todo:
            QtWidgets.QMessageBox.information(self, "Alles automatisch", "Zuerst ein 1H- oder 13C-Spektrum öffnen.")
            return ""
        back = self.list.currentRow()
        out = []
        for ds in todo:
            self.list.setCurrentRow(next(i for i, d in enumerate(self.sets) if d is ds))
            s = ds.spec
            if s.from_fid:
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
                ds.mults, ds.h_user = core.auto_analyse(s, self.total_h.value() or None), bool(self.total_h.value())
                self._auto_integrals()
                line = core.report(s, ds.mults) if ds.mults else ""
                frags = [f"{f.name} ({f.evidence})" for f in self._fragments()]
            else:
                ds.peaks = core.drop_solvent(s, core.pick_peaks(s, snr=8, min_rel=0.02))
                line, frags = core.peak_report(s, ds.peaks), []
            self.redraw()
            res, msg = self._struct_result(ds)
            hits = library.search(self.lib_path, s, top=1)
            out.append(f"{s.nucleus}: {line}" + (f"\nFragmente: {'; '.join(frags)}" if s.nucleus == "1H" else "")
                       + (f"\nStrukturabgleich: {msg}" if msg else "")
                       + (f"\nBibliothek: {hits[0]['name']} – {hits[0]['verdict']}" if hits else ""))
        self.list.setCurrentRow(back)
        self.auto_text = "\n\n".join(out)
        dlg = QtWidgets.QDialog(self)
        dlg.setWindowTitle("Alles automatisch – Übersicht")
        dlg.resize(700, 400)
        box = QtWidgets.QPlainTextEdit(self.auto_text, readOnly=True)
        QtWidgets.QVBoxLayout(dlg).addWidget(box)
        dlg.show()
        self._auto_dialog = dlg
        return self.auto_text

    def _sample_sets(self) -> tuple[str, list]:
        row = self.list.currentRow()
        if not 0 <= row < len(self.sets):
            return "", []
        sample = self.sets[row].spec.path.parent
        return sample.name, [d for d in self.sets if d.spec.path.parent == sample]

    def assign_sample(self) -> None:
        name, sets = self._sample_sets()
        if not sets:
            QtWidgets.QMessageBox.information(self, "Zuordnung", "Zuerst eine Probe öffnen.")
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
            self.verdict.setText("Keine Verschiebungen im Text gefunden.")

    def add_to_library(self, name: str | None = None) -> None:
        """Signale des aktuellen Spektrums (Multipletts bzw. Peakliste) mit Lösungsmittel und SMILES ablegen."""
        text = self.report.toPlainText() or self.peak_report.toPlainText()
        if not self.ds or not text:
            QtWidgets.QMessageBox.information(self, "Eigene Bibliothek", "Erst Multipletts bzw. Peaks bestimmen.")
            return
        if name is None:
            name, ok = QtWidgets.QInputDialog.getText(self, "Eigene Bibliothek", "Name:", text=self.ds.spec.path.parent.name)
            if not ok or not name.strip():
                return
        s = self.ds.spec
        library.add_entry(self.lib_path, name.strip(), text, s.nucleus, s.solvent or "", self.smiles.text().strip())
        self.verdict.setText(f"„{name.strip()}“ in der eigenen Bibliothek gespeichert ({self.lib_path}).")

    def library_search(self) -> list[dict]:
        """Aktuelles Spektrum gegen alle Einträge desselben Kerns; Doppelklick lädt den Eintrag als Literaturtext."""
        if not self.ds:
            return []
        hits = library.search(self.lib_path, self.ds.spec)
        if not hits:
            QtWidgets.QMessageBox.information(self, "Eigene Bibliothek", f"Keine {self.ds.spec.nucleus}-Einträge vorhanden.")
            return []
        d = QtWidgets.QDialog(self)
        d.setWindowTitle("Eigene Bibliothek")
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
        n = library.import_text(self.lib_path, Path(f).read_text(encoding="utf-8"))
        self.verdict.setText(f"{n} Einträge in die eigene Bibliothek übernommen.")

    def _assign(self) -> None:
        if not self.ds:
            return
        s = self.ds.spec
        if self.ds.mults:
            xs = [m.center for m in self.ds.mults]
        else:
            peaks = self.ds.peaks or core.pick_peaks(s, snr=8, min_rel=0.02)
            xs = lit._cluster([p.ppm for p in peaks], 0.08 if s.nucleus == "1H" else 0.2)
        self._set(assigned=lit.assign(s, xs))
