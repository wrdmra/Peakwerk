"""NMR-Oberfläche: Aufbau der Seitenleisten und Parameterfelder."""

from __future__ import annotations

from PySide6 import QtCore, QtWidgets

from ..i18n import tr, KeyComboBox
from .. import ui
from . import core
from . import fragments
from .view_basis import SI_K, _fill, _table


class SeitenMixin:
    """Methoden von ``NmrView``; der Zustand liegt dort."""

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
        self.nh_hint = ui.muted("")
        self._rep_h = ui.column(self.report, self.nh_hint, ui.button("Kopieren", lambda: QtWidgets.QApplication.clipboard().setText(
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
                ("Temperaturreihe: Austausch, ppb/K …", lambda: self.window()._tool("vt_dialog"),
                 "Austauschrate und Barriere aus Spektren bei mehreren Temperaturen"),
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
