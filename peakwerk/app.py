"""Hauptfenster. Neue Analysemethoden: Widget mit ``title`` und ``open_path`` schreiben und in MODULES eintragen."""

from __future__ import annotations

from .i18n import tr, KeyComboBox

import json
import os
import sys
import uuid
from contextlib import contextmanager
from pathlib import Path

from PySide6 import QtCore, QtGui, QtWidgets

from . import __version__, characterisation, crosscheck, display, history, i18n, probe, series, session, style, tabelle
from . import ui
from .migration import migrate_from_aprogram
from .ui import row as ui_row
from .ir.view import IrView
from .ms.view import MsView
from .uv.view import UvView
from .chrom.view import ChromView
from .thermal.view import ThermalView
from .xrd.view import XrdView
from .pl.view import PlView
from .cv.view import CvView
from .decay.view import DecayView
from .epr.view import EprView
from .raman.view import RamanView
from .cd.view import CdView
from .cif.view import CifView
from .dls.view import DlsView
from .dc.view import DcView
from .mol.view import MolView
from .nmr import core
from .nmr.view import NmrView
from .plot import SpectrumPlot

MODULES = [NmrView, IrView, MsView, UvView, ChromView, ThermalView, XrdView, PlView, CvView, DecayView, EprView, RamanView, CdView, CifView, DlsView, DcView, MolView]
# Seitenleiste: Gruppe, Pastellfarbe (Hintergrund, Schrift), je Methode Kürzel und Kurzbeschreibung
NAV = [
    ("Struktur", ("#e1f3fe", "#1f6c9f"), [(MolView, "MOL", "Struktur aus SMILES, CAS, Name oder PubChem-CID"),
                                          (NmrView, "NMR", "Bruker-Daten und JCAMP, 1D und 2D, Zuordnung"),
                                          (IrView, "IR", "Banden, funktionelle Gruppen, Bibliothekssuche"),
                                          (MsView, "MS", "Summenformel, Isotopenmuster, HRMS"),
                                          (RamanView, "RA", "Banden, Kohlenstoffmaterialien, IR-Vergleich")]),
    ("Optik", ("#fbf3db", "#956400"), [(UvView, "UV", "λmax, ε, optische Bandlücke"),
                                       (PlView, "PL", "Emission, Quantenausbeute, Farbe, Anregung"),
                                       (DecayView, "τ", "Abklingkurven, Rekonvolution, Stern-Volmer"),
                                       (CdView, "CD", "Δε, Cotton-Effekte, Dissymmetriefaktor"),
                                       (DlsView, "DLS", "Partikelgröße, Größenverteilung, Z-Average, PDI")]),
    ("Trennung & Thermik", ("#edf3ec", "#346538"), [(ChromView, "LC", "Peaks, Reinheit, Auflösung"),
                                                    (DcView, "DC", "Laufmittelstärke und alternative Gemische"),
                                                    (ThermalView, "TG", "Massenverlust, Stufen, DSC-Signale")]),
    ("Festkörper", ("#fdebec", "#9f2f2d"), [(XrdView, "XR", "Reflexe, Kristallitgröße, Referenzvergleich"),
                                            (CifView, "CIF", "CIF oder SHELX .res: Strukturbild, Geometrie, Pulverdiagramm")]),
    ("Elektrochemie & Magnetik", ("#f1ecf9", "#6940a5"), [(CvView, "CV", "Redoxpotentiale, Reversibilität"),
                                                          (EprView, "EP", "g-Werte, Hyperfeinkopplung")]),
]
def sniffed(p: Path):
    """Reiter, dessen Kernmodul die Datei bzw. den Ordner am Inhalt als eigenes Geräteformat erkennt (sniff), sonst
    None. CSV/TXT ohne eindeutigen Inhalt gehen weiter nach Endung bzw. in den offenen Reiter."""
    import importlib

    for cls in MODULES:
        try:
            mod = importlib.import_module(cls.__module__.rsplit(".", 1)[0] + ".core")
        except ImportError:
            continue
        sniff = getattr(mod, "sniff", None)
        if sniff is not None and sniff(p):
            return cls
    return None


def mixed_folder(p: Path) -> bool:
    """Ordner, der weder ein einzelnes Bruker-Experiment noch eine Gerätemessung ist: wird erst durchsucht."""
    if os.environ.get("PEAKWERK_SMOKE"):  # Build-Rauchtest: unbeaufsichtigt, kein Dialog; liest tests/data als NMR
        return False
    return p.is_dir() and not any((p / n).is_file() for n in ("acqus", "procs")) and sniffed(p) is None


IR_SUFFIXES = {".csv", ".txt", ".dpt", ".jdx", ".dx", ".jcamp"}
SESSION = ".aprog"


def _panel_icon(right: bool) -> QtGui.QIcon:
    """Kleines Fenster mit ausgefüllter Seitenleiste links oder rechts (Schriftzeichen dafür fehlen in Segoe UI)."""
    pm = QtGui.QPixmap(36, 28)
    pm.fill(QtCore.Qt.GlobalColor.transparent)
    p = QtGui.QPainter(pm)
    p.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing)
    p.setPen(QtGui.QPen(QtGui.QColor(style.TEXT), 2.4))
    p.drawRoundedRect(QtCore.QRectF(2, 3, 32, 22), 4, 4)
    p.fillRect(QtCore.QRectF(23 if right else 4, 5, 9, 18), QtGui.QColor(style.TEXT))
    p.end()
    pm.setDevicePixelRatio(2)
    return QtGui.QIcon(pm)


def settings() -> QtCore.QSettings:
    return ui.settings()


RELEASES_API = "https://api.github.com/repos/wrdmra/Peakwerk/releases/latest"
LOG_LIMIT = 200_000  # Bytes; darüber wird der alte Teil abgeschnitten


def version_newer(tag: str, current: str) -> bool:
    """True, wenn Release-Tag (z. B. „v3.6.1“) neuer als die laufende Version ist; Unlesbares gilt als nicht neuer."""
    import re

    def num(s: str) -> tuple[int, ...]:
        m = re.match(r"v?(\d+(?:\.\d+)*)", s.strip())
        return tuple(int(x) for x in m.group(1).split(".")) if m else ()

    a, b = num(tag), num(current)
    n = max(len(a), len(b))
    return bool(a) and a + (0,) * (n - len(a)) > b + (0,) * (n - len(b))


def fetch_latest_release() -> tuple[str, str] | None:
    """(Tag, Seite) des neuesten Releases; ohne Token und ohne Benutzerdaten. Netzfehler → None."""
    import urllib.request

    try:
        req = urllib.request.Request(RELEASES_API, headers={"User-Agent": "Peakwerk", "Accept": "application/vnd.github+json"})
        with urllib.request.urlopen(req, timeout=3) as r:
            data = json.load(r)
        return str(data["tag_name"]), str(data.get("html_url") or "https://github.com/wrdmra/Peakwerk/releases")
    except Exception:  # shortcut: jeder Fehler still ignoriert, bei Bedarf Fehlerart im Protokoll vermerken
        return None


def error_log_path() -> Path:
    local = QtCore.QStandardPaths.writableLocation(QtCore.QStandardPaths.StandardLocation.AppLocalDataLocation)
    return Path(local) / "fehler.log"


def log_error(text: str) -> None:
    import datetime

    try:
        path = error_log_path()
        path.parent.mkdir(parents=True, exist_ok=True)
        old = path.read_bytes()[-LOG_LIMIT:] if path.exists() else b""
        entry = f"[{datetime.datetime.now():%Y-%m-%d %H:%M:%S}] {text}\n".encode("utf-8", "replace")
        path.write_bytes((old + entry)[-LOG_LIMIT:])  # shortcut: ganzes Lesen/Schreiben, bei seltenen Fehlern ausreichend
    except OSError:
        pass


def logging_hook(previous):
    """excepthook, der unbehandelte Ausnahmen mit Zeitstempel protokolliert und dann den bisherigen Hook aufruft."""
    def hook(kind, exc, tb) -> None:
        import traceback

        log_error("".join(traceback.format_exception(kind, exc, tb)))
        previous(kind, exc, tb)

    return hook


class MainWindow(QtWidgets.QMainWindow):
    _sources_button = None  # Statuszeile, nur beim Beispielprojekt sichtbar
    update_found = QtCore.Signal(str, str)

    def __init__(self) -> None:
        super().__init__()
        self.update_found.connect(self._show_update)
        i18n.set_language(settings().value("language", "de"))
        from . import tabelle_view

        tabelle_view.restore()  # gemerkte Leseregeln für „Zuletzt geöffnet“
        self.setWindowTitle(tr(f"Peakwerk {__version__} – Spektrenauswertung"))
        self.resize(1500, 900)
        self.setAcceptDrops(True)
        self.setWindowIcon(QtGui.QIcon(str(Path(__file__).parent / "icon.png")))
        self.tabs = QtWidgets.QTabWidget()  # Reiterleiste verborgen, gewechselt wird über die Seitenleiste
        self.tabs.setDocumentMode(True)
        self.tabs.tabBar().hide()
        self.views = [cls() for cls in MODULES]
        for v in self.views:
            self.tabs.addTab(v, v.title)
            if display.method_of(v) in display.NAMES:
                display.apply(v)
        self.setCentralWidget(self._frame())
        self.probe_label = QtWidgets.QLabel()  # Probenmolekül in der Statuszeile, in jedem Reiter sichtbar
        self.probe_label.setStyleSheet("color: gray")
        self.statusBar().addPermanentWidget(self.probe_label)
        self._connect_views()
        self.session_path: Path | None = None
        self.candidate_text = ""
        self.series = series.new()  # Messreihe mit mehreren Proben (2.0)
        self.candidate_choice = {}  # Kandidatenvergleich: {"use_2d": bool, "notes": {SMILES: eigene Entscheidung}}
        self.publication = {}
        self.tool_states = {}
        self._tool_dialogs = {}
        self._folder_job = self._watcher = None  # Ordner durchsuchen bzw. beobachten
        local = QtCore.QStandardPaths.writableLocation(QtCore.QStandardPaths.StandardLocation.AppLocalDataLocation)
        self.substance_path = Path(local) / "substanzen.sqlite3"
        self.sample: dict = {}  # Ausbeute, Aussehen, Smp., Rf für die Charakterisierung
        m = self.menu = QtWidgets.QMenu("Datei", self)
        self.search_action = m.addAction("Befehl suchen …", self.command_search, QtGui.QKeySequence("Ctrl+F"))
        o = m.addMenu("Spektrum öffnen")
        o.addAction("Molekül (Molfile/SDF) öffnen …", lambda: self._show(MolView).open_dialog())
        o.addAction("NMR öffnen …", lambda: self._show(NmrView).open_dialog(), QtGui.QKeySequence.StandardKey.Open)
        o.addAction("IR öffnen …", lambda: self._show(IrView).open_dialog())
        o.addAction("Massenspektrum öffnen …", lambda: self._show(MsView).open_dialog())
        o.addAction("UV/Vis-Spektrum öffnen …", lambda: self._show(UvView).open_dialog())
        o.addAction("DC-Rezepte öffnen …", lambda: self._show(DcView).open_dialog())
        o.addAction("Chromatogramm (HPLC/GC) öffnen …", lambda: self._show(ChromView).open_dialog())
        o.addAction("Thermoanalyse (TGA/DSC) öffnen …", lambda: self._show(ThermalView).open_dialog())
        o.addAction("Pulverdiffraktogramm (PXRD) öffnen …", lambda: self._show(XrdView).open_dialog())
        o.addAction("Fluoreszenzspektrum öffnen …", lambda: self._show(PlView).open_dialog())
        o.addAction("Cyclovoltammogramm öffnen …", lambda: self._show(CvView).open_dialog())
        o.addAction("Abklingkurve (Lebensdauer) öffnen …", lambda: self._show(DecayView).open_dialog())
        o.addAction("EPR-Spektrum öffnen …", lambda: self._show(EprView).open_dialog())
        o.addAction("Raman-Spektrum öffnen …", lambda: self._show(RamanView).open_dialog())
        o.addAction("CD-Spektrum öffnen …", lambda: self._show(CdView).open_dialog())
        o.addAction("Kristallstruktur (CIF) öffnen …", lambda: self._show(CifView).open_dialog())
        o.addAction("DLS-Messung (Partikelgröße) öffnen …", lambda: self._show(DlsView).open_dialog())
        self.recent_menu = m.addMenu("Zuletzt geöffnet")
        self._fill_recent()
        o.addSeparator()
        o.addAction("Als Tabelle öffnen …", self.open_table_dialog)
        o.addAction("Tabellenvorlagen …", self.table_templates)
        self.watch_action = m.addAction("Ordner beobachten …", self.watch_folder)
        self.watch_action.setCheckable(True)
        m.addSeparator()
        m.addAction("Auswertung öffnen …", self.load_dialog, QtGui.QKeySequence("Ctrl+Shift+O"))
        m.addAction("Auswertung speichern", self.save, QtGui.QKeySequence.StandardKey.Save)
        m.addAction("Auswertung speichern unter …", self.save_as, QtGui.QKeySequence("Ctrl+Shift+S"))
        m.addAction("Projekt mit Messdaten kopieren …", self.export_project)
        m.addSeparator()
        be = m.addMenu("Bearbeiten")
        self.undo_action = be.addAction("Rückgängig", lambda: self.history.step(), QtGui.QKeySequence("Ctrl+Z"))
        self.redo_action = be.addAction("Wiederholen", lambda: self.history.step(redo=True))
        self.redo_action.setShortcuts([QtGui.QKeySequence("Ctrl+Y"), QtGui.QKeySequence("Ctrl+Shift+Z")])
        be.aboutToShow.connect(self._edit_menu)
        e = m.addMenu("Exportieren")
        e.addAction("Spektrum als Bild exportieren …", self.export_image, QtGui.QKeySequence("Ctrl+E"))
        e.addAction("1D-Spektrum als JCAMP-DX exportieren …", self.export_jcamp)
        e.addAction("Exportieren als … (JCAMP-DX, nmrML, mzML)", self.export_as)
        e.addAction("Tabellen und Kurven als Excel …", self.export_excel)
        b = m.addMenu("Berichte")
        b.addAction("Bericht als PDF …", self.export_pdf, QtGui.QKeySequence("Ctrl+P"))
        b.addAction("Probenbericht (alle Methoden) als PDF …", self.sample_report, QtGui.QKeySequence("Ctrl+Shift+P"))
        b.addAction("Charakterisierung für den Experimentalteil …", self.characterisation, QtGui.QKeySequence("Ctrl+K"))
        b.addAction("Publikation und Supporting Information …", self.publish_dialog, QtGui.QKeySequence("Ctrl+Shift+E"))
        b.addSeparator()
        b.addAction("Berichtskopf …", self.reporthead_dialog)
        pr = m.addMenu("Probe")
        pr.addAction("Probe und Zuordnung …", self.sample_dialog)
        pr.addAction("Probe gesamt prüfen …", self.crosscheck)
        pr.addAction("Fragmente aus NMR und IR …", self.fragment_dialog)
        pr.addAction("Substanz am NMR suchen …", self.substance_search)
        # Programmweit, damit das Kürzel auch im Fenster „Messreihe“ und anderen eigenen Fenstern wirkt
        pr.addAction("Strukturaufklärung …", self.compare_candidates, QtGui.QKeySequence("Ctrl+Shift+K")
                     ).setShortcutContext(QtCore.Qt.ShortcutContext.ApplicationShortcut)
        pr.addAction("Probenübersicht (mehrere Proben) …", self.series_dialog)
        pr.addAction("Proben vergleichen (alle Methoden) …", self.compare_samples)
        pr.addAction("Karte aus einer Reihe …", self.series_map)
        pr.addAction("Nanopartikel-Blatt …", self.nanoparticle_sheet)
        pr.addAction("Ansatzrechner …", lambda: self._tool("ansatz_dialog"))
        pr.addAction("Substanzdatenbank und Fremdsignale …", self.substances, QtGui.QKeySequence("Ctrl+Shift+D"))
        wz = m.addMenu("Werkzeuge")
        wz.addAction("Rechner …", self._calculator, QtGui.QKeySequence("Ctrl+Shift+R"))
        wz.addAction("DOSY-Auswertung …", lambda: self._tool("dosy_dialog"))
        wz.addAction("Kalibriergerade (UV/Vis) …", lambda: self._tool("calibration_dialog"))
        wz.addAction("Reaktionsverfolgung …", lambda: self._tool("reaction_dialog"))
        wz.addAction("Titration …", lambda: self._tool("titration_dialog"))
        wz.addAction("Arrhenius und Eyring …", lambda: self._tool("arrhenius_dialog"))
        wz.addAction("NMR-Datenordner stapelweise auswerten …", self.batch)
        wz.addSeparator()
        wz.addAction("Substanz bei PubChem suchen …", lambda: self._lookup("pubchem"))
        wz.addAction("Struktur aus der COD laden …", lambda: self._lookup("cod"))
        m.addSeparator()
        an = m.addMenu("Ansicht")
        an.addAction("Anzeige dieser Methode …", self.display_dialog)
        self.left_action = an.addAction("Seitenleiste links", lambda: self._show_left(self.left_action.isChecked()), QtGui.QKeySequence("Ctrl+B"))
        self.right_action = an.addAction("Seitenleiste rechts", lambda: self._show_right(self.right_action.isChecked()),
                                         QtGui.QKeySequence("Ctrl+Shift+B"))
        for a, key in ((self.left_action, "ui/left"), (self.right_action, "ui/right")):
            a.setCheckable(True)
            a.setChecked(settings().value(key, True, bool))
        for btn, a in ((self.left_button, self.left_action), (self.left_open, self.left_action),
                       (self.right_button, self.right_action)):
            btn.setIcon(_panel_icon(a is self.right_action))
            btn.setCheckable(True)
            btn.setChecked(a.isChecked())
            btn.clicked.connect(a.trigger)
            a.toggled.connect(btn.setChecked)
        self._inspector_buttons()
        self._show_left(self.left_action.isChecked())
        self._show_right(self.right_action.isChecked())
        hi = m.addMenu("Hilfe")
        hi.addAction("Kurzhilfe zur Methode", self.show_help, QtGui.QKeySequence("F1"))
        hi.addAction("Bedienung", self._help, QtGui.QKeySequence("Shift+F1"))
        hi.addAction("Beispiel öffnen", self.open_example)
        hi.addAction("Fehlerprotokoll öffnen", self.open_error_log)
        self.update_action = hi.addAction("Beim Start auf neue Version prüfen")
        self.update_action.setCheckable(True)
        self.update_action.setChecked(settings().value("update/check", True, bool))
        self.update_action.toggled.connect(lambda on: settings().setValue("update/check", on))
        an.addSeparator()
        self.lang_action = an.addAction("English interface (after restart)")
        self.lang_action.setCheckable(True)
        self.lang_action.setChecked(settings().value("language", "de") == "en")
        self.lang_action.toggled.connect(self._set_language)
        m.addSeparator()
        m.addAction("Beenden", self.close, QtGui.QKeySequence.StandardKey.Quit)
        # Kürzel ohne Menüleiste (Dateilisten wie „Zuletzt geöffnet“ haben keine)
        self.addActions([a for menu in (m, o, be, e, b, pr, wz, an, hi) for a in menu.actions() if not a.menu()])
        order = [self.nav.item(r) for r in range(self.nav.count())
                 if self.nav.item(r).data(QtCore.Qt.ItemDataRole.UserRole) >= 0]
        for k, it in enumerate(order[:9], 1):  # Strg+1 … 9: Methoden in der Reihenfolge der Seitenleiste
            QtGui.QShortcut(QtGui.QKeySequence(f"Ctrl+{k}"), self, activated=lambda it=it: (
                self.nav.setCurrentItem(it), self._leave_start()))
            it.setToolTip(tr(f"Strg+{k}"))
        QtGui.QShortcut(QtGui.QKeySequence("Ctrl+0"), self, activated=self.show_start)
        self.menu_button.setMenu(m)
        self.statusBar().showMessage(tr("Messdatei oder Bruker-Ordner hierher ziehen oder oben rechts „Öffnen …“ wählen."))
        i18n.translate_tree(self)  # englische Oberfläche, falls gewählt (nur beim Start)
        self.vergleich: dict[str, dict] = {}  # „Proben vergleichen“ je Methode, Teil der Sitzung
        self._vergleich_dialog = None
        self.blatt: dict = {}  # Nanopartikel-Blatt: Quellen und Auswahl, Teil der Sitzung
        self._blatt_dialog = None
        self.karte: dict = {}  # Karte aus einer Reihe: Dateien und Werte, Teil der Sitzung
        self._karte_dialog = None
        self._temp_noted = False
        self.history = history.History(self)  # Rückgängig je Reiter und Fenster
        self._saved = self._state()  # leeres Fenster gilt als unverändert
        self._backup: Path | None = None
        self._backup_lock = None
        self._backup_state = None
        # Ablegen über allen Teilfenstern; erst nach dem Aufbau, sonst laufen ~190 000 Aufbau-Ereignisse durch Python
        QtWidgets.QApplication.instance().installEventFilter(self)

    def _edit_menu(self) -> None:
        """Menüeintrag nennt, was zurückgenommen wird."""
        self.history.commit()
        for action, redo, word in ((self.undo_action, False, tr("Rückgängig")), (self.redo_action, True, tr("Wiederholen"))):
            stack = self.history.stack(redo=redo)
            text = stack.redo_text if redo else stack.undo_text
            action.setText(f"{word}: {tr(text)}" if text else word)

    def _undo_keys(self, dialog, scope: str) -> None:
        """Strg+Z/Strg+Y in eigenen Fenstern (Vergleich, Messreihe, Blatt)."""
        for key, redo in (("Ctrl+Z", False), ("Ctrl+Y", True), ("Ctrl+Shift+Z", True)):
            QtGui.QShortcut(QtGui.QKeySequence(key), dialog, activated=lambda redo=redo: self.history.step(redo, scope))

    def _connect_views(self) -> None:
        self._uniform_plots()
        for v in self.views:  # leerer Hauptplot: wie man Daten hineinbekommt
            if isinstance(getattr(v, "plot", None), SpectrumPlot):
                v.plot.hint = ("Noch keine Daten.\nBruker-Ordner hierher ziehen oder „Öffnen …“ oben rechts."
                               if isinstance(v, NmrView) else
                               "Noch keine Daten.\nDatei hierher ziehen oder „Öffnen …“ oben rechts.")
        uv = self.views[3]
        self.views[7].absorption = lambda: (uv.x, uv.y) if len(uv.x) else None
        self.views[7].absorption_info = lambda: (uv.path.name if uv.path else "", uv.d.value(), uv.km.isChecked())
        self.views[12].absorption = self.views[7].absorption
        self.views[13].expected = self._formula
        ir = self.views[1]
        self.views[11].ir_bands = lambda: [float(p["cm-1"]) for p in ir.res["peaks"]] if ir.res else []
        self.views[13].to_pxrd = lambda p: self._show(XrdView).set_reference(p)
        self._probe_auto: dict[int, str] = {}  # id(Feld) → zuletzt vom Probenmolekül eingetragener Text
        self.views[16].molecule_changed.connect(self._probe_changed)
        pl = self.views[7]
        self.views[9].from_pl = lambda: (pl.phi, pl.em[0].nm if pl.em else 0.0, pl.lam_ex.value(), pl.solvent.currentText())

    def probe_molecule(self):
        """(Molekül, PubChem-Stoffdaten) des Molekül-Reiters; (None, None) ohne Molekül."""
        view = self.views[16]
        return (view.molecule, view.props) if view.molecule else (None, None)

    def probe_candidate(self) -> str:
        """Probenmolekül als Zeile für die Kandidatenliste („SMILES Name“), sonst leer."""
        m = self.probe_molecule()[0]
        return f"{m.smiles} {m.name}".strip() if m else ""

    def _probe_changed(self, m) -> None:
        """Probenmolekül verteilt sich auf die Reiter: leere Felder (oder zuvor selbst eingetragene) werden vorbelegt,
        Eingaben des Nutzers bleiben unangetastet."""
        nmr, ir, ms = self.views[:3]
        self.probe_label.setText(tr("Molekül: {0}").replace("{0}", probe.label(m)) if m else "")
        self.probe_label.setToolTip(m.smiles if m else "")
        nmr.panel2d.redraw()  # erwartete Kreuzpeaks folgen dem Molekül
        for field, value, after in ((nmr.smiles, m.smiles if m else "", nmr._struct_changed),
                                    (ir.smiles, m.smiles if m else "", ir._struct),
                                    (ms.formula, m.formula if m else "", ms.calc_ea),
                                    (ms.msms.smiles, m.smiles if m else "", lambda: None)):
            now = field.text().strip()
            if now and now != self._probe_auto.get(id(field)):
                continue  # vom Nutzer eingetragen
            if now != value:
                field.setText(value)
                after()
            self._probe_auto[id(field)] = value

    def _inspector_buttons(self) -> None:
        for v in self.views:  # Schalter der rechten Leiste oben in jedem Inspektor, wie links
            for area in v.findChildren(QtWidgets.QScrollArea, "inspectorArea"):
                b = QtWidgets.QToolButton(objectName="sideToggle", toolTip="Seitenleiste rechts ausblenden (Strg+Umschalt+B)")
                b.setIcon(_panel_icon(True))
                b.clicked.connect(self.right_action.trigger)
                top = QtWidgets.QHBoxLayout()
                top.addStretch(1)
                top.addWidget(b)
                area.widget().layout().insertLayout(0, top)

    @contextmanager
    def session_views(self, index: int):
        """Alle Methoden zunächst getrennt laden, damit sich zwei Proben nicht vermischen."""
        old = self.views
        app = QtWidgets.QApplication.instance()
        app.removeEventFilter(self)
        try:
            self.views = [cls() for cls in MODULES]
            self._connect_views()
            self._inspector_buttons()
            self._show_right(self.right_action.isChecked())
            yield
        except Exception:
            if self.views is not old:
                for v in self.views:
                    v.deleteLater()
            self.views = old
            raise
        finally:
            app.installEventFilter(self)
        with QtCore.QSignalBlocker(self.tabs):
            self.tabs.clear()
            for v in old:
                v.deleteLater()
            for v in self.views:
                i18n.translate_tree(v)
                self.tabs.addTab(v, tr(v.title))
            self.tabs.setCurrentIndex(index)
        self._sync_nav(self.tabs.currentIndex())
        self.history.reset()  # neue Reiter, leere Stapel

    def _frame(self) -> QtWidgets.QWidget:
        """Seitenleiste mit den Methoden links, rechts Kopfzeile (Titel, Aktionen) über der aktiven Methode."""
        self.nav = QtWidgets.QListWidget()
        self.nav.setObjectName("nav")
        self.nav.setIconSize(QtCore.QSize(24, 24))
        self.nav.setFixedWidth(184)
        self.nav.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self._subtitles = {}
        for group, (bg, fg), items in NAV:
            head = QtWidgets.QListWidgetItem(group.upper())
            head.setFlags(QtCore.Qt.ItemFlag.NoItemFlags)
            head.setData(QtCore.Qt.ItemDataRole.UserRole, -1)
            f = head.font()
            f.setPointSizeF(7.5)
            f.setWeight(QtGui.QFont.Weight.DemiBold)
            f.setLetterSpacing(QtGui.QFont.SpacingType.PercentageSpacing, 108)
            head.setFont(f)
            head.setForeground(QtGui.QColor(style.MUTED))
            head.setSizeHint(QtCore.QSize(0, 34))
            self.nav.addItem(head)
            for cls, short, sub in items:
                i = next(k for k, v in enumerate(self.views) if isinstance(v, cls))
                it = QtWidgets.QListWidgetItem(ui.badge_icon(short, bg, fg, 24), self.views[i].title)
                it.setData(QtCore.Qt.ItemDataRole.UserRole, i)
                it.setSizeHint(QtCore.QSize(0, 36))
                self.nav.addItem(it)
                self._subtitles[i] = sub
        brand = QtWidgets.QLabel(f"Peakwerk <span style='color:{style.MUTED}; font-weight:400'>{__version__}</span>")
        brand.setObjectName("brand")
        side = QtWidgets.QWidget()
        side.setObjectName("sidebar")
        sl = QtWidgets.QVBoxLayout(side)
        sl.setContentsMargins(10, 14, 10, 10)
        # Schalter der linken Leiste sitzt in ihr; ist sie zu, holt ihn derselbe Schalter in der Kopfzeile zurück
        self.left_button, self.left_open, self.right_button = (QtWidgets.QToolButton() for _ in range(3))
        top = QtWidgets.QHBoxLayout()
        top.addWidget(brand, 1)
        top.addWidget(self.left_button, 0, QtCore.Qt.AlignmentFlag.AlignTop)
        sl.addLayout(top)
        sl.addWidget(self.nav, 1)
        self.side = side
        for b, tip in ((self.left_button, "Seitenleiste links ausblenden (Strg+B)"),
                       (self.left_open, "Seitenleiste links einblenden (Strg+B)"),
                       (self.right_button, "Seitenleiste rechts einblenden (Strg+Umschalt+B)")):
            b.setObjectName("menuButton")
            b.setToolTip(tr(tip))
        self.left_button.setObjectName("sideToggle")  # in der Leiste rahmenlos wie deren Einträge
        self.page_title = QtWidgets.QLabel()
        self.page_title.setObjectName("pageTitle")
        self.page_sub = ui.muted("")
        self.menu_button = QtWidgets.QToolButton(text="Menü")
        self.menu_button.setObjectName("menuButton")
        self.menu_button.setPopupMode(QtWidgets.QToolButton.ToolButtonPopupMode.InstantPopup)
        self.menu_button.setToolButtonStyle(QtCore.Qt.ToolButtonStyle.ToolButtonTextOnly)
        head = QtWidgets.QWidget()
        head.setObjectName("header")
        hl = QtWidgets.QHBoxLayout(head)
        hl.setContentsMargins(20, 12, 14, 12)
        hl.setSpacing(8)
        titles = QtWidgets.QVBoxLayout()
        titles.setSpacing(0)
        titles.addWidget(self.page_title)
        titles.addWidget(self.page_sub)
        hl.addWidget(self.left_open)
        hl.addSpacing(6)
        hl.addLayout(titles, 1)
        hl.addWidget(ui.button("Charakterisierung", lambda: self.characterisation(), "Text für den Experimentalteil (Strg+K)"))
        hl.addWidget(ui.button("PDF", lambda: self.export_pdf(), "Bericht der aktiven Methode als PDF (Strg+P)"))
        hl.addWidget(ui.button("Speichern", lambda: self.save(), "Auswertung speichern (Strg+S)"))
        hl.addWidget(ui.button("Öffnen …", lambda: self._leave_start() or self.tabs.currentWidget().open_dialog(),
                               "Datei für die aktive Methode öffnen – oder einfach ins Fenster ziehen"))
        hl.addWidget(self.menu_button)
        hl.addWidget(self.right_button)
        main = QtWidgets.QWidget()
        main.setObjectName("main")
        ml = QtWidgets.QVBoxLayout(main)
        ml.setContentsMargins(0, 0, 0, 0)
        ml.setSpacing(0)
        ml.addWidget(head)
        self.pages = QtWidgets.QStackedWidget()  # 0: Startseite, 1: Methoden
        self.pages.addWidget(self._start_page())
        self.pages.addWidget(self.tabs)
        self.pages.setCurrentIndex(1)
        ml.addWidget(self.pages, 1)
        w = QtWidgets.QWidget()
        lay = QtWidgets.QHBoxLayout(w)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(0)
        lay.addWidget(side)
        lay.addWidget(main, 1)
        self.nav.currentItemChanged.connect(
            lambda it, _: it and it.data(QtCore.Qt.ItemDataRole.UserRole) >= 0
            and self.tabs.setCurrentIndex(it.data(QtCore.Qt.ItemDataRole.UserRole)))
        self.nav.itemClicked.connect(lambda it: it.data(QtCore.Qt.ItemDataRole.UserRole) >= 0 and self._leave_start())
        self.tabs.currentChanged.connect(self._sync_nav)
        self.tabs.currentChanged.connect(lambda _: self._leave_start())
        self._sync_nav(0)
        return w

    def _uniform_plots(self) -> None:
        """Spektrum überall gleich hoch (außer NMR und Kristall, die eigene Aufteilungen haben)."""
        import pyqtgraph as pg

        for v in self.views:
            if isinstance(v, (NmrView, CifView)):
                continue
            for s in v.findChildren(QtWidgets.QSplitter):
                if s.orientation() == QtCore.Qt.Orientation.Vertical and isinstance(s.widget(0), pg.PlotWidget):
                    ui.share_plot(s)
                    break

    def _show_left(self, on: bool) -> None:
        self.side.setVisible(on)
        self.left_open.setVisible(not on)
        settings().setValue("ui/left", on)

    def _show_right(self, on: bool) -> None:
        """Rechte Spalte (Inspektor) aller Reiter ein- oder ausblenden; das Spektrum nimmt den Platz."""
        for v in self.views:
            for area in v.findChildren(QtWidgets.QScrollArea, "inspectorArea"):
                w = area  # bis zum Kind der Teilung hochgehen (NMR: Stapel aus 1D- und 2D-Inspektor)
                while w.parentWidget() is not v and not isinstance(w.parentWidget(), QtWidgets.QSplitter):
                    w = w.parentWidget()
                w.setVisible(on)
        self.right_button.setVisible(not on)  # Kopfzeile: nur zum Zurückholen
        settings().setValue("ui/right", on)

    def _sync_nav(self, i: int) -> None:
        for r in range(self.nav.count()):
            if self.nav.item(r).data(QtCore.Qt.ItemDataRole.UserRole) == i:
                self.nav.setCurrentRow(r)
        title = self.views[i].title if i < len(getattr(self, "views", [])) else ""
        if title and i in session.KEYS and hasattr(self, "sample") and not self.belongs(self.views[i]):
            title += f" · {self.role(self.views[i])}"  # Vergleichsdaten oder unklar, nicht Teil der Probe
        self.page_title.setText(title)
        self.page_sub.setText(self._subtitles.get(i, ""))

    def _show(self, cls):
        v = next(v for v in self.views if isinstance(v, cls))
        self.tabs.setCurrentWidget(v)
        self._leave_start()
        return v

    # ------------------------------------------------------------ Startseite

    def _start_page(self) -> QtWidgets.QWidget:
        """Zuletzt geöffnete Dateien und Auswertungen mit einem Klick wieder öffnen."""
        self.start_list = QtWidgets.QListWidget()
        self.start_list.itemActivated.connect(lambda it: self.open_path(Path(it.data(QtCore.Qt.ItemDataRole.UserRole))))
        self.start_list.itemClicked.connect(lambda it: self.open_path(Path(it.data(QtCore.Qt.ItemDataRole.UserRole))))
        self.start_empty = ui.muted("Noch nichts geöffnet. Datei oder Bruker-Ordner ins Fenster ziehen oder links "
                                    "eine Methode wählen.")
        head = QtWidgets.QLabel("Zuletzt geöffnet")
        head.setObjectName("paneTitle")
        box = ui.column(head, self.start_empty, self.start_list,
                        ui.row(ui.button("Auswertung öffnen …", self.load_dialog, "Gespeicherte Auswertung (.aprog)"),
                               ui.button("Beispiel öffnen", self.open_example, "Echte, frei lizenzierte Messungen: NMR, MS, PXRD, EPR und eine Kristallstruktur"),
                               ui.muted("Strg+1 bis 9: Methode wählen · Strg+0: diese Seite"), stretch_last=True),
                        margins=(28, 20, 28, 20))
        box.setMaximumWidth(860)
        box.layout().setStretchFactor(self.start_list, 100)
        box.layout().addStretch(1)  # leere Liste: Hinweis bleibt oben statt über die Seite verteilt
        page = QtWidgets.QWidget()
        lay = QtWidgets.QHBoxLayout(page)
        lay.addWidget(box, 1)
        lay.addStretch(0)
        return page

    def open_table_dialog(self) -> None:
        """Spalten selbst wählen, auch wenn die Datei sonst direkt oder über eine Vorlage geöffnet würde."""
        from . import tabelle_view

        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, tr("Tabelle öffnen"), settings().value("last_dir", ""),
                                                     tr("Tabellen (*.csv *.txt *.dat *.asc *.xy *.dpt *.xlsx);;Alle Dateien (*)"))
        if f:
            tabelle_view.open_table(self, Path(f).resolve(), force=True)

    def table_templates(self) -> None:
        from . import tabelle_view

        tabelle_view.manage_templates(self)

    def _fill_start(self) -> None:
        self.start_list.clear()
        for x in settings().value("recent", [], list):
            p = Path(x)
            if not p.exists():  # verschoben oder gelöscht: nicht anbieten
                continue
            kind = "Auswertung" if p.suffix.lower() == SESSION else "Ordner" if p.is_dir() else p.suffix.lstrip(".").upper()
            it = QtWidgets.QListWidgetItem(f"{p.name}    ·  {kind}  ·  {p.parent}")
            it.setData(QtCore.Qt.ItemDataRole.UserRole, x)
            it.setToolTip(tr(x))
            it.setSizeHint(QtCore.QSize(0, 34))
            self.start_list.addItem(it)
        self.start_empty.setVisible(not self.start_list.count())
        self.start_list.setVisible(bool(self.start_list.count()))

    def command_search(self) -> None:
        """Strg+F: Befehle, Methoden und zuletzt geöffnete Dateien tippen statt suchen."""
        from . import cmdsearch_view

        dlg = cmdsearch_view.CommandSearch(self, cmdsearch_view.entries(self, self.search_action))
        if dlg.exec() and dlg.chosen:
            dlg.chosen.run()
        dlg.deleteLater()

    def show_start(self) -> None:
        self._fill_start()
        self.pages.setCurrentIndex(0)
        self.nav.setCurrentRow(-1)
        self.page_title.setText(tr("Start"))
        self.page_sub.setText(tr("Zuletzt geöffnete Dateien und Auswertungen"))

    def _leave_start(self) -> None:
        if self.pages.currentIndex() == 0:
            self.pages.setCurrentIndex(1)
            self._sync_nav(self.tabs.currentIndex())

    def watch_folder(self, on: bool) -> None:
        from . import ordner_view

        ordner_view.toggle_watch(self, on)

    def open_path(self, p: Path) -> bool:
        """False nur, wenn der Tabellen- oder Ordnerdialog abgebrochen wurde."""
        p = p.resolve()  # relativ (Kommandozeile) fänden Sitzung und Startseite die Daten später nicht wieder
        if mixed_folder(p):  # Fundliste
            from . import ordner_view

            if (done := ordner_view.open_folder(self, p)) is not None:
                return done
        if p.suffix.lower() in tabelle.SUFFIXES and p.is_file():
            from . import tabelle_view

            if (done := tabelle_view.open_table(self, p)) is not None:
                return done
        start = self.pages.currentIndex() == 0
        self._leave_start()
        if p.suffix.lower() == SESSION:
            self.load(p)
            return True
        self._remember(p)
        cur = None if start else self.tabs.currentWidget()  # auf der Startseite ist kein Reiter gewählt, nur einer verdeckt
        cls = self._target(p, cur)
        # NMR: Datei selbst, wenn sie das Spektrum ist (JEOL, JCAMP), sonst liegt sie in einem Bruker-Ordner
        whole = cls is not NmrView or p.is_dir() or core.is_nmr_jcamp(p) or sniffed(p) is NmrView
        self._show(cls).open_path(p if whole else p.parent)
        self._warn_foreign(p)
        self._temp_note([p])
        return True

    def _target(self, p: Path, cur) -> type:
        """Reiter für eine Datei: am Inhalt erkannt, sonst der offene Messreiter, sonst nach der Endung."""
        if (owner := sniffed(p)) is not None:  # Gerätedatei, am Inhalt eindeutig erkannt (Ablegen wie Öffnen)
            return owner
        if p.is_file() and isinstance(cur, DcView) and p.suffix.lower() in (".csv", ".txt"):
            return DcView
        if p.is_file() and isinstance(cur, (MsView, UvView, ChromView, ThermalView, XrdView, PlView, CvView, DecayView, EprView, RamanView, CdView, DlsView)) and p.suffix.lower() in (".csv", ".txt", ".xy", ".dat", ".asc"):
            return type(cur)  # CSV ist mehrdeutig: im MS- bzw. UV-Reiter abgelegt = Spektrum dieser Art
        if p.is_file() and p.suffix.lower() == ".mzxml":  # Massenspektrometer-Export (z. B. Bruker timsTOF)
            return MsView
        if p.is_file() and p.suffix.lower() in (".cif", ".res", ".ins", ".fcf", ".hkl"):  # Einkristall: CIF oder SHELX
            return CifView
        if p.is_file() and p.suffix.lower() == ".xy":  # übliches Exportformat der Diffraktometer
            return XrdView
        if p.is_file() and p.suffix.lower() in IR_SUFFIXES and not core.is_nmr_jcamp(p):
            return IrView
        return NmrView

    def _warn_foreign(self, p: Path) -> None:
        """Gleich beim Öffnen sagen, wenn die Datei nicht zur eingestellten Probe passt."""
        i = self.tabs.currentIndex()
        if i in session.KEYS and self.sample.get("name") and self.role(self.views[i]) == "unklar":
            sample = " / ".join(x for x in (self.sample.get("name"), self.sample.get("batch")) if x)
            self.statusBar().showMessage(tr(f"{p.name} passt nicht zu Probe {sample}: als „unklar“ markiert, geht nicht "
                                         "in Berichte ein. Zuordnung über Menü → Probe → Probe und Zuordnung …"))
        self._sync_nav(i)

    # ------------------------------------------------------------ zuletzt geöffnet

    def _remember(self, p: Path) -> None:
        p = p.resolve()  # auch für load(): relativ gemerkt fände die Startseite die Datei nicht
        if session.temporary(p):  # nach dem Schließen des Archivs wäre der Eintrag tot
            return
        recent = [str(p)] + [x for x in settings().value("recent", [], list) if x != str(p)]
        settings().setValue("recent", recent[:10])
        settings().setValue("last_dir", str(p.parent if p.is_file() else p))
        self._fill_recent()

    def _fill_recent(self) -> None:
        self.recent_menu.clear()
        for x in settings().value("recent", [], list):
            if Path(x).exists():  # verschobene oder gelöschte Pfade überspringen
                self.recent_menu.addAction(x, lambda x=x: self.open_path(Path(x)))
        self.recent_menu.setEnabled(not self.recent_menu.isEmpty())
        if self.pages.currentIndex() == 0:
            self._fill_start()

    # ------------------------------------------------------------ Auswertung speichern/laden

    def load_dialog(self) -> None:
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Auswertung öffnen", settings().value("last_dir", ""),
                                                     f"Auswertung (*{SESSION})")
        if f:
            self.load(Path(f))

    def open_example(self) -> None:
        """Mitgelieferte echte Messungen (Herkunft und Lizenzen: ``beispiel/QUELLE.md``, ``LIZENZEN.txt``)."""
        if self.load(Path(__file__).parent / "beispiel" / "Beispiel.aprog", example=True):
            if not self._sources_button:
                # Verweis statt Knopf: ein Knopf macht die Statuszeile und damit das Fenster höher
                self._sources_button = QtWidgets.QLabel(f'<a href="#">{tr("Quellen und Lizenzen")}</a>')
                self._sources_button.setToolTip(tr("Herkunft der Messungen im Beispielprojekt"))
                self._sources_button.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.LinksAccessibleByMouse
                                                             | QtCore.Qt.TextInteractionFlag.LinksAccessibleByKeyboard)
                self._sources_button.linkActivated.connect(lambda _: self._show_sources())
                self.statusBar().addPermanentWidget(self._sources_button)
            self._sources_button.show()
            self.statusBar().showMessage(tr("Beispielprojekt: unabhängige Messungen verschiedener Substanzen. "
                                            "Zum Behalten unter eigenem Namen speichern."), 15000)

    def _show_sources(self) -> None:
        folder = Path(__file__).parent / "beispiel"
        box = QtWidgets.QDialog(self)
        box.setWindowTitle(tr("Quellen und Lizenzen"))
        text = QtWidgets.QPlainTextEdit("\n\n".join((folder / n).read_text(encoding="utf-8")
                                                    for n in ("QUELLE.md", "LIZENZEN.txt")))
        text.setReadOnly(True)
        QtWidgets.QVBoxLayout(box).addWidget(text)
        box.resize(720, 520)
        box.show()

    def load(self, p: Path, *, recovery=False, example=False) -> bool:
        if not self._confirm_changes("Vor dem Öffnen speichern?"):
            return False
        choices = self._reassign(session.external_references(p), "liegt außerhalb der Projektkopie (ältere Version).",
                                 "ohne diese Datei öffnen")
        if choices is None:
            return False
        self._leave_start()
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        if self._vergleich_dialog:  # zeigt die bisherige Sitzung
            self._vergleich_dialog.close()
            self._vergleich_dialog.deleteLater()
            self._vergleich_dialog = None
        if self._blatt_dialog:
            self._blatt_dialog.close()
            self._blatt_dialog.deleteLater()
            self._blatt_dialog = None
        if self._karte_dialog:
            self._karte_dialog.close()
            self._karte_dialog.deleteLater()
            self._karte_dialog = None
        try:
            errors = session.load(self, p, *choices)
        except Exception as e:
            QtWidgets.QMessageBox.warning(self, tr("Auswertung nicht geöffnet"), tr(str(e)))
            return False
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        if self.vergleich:
            self._compare_window().show()
        if self.karte.get("files"):
            self.series_map()
        self.history.rebase()  # Öffnen ist kein Rückgängig-Schritt
        self._clear_backup()
        self.session_path = None if errors or recovery or example else p  # nie in den Beispielordner speichern
        if self._sources_button:
            self._sources_button.hide()
        self._saved = None if recovery else self._state()
        if not (recovery or example):
            self._remember(p)
        title = "Wiederhergestellt – bitte speichern" if recovery else p.name
        self.setWindowTitle(tr(f"Peakwerk {__version__} – {title}"))
        if errors:
            QtWidgets.QMessageBox.warning(self, tr("Nicht alles geladen"), tr("\n".join(errors)))
        return not errors

    def save(self) -> bool:
        if not self.session_path:
            return self.save_as()
        return self._save_to(self.session_path)

    def _save_to(self, path: Path) -> bool:
        if self._backup is not None and path.resolve() == self._backup.resolve():
            QtWidgets.QMessageBox.warning(self, tr("Speichern"), tr("Bitte außerhalb der automatischen Sicherung speichern."))
            return False
        if any(session.temporary(st[k]) for st, k in session._sources(session.to_dict(self, path.parent))):
            answer = self._ask_temp()
            if answer is None:
                return False
            if answer == "copy":
                return self._save_with_data(path)
        try:
            session.save(self, path)
        except (OSError, ValueError, TypeError) as e:
            QtWidgets.QMessageBox.warning(self, tr("Speichern fehlgeschlagen"), tr(str(e)))
            return False
        self.session_path = path
        self.setWindowTitle(tr(f"Peakwerk {__version__} – {path.name}"))
        self._saved = self._state()
        self._clear_backup()
        self.statusBar().showMessage(tr(f"Gespeichert: {self.session_path}"), 5000)
        return True

    def _ask_temp(self) -> str | None:
        box = QtWidgets.QMessageBox(self)
        box.setWindowTitle(tr("Messdateien liegen im Temp-Ordner"))
        box.setText(tr("Einige Messdateien wurden direkt aus einem Archiv geöffnet und verschwinden, wenn es geschlossen "
                       "wird. Dann findet die gespeicherte Auswertung sie nicht mehr.\n\nMessdateien in einen "
                       "Projektordner neben der Auswertung kopieren?"))
        role = QtWidgets.QMessageBox.ButtonRole
        copy_ = box.addButton(tr("Kopieren und speichern"), role.AcceptRole)
        keep = box.addButton(tr("Nur speichern"), role.DestructiveRole)
        box.addButton(tr("Abbrechen"), role.RejectRole)
        box.exec()
        return "copy" if box.clickedButton() is copy_ else "keep" if box.clickedButton() is keep else None

    def _save_with_data(self, path: Path) -> bool:
        """Projektkopie (``session.export_project``) in einen neuen Ordner neben ``path`` und von dort weiterarbeiten."""
        folder, i = path.with_suffix(""), 2
        while folder.exists():
            folder, i = path.with_name(f"{path.stem} {i}"), i + 1
        try:
            target = session.export_project(self, folder)
            target = target.rename(folder / path.name)
        except (OSError, ValueError, TypeError) as e:
            QtWidgets.QMessageBox.warning(self, tr("Speichern fehlgeschlagen"), tr(str(e)))
            return False
        self._saved = self._state()  # steht in der Kopie: beim Laden nicht nachfragen
        ok = self.load(target)
        self.statusBar().showMessage(tr(f"Gespeichert: {target}"), 10000)
        return ok

    def save_as(self) -> bool:
        start = str(self.session_path or Path(settings().value("last_dir", "")) / f"auswertung{SESSION}")
        f, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Auswertung speichern", start, f"Auswertung (*{SESSION})")
        if not f:
            return False
        return self._save_to(Path(f).with_suffix(SESSION))

    def _reassign(self, paths, problem: str, drop: str):
        """Je Pfad fragen: neu zuordnen oder weglassen. ``None`` bei Abbruch, sonst (weglassen, ersetzen)."""
        box = QtWidgets.QMessageBox
        exclude, replace = [], {}
        for p in paths:
            answer = box.question(self, "Quelle prüfen", f"{p}\n{problem}\n\nJa: neu zuordnen · Nein: {drop}",
                                  box.StandardButton.Yes | box.StandardButton.No | box.StandardButton.Cancel)
            if answer == box.StandardButton.Cancel:
                return None
            if answer == box.StandardButton.No:
                exclude.append(p)
                continue
            new = (QtWidgets.QFileDialog.getOpenFileName(self, "Ersatz wählen", str(Path(p).parent))[0] if Path(p).suffix
                   else QtWidgets.QFileDialog.getExistingDirectory(self, "Ersatz-Experiment wählen", str(Path(p).parent)))
            if not new:
                return None
            replace[p] = new
        return exclude, replace

    def export_project(self) -> None:
        name, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Neuer Projektordner – kopiert vollständige Bruker-Experimente", "Projekt")
        if not name:
            return
        count, size, missing = session.project_overview(self)
        box = QtWidgets.QMessageBox
        choices = self._reassign(missing, "wurde nicht gefunden.", "aus der Kopie ausschließen")
        if choices is None:
            return
        exclude, replace = choices
        count += len(replace)
        text = f"{count} Messdateien oder -ordner, zusammen etwa {size / 1e6:.1f} MB, werden kopiert."
        if exclude:
            text += f"\n\nAusgeschlossen ({len(exclude)}):\n" + "\n".join(exclude)
        if box.question(self, "Projekt kopieren", text, box.StandardButton.Ok | box.StandardButton.Cancel) != box.StandardButton.Ok:
            return
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        try:
            target = session.export_project(self, Path(name), exclude, replace)
        except (OSError, ValueError, TypeError) as exc:
            QtWidgets.QMessageBox.warning(self, tr("Projekt konnte nicht kopiert werden"), tr(str(exc)))
        else:
            self.statusBar().showMessage(tr(f"Projektkopie gespeichert: {target}"), 10000)
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()

    def _state(self) -> dict:
        """Inhalt aller Reiter wie in der .aprog-Datei, ohne Ablageort und gewählten Reiter (die ändern nichts)."""
        d = json.loads(json.dumps(session.to_dict(self, Path())))
        for k in ("base", "tab", "current"):
            d.pop(k, None)
        return d

    def changed(self) -> bool:
        """Seit dem letzten Laden oder Speichern etwas geändert, in irgendeinem Reiter?"""
        return self._state() != self._saved

    def _confirm_changes(self, question: str) -> bool:
        if not self.changed():
            return True
        buttons = QtWidgets.QMessageBox.StandardButton
        b = QtWidgets.QMessageBox.question(self, tr("Auswertung speichern?"),
                                          tr(f"Die Auswertung wurde geändert. {question}"),
                                          buttons.Save | buttons.Discard | buttons.Cancel)
        return b == buttons.Discard or (b == buttons.Save and self.save())

    def start_recovery(self, folder: Path, *, offer: bool) -> None:
        """Nur im echten Programm starten. Jedes Fenster besitzt seine eigene Sicherung."""
        self._backup_dir = folder
        self._timer = QtCore.QTimer(self)
        self._timer.timeout.connect(self._autosave)
        if not offer:
            self._timer.start(60_000)
            return
        buttons = QtWidgets.QMessageBox.StandardButton
        for path in sorted(folder.glob("*.aprog"), reverse=True):
            lock = QtCore.QLockFile(str(path) + ".lock")
            lock.setStaleLockTime(0)
            if not lock.tryLock(0):
                continue
            try:
                if not path.exists():
                    continue
                stamp = QtCore.QFileInfo(str(path)).lastModified().toString("dd.MM.yyyy HH:mm")
                answer = QtWidgets.QMessageBox.question(
                    self, tr("Auswertung wiederherstellen"),
                    tr(f"Ungespeicherte Auswertung vom {stamp} wiederherstellen?\n"
                    "Verwerfen löscht diese Sicherung. Abbrechen behält sie für den nächsten Start."),
                    buttons.Yes | buttons.Discard | buttons.Cancel, buttons.Yes)
                if answer == buttons.Cancel:
                    break
                if answer == buttons.Discard:
                    path.unlink(missing_ok=True)
                    continue
                if self.load(path, recovery=True):
                    self._backup, self._backup_lock = path, lock
                    self._backup_state = self._state()
                break
            except OSError as exc:
                QtWidgets.QMessageBox.warning(self, tr("Sicherung"), tr(str(exc)))
            finally:
                if self._backup_lock is not lock:
                    lock.unlock()
        self._timer.start(60_000)

    def _autosave(self) -> None:
        if QtWidgets.QApplication.activeModalWidget() or QtWidgets.QApplication.overrideCursor():
            return
        try:
            state = self._state()
            if state == self._saved:
                self._clear_backup()
                return
            if state == self._backup_state and self._backup.is_file():
                return
            if self._backup is None:
                self._backup_dir.mkdir(parents=True, exist_ok=True)
                stamp = QtCore.QDateTime.currentDateTimeUtc().toString("yyyyMMdd-HHmmss")
                path = self._backup_dir / f"{stamp}-{QtCore.QUuid.createUuid().toString()}.aprog"
                lock = QtCore.QLockFile(str(path) + ".lock")
                lock.setStaleLockTime(0)
                if not lock.tryLock(0):
                    raise OSError(f"Sicherung gesperrt: {path}")
                self._backup, self._backup_lock = path, lock
            session.save(self, self._backup)
            self._backup_state = state
            self.statusBar().showMessage(tr("Lokale Sicherung aktualisiert"), 3000)
        except (OSError, ValueError, TypeError) as exc:
            self.statusBar().showMessage(tr(f"Automatische Sicherung fehlgeschlagen: {exc}"))

    def _clear_backup(self) -> None:
        if self._backup is None:
            return
        try:
            self._backup.unlink(missing_ok=True)
        except OSError as exc:
            self.statusBar().showMessage(tr(f"Sicherung konnte nicht entfernt werden: {exc}"))
        finally:
            self._backup_lock.unlock()
            self._backup = self._backup_lock = self._backup_state = None

    def closeEvent(self, e):  # noqa: N802
        if os.environ.get("PEAKWERK_SMOKE") or self._confirm_changes("Vor dem Beenden speichern?"):
            if hasattr(self, "_timer"):
                self._timer.stop()
            if self._folder_job or self._watcher:
                from . import ordner_view

                ordner_view.stop(self)
            self._clear_backup()
            e.accept()
        else:
            e.ignore()

    # ------------------------------------------------------------ Bild

    def export_image(self) -> None:
        v = self.tabs.currentWidget()
        if isinstance(v, MolView):
            return self._export_molecule(v)
        if not hasattr(v, "plot"):
            QtWidgets.QMessageBox.information(self, tr("Exportieren"), tr("Diese Ansicht hat kein Spektrum."))
            return
        if not isinstance(v, CifView):
            from .abbildung_view import exportieren

            if isinstance(v, NmrView) and v.center.currentIndex() == 1:
                item = v.panel2d.center.ci
            else:
                item = v.plot.getPlotItem()
            f = exportieren(self, item, self.tabs.tabText(self.tabs.currentIndex()))
        else:  # Kristall: wie auf dem Bildschirm, mit Namen und Legende
            f, selected = QtWidgets.QFileDialog.getSaveFileName(self, "Kristallbild exportieren", settings().value("last_dir", ""),
                                                                "PNG (*.png);;SVG (*.svg);;PDF (*.pdf)")
            if not f:
                return
            if not f.lower().endswith((".png", ".svg", ".pdf")):
                f += ".pdf" if selected.startswith("PDF") else ".svg" if selected.startswith("SVG") else ".png"
                if Path(f).exists() and QtWidgets.QMessageBox.question(self, tr("Ersetzen"), tr(f"{f} ersetzen?")) != QtWidgets.QMessageBox.StandardButton.Yes:
                    return
            try:
                v.plot.export(f, int(v.png_scale.currentText()[0]), v.transparent.isChecked())
            except (OSError, ValueError) as exc:
                QtWidgets.QMessageBox.warning(self, tr("Kristallbild"), tr(str(exc)))
                return
        if not f:
            return
        self.statusBar().showMessage(tr(f"Exportiert: {f}"), 5000)

    def _export_molecule(self, v: MolView) -> None:
        if v.molecule is None:
            QtWidgets.QMessageBox.information(self, tr("Exportieren"), tr("Zuerst ein Molekül anzeigen."))
            return
        f, selected = QtWidgets.QFileDialog.getSaveFileName(self, tr("Strukturbild exportieren"), settings().value("last_dir", ""),
                                                            "PNG (*.png);;SVG (*.svg)")
        if not f:
            return
        if not f.lower().endswith((".png", ".svg")):
            f += ".svg" if selected.startswith("SVG") else ".png"
        if not v.save_image(Path(f)):
            QtWidgets.QMessageBox.warning(self, tr("Exportieren"), tr("Speichern fehlgeschlagen: {0}").replace("{0}", f))
            return
        self.statusBar().showMessage(tr(f"Exportiert: {f}"), 5000)

    def reporthead_dialog(self):
        from .reporthead_view import ReportHeadDialog
        ReportHeadDialog(self).exec()

    def export_pdf(self) -> None:
        v = self.tabs.currentWidget()
        if not ((isinstance(v, NmrView) and v.ds) or (isinstance(v, IrView) and v.path)
                or (isinstance(v, MsView) and (v.path or v.formula.text().strip())) or (isinstance(v, (UvView, ChromView, ThermalView, XrdView, PlView, CvView, DecayView, EprView, RamanView, CdView, CifView, DlsView)) and v.path)):
            QtWidgets.QMessageBox.information(self, tr("Bericht"), tr("Zuerst ein 1D-NMR-, IR-, UV/Vis- oder Massenspektrum, Chromatogramm, TGA/DSC, Diffraktogramm, CV, eine Abklingkurve, ein EPR-, Raman-, CD-Spektrum, eine CIF oder DLS-Messung auswählen "
                                              "(MS: oder eine Formel eintragen)."))
            return
        f, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Bericht als PDF", settings().value("last_dir", ""),
                                                     "PDF (*.pdf)")
        if not f:
            return
        f = f if f.lower().endswith(".pdf") else f + ".pdf"
        v.write_pdf(Path(f))
        self.statusBar().showMessage(tr(f"Bericht gespeichert: {f}"), 5000)

    def sample_name(self) -> str:
        nmr = self.views[0]
        return (self.sample.get("name") or nmr._sample_sets()[0] or (self.session_path.stem if self.session_path else "")
                or "Probe")

    def _source(self, view) -> Path | None:
        """Datei der Messung; bei NMR der Ordner der gewählten Probe."""
        if view is self.views[0]:
            sets = view._sample_sets()[1]
            return sets[0].spec.path.parent if sets else None
        return view.path

    def decided(self, view) -> str | None:
        """Im Dialog getroffene Zuordnung; gilt nur für die Datei bzw. den NMR-Ordner, für die sie getroffen wurde."""
        path, role = getattr(view, "sample_role", (None, None))
        return role if path == self._source(view) else None

    def role(self, view) -> str:
        """Zuordnung der Messung im Reiter: Entscheidung, sonst Vorschlag aus Pfad, Probe und Charge."""
        return self.decided(view) or session.suggest(self._source(view), self.sample.get("name", ""),
                                                     self.sample.get("batch", ""))

    def set_role(self, view, role: str) -> None:
        view.sample_role = (self._source(view), role)

    def nmr_sets(self) -> list:
        """NMR-Datensätze der gewählten Probe, leer wenn der Ordner nicht zur Probe gehört."""
        nmr = self.views[0]
        return nmr._sample_sets()[1] if self.belongs(nmr) else []

    def belongs(self, view) -> bool:
        return self.role(view) == "Probe"

    def excluded(self) -> list[str]:
        """Geöffnete Messungen, die nicht in Auswertungen der Probe eingehen."""
        return [f"{v.title}: {self._source(v).name if self._source(v) else 'Eingaben'} ({self.role(v)})"
                for i, v in enumerate(self.views) if i in session.KEYS and not self.belongs(v)]

    def sample_dialog(self) -> None:
        """Probe, Charge und Zuordnung der geöffneten Messungen festlegen."""
        d = QtWidgets.QDialog(self, windowTitle="Probe und Zuordnung")
        s = self.sample
        ident = s.get("id") or uuid.uuid4().hex[:12]  # erst beim Bestätigen gespeichert
        name = QtWidgets.QLineEdit(s.get("name", ""), placeholderText=self.sample_name())
        batch = QtWidgets.QLineEdit(s.get("batch", ""), placeholderText="z. B. DM-123-2")
        form = QtWidgets.QFormLayout(d)
        form.addRow("Probe", name)
        form.addRow("Charge", batch)
        id_label = QtWidgets.QLabel(ident, textInteractionFlags=QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        form.addRow("Kennung", id_label)
        unclear = QtWidgets.QLabel(wordWrap=True, styleSheet="color: #b9770e")
        form.addRow(unclear)
        change = QtWidgets.QLabel(wordWrap=True, objectName="sampleSwitch")
        form.addRow(change)
        before = {i: self.role(self.views[i]) for i in session.KEYS if self._source(self.views[i])}
        label = lambda i: f"{self.views[i].title} · {self._source(self.views[i]).name}"  # noqa: E731
        combos, touched = {}, set()
        for i in session.KEYS:
            v = self.views[i]
            if self._source(v):
                combos[i] = box = KeyComboBox()
                box.addItems(session.ROLES)
                box.setCurrentText(self.role(v))
                box.activated.connect(lambda _, i=i: (touched.add(i), refresh()))
                form.addRow(label(i) + ("" if self.decided(v) else " (Vorschlag)"), box)

        def refresh() -> None:
            for i, box in combos.items():  # Vorschläge folgen Probe und Charge, bis selbst entschieden
                if i not in touched and not self.decided(self.views[i]):
                    box.setCurrentText(session.suggest(self._source(self.views[i]), name.text(), batch.text()))
            names = [label(i) for i, box in combos.items() if box.currentText() == "unklar"]
            unclear.setText("Unklar, bitte zuordnen:\n" + "\n".join(names) if names else "")
            unclear.setVisible(bool(names))
            new = (name.text().strip(), batch.text().strip())
            switching = bool(s.get("name")) and new != (s.get("name", ""), s.get("batch", ""))
            moved = [f"{label(i)}: {before[i]} → {box.currentText()}" for i, box in combos.items()
                     if box.currentText() != before[i]]
            kept = [f"{label(i)}: {self.decided(self.views[i])}" for i in combos
                    if self.decided(self.views[i]) and i not in touched]
            text = (f"Wechsel von {' / '.join(x for x in (s.get('name', ''), s.get('batch', '')) if x)} "
                    f"zu {' / '.join(x for x in new if x) or 'ohne Probenname'}.\n"
                    + ("Ändert sich:\n" + "\n".join(moved) if moved else "Keine Messung wechselt die Zuordnung.")
                    + ("\nBleibt, selbst zugeordnet – bitte prüfen:\n" + "\n".join(kept) if kept else ""))
            change.setText(text if switching else "")
            change.setVisible(switching)
            # andere Probe oder Charge = anderes Material: eigene Kennung, damit Berichte nicht verwechselt werden
            id_label.setText("neu, wird beim Bestätigen vergeben (bisher " + ident + ")" if switching else ident)

        name.textChanged.connect(refresh)
        batch.textChanged.connect(refresh)
        refresh()
        form.addRow(QtWidgets.QLabel("Nur Messungen der Probe gehen in Gesamtprüfung, Strukturaufklärung, Probenbericht "
                                     "und Supporting Information ein. Bei NMR gilt die Zuordnung für den gewählten Probenordner."))
        b = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok | QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        b.accepted.connect(d.accept)
        b.rejected.connect(d.reject)
        form.addRow(b)
        if d.exec() == QtWidgets.QDialog.DialogCode.Accepted:
            new = (name.text().strip(), batch.text().strip())
            fresh = bool(s.get("name")) and new != (s.get("name", ""), s.get("batch", ""))
            self.sample = {**s, "id": uuid.uuid4().hex[:12] if fresh else ident, "name": new[0], "batch": new[1]}
            for i, box in combos.items():
                self.set_role(self.views[i], box.currentText())
            self._sync_nav(self.tabs.currentIndex())
        d.deleteLater()

    def sample_report(self, path: Path | None = None) -> bool:
        """Ein PDF für die ganze Probe: Charakterisierungsabsatz, Gesamtprüfung, dann je Methode mit Daten das Bild
        und die Ergebnisse. Gibt False zurück, wenn nichts ausgewertet ist oder der Dialog abgebrochen wurde."""
        import html

        nmr, ir, ms, *rest = self.views
        sections = []
        lines = characterisation.nmr_lines(self.nmr_sets(), nmr.ds)
        if nmr.ds is not None and lines:
            sections.append(("NMR", nmr.plot, "".join(f"<p>{html.escape(x)}</p>" for x in lines)))
        if ir.path and self.belongs(ir):
            sections.append(("IR", ir.plot, f"<p>{html.escape(ir.exp_line())}</p>" if ir.res else ""))
        ms_text = [x for x in (ms.line(), ms.ea_line() if ms._ea_found() else "") if x]
        if (ms.path or ms_text) and self.belongs(ms):
            sections.append(("MS / Elementaranalyse", ms.plot if ms.path else None,
                             "".join(f"<p>{html.escape(x)}</p>" for x in ms_text)))
        for v in rest:
            if v.path and hasattr(v, "plot") and self.belongs(v):  # Molekül und DC-Laufmittel haben kein Spektrum
                sections.append((v.title, v.plot, (f"<p>{html.escape(v.exp_line())}</p>" if v.exp_line() else "")
                                 + (ui.html_table(v.table, 30) if v.table.rowCount() else "")))
        from . import fragmente, fragmente_view

        rows, rest = fragmente_view.collect(self)
        if rows:
            sections.append((tr("Fragmente aus NMR und IR"), None, fragmente.to_html(rows, rest)))
        mol, props = self.probe_molecule()
        if mol and sections:  # Molekül steht vor den Messungen
            sections.insert(0, (tr("Molekül") + ": " + probe.label(mol), self.views[16].image_of(840, 640),
                                probe.html(mol, props, self.views[16].prediction)))
        if not sections:
            QtWidgets.QMessageBox.information(self, tr("Probenbericht"), tr("Keine Messung der Probe zugeordnet (Menü → Probe → Probe und "
                                              "Zuordnung)." if self.excluded() else "Noch keine Messung geöffnet."))
            return False
        if path is None:
            f, _ = QtWidgets.QFileDialog.getSaveFileName(
                self, "Probenbericht als PDF", str(Path(settings().value("last_dir", "")) / f"{self.sample_name()}.pdf"),
                "PDF (*.pdf)")
            if not f:
                return False
            path = Path(f if f.lower().endswith(".pdf") else f + ".pdf")
        para = self.characterisation_text()
        check = self.crosscheck_text().splitlines()
        s = self.sample
        ident = " · ".join(html.escape(x) for x in (f"{tr('Charge')} {s['batch']}" if s.get("batch") else "",
                                                     f"{tr('Kennung')} {s['id']}" if s.get("id") else "") if x)
        intro = ((f"<p>{ident}</p>" if ident else "")  # nicht verwendete Messungen nennt die Gesamtprüfung
                 + (f"<h3>Charakterisierung</h3><p>{html.escape(para)}</p>" if para else "")
                 + "<h3>Gesamtprüfung</h3><p>" + "<br>".join(html.escape(x) for x in check if x) + "</p>")
        ui.write_report(path, f"Probenbericht – {self.sample_name()}", intro, sections)
        self.statusBar().showMessage(tr(f"Probenbericht gespeichert: {path}"), 5000)
        return True

    def crosscheck_text(self) -> str:
        """Befunde aus den offenen NMR-Datensätzen (1H mit Multipletts, 13C mit Peaks), IR, MS/EA und TGA/DSC."""
        nmr, ir, ms, _uv, _ch, th, *_ = self.views
        ones = [d for d in self.nmr_sets() if hasattr(d, "mults")]
        d1 = [d for d in ones if d.spec.nucleus == "1H" and d.mults]
        d13 = [d for d in ones if d.spec.nucleus == "13C" and d.peaks]
        d1 = [nmr.ds] if any(d is nmr.ds for d in d1) else d1
        d13 = [nmr.ds] if any(d is nmr.ds for d in d13) else d13
        use = self.belongs
        groups = ir.res["groups"] if ir.res and use(ir) else None
        smiles = nmr.smiles.text().strip() or ir.smiles.text().strip()
        skipped = "".join(f"\n{tr('Vergleichsdaten' if x.endswith('(Referenz)') else 'Nicht verwendet')}: {x}"
                          for x in self.excluded())
        return crosscheck.report(crosscheck.check(
            d1[0].mults if d1 else None, [p.ppm for p in core.drop_solvent(d13[0].spec, d13[0].peaks)] if d13 else None,
            groups, smiles, hrms=(ms.formula.text(), ms.adduct.currentText(), ms._found() if use(ms) else None),
            hrms_tol=ms.tol.value(),
            ea=(ms.formula.text(), ms._ea_found() if use(ms) else {}, ms.solvate.text()),
            tga=[(st.onset, st.loss) for st in th.result.steps] if th.path and use(th) and th.kind.currentText() == "TGA" else None,
            dsc_melt=next((e.onset for e in th.result if e.kind == "endo"), None)
            if th.path and use(th) and th.kind.currentText() == "DSC" else None, mp=self.sample.get("mp", ""))) + skipped

    def _formula(self) -> dict | None:
        """Summenformel aus dem MS-Reiter, sonst aus dem SMILES des NMR-Reiters."""
        from . import chem
        from .ms import core as msc

        nmr, _ir, ms, *_ = self.views
        for get in (ms._formula, lambda: msc.parse_formula(chem.formula(chem.parse_smiles(nmr.smiles.text())))
                    if nmr.smiles.text().strip() else None):
            try:
                f = get()
            except (ValueError, KeyError):
                f = None
            if f:
                return f
        return None

    def _molar_mass(self) -> float | None:
        from .ms import core as msc

        f = self._formula()
        return msc.average_mass(f) if f else None

    def publish_dialog(self) -> None:
        from .publication_view import PublicationDialog

        dialog = PublicationDialog(self)
        dialog.exec()
        dialog.deleteLater()

    def sample_head(self) -> str:
        s = self.sample
        return characterisation.sample_line(s.get("mass", 0.0), self._molar_mass(), s.get("theo", 0.0),
                                            s.get("appearance", ""), s.get("mp", ""), s.get("rf", ""), s.get("eluent", ""),
                                            characterisation.rotation_line(s.get("alpha", ""), s.get("conc", ""), s.get("path_dm", "1"),
                                                                           s.get("rot_solvent", ""), s.get("rot_temp", "20")))

    def characterisation_text(self) -> str:
        nmr, ir, ms, uv, ch, th, xrd, pl, cv, dec, epr, ram, cd, _cif, dls, *_ = self.views
        line = lambda v: v.exp_line() if self.belongs(v) else ""  # noqa: E731  nur Messungen der Probe
        own_ms = self.belongs(ms)
        return characterisation.paragraph([self.sample_head()] + characterisation.nmr_lines(self.nmr_sets(), nmr.ds),
                                          "; ".join(x for x in (line(ir) if ir.res else "", line(ram)) if x), ms.line() if own_ms else "",
                                          "; ".join(x for x in (line(uv), line(cd), line(pl), line(dec)) if x),
                                          ms.ea_line() if own_ms and ms._ea_found() else "", line(ch),
                                          line(th) if th.path else "", "; ".join(x for x in (line(xrd), line(dls)) if x),
                                          "; ".join(x for x in (line(cv), line(epr), self._evans_line()) if x))

    def _evans_line(self) -> str:
        s = self.sample
        try:
            dd, c, t = (float(str(s.get(k, d)).replace(",", ".") or d) for k, d in (("evans_dd", 0), ("evans_c", 0), ("evans_t", 298)))
        except ValueError:
            return ""
        return characterisation.evans_line(dd, c, t, self._molar_mass(), s.get("evans_solvent", ""))

    def characterisation(self) -> None:
        d = QtWidgets.QDialog(self, windowTitle="Charakterisierung für den Experimentalteil")
        d.resize(820, 480)
        t = QtWidgets.QPlainTextEdit(self.characterisation_text())
        s = self.sample
        mass = QtWidgets.QDoubleSpinBox(decimals=1, maximum=1e6, value=s.get("mass", 0.0), suffix=" mg")
        theo = QtWidgets.QDoubleSpinBox(decimals=3, maximum=1e5, value=s.get("theo", 0.0), suffix=" mmol")
        theo.setToolTip(tr("Theoretische Stoffmenge (Unterschusskomponente) für die Ausbeute in %"))
        texts = {k: QtWidgets.QLineEdit(s.get(k, ""), placeholderText=ph) for k, ph in (
            ("appearance", "z. B. colourless solid"), ("mp", "z. B. 75-77"), ("rf", "z. B. 0.30"),
            ("eluent", "z. B. PE/EtOAc 4:1"), ("alpha", "α gemessen, z. B. +0.123"), ("conc", "c in g/100 mL"),
            ("path_dm", "l in dm"), ("rot_solvent", "z. B. CHCl3"), ("rot_temp", "T in °C"),
            ("evans_dd", "Δδ in ppm"), ("evans_c", "c in mmol/L"), ("evans_solvent", "z. B. CD2Cl2"), ("evans_t", "T in K"))}
        texts["evans_t"].setText(s.get("evans_t", "298"))
        texts["path_dm"].setText(s.get("path_dm", "1"))
        texts["rot_temp"].setText(s.get("rot_temp", "20"))
        mw = self._molar_mass()
        form = QtWidgets.QFormLayout()
        form.addRow("Ausbeute", ui_row(mass, QtWidgets.QLabel("von"), theo,
                                       QtWidgets.QLabel(f"M = {mw:.2f} g/mol" if mw else "M: Formel im MS-Reiter oder SMILES")))
        form.addRow("Aussehen", texts["appearance"])
        form.addRow("Smp. (°C)", texts["mp"])
        form.addRow("Rf", ui_row(texts["rf"], QtWidgets.QLabel("Laufmittel"), texts["eluent"]))
        form.addRow("Drehwert", ui_row(texts["alpha"], QtWidgets.QLabel("°   c (g/100 mL)"), texts["conc"],
                                       QtWidgets.QLabel("l (dm)"), texts["path_dm"], QtWidgets.QLabel("in"), texts["rot_solvent"],
                                       QtWidgets.QLabel("bei (°C)"), texts["rot_temp"]))
        form.addRow("Evans", ui_row(texts["evans_dd"], QtWidgets.QLabel("ppm   c (mmol/L)"), texts["evans_c"],
                                    QtWidgets.QLabel("in"), texts["evans_solvent"], QtWidgets.QLabel("T (K)"), texts["evans_t"]))
        texts["evans_dd"].setToolTip(tr("Verschiebung des Lösungsmittel-Referenzsignals (Koaxialröhrchen) durch die "
                                     "paramagnetische Probe; diamagnetische Korrektur aus der Molmasse"))

        def update() -> None:
            self.sample = {**self.sample, "mass": mass.value(), "theo": theo.value(), **{k: w.text() for k, w in texts.items()}}
            t.setPlainText(self.characterisation_text())

        mass.valueChanged.connect(lambda _: update())
        theo.valueChanged.connect(lambda _: update())
        for w in texts.values():
            w.editingFinished.connect(update)
        lay = QtWidgets.QVBoxLayout(d)
        lay.addLayout(form)
        lay.addWidget(t)
        lay.addWidget(QtWidgets.QLabel("Probe, 1H, 13C, 19F, 31P, IR, UV/Vis, HRMS, Elementaranalyse, Fluoreszenz, HPLC/GC, TGA/DSC, PXRD, DLS und CV aus den offenen "
                                       "Auswertungen. Der Text ist bearbeitbar; eine Änderung oben erzeugt ihn neu."))
        b = QtWidgets.QDialogButtonBox()
        b.addButton("Kopieren", QtWidgets.QDialogButtonBox.ButtonRole.AcceptRole).clicked.connect(
            lambda: QtWidgets.QApplication.clipboard().setText(t.toPlainText()))
        b.addButton(QtWidgets.QDialogButtonBox.StandardButton.Close).clicked.connect(d.close)
        lay.addWidget(b)
        d.show()
        self._char_dialog = d

    def substances(self) -> None:
        from .substance_view import SubstanceDialog

        dialog = SubstanceDialog(self)
        dialog.exec()
        dialog.deleteLater()

    def display_dialog(self) -> None:
        """Farben, Linien und Beschriftungen der gerade gezeigten Methode; dauerhaft gespeichert."""
        v = self.tabs.currentWidget()
        method = display.method_of(v)
        if method not in display.NAMES:
            QtWidgets.QMessageBox.information(self, tr("Anzeige"), tr("Für diese Seite gibt es keine Anzeigeeinstellungen. "
                                              "Das Kristallbild hat eigene Schalter in der Seitenleiste."))
            return
        dialog = display.DisplayDialog(method, self)
        if dialog.exec():
            display.apply(v)
        dialog.deleteLater()

    def compare_candidates(self) -> None:
        from .candidate_view import CandidateDialog

        dialog = CandidateDialog(self)
        dialog.exec()
        dialog.deleteLater()

    def _set_language(self, on: bool) -> None:
        settings().setValue("language", "en" if on else "de")
        QtWidgets.QMessageBox.information(self, tr("Language / Sprache"), tr("Gilt nach dem Neustart. / Takes effect after restart."))

    def _calculator(self) -> None:
        from .calcdialog import CalcDialog

        self._calc_dialog = CalcDialog(self)
        self._calc_dialog.show()

    def _tool(self, name: str) -> None:
        from . import tabledialog

        dialog = self._tool_dialogs.get(name)
        if dialog is None:
            dialog = getattr(tabledialog, name)(self)
            dialog.restore(self.tool_states.get(name, {}))
            if name == "dosy_dialog":
                def source():
                    from .nmr import dosy
                    rows, delta, big = self.views[0].dosy_rows()
                    shift = dosy.correction(self.views[0].ds.spec.path)["shift"]
                    return rows, {"percent": False, "delta": delta*1000, "big": big*1000, "shift": shift*1000}, ["g (T/m)", "I"]
                dialog.set_source(source, "Aus Spektrum übernehmen",
                                  key=lambda: self.views[0].ds.spec.path if self.views[0].ds else None)
                dialog.map_panel.set_source(self.views[0].dosy_map_source)
            elif name == "calibration_dialog":
                def source():
                    uv = self.views[3]
                    if not uv.calibration_points:
                        raise ValueError("Keine UV-Kalibrierpunkte vorhanden.")
                    return uv.calibration_points, {}, [f"c ({uv.calibration_unit})", f"A ({uv.calibration_nm or 'λ'} nm)"]
                dialog.set_source(source, key=lambda: self.views[3].calibration_points)
                if self.views[3].calibration_points and not len(dialog.values()):
                    dialog.import_measurements()
            elif name == "arrhenius_dialog":
                dialog.set_source(lambda: (series.arrhenius_rows(self.series), {"kelvin": True}, ["T (K)", "k (1/s)", "u(k) (1/s)"]),
                                  key=lambda: series.arrhenius_rows(self.series))
                if self.series.get("samples") and not len(dialog.values()):
                    dialog.import_measurements()
            self._tool_dialogs[name] = dialog
            dialog.finished.connect(lambda _, n=name, d=dialog: self.tool_states.update({n: d.state()}))
            i18n.translate_tree(dialog)
        self._tool_dialog = dialog
        if hasattr(dialog, "check_source"):  # die Reaktionsverfolgung hat keine einzelne Quelldatei
            dialog.check_source()
        dialog.show()
        dialog.raise_()

    def table_tool_state(self) -> dict:
        return self.tool_states | {name: dialog.state() for name, dialog in self._tool_dialogs.items()}

    def restore_table_tools(self, state: dict) -> None:
        for dialog in self._tool_dialogs.values():
            dialog.close()
            dialog.deleteLater()
        self._tool_dialogs.clear()
        self.tool_states = dict(state)

    def _lookup(self, kind: str) -> None:
        from .lookup_view import LookupDialog

        self._lookup_dialog = LookupDialog(self, kind)
        i18n.translate_tree(self._lookup_dialog)
        self._lookup_dialog.show()

    def series_dialog(self):
        """Nicht modal: Proben lassen sich in den Reitern nachbearbeiten, während die Liste offen bleibt."""
        from .series_view import SeriesDialog

        self._series = SeriesDialog(self)
        self._undo_keys(self._series, "series")
        self._series.show()
        return self._series

    def fragment_dialog(self) -> None:
        from .fragmente_view import FragmentDialog

        dialog = FragmentDialog(self)  # nicht modal: der Sprung zum Signal bleibt sichtbar
        dialog.setAttribute(QtCore.Qt.WidgetAttribute.WA_DeleteOnClose)
        dialog.show()

    def substance_search(self) -> None:
        from .nmr import suche_view

        suche_view.open_dialog(self)  # nicht modal: die Treffer liegen über dem Spektrum

    def crosscheck(self) -> None:
        QtWidgets.QMessageBox.information(self, tr("Probe gesamt prüfen"), self.crosscheck_text())

    def batch(self, folder: Path | None = None, out: Path | None = None) -> int:
        """Alle 1D-Experimente eines Datenordners auswerten und als CSV speichern; gibt die Zeilenzahl zurück."""
        from .nmr import batch
        folder = folder or QtWidgets.QFileDialog.getExistingDirectory(self, "Datenordner mit NMR-Proben",
                                                                      settings().value("last_dir", ""))
        if not folder:
            return 0
        bar = QtWidgets.QProgressDialog("Werte aus …", "Abbrechen", 0, 1, self)
        bar.setWindowModality(QtCore.Qt.WindowModality.WindowModal)

        def step(i: int, n: int) -> bool:
            bar.setMaximum(n)
            bar.setValue(i)
            QtWidgets.QApplication.processEvents()
            return not bar.wasCanceled()

        rows = list(batch.evaluate(Path(folder), step))
        bar.close()
        if not rows:
            QtWidgets.QMessageBox.information(self, tr("Stapelauswertung"), tr(f"In {folder} wurde kein 1D-Experiment gefunden."))
            return 0
        while True:  # Datei in Excel offen = gesperrt: die minutenlang berechneten Zeilen nicht wegwerfen
            if out is None:
                f, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Ergebnis speichern",
                                                             str(Path(settings().value("last_dir", "")) / "auswertung.csv"),
                                                             "CSV für Excel (*.csv)")
                if not f:
                    return 0
                out = Path(f if f.lower().endswith(".csv") else f + ".csv")
            try:
                batch.write_csv(rows, out)
                break
            except OSError as e:
                QtWidgets.QMessageBox.warning(self, tr("Stapelauswertung"), tr(f"{out} lässt sich nicht schreiben ({e}).\n"
                                              "Ist die Datei noch in Excel offen? Schließen oder anderen Namen wählen."))
                out = None
        self.statusBar().showMessage(tr(f"{len(rows)} Experimente ausgewertet: {out}"), 8000)
        return len(rows)

    def export_jcamp(self) -> None:
        v = self.tabs.currentWidget()
        ds = v.ds if isinstance(v, NmrView) else None
        if ds is None:
            QtWidgets.QMessageBox.information(self, tr("JCAMP-DX"), tr("Zuerst ein 1D-NMR-Spektrum auswählen."))
            return
        f, _ = QtWidgets.QFileDialog.getSaveFileName(self, "JCAMP-DX exportieren", settings().value("last_dir", ""),
                                                     "JCAMP-DX (*.jdx *.dx)")
        if not f:
            return
        f = f if f.lower().endswith((".jdx", ".dx")) else f + ".jdx"
        core.write_jcamp(ds.spec, Path(f))
        self.statusBar().showMessage(tr(f"Exportiert: {f}"), 5000)

    # Methode → (Datentyp, x-Einheit, y-Einheit) für JCAMP-DX
    _XY_EXPORT = {"IrView": ("INFRARED SPECTRUM", "1/CM", "ARBITRARY UNITS"),
                  "RamanView": ("RAMAN SPECTRUM", "1/CM", "ARBITRARY UNITS"),
                  "UvView": ("UV/VIS SPECTRUM", "NANOMETERS", "ABSORBANCE"),
                  "XrdView": ("X-RAY DIFFRACTION", "2THETA (DEGREES)", "COUNTS")}

    def _export_source(self, v):
        """(Quellpfad, Formatliste) der aktiven Ansicht oder None. Format = (Filtertext, Endung, Schreibfunktion(Pfad))."""
        from . import exporters as ex  # erst beim Export laden

        name = type(v).__name__
        if name in self._XY_EXPORT:
            if getattr(v, "path", None) is None:
                return None
            if name == "IrView":  # shortcut: IR-View hat keine x/y-Attribute; _load() liefert normierte Absorbanz, nachrüsten wenn view.py frei ist
                d = v._load()
                if d is None:
                    return None
                x, y = d[0], d[1]
            else:
                x, y = (v.tt, v.y) if name == "XrdView" else (v.x, v.y)
            dt, xu, yu = self._XY_EXPORT[name]
            return v.path, [("JCAMP-DX (*.jdx *.dx)", ".jdx",
                             lambda p: ex.write_jcamp_xy(p, x, y, v.path.stem, dt, xu, yu))]
        if name == "MsView":
            if getattr(v, "path", None) is None or getattr(v, "x", None) is None:
                return None
            return v.path, [
                ("JCAMP-DX Peaktabelle (*.jdx *.dx)", ".jdx", lambda p: ex.write_jcamp_ms(p, v.x, v.y, v.path.stem)),
                ("mzML (*.mzML)", ".mzML", lambda p: ex.write_mzml(p, v.x, v.y, v.path.stem))]
        if name == "NmrView":
            ds = v.ds
            if ds is None:
                return None
            return ds.spec.path, [
                ("JCAMP-DX (*.jdx *.dx)", ".jdx", lambda p: core.write_jcamp(ds.spec, p)),
                ("nmrML (*.nmrML)", ".nmrML", lambda p: ex.write_nmrml(p, ds.spec))]
        return None

    def export_excel(self) -> None:
        """Menü „Tabellen und Kurven als Excel …“: was der aktive Reiter zeigt, als .xlsx."""
        v = self.tabs.currentWidget()
        sheets = ui.tab_sheets(v)
        if not sheets:
            QtWidgets.QMessageBox.information(self, tr("Exportieren"), tr("Diese Ansicht hat noch keine Tabellen oder Kurven."))
            return
        ui.save_xlsx(self, sheets, f"{self.tabs.tabText(self.tabs.currentIndex())}.xlsx".replace("/", "-"))

    def export_as(self) -> None:
        """Menü „Exportieren als …“: Daten der aktiven Methode als JCAMP-DX/nmrML/mzML schreiben (nie in den Messdatenordner)."""
        v = self.tabs.currentWidget()
        src = self._export_source(v)
        if src is None:
            QtWidgets.QMessageBox.information(self, tr("Exportieren"), tr("Für diese Ansicht gibt es keinen Austauschformat-Export "
                                              "oder es ist noch nichts geladen."))
            return
        path, formats = src
        start = settings().value("export_dir", "") or QtCore.QStandardPaths.writableLocation(
            QtCore.QStandardPaths.StandardLocation.DocumentsLocation)
        f, chosen = QtWidgets.QFileDialog.getSaveFileName(self, "Exportieren als", start, ";;".join(t for t, _, _ in formats))
        if not f:
            return
        fmt = next((x for x in formats if x[0] == chosen), None) or next(
            (x for x in formats if Path(f).suffix.lower() == x[1].lower()), formats[0])
        out = Path(f)
        if out.suffix.lower() not in (".jdx", ".dx", ".nmrml", ".mzml"):
            out = out.with_name(out.name + fmt[1])
        src_dir = Path(path).resolve()
        src_dir = src_dir if src_dir.is_dir() else src_dir.parent
        if out.resolve().parent == src_dir or src_dir in out.resolve().parents:
            QtWidgets.QMessageBox.warning(self, tr("Exportieren"), tr("Nicht in den Messdatenordner schreiben – bitte anderen Ordner wählen."))
            return
        try:
            fmt[2](out)
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, tr("Exportieren"), f"{out.name}: {tr(str(e))}")
            return
        settings().setValue("export_dir", str(out.parent))
        self.statusBar().showMessage(tr(f"Exportiert: {out}"), 5000)

    def eventFilter(self, obj, e):  # noqa: N802
        """Dateien und Ordner überall im Fenster annehmen – auch über dem Spektrum, das Ablagen sonst abfängt.
        Text (z. B. Literaturdaten ins Textfeld) wird normal weitergereicht."""
        history_ = getattr(self, "history", None)
        if history_ and history_.watch(obj, e):
            return True
        t = e.type()
        if t in (QtCore.QEvent.Type.DragEnter, QtCore.QEvent.Type.DragMove, QtCore.QEvent.Type.Drop):
            paths = self._dropped(e.mimeData())
            dlg, card = self._vergleich_dialog, self._karte_dialog
            if paths and isinstance(obj, QtWidgets.QWidget) and obj.window() in (self, dlg, card):
                e.acceptProposedAction()
                if t == QtCore.QEvent.Type.Drop:
                    if obj.window() is self:
                        if any(mixed_folder(x) for x in paths):  # nach dem Ablegen, sonst wartet der Explorer auf den Dialog
                            QtCore.QTimer.singleShot(0, lambda: self.open_paths(paths))
                        else:
                            self.open_paths(paths)
                    else:
                        (card if obj.window() is card else dlg).add_paths([p.resolve() for p in paths])
                return True
        return ui.table_event(obj, e) or super().eventFilter(obj, e)

    @staticmethod
    def _dropped(mime: QtCore.QMimeData) -> list[Path]:
        return [Path(u.toLocalFile()) for u in mime.urls() if u.isLocalFile()] if mime.hasUrls() else []

    def open_paths(self, paths: list[Path]) -> None:
        from . import tabelle_view

        groups = self._comparable(paths) if len(paths) > 1 else {}
        groups = {m: ps for m, ps in groups.items() if len(ps) >= 2}
        if groups:
            answer = self._ask_compare(groups)
            if answer is None:
                return
            if answer == "compare":
                for method, ps in groups.items():
                    self.compare(method, ps)
                compared = {p for ps in groups.values() for p in ps}
                paths = [p for p in paths if p.resolve() not in compared]
        noted = self._temp_noted
        with tabelle_view.batch():  # gleich aufgebaute Tabellen nur einmal erfragen
            done = [p for p in paths if self.open_path(p) is not False]
        if done and self._temp_noted == noted:  # sonst verdeckt die Meldung den Temp-Hinweis
            self.statusBar().showMessage(tr(f"Geöffnet: {', '.join(p.name for p in done)}"), 5000)

    def _temp_note(self, paths) -> None:
        if self._temp_noted or not any(session.temporary(p) for p in paths):
            return
        self._temp_noted = True
        self.statusBar().showMessage(tr("Aus einem Archiv geöffnet (Temp-Ordner): Die Datei verschwindet beim Schließen "
                                        "des Archivs und steht nicht unter „Zuletzt geöffnet“."), 20000)

    # ------------------------------------------------------------ Proben vergleichen

    def _comparable(self, paths: list[Path]) -> dict[str, list[Path]]:
        from . import vergleich_view

        groups: dict[str, list[Path]] = {}
        for p in (p.resolve() for p in paths):
            if m := vergleich_view.classify(self, p):
                groups.setdefault(m, []).append(p)
        return groups

    def _ask_compare(self, groups: dict[str, list[Path]]) -> str | None:
        from .vergleich import METHODS

        box = QtWidgets.QMessageBox(self)
        box.setWindowTitle(tr("Mehrere Proben"))
        found = ", ".join(f"{tr(METHODS[m])} ({len(ps)})" for m, ps in groups.items())
        box.setText(tr("Mehrere Dateien derselben Methode: {a}. Vergleichen oder einzeln öffnen?").format(a=found))
        role = QtWidgets.QMessageBox.ButtonRole
        compare = box.addButton(tr("Vergleichen"), role.AcceptRole)
        single = box.addButton(tr("Einzeln öffnen"), role.ActionRole)
        box.addButton(tr("Abbrechen"), role.RejectRole)
        box.setDefaultButton(compare)
        box.exec()
        return "compare" if box.clickedButton() is compare else "single" if box.clickedButton() is single else None

    def _compare_window(self):
        if self._vergleich_dialog is None:
            from .vergleich_view import CompareDialog

            self._vergleich_dialog = CompareDialog(self)
            self._undo_keys(self._vergleich_dialog, "vergleich")
        return self._vergleich_dialog

    def series_map(self) -> None:
        if self._karte_dialog is None:
            from .karte_view import MapDialog

            self._karte_dialog = MapDialog(self)
            i18n.translate_tree(self._karte_dialog)
            self._undo_keys(self._karte_dialog, "karte")
        self._karte_dialog.show()
        self._karte_dialog.raise_()

    def compare(self, method: str, paths: list[Path], only: list[str] | None = None) -> None:
        dlg = self._compare_window()
        dlg.add(method, paths, only)
        for p in paths:
            self._remember(p)
        self._temp_note(paths)
        dlg.show()
        dlg.raise_()

    def compare_samples(self) -> None:
        """Menü: vorhandenen Vergleich zeigen, sonst Dateien wählen."""
        if not self.vergleich:
            files, _ = QtWidgets.QFileDialog.getOpenFileNames(self, tr("Proben vergleichen"),
                                                              settings().value("last_dir", ""))
            if not files:
                return
            groups = self._comparable([Path(f) for f in files])
            if not groups:
                QtWidgets.QMessageBox.information(self, tr("Proben vergleichen"),
                                                  tr("Keine vergleichbare Datei sicher erkannt."))
                return
            for method, ps in groups.items():
                self.compare(method, ps)
            return
        dlg = self._compare_window()
        dlg.show()
        dlg.raise_()

    def nanoparticle_sheet(self) -> None:
        if self._blatt_dialog is None:
            from .blatt_view import SheetDialog

            self._blatt_dialog = SheetDialog(self)
            i18n.translate_tree(self._blatt_dialog)
            self._undo_keys(self._blatt_dialog, "blatt")
        self._blatt_dialog.show()
        self._blatt_dialog.raise_()

    def show_help(self) -> None:
        """Kurzhilfe der aktiven Methode (F1)."""
        from .hilfe import hilfe_text

        v = self.tabs.currentWidget()
        text = hilfe_text(v) if v is not None else ""
        QtWidgets.QMessageBox.information(self, tr("Kurzhilfe"), tr(text or "Für diese Ansicht gibt es noch keine Kurzhilfe."))

    def open_error_log(self) -> None:
        path = error_log_path()
        path.parent.mkdir(parents=True, exist_ok=True)
        path.touch(exist_ok=True)
        QtGui.QDesktopServices.openUrl(QtCore.QUrl.fromLocalFile(str(path)))

    def start_update_check(self, fetch=None) -> None:
        """Höchstens einmal pro Tag im Hintergrund nach einer neuen Version fragen; nur ein Hinweis, kein Download."""
        import datetime
        import threading

        today = datetime.date.today().isoformat()
        if not settings().value("update/check", True, bool) or settings().value("update/last", "", str) == today:
            return
        settings().setValue("update/last", today)
        fetch = fetch or fetch_latest_release

        def work() -> None:
            found = fetch()
            if found and version_newer(found[0], __version__):
                self.update_found.emit(*found)

        thread = threading.Thread(target=work, daemon=True)
        ui.when_finished(thread.is_alive)
        thread.start()

    def _show_update(self, tag: str, url: str) -> None:
        label = QtWidgets.QLabel(f'Neue Version {tag} verfügbar: <a href="{url}">Seite öffnen</a>')
        label.setOpenExternalLinks(True)
        self.statusBar().addPermanentWidget(label)

    def _help(self) -> None:
        QtWidgets.QMessageBox.information(self, tr("Bedienung"), (
            tr("Spektrum:\n"
            "• Zoom: Bereich mit der linken Maustaste ziehen (nur waagrecht, die Höhe passt sich an)\n"
            "• Doppelklick: ganzes Spektrum\n"
            "• Mausrad: Intensität (die Basislinie bleibt stehen), Strg + Mausrad: Zoom in x\n"
            "• Esc: zurück zum Zoom-Werkzeug\n\n"
            "NMR-Werkzeuge (Leiste über dem Spektrum):\n"
            "• Integral / Multiplett: Bereiche nacheinander ziehen\n"
            "• Referenz: auf Peak klicken, Sollwert eingeben\n"
            "• Literatur: Daten einfügen und abgleichen\n"
            "• Befehlszeile unter dem Spektrum wie in TopSpin (lb, si, efp, apk, pp …, help)\n\n"
            "Plot exportieren: Rechtsklick ins Spektrum → Export.")))


def _smoke_deep(w: MainWindow) -> bool:
    """Build-Prüfung der Auswertungsmodule im gebauten Programm (nur wenn ein IR-Spektrum mitgegeben wurde):
    IR-Analyse, SMILES-Abgleich, Kreuzprüfung und PDF-Bericht in einen Temp-Ordner."""
    import tempfile
    import traceback

    ir = w.views[1]
    if not ir.path:
        return True
    try:
        from .cif import core as cif

        if len(cif.symops(cif.loops("data_test\n_cell_length_a 10\n_space_group_IT_number 14\n"))) != 4:
            return False
        mol = w.views[16]  # RDKit im Build: lesen, Kennungen, Strukturbild
        mol.query.setText("CC(=O)Oc1ccccc1C(=O)O")
        mol.search()
        if mol.molecule is None or mol.molecule.inchikey != "BSYNRYMUTXBXSQ-UHFFFAOYSA-N" or mol.image_of(200, 150).isNull():
            return False
        if ir.smiles.text() != mol.molecule.smiles:  # Probenmolekül aus dem Molekül-Reiter kommt im IR-Reiter an
            return False
        ir.smiles.setText(tr("CC(C)=O"))
        ir.analyse()
        w.crosscheck_text()
        from .candidate_view import CandidateDialog

        dialog = CandidateDialog(w)
        if not dialog.results:
            return False
        from .assignment_view import AssignmentDialog

        visual = AssignmentDialog(dialog, dialog.results[0].smiles, dialog.data)
        visual.select_atom(0)
        if not visual.selected:
            return False
        dialog.deleteLater()
        with tempfile.TemporaryDirectory() as t:
            from . import substances
            from .substance_view import SubstanceDialog

            crystal = w.views[13]
            if crystal.path:
                crystal.style.setCurrentText("Ellipsoide (70 %)")
                for suffix in ("png", "pdf", "svg"):
                    image = Path(t) / f"crystal.{suffix}"
                    crystal.plot.export(str(image))
                    if image.stat().st_size < 1000:
                        return False

            w.substance_path = Path(t) / "smoke.sqlite3"
            library = SubstanceDialog(w)
            substances.save(w.substance_path, library.active())
            library.reload()
            if not library.rows:
                return False
            library.deleteLater()
            from . import publication_export
            from .publication_view import PublicationDialog

            publication = PublicationDialog(w)
            package = publication_export.export(Path(t) / "SI", publication.content, publication.language.currentText())
            if not all((package / f"Supporting-Information.{ext}").stat().st_size for ext in ("docx", "tex", "pdf")):
                return False
            publication.deleteLater()
            ir.write_pdf(Path(t) / "ir.pdf")
            ok = bool(ir.res and ir.res["groups"]) and (Path(t) / "ir.pdf").stat().st_size > 0
        print("Smoke IR:", "ok" if ok else "keine Gruppen/PDF")
        return ok
    except Exception:
        traceback.print_exc()
        return False


def show_error(kind, exc, tb) -> None:
    """Fehler hinter einem Knopf: PySide schreibt sie sonst nur in die Konsole, und die fehlt im Windows-Build
    (console=False) – ein fehlgeschlagenes Speichern sähe dann aus wie ein gelungenes."""
    import traceback

    text = "".join(traceback.format_exception(kind, exc, tb))
    if sys.stderr:
        sys.stderr.write(text)
    box = QtWidgets.QMessageBox(QtWidgets.QMessageBox.Icon.Critical, "Fehler", f"Das hat nicht geklappt:\n{exc}",
                                parent=QtWidgets.QApplication.activeWindow())
    box.setDetailedText(text)
    box.exec()


def install_qt_translation(app: QtWidgets.QApplication) -> QtCore.QTranslator | None:
    """Qts eigene Texte (OK, Abbrechen, Schließen, Ja/Nein, Kontextmenüs) deutsch, außer bei englischer Oberfläche."""
    if settings().value("language", "de") == "en":
        return None
    translator = QtCore.QTranslator(app)
    if not translator.load("qtbase_de", QtCore.QLibraryInfo.path(QtCore.QLibraryInfo.LibraryPath.TranslationsPath)):
        return None
    app.installTranslator(translator)
    return translator


def main() -> None:
    # fester Name: sonst hängt der Benutzerdatenordner (Bibliotheken, eingefügte IR-Daten) am Programmnamen
    QtCore.QCoreApplication.setOrganizationName("peakwerk")
    QtCore.QCoreApplication.setApplicationName("peakwerk")
    app = QtWidgets.QApplication(sys.argv)
    if os.environ.get("PEAKWERK_SMOKE"):
        # Der Installationstest darf die zuletzt geöffneten Proben nicht verändern.
        sandbox = QtCore.QTemporaryDir()
        if not sandbox.isValid():
            sys.exit(1)
        QtCore.QSettings.setDefaultFormat(QtCore.QSettings.Format.IniFormat)
        QtCore.QSettings.setPath(QtCore.QSettings.Format.IniFormat, QtCore.QSettings.Scope.UserScope, sandbox.path())
        QtCore.QStandardPaths.setTestModeEnabled(True)
    else:
        migrate_from_aprogram()
    style.apply(app)
    install_qt_translation(app)
    sys.excepthook = logging_hook(show_error)
    w = MainWindow()
    style.sheet(app, w)
    w.show()
    if len(sys.argv) == 1:
        w.show_start()
    if not os.environ.get("PEAKWERK_SMOKE"):
        local = QtCore.QStandardPaths.writableLocation(QtCore.QStandardPaths.StandardLocation.AppLocalDataLocation)
        w.start_recovery(Path(local) / "Sicherungen", offer=len(sys.argv) == 1)
        w.start_update_check()
    for arg in sys.argv[1:]:
        w.open_path(Path(arg))
    if os.environ.get("PEAKWERK_SMOKE"):  # Build-Prüfung: Fenster öffnen, Daten laden, beenden
        ok = bool(w.views[0].sets) or len(sys.argv) == 1
        QtCore.QTimer.singleShot(1500, lambda: app.exit(0 if ok and _smoke_deep(w) else 1))
    sys.exit(app.exec())
