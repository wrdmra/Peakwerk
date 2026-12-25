"""Hauptfenster. Neue Analysemethoden: Widget mit ``title`` und ``open_path`` schreiben und in MODULES eintragen."""

from __future__ import annotations

from .i18n import tr, KeyComboBox

import json
import os
import sys
import uuid
from contextlib import contextmanager
from functools import lru_cache
from pathlib import Path

from PySide6 import QtCore, QtGui, QtWidgets

from . import __version__, characterisation, crosscheck, display, history, i18n, probe, series, session, style, tabelle, vorlagen_view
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
from .app_basis import SESSION, available, settings
from .app_projekt import ProjektMixin
from .app_export import ExportMixin
from .app_probe import ProbeMixin
from .app_werkzeuge import WerkzeugeMixin
from .app_daten_export import DatenExportMixin
from .app_vergleich import VergleichMixin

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
    try:
        stat = p.stat()
    except OSError:
        return None
    if not p.is_file():  # Ordnerinhalt ändert sich, ohne dass man es dem Ordner ansieht
        return _sniffed(p)
    return _sniffed_file(p, stat.st_mtime_ns, stat.st_size)


@lru_cache(maxsize=64)  # beim Öffnen wird mehrfach gefragt, jedes Mal läse es die Datei ganz
def _sniffed_file(p: Path, mtime: int, size: int):
    return _sniffed(p)


def _sniffed(p: Path):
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
    try:
        from . import update

        data = update.latest()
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


class MainWindow(QtWidgets.QMainWindow, ProjektMixin, ExportMixin, ProbeMixin, WerkzeugeMixin, DatenExportMixin, VergleichMixin):
    _sources_button = None  # Statuszeile, nur beim Beispielprojekt sichtbar
    _update_label = _update_button = None  # Statuszeile, nur wenn es eine neue Version gibt
    _update_running = False  # Installationsprogramm gestartet: schließen, ohne noch einmal zu fragen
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
        self.watch_action = m.addAction("Ordner beobachten …", lambda: self.watch_folder(self.watch_action.isChecked()))
        self.watch_action.setCheckable(True)
        m.addSeparator()
        m.addAction("Auswertung öffnen …", self.load_dialog, QtGui.QKeySequence("Ctrl+Shift+O"))
        m.addAction("Auswertung speichern", self.save, QtGui.QKeySequence.StandardKey.Save)
        m.addAction("Auswertung speichern unter …", self.save_as, QtGui.QKeySequence("Ctrl+Shift+S"))
        m.addAction("Projekt mit Messdaten kopieren …", self.export_project)
        m.addAction("Datenpaket für ein Archiv …", self.data_package)
        m.addSeparator()
        be = m.addMenu("Bearbeiten")
        self.undo_action = be.addAction("Rückgängig", lambda: self.history.step(), QtGui.QKeySequence("Ctrl+Z"))
        self.redo_action = be.addAction("Wiederholen", lambda: self.history.step(redo=True))
        self.redo_action.setShortcuts([QtGui.QKeySequence("Ctrl+Y"), QtGui.QKeySequence("Ctrl+Shift+Z")])
        be.aboutToShow.connect(self._edit_menu)
        be.addSeparator()
        be.addAction("Wie bei der vorigen Probe", lambda: vorlagen_view.wie_vorige(self))
        be.addAction("Vorlagen …", lambda: vorlagen_view.dialog(self))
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
        b.addAction("Text vor der Abgabe prüfen …", self.check_text)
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
        wz.addAction("NMR bei mehreren Temperaturen …", lambda: self._tool("vt_dialog"))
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
        hi.addAction("Nach Updates suchen …", self.check_update)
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
        self._saved = self._blank = self._state()  # leeres Fenster gilt als unverändert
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
        """Alle Methoden zunächst getrennt laden, damit sich zwei Proben nicht vermischen. Ist noch nichts geöffnet,
        werden die leeren Reiter genommen: 17 neue zu bauen dauert 3 s."""
        if self._state() == self._blank:
            try:
                yield
            except Exception:  # halb geladen: verwerfen
                self._blank = None
                with self.session_views(index):
                    pass
                raise
            self.tabs.setCurrentIndex(index)
            self._sync_nav(self.tabs.currentIndex())
            self.history.reset()
            return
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
            app.installEventFilter(self)
            raise
        try:
            with QtCore.QSignalBlocker(self.tabs):
                self.tabs.clear()
                for v in old:
                    v.deleteLater()
                for v in self.views:
                    i18n.translate_tree(v)
                    self.tabs.addTab(v, tr(v.title))
                    if display.method_of(v) in display.NAMES:
                        display.apply(v)
                self.tabs.setCurrentIndex(index)
        finally:
            app.installEventFilter(self)  # erst jetzt: das Einhängen löst gut 40 000 Ereignisse aus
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

    def check_text(self) -> None:
        from .textpruefung_view import TextCheckDialog
        if getattr(self, "_textcheck", None) is None:  # bleibt offen, damit der eingefügte Text erhalten bleibt
            nmr = self.views[0]
            self._textcheck = TextCheckDialog(self, lambda: nmr.ds.spec if nmr.ds else None)
        self._textcheck.show()
        self._textcheck.raise_()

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
            if not available(x):  # verschoben oder gelöscht: nicht anbieten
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

    def open_path(self, p: Path, nmr: bool = False) -> bool:
        self.history.commit()  # Stand vor dem Öffnen für „Wie bei der vorigen Probe“
        try:
            return self._open_file(p, nmr)
        finally:
            self.history.commit()  # neue Messung erkennen (Vorgabe anwenden)

    def _open_file(self, p: Path, nmr: bool) -> bool:
        """False nur, wenn der Tabellen- oder Ordnerdialog abgebrochen wurde. ``nmr``: aus einem Ordner nur, aber alle
        NMR-Messungen öffnen, ohne Fundliste (Vorgabe, wenn der NMR-Reiter vorn ist)."""
        p = p.resolve()  # relativ (Kommandozeile) fänden Sitzung und Startseite die Daten später nicht wieder
        if mixed_folder(p):  # Fundliste
            from . import ordner_view

            nmr = nmr or self.pages.currentIndex() != 0 and isinstance(self.tabs.currentWidget(), NmrView)
            if (done := ordner_view.open_folder(self, p, nmr)) is not None:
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
            if available(x):  # verschobene oder gelöschte Pfade überspringen
                self.recent_menu.addAction(x, lambda x=x: self.open_path(Path(x)))
        self.recent_menu.setEnabled(not self.recent_menu.isEmpty())
        if self.pages.currentIndex() == 0:
            self._fill_start()

    def closeEvent(self, e):  # noqa: N802
        if os.environ.get("PEAKWERK_SMOKE") or self._update_running or self._confirm_changes("Vor dem Beenden speichern?"):
            if hasattr(self, "_timer"):
                self._timer.stop()
            if self._folder_job or self._watcher:
                from . import ordner_view

                ordner_view.stop(self)
            self._clear_backup()
            e.accept()
        else:
            e.ignore()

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
        from . import update

        if self._update_label is None:
            self._update_label = QtWidgets.QLabel()
            self._update_label.setOpenExternalLinks(True)
            self.statusBar().addPermanentWidget(self._update_label)
            if update.installable():
                self._update_button = ui.button(tr("Jetzt installieren"), self.install_update,
                                                "Lädt die neue Version von GitHub, installiert sie und startet Peakwerk neu")
                self.statusBar().addPermanentWidget(self._update_button)
        self._update_label.setText(tr(f'Neue Version {tag} verfügbar: <a href="{url}">Seite öffnen</a>'))

    def check_update(self, fetch=None) -> None:
        """Menü: sofort nachsehen, auch wenn heute schon geprüft wurde, und die Installation anbieten."""
        def done(found) -> None:
            box = QtWidgets.QMessageBox
            if not found or isinstance(found, Exception):
                box.warning(self, tr("Update"), tr("Es ließ sich nicht prüfen, ob es eine neue Version gibt. Besteht eine Internetverbindung?"))
            elif not version_newer(found[0], __version__):
                box.information(self, tr("Update"), tr(f"Peakwerk {__version__} ist die neueste Version."))
            else:
                self._show_update(*found)
                if self._update_button is None:
                    box.information(self, tr("Update"), self._update_label.text())
                elif box.question(self, tr("Update"), tr(f"Neue Version {found[0]} jetzt installieren? Peakwerk startet danach neu.")
                                  ) == box.StandardButton.Yes:
                    self.install_update()

        ui.background(self, fetch or fetch_latest_release, done)

    def install_update(self) -> None:
        """Lädt das Installationsprogramm im Hintergrund, prüft es, fragt nach ungespeicherter Arbeit und startet es."""
        from . import update

        if not self._update_button.isEnabled():
            return
        self._update_button.setEnabled(False)
        bar = QtWidgets.QProgressDialog(tr("Neue Version wird geladen …"), tr("Abbrechen"), 0, 100, self)
        bar.setWindowTitle(tr("Update"))
        bar.setMinimumDuration(0)
        bar.setAutoReset(False)
        state = {"percent": 0, "stop": False}
        bar.canceled.connect(lambda: state.update(stop=True))
        timer = QtCore.QTimer(bar, interval=100)
        timer.timeout.connect(lambda: bar.setValue(state["percent"]))
        bar.canceled.connect(timer.stop)  # sonst öffnet setValue den Dialog wieder
        timer.start()
        bar.setValue(0)

        def progress(count: int, total: int) -> bool:
            state["percent"] = 100 * count // max(total, 1)
            return not state["stop"]

        def done(setup) -> None:
            timer.stop()
            bar.deleteLater()
            self._update_button.setEnabled(True)
            if setup is None or state["stop"]:
                return
            try:
                if isinstance(setup, Exception):
                    raise setup
                if not self._confirm_changes("Vor dem Update speichern?"):
                    return
                update.install(setup)
            except (OSError, ValueError) as e:
                QtWidgets.QMessageBox.warning(self, tr("Update"), tr(f"Das Update hat nicht geklappt:\n{tr(str(e))}"))
                return
            self._update_running = True
            self.close()

        local = QtCore.QStandardPaths.writableLocation(QtCore.QStandardPaths.StandardLocation.AppLocalDataLocation)
        ui.background(self, lambda: update.download(Path(local) / "Update", progress), done)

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


def preload() -> None:
    """Rechenbibliotheken nach dem Start im Hintergrund laden. Sonst wartet darauf das erste Spektrum: 1 s, nach dem
    Hochfahren des Rechners bis zu 8 s."""
    import threading

    def work() -> None:
        import nmrglue  # noqa: F401
        import scipy.optimize  # noqa: F401
        import scipy.signal  # noqa: F401

    thread = threading.Thread(target=work, daemon=True)
    ui.when_finished(thread.is_alive)
    thread.start()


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
        QtCore.QTimer.singleShot(200, preload)  # erst das Fenster zeichnen
    for arg in sys.argv[1:]:
        w.open_path(Path(arg))
    if os.environ.get("PEAKWERK_SMOKE"):  # Build-Prüfung: Fenster öffnen, Daten laden, beenden
        ok = bool(w.views[0].sets) or len(sys.argv) == 1
        QtCore.QTimer.singleShot(1500, lambda: app.exit(0 if ok and _smoke_deep(w) else 1))
    sys.exit(app.exec())
