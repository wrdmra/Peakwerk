"""Dialog „Abbildung exportieren“: Maße, Stil, Teilbilder mit Vorschau. Gezeichnet wird in ``abbildung.py``."""

from __future__ import annotations

import json
from dataclasses import asdict, fields
from pathlib import Path

from PySide6 import QtCore, QtGui, QtWidgets

from . import abbildung as ab
from . import ui
from .i18n import tr

BREITEN = (("Einspaltig (85 mm)", 85.0), ("Zweispaltig (170 mm)", 170.0), ("Textbreite (160 mm)", 160.0),
           ("Frei", None))
FARBEN = (("wie am Bildschirm", "bildschirm"), ("farbfehlsichtig sicher", "sicher"), ("Graustufen mit Linienarten", "grau"))
ECKEN = ("automatisch", *ab.ECKEN)
FORMATE = {"png": "PNG (*.png)", "svg": "SVG (*.svg)", "pdf": "PDF (*.pdf)"}
SEITE = 0.7  # Höhe je Breite, solange keine Höhe gewählt ist


def stil_aus(daten: str) -> ab.Stil | None:
    try:
        d = json.loads(daten)
        namen = {f.name: f.type for f in fields(ab.Stil)}
        stil = ab.Stil()
        for k, v in d.items():
            if k in namen and isinstance(v, (bool, int, float, str)) and (type(v) is type(getattr(stil, k))
                    or isinstance(getattr(stil, k), float) and isinstance(v, int)):
                setattr(stil, k, v)
        return stil
    except (ValueError, TypeError, AttributeError):
        return None


def stile() -> dict[str, str]:
    try:
        d = json.loads(ui.settings().value("abbildung/stile", "{}"))
        return d if isinstance(d, dict) else {}
    except (ValueError, TypeError):
        return {}


def _hat_daten(item) -> bool:
    import pyqtgraph as pg

    return any(isinstance(i, (pg.PlotDataItem, pg.BarGraphItem, pg.ImageItem, pg.PlotCurveItem)) for i in ab.teile(item))


def reiter_plots(fenster) -> tuple[list[tuple[str, object]], str | None]:
    """Diagramme aller offenen Reiter des Hauptfensters mit Daten sowie die Strukturformel eines Moleküls."""
    from .cif.view import CifView
    from .mol.view import MolView
    from .nmr.view import NmrView

    out, svg = [], None
    haupt = next((w for w in [fenster, *QtWidgets.QApplication.topLevelWidgets()]
                  if isinstance(getattr(w, "tabs", None), QtWidgets.QTabWidget)), None)
    if haupt is None:
        return out, svg
    for i in range(haupt.tabs.count()):
        v = haupt.tabs.widget(i)
        if isinstance(v, MolView):
            if v.molecule is not None and svg is None:
                from .mol import core

                svg = core.svg(v.molecule, 420, 320)
        elif not isinstance(v, CifView) and hasattr(v, "plot"):
            item = (v.panel2d.center.ci if isinstance(v, NmrView) and v.center.currentIndex() == 1
                    else v.plot.getPlotItem())
            if _hat_daten(item):
                out.append((haupt.tabs.tabText(i), item))
    return out, svg


class AbbildungDialog(QtWidgets.QDialog):
    def __init__(self, item, titel: str = "", quellen: list | None = None, struktur_svg: str | None = None,
                 parent=None) -> None:
        super().__init__(parent)
        self.setWindowTitle(tr("Abbildung exportieren"))
        self.quellen = list(quellen or [])
        eigener = next((t for t, i in self.quellen if i is item), titel or tr("Diagramm"))
        if not any(i is item for _, i in self.quellen):
            self.quellen.insert(0, (eigener, item))
        self.struktur_svg = struktur_svg
        self.gespeichert: str | None = None
        self._hoehe_fest = False

        form = QtWidgets.QFormLayout()
        self.stilname = QtWidgets.QComboBox(editable=True)
        self.stilname.addItems(["", *sorted(stile())])
        self.stilname.textActivated.connect(self._stil_laden)
        speichern = QtWidgets.QPushButton(tr("Stil speichern"), autoDefault=False)
        speichern.clicked.connect(self._stil_speichern)
        form.addRow(tr("Stil"), ui.row(self.stilname, speichern))

        self.vorgabe = QtWidgets.QComboBox()
        for name, mm in BREITEN:
            self.vorgabe.addItem(tr(name), mm)
        self.breite = self._zahl(20, 1000, 1, " mm")
        self.hoehe = self._zahl(10, 1000, 1, " mm")
        form.addRow(tr("Breite"), ui.row(self.vorgabe, self.breite))
        form.addRow(tr("Höhe"), self.hoehe)
        self.schrift = QtWidgets.QFontComboBox()
        self.pt = self._zahl(4, 30, 0.5, " pt")
        form.addRow(tr("Schrift"), ui.row(self.schrift, self.pt))
        self.linie = self._zahl(0.1, 5, 0.25, " pt")
        self.linie.setDecimals(2)
        form.addRow(tr("Liniendicke"), self.linie)
        self.grenzen = {}
        for achse in ("x", "y"):
            von, bis = QtWidgets.QLineEdit(), QtWidgets.QLineEdit()
            for e in (von, bis):
                e.setValidator(QtGui.QDoubleValidator())
                e.textChanged.connect(self._spaeter)
            self.grenzen[achse] = (von, bis)
            form.addRow(tr(f"{achse}-Bereich"), ui.row(von, QtWidgets.QLabel("–"), bis))
        self.farben = QtWidgets.QComboBox()
        for name, key in FARBEN:
            self.farben.addItem(tr(name), key)
        form.addRow(tr("Farben"), self.farben)
        self.legende = QtWidgets.QCheckBox(tr("Legende zeigen"))
        form.addRow("", self.legende)
        self.marken = QtWidgets.QCheckBox(tr("Beschriftungen im Bild"))
        form.addRow("", self.marken)
        self.dpi = self._zahl(72, 1200, 50, " dpi")
        self.dpi.setDecimals(0)
        form.addRow(tr("PNG-Auflösung"), self.dpi)

        # Teilbilder
        self.liste = QtWidgets.QListWidget()
        self.liste.setMaximumHeight(90)
        self.teile: list = []
        self.hinzu = QtWidgets.QComboBox()
        self.hinzu.addItem(tr("Teilbild hinzufügen …"))
        self.hinzu.addItems([t for t, _ in self.quellen])
        self.hinzu.activated.connect(self._hinzufuegen)
        knoepfe = []
        for text, f in (("↑", lambda: self._schieben(-1)), ("↓", lambda: self._schieben(1)),
                        ("Entfernen", self._entfernen)):
            b = QtWidgets.QPushButton(tr(text), autoDefault=False)
            b.clicked.connect(f)
            knoepfe.append(b)
        self.spalten = QtWidgets.QSpinBox(minimum=1, maximum=4, prefix=tr("Spalten: "))
        self.buchstaben = QtWidgets.QCheckBox(tr("Buchstaben (a), (b) …"))
        self.gemeinsam = QtWidgets.QCheckBox(tr("Gemeinsame x-Achse"))
        form.addRow(tr("Teilbilder"), self.hinzu)
        form.addRow("", self.liste)
        form.addRow("", ui.row(*knoepfe, self.spalten))
        form.addRow("", ui.row(self.buchstaben, self.gemeinsam))
        self.struktur = QtWidgets.QCheckBox(tr("Strukturformel einsetzen"))
        self.ecke = QtWidgets.QComboBox()
        for e in ECKEN:
            self.ecke.addItem(tr(e), e)
        self.sbreite = self._zahl(5, 200, 5, " mm")
        self.sbreite.setValue(25)
        form.addRow("", ui.row(self.struktur, self.ecke, self.sbreite))
        self.struktur.setEnabled(struktur_svg is not None)
        if struktur_svg is None:
            self.struktur.setToolTip(tr("Zuerst ein Molekül anzeigen."))

        links = QtWidgets.QWidget()
        links.setLayout(form)
        rollen = QtWidgets.QScrollArea(widgetResizable=True, frameShape=QtWidgets.QFrame.Shape.NoFrame)
        rollen.setWidget(links)
        rollen.setMinimumWidth(links.sizeHint().width() + 24)

        self.vorschau = QtWidgets.QLabel(alignment=QtCore.Qt.AlignmentFlag.AlignCenter)
        self.vorschau.setMinimumSize(360, 300)
        self.vorschau.setSizePolicy(QtWidgets.QSizePolicy.Policy.Ignored, QtWidgets.QSizePolicy.Policy.Ignored)
        self.vorschau.setStyleSheet("background: #d9d9d9")
        self.meldung = QtWidgets.QLabel(wordWrap=True)
        knopf = QtWidgets.QDialogButtonBox()
        self.ok = knopf.addButton(tr("Speichern …"), QtWidgets.QDialogButtonBox.ButtonRole.AcceptRole)
        self.ok.setDefault(True)
        knopf.addButton(tr("Abbrechen"), QtWidgets.QDialogButtonBox.ButtonRole.RejectRole)
        kopie = knopf.addButton(tr("Bild kopieren"), QtWidgets.QDialogButtonBox.ButtonRole.ActionRole)
        kopie.setToolTip(tr("In die Zwischenablage, in der eingestellten Größe (zum Einfügen in Word)"))
        kopie.clicked.connect(self._kopieren)
        knopf.accepted.connect(self._exportieren)
        knopf.rejected.connect(self.reject)
        rechts = QtWidgets.QVBoxLayout()
        rechts.addWidget(self.vorschau, 1)
        rechts.addWidget(self.meldung)
        rechts.addWidget(knopf)
        haupt = QtWidgets.QHBoxLayout(self)
        haupt.addWidget(rollen)
        haupt.addLayout(rechts, 1)
        self.resize(1100, 660)

        self._uhr = QtCore.QTimer(self, singleShot=True, interval=200)
        self._uhr.timeout.connect(self.vorschau_zeichnen)
        self._setze(stil_aus(ui.settings().value("abbildung/letzter", "")) or ab.Stil())
        self.vorgabe.currentIndexChanged.connect(self._vorgabe)
        self.breite.valueChanged.connect(self._breite_geaendert)
        self.hoehe.valueChanged.connect(self._hoehe_geaendert)
        for w in (self.pt, self.linie, self.dpi, self.sbreite, self.spalten):
            w.valueChanged.connect(self._spaeter)
        for w in (self.schrift, self.farben, self.ecke):
            w.currentIndexChanged.connect(self._spaeter)
        for w in (self.legende, self.marken, self.buchstaben, self.gemeinsam, self.struktur):
            w.toggled.connect(self._spaeter)
        self._anhaengen(eigener, item)
        pls = ab.plots(item)
        if pls:  # aktuelle Grenzen als Platzhalter
            for achse, name, bereich in zip(("bottom", "left"), ("x", "y"), pls[0].getViewBox().viewRange()):
                werte = [ab.anzeige(pls[0].getAxis(achse), v) for v in bereich]
                for e, v in zip(self.grenzen[name], sorted(werte)):
                    e.setPlaceholderText(f"{v:.5g}")
        self.ok.setFocus()

    def _zahl(self, lo, hi, schritt, einheit) -> QtWidgets.QDoubleSpinBox:
        w = QtWidgets.QDoubleSpinBox(decimals=1, minimum=lo, maximum=hi, singleStep=schritt, suffix=einheit)
        w.setKeyboardTracking(False)
        return w

    # ------------------------------------------------------------ Stil

    def _setze(self, s: ab.Stil) -> None:
        self.breite.setValue(s.breite)
        i = next((i for i, (_, mm) in enumerate(BREITEN) if mm == s.breite), len(BREITEN) - 1)
        self.vorgabe.setCurrentIndex(i)
        self.hoehe.setValue(s.hoehe)
        self._hoehe_fest = abs(s.hoehe - s.breite * SEITE) > 0.6
        self.schrift.setCurrentFont(QtGui.QFont(s.schrift))
        self.pt.setValue(s.pt)
        self.linie.setValue(s.linie)
        self.dpi.setValue(s.dpi)
        self.farben.setCurrentIndex(max(self.farben.findData(s.farben), 0))
        self.legende.setChecked(s.legende)
        self.marken.setChecked(s.marken)
        self.spalten.setValue(s.spalten)
        self.buchstaben.setChecked(s.buchstaben)
        self.gemeinsam.setChecked(s.gemeinsam_x)

    def stil(self) -> ab.Stil:
        return ab.Stil(breite=self.breite.value(), hoehe=self.hoehe.value(), schrift=self.schrift.currentFont().family(),
                       pt=self.pt.value(), linie=self.linie.value(), dpi=int(self.dpi.value()),
                       farben=self.farben.currentData(), legende=self.legende.isChecked(), marken=self.marken.isChecked(),
                       spalten=self.spalten.value(),
                       buchstaben=self.buchstaben.isChecked(), gemeinsam_x=self.gemeinsam.isChecked())

    def _stil_speichern(self) -> None:
        name = self.stilname.currentText().strip()
        if not name:
            self.meldung.setText(tr("Für den Stil einen Namen eingeben."))
            return
        d = stile()
        d[name] = json.dumps(asdict(self.stil()))
        ui.settings().setValue("abbildung/stile", json.dumps(d))
        if self.stilname.findText(name) < 0:
            self.stilname.addItem(name)
        self.meldung.setText(tr("Stil gespeichert."))

    def _stil_laden(self, name: str) -> None:
        s = stil_aus(stile().get(name, ""))
        if s:
            self._setze(s)
            self._spaeter()

    def _vorgabe(self) -> None:
        mm = self.vorgabe.currentData()
        if mm is not None:
            self.breite.setValue(mm)

    def _breite_geaendert(self, mm: float) -> None:
        if BREITEN[self.vorgabe.currentIndex()][1] not in (None, mm):
            self.vorgabe.setCurrentIndex(len(BREITEN) - 1)
        if not self._hoehe_fest:
            self.hoehe.blockSignals(True)
            self.hoehe.setValue(mm * SEITE)
            self.hoehe.blockSignals(False)
        self._spaeter()

    def _hoehe_geaendert(self) -> None:
        self._hoehe_fest = True
        self._spaeter()

    # ------------------------------------------------------------ Teilbilder

    def _anhaengen(self, titel: str, item) -> None:
        self.teile.append(item)
        self.liste.addItem(titel)
        self.liste.setCurrentRow(len(self.teile) - 1)
        self._spaeter()

    def _hinzufuegen(self, i: int) -> None:
        if i:
            self._anhaengen(*self.quellen[i - 1])
            if len(self.teile) == 2 and self.spalten.value() == 1 and not self._hoehe_fest:
                self.hoehe.setValue(self.breite.value() * SEITE * len(self.teile))
        self.hinzu.setCurrentIndex(0)

    def _entfernen(self) -> None:
        i = self.liste.currentRow()
        if i >= 0 and len(self.teile) > 1:
            del self.teile[i]
            self.liste.takeItem(i)
            self._spaeter()

    def _schieben(self, d: int) -> None:
        i = self.liste.currentRow()
        j = i + d
        if i >= 0 and 0 <= j < len(self.teile):
            self.teile[i], self.teile[j] = self.teile[j], self.teile[i]
            self.liste.insertItem(j, self.liste.takeItem(i))
            self.liste.setCurrentRow(j)
            self._spaeter()

    # ------------------------------------------------------------ Zeichnen

    def _spaeter(self, *_) -> None:
        self._uhr.start()

    def optionen(self) -> dict:
        bereich = {}
        for name, (von, bis) in self.grenzen.items():
            if von.text().strip() or bis.text().strip():
                try:
                    a, b = (float((e.text().strip() or e.placeholderText()).replace(",", ".")) for e in (von, bis))
                except ValueError:
                    raise ValueError(tr("Achsenbereich: bitte Zahlen eingeben.")) from None
                if a == b:
                    raise ValueError(tr("Achsenbereich: Anfang und Ende sind gleich."))
                bereich[name] = (a, b)
        struktur = None
        if self.struktur.isChecked() and self.struktur_svg:
            struktur = ab.Struktur(self.struktur_svg, self.sbreite.value(), self.ecke.currentData())
        return {"bereich": bereich, "struktur": struktur}

    def vorschau_zeichnen(self) -> None:
        try:
            stil = self.stil()
            rand = self.vorschau.size()
            ratio = self.devicePixelRatioF()
            je_mm = min((rand.width() - 12) / stil.breite, (rand.height() - 12) / stil.hoehe) * ratio
            stil.dpi = max(36, min(int(je_mm * 25.4), 600))
            zu_gross: list = []
            zahlen: dict = {}
            png = ab.rendern(self.teile, stil, "png", meldungen=zu_gross, statistik=zahlen, **self.optionen())
            bild = QtGui.QPixmap()
            bild.loadFromData(png, "PNG")
            bild.setDevicePixelRatio(ratio)
            self.vorschau.setPixmap(bild)
            hinweise = []
            if zu_gross:
                hinweise.append(tr(f"Passt nicht ins Bild: {', '.join(zu_gross[:5])}"))
            if zahlen.get("ausgeblendet"):
                hinweise.append(tr(f"Wegen Überlappung ausgeblendete Beschriftungen: {zahlen['ausgeblendet']}"))
            for was in dict.fromkeys(zahlen.get("verdeckt", [])):
                hinweise.append(tr(f"Verdeckt Daten: {tr(was)}"))
            self.meldung.setText("\n".join(hinweise))
        except (ValueError, OSError) as exc:
            self.vorschau.clear()
            self.meldung.setText(tr(str(exc)))

    def resizeEvent(self, e):  # noqa: N802
        super().resizeEvent(e)
        self._spaeter()

    def _kopieren(self) -> None:
        try:
            stil = self.stil()
            ab.kopieren(self.teile, stil, **self.optionen())
        except (ValueError, OSError) as exc:
            self.meldung.setText(tr(str(exc)))
            return
        ui.settings().setValue("abbildung/letzter", json.dumps(asdict(stil)))
        self.meldung.setText(tr("Bild kopiert."))

    def _exportieren(self) -> None:
        s = ui.settings()
        endung = s.value("abbildung/format", "png")
        endung = endung if endung in FORMATE else "png"
        filter_ = ";;".join([FORMATE[endung], *(v for k, v in FORMATE.items() if k != endung)])
        f, gewaehlt = QtWidgets.QFileDialog.getSaveFileName(self, tr("Abbildung speichern"), s.value("last_dir", ""),
                                                            filter_)
        if not f:
            return
        if not f.lower().endswith((".png", ".svg", ".pdf")):
            f += "." + next((k for k, v in FORMATE.items() if v == gewaehlt), endung)
            if Path(f).exists() and QtWidgets.QMessageBox.question(
                    self, tr("Ersetzen"), tr(f"{f} ersetzen?")) != QtWidgets.QMessageBox.StandardButton.Yes:
                return
        try:
            stil = self.stil()
            ab.speichern(self.teile, f, stil, **self.optionen())
        except (ValueError, OSError) as exc:
            self.meldung.setText(tr(str(exc)))
            return
        s.setValue("abbildung/letzter", json.dumps(asdict(stil)))
        s.setValue("abbildung/format", ab.format_von(f))
        self.gespeichert = f
        self.accept()


def bild_kopieren(item) -> None:
    """Rechtsklick „Bild kopieren“: mit den zuletzt benutzten Einstellungen des Dialogs."""
    ab.kopieren([item], stil_aus(ui.settings().value("abbildung/letzter", "")) or ab.Stil())


def exportieren(eltern: QtWidgets.QWidget, item, titel: str = "") -> str | None:
    """Dialog für ``item`` zeigen; liefert den Pfad der gespeicherten Datei oder None."""
    quellen, svg = reiter_plots(eltern.window())
    d = AbbildungDialog(item, titel, quellen, svg, eltern)
    d.exec()
    return d.gespeichert
