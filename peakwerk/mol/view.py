"""Molekül-Reiter: Eingabe (SMILES, InChI, Molfile, CAS, Name, CID, InChIKey), Strukturbild, Kennungen, bekannte
Stoffdaten (PubChem) und Vorhersage (Joback, RDKit)."""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtSvg, QtSvgWidgets, QtWidgets

from .. import ui
from ..i18n import tr
from . import core, editor, predict, pubchem
from .references_view import ReferencesPanel
from .spectra_view import SpectraPanel

NET_HINT = ("SMILES, InChI und Molfile werden lokal gelesen. Nur CAS-Nummer, Name, CID oder InChIKey werden an "
            "pubchem.ncbi.nlm.nih.gov gesendet, sonst nichts.")
FIELDS = [("name", "Name"), ("formula", "Summenformel"), ("mass", "Molare Masse"), ("exact", "Monoisotopische Masse"),
          ("smiles", "SMILES"), ("inchi", "InChI"), ("inchikey", "InChIKey"), ("cid", "PubChem-CID"),
          ("cas", "CAS-Nummer"), ("source", "Quelle")]


def cache_dir() -> Path:
    base = QtCore.QStandardPaths.writableLocation(QtCore.QStandardPaths.StandardLocation.AppLocalDataLocation)
    return Path(base) / "pubchem"


def _num(v, unit: str, digits: int) -> str:
    return "–" if v is None else f"{v:.{digits}f} {unit}".strip()


def _table(rows) -> str:
    return "<table>" + "".join(f"<tr><td style='padding-right:8px'>{a}</td><td>{b}</td></tr>" for a, b in rows) + "</table>"


def formula_html(f: str) -> str:
    return re.sub(r"(?<=[A-Za-z\)])(\d+)", r"<sub>\1</sub>", f)


class CopyLabel(QtWidgets.QLabel):
    """Wert in den Kennungen: passt sich der Breite an (Mitte gekürzt, voller Wert im Tooltip), Klick kopiert ihn."""

    def __init__(self, copied) -> None:
        super().__init__("–")
        self.full, self.shown, self.copied = "", "", copied
        self.setSizePolicy(QtWidgets.QSizePolicy.Policy.Ignored, QtWidgets.QSizePolicy.Policy.Preferred)
        self.setMinimumWidth(40)

    def set_value(self, full: str, shown: str = "") -> None:
        self.full, self.shown = full, shown
        self.setCursor(QtCore.Qt.CursorShape.PointingHandCursor if full else QtCore.Qt.CursorShape.ArrowCursor)
        self.setToolTip(f"{full}\n{tr('Klicken kopiert')}" if full else "")
        self._fit()

    def _fit(self) -> None:
        if not self.full:
            super().setText("–")
        elif "<" in self.shown:  # Formel mit Tiefstellung: kurz, nicht kürzen
            super().setText(self.shown)
        else:
            text = self.shown or self.full
            super().setText(self.fontMetrics().elidedText(text, QtCore.Qt.TextElideMode.ElideMiddle, max(self.width(), 40)))

    def resizeEvent(self, e) -> None:
        super().resizeEvent(e)
        self._fit()

    def mousePressEvent(self, e) -> None:
        if self.full:
            QtWidgets.QApplication.clipboard().setText(self.full)
            self.copied(self.full)


class MolView(QtWidgets.QWidget):
    title = "Molekül"
    molecule_changed = QtCore.Signal(object)  # Probenmolekül (core.Molecule oder None); das Hauptfenster verteilt es

    def __init__(self, fetch=None):
        super().__init__()
        self.path = None
        self.fetch = fetch or core.fetch_text
        self.molecule: core.Molecule | None = None
        self.hits: list[core.Molecule] = []
        self.query = QtWidgets.QLineEdit(placeholderText=tr("SMILES, CAS-Nummer, Name, PubChem-CID, InChI oder InChIKey"))
        self.query.returnPressed.connect(self.search)
        self.go = ui.button("Anzeigen", self.search, primary=True)
        self.status = ui.muted(NET_HINT)
        self.status.setWordWrap(True)
        self.list = QtWidgets.QListWidget()
        self.list.setMaximumHeight(120)
        self.list.hide()
        self.list.currentRowChanged.connect(self._choose)
        self.image = QtSvgWidgets.QSvgWidget()
        self.image.renderer().setAspectRatioMode(QtCore.Qt.AspectRatioMode.KeepAspectRatio)
        self.image.setMinimumSize(320, 260)
        self.numbers = QtWidgets.QCheckBox(tr("Atomnummern"))
        self.numbers.toggled.connect(self._draw)
        self.values: dict[str, CopyLabel] = {}
        form = QtWidgets.QFormLayout()
        form.setFieldGrowthPolicy(QtWidgets.QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
        for key, label in FIELDS:
            self.values[key] = CopyLabel(lambda text, lab=label: self.status.setText(tr("{0} kopiert.").replace("{0}", tr(lab))))
            form.addRow(tr(label), self.values[key])
        self.link = QtWidgets.QLabel(openExternalLinks=True)
        form.addRow("", self.link)
        self.props: pubchem.Props | None = None
        self.prediction: predict.Prediction | None = None
        self.data, self.pred = QtWidgets.QLabel(), QtWidgets.QLabel()
        for lab in (self.data, self.pred):
            lab.setWordWrap(True)
            lab.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        self.data_note = ui.muted("")
        self.data_note.setWordWrap(True)
        side = ui.inspector(
            ui.column(ui.button("Struktur prüfen", self.check, "Alle Messungen der Probe gegen dieses Molekül prüfen"),
                      ui.button("Aus Zwischenablage einfügen", self.paste),
                      ui.button("Molfile/SDF öffnen …", self.open_dialog),
                      ui.button("Als Molfile speichern …", self.save_dialog)),
            ui.Section("Kennungen", ui.column(ui.muted(tr("Klick auf einen Wert kopiert ihn.")), form)),
            ui.Section("Stoffdaten", ui.column(self.data, self.data_note)),
            ui.Section("Vorhersage", ui.column(self.pred)),
            ui.Section("Darstellung", ui.column(self.numbers)), width=320)
        line = QtWidgets.QHBoxLayout()
        line.addWidget(self.query, 1)
        line.addWidget(self.go)
        self.editor = editor.StructureEditor()
        self.editor.changed.connect(self._edited)
        self._editing = False
        self._serial = 0  # verwirft PubChem-Antworten, wenn inzwischen etwas anderes geladen wurde
        self.spectra = SpectraPanel()
        compare = ui.button("Mit Messung vergleichen", self.compare,
                            "Vorhersage mit dem Spektrum im NMR- bzw. IR-Reiter überlagern")
        compare.setProperty("ghost", True)  # flach, passt in die Höhe der Reiterleiste
        self.spectra.tabs.setCornerWidget(compare)
        self.tabs = QtWidgets.QTabWidget()
        self.tabs.addTab(self.image, tr("Struktur"))
        self.tabs.addTab(self.editor, tr("Zeichnen"))
        self.tabs.addTab(self.spectra, tr("Spektren"))
        self.refs = ReferencesPanel(fetch=self.fetch, cache=cache_dir().parent / "referenzen")
        self.refs.open_reference.connect(self.open_reference)
        self.tabs.addTab(self.refs, tr("Referenzen"))
        body = ui.column(line, self.status, self.list, self.tabs)
        body.layout().setStretchFactor(self.tabs, 1)
        split = QtWidgets.QSplitter()
        split.setChildrenCollapsible(False)
        split.addWidget(body)
        split.addWidget(side)
        split.setStretchFactor(0, 1)
        QtWidgets.QHBoxLayout(self).addWidget(split)
        self._show(None)

    # Eingabe
    def search(self) -> None:
        text = self.query.text().strip()
        if not text:
            return
        try:
            how = core.kind(text)
            core._rdkit()  # im Hauptthread laden: CAS/CID/InChIKey erkennt kind() ohne RDKit, der Import hing im Thread
        except ImportError:
            self.status.setText(tr("RDKit fehlt; Strukturen können nicht gelesen werden."))
            return
        if how not in core.REMOTE:
            self._resolved(text, self._safe(lambda: core.resolve(text)))
            return
        self.go.setEnabled(False)
        self.status.setText(tr("Frage PubChem …"))
        self._serial += 1
        serial = self._serial

        def done(r) -> None:
            if serial == self._serial:
                self._resolved(text, r)
            else:
                self.go.setEnabled(True)

        ui.background(self, lambda: core.resolve(text, self.fetch, cache_dir()), done)

    @staticmethod
    def _safe(fn):
        try:
            return fn()
        except Exception as e:  # noqa: BLE001 – wird angezeigt
            return e

    def _resolved(self, text: str, result) -> None:
        self.go.setEnabled(True)
        if isinstance(result, ConnectionError):
            self.status.setText(tr("PubChem nicht erreichbar: {0}").replace("{0}", str(result)))
            return
        if isinstance(result, Exception):
            self.status.setText(tr(str(result)))
            return
        if not result:
            self.status.setText(tr("Nichts gefunden: {0}").replace("{0}", text))
            return
        self.hits = result
        self.list.blockSignals(True)
        self.list.clear()
        self.list.addItems([f"{m.name or m.smiles} · {m.formula}" + (f" · CID {m.cid}" if m.cid else "") for m in result])
        self.list.setCurrentRow(0)  # stumm: _show folgt unten einmal
        self.list.blockSignals(False)
        self.list.setVisible(len(result) > 1)
        self.status.setText(tr("{0} Treffer bei PubChem").replace("{0}", str(len(result))) if result[0].source == "PubChem"
                            else tr("Lokal gelesen ({0}).").replace("{0}", result[0].source))
        self._show(result[0])

    def _choose(self, row: int) -> None:
        if 0 <= row < len(self.hits):
            self._show(self.hits[row])

    def paste(self) -> None:
        text = QtWidgets.QApplication.clipboard().text().strip()
        if not text:
            self.status.setText(tr("Zwischenablage enthält keinen Text."))
            return
        self.query.setText(text.splitlines()[0] if core.kind(text) != "molfile" else tr("(Molfile aus der Zwischenablage)"))
        self._resolved(tr("Zwischenablage"), self._safe(lambda: core.resolve(text)))

    # Anzeige
    def _show(self, m: core.Molecule | None) -> None:
        self.molecule = m
        self._serial += 1
        self._clear_references()
        for key, label in self.values.items():
            v = getattr(m, key, None) if m else None
            if v in (None, ""):
                label.set_value("")
            elif key == "formula":
                label.set_value(v, formula_html(v))
            elif key in ("mass", "exact"):
                label.set_value(f"{v:.4f}" if key == "mass" else f"{v:.6f}", f"{v:.4f} g/mol" if key == "mass" else f"{v:.6f} u")
            else:
                label.set_value(str(v))
        cid = m.cid if m else None
        self.link.setText(f'<a href="https://pubchem.ncbi.nlm.nih.gov/compound/{cid}">{tr("Auf PubChem öffnen")}</a>' if cid else "")
        self.props = None
        self.prediction = self._safe(lambda: predict.predict(m)) if m else None
        if isinstance(self.prediction, Exception):
            self.prediction = None
        self.data_note.setText(tr("Gemessene Werte gibt es nur zu PubChem-Treffern (CAS, Name, CID, InChIKey).") if m and not cid else "")
        self._fill()
        if cid:
            self.data_note.setText(tr("Lade Stoffdaten von PubChem …"))
            ui.background(self, lambda: pubchem.fetch_props(cid, self.fetch, cache_dir()), lambda r: self._props_done(cid, r))
        self.spectra.set_molecule(m)
        self.refs.set_molecule(m)
        if not self._editing:
            self.editor.set_molecule(m)
        self._draw()
        self.molecule_changed.emit(m)

    def _edited(self, m) -> None:
        """Zeichnung geändert (verzögert): Kennungen, Stoffdaten und Vorhersagen nachziehen, Zeichnung behalten."""
        if m is None and self.editor.model.atoms:
            self.status.setText(tr("Ungültige Struktur"))
            return
        if m is not None and self.molecule is not None and m.smiles == self.molecule.smiles:
            return  # nur verschoben oder aufgeräumt: Name, CID und Stoffdaten behalten
        self._editing = True
        try:
            self.hits = [m] if m else []
            self.list.hide()
            self.query.setText(m.smiles if m else "")
            self.status.setText(tr("Gezeichnet.") if m else tr("Zeichnung ist leer."))
            self._show(m)
        finally:
            self._editing = False

    def _clear_references(self) -> None:
        """Gespiegelte Referenzstriche gehören zum vorigen Molekül: aus NMR- und MS-Reiter nehmen."""
        for v in getattr(self.window(), "views", None) or []:
            item = getattr(v, "_mol_ref", None)
            if item is not None:
                v.plot.removeItem(item)
                v._mol_ref = None

    def open_reference(self, ref) -> None:
        """Referenz im passenden Reiter neben der eigenen Messung zeigen: IR als orange Referenzkurve (mit Vergleich),
        MS und NMR als graue, nach unten gespiegelte Striche unter dem eigenen Spektrum."""
        win = self.window()
        views = getattr(win, "views", None)
        if not views or not ref.x:
            return
        if ref.kind == "ir":
            from ..ir.view import IrView

            d = cache_dir().parent / "referenzen"
            d.mkdir(parents=True, exist_ok=True)
            f = d / (re.sub(r"[^\w.-]+", "_", ref.title)[:60] + ".csv")
            f.write_text("".join(f"{x},{y}\n" for x, y in zip(ref.x, ref.y)), encoding="utf-8")
            ir = win._show(IrView)
            ir.set_reference(f) if ir.path else ir.open_path(f)
        else:
            from ..ms.view import MsView
            from ..nmr.view import NmrView

            nmr = ref.kind.startswith("nmr")
            v = win._show(NmrView if nmr else MsView)
            if nmr:
                top = float(v.ds.spec.real.max()) if v.ds is not None else 1.0
                width = 0.01 if ref.kind == "nmr1h" else 0.15
            else:
                top = float(np.max(v.y)) if len(v.y) else 100.0
                width = 0.3
            item = getattr(v, "_mol_ref", None)
            if item is None:  # shortcut: bleibt beim Wechsel des Datensatzes stehen und skaliert nicht mit, bei Bedarf in redraw
                item = pg.BarGraphItem(x=[], height=[], width=width, brush="#7f8c8d", pen=pg.mkPen("#7f8c8d"))
                v.plot.addItem(item, ignoreBounds=True)
                v._mol_ref = item
            m = max(ref.y) or 1.0
            item.setOpts(x=list(ref.x), height=[-0.5 * top * y / m for y in ref.y], width=width)
        win.statusBar().showMessage(tr("Referenz gezeigt: {0}").replace("{0}", f"{ref.title} ({ref.source})"), 8000)

    def check(self) -> None:
        """Ergebnisblatt: alle geöffneten Messungen der Probe gegen das Molekül."""
        win = self.window()
        if self.molecule is None or not getattr(win, "views", None):
            self.status.setText(tr("Zuerst ein Molekül anzeigen."))
            return
        from ..candidate_view import CheckDialog

        old = getattr(self, "_check", None)
        if old is not None:
            old.close()
            old.deleteLater()
        self._check = CheckDialog(win, self.molecule)
        self._check.show()  # nicht modal: neben den Spektren offen lassen

    def compare(self) -> None:
        """Vorhersage mit einer geöffneten NMR- oder IR-Messung überlagern."""
        views = getattr(self.window(), "views", None)
        if self.molecule is None:
            self.status.setText(tr("Zuerst ein Molekül anzeigen."))
            return
        if self.spectra.tabs.currentWidget() is self.spectra.pages["IR"]:
            ir = views[1] if views and len(views) > 1 else None
            data = ir.measurement_absorbance() if ir is not None else ([], [])
            if self.spectra.overlay_ir(*data):
                self.status.setText(tr("Messung überlagert: {0}").replace("{0}", "IR"))
            else:
                self.status.setText(tr("Im IR-Reiter ist kein vergleichbares IR-Spektrum geöffnet."))
            return
        page = self.spectra.tabs.currentWidget()
        wanted = next((k for k in ("1H", "13C") if self.spectra.pages[k] is page), None)
        nmr = views[0] if views else None
        specs = [s for d in [getattr(nmr, "ds", None), *getattr(nmr, "sets", [])]
                 if (s := getattr(d, "spec", None)) is not None and getattr(s, "nucleus", "") in ("1H", "13C")
                 and hasattr(s, "real")]
        spec = next((s for s in specs if s.nucleus == wanted), specs[0] if specs else None)  # Kern des offenen Reiters zuerst
        if spec is None:
            self.status.setText(tr("Im NMR-Reiter ist kein 1H- oder 13C-Spektrum geöffnet."))
        else:
            self.spectra.overlay(spec.ppm, spec.real, spec.nucleus, spec.mhz, spec.solvent)
            self.spectra.tabs.setCurrentWidget(self.spectra.pages[spec.nucleus])
            self.status.setText(tr("Messung überlagert: {0}").replace("{0}", spec.nucleus))

    def _props_done(self, cid: int, result) -> None:
        if self.molecule is None or self.molecule.cid != cid:
            return  # inzwischen anderes Molekül
        if isinstance(result, Exception):
            self.data_note.setText(tr("Stoffdaten nicht abrufbar: {0}").replace("{0}", str(result)))
            return
        self.props = result
        note = tr(pubchem.LICENSE) + " " + tr("Abgerufen am {0}.").replace("{0}", result.fetched)
        self.data_note.setText(note + (" " + tr("(gespeicherter Stand)") if result.from_cache else ""))
        self._fill()

    def _fill(self) -> None:
        """Stoffdaten (gemessen vor vorhergesagt) und Vorhersage als Tabellen."""
        p, d = self.prediction, self.props
        rows, tips = [], []

        def temp(key, pred_c, mae):
            s = d.summary(key) if d else None
            es = d.entries.get(key, []) if d else []
            flags = [tr(t) for t, hit in (("Zersetzung", any(e.decomposes for e in es)),
                                          ("Sublimation", any(e.sublimes for e in es)),
                                          ("verminderter Druck", any(e.reduced for e in es))) if hit]
            if s:
                extra = f", {s.low:.0f}…{s.high:.0f}" if s.spread else ""
                extra += "; " + tr("teils") + " " + ", ".join(flags) if flags else ""
                return s.median, None, f"{s.median:.1f} °C <span style='color:gray'>({tr('gemessen')}, n={s.n}{extra})</span>"
            first = next((e for e in es if e.value is not None), None)
            if first:  # nur Angaben mit Zersetzung, Sublimation oder vermindertem Druck: kein Normalwert
                return None, None, f"{first.value:.0f} °C <span style='color:gray'>({', '.join(flags)})</span>"
            if pred_c is not None:
                b = predict.band(mae)
                return pred_c, b, f"≈ {pred_c:.0f} ± {b:.0f} °C <span style='color:gray'>({tr('vorhergesagt')})</span>"
            return None, None, "–"

        tm, tm_b, tm_t = temp("melting_point", p.tm_c if p else None, predict.MAE_TM)
        tb, tb_b, tb_t = temp("boiling_point", p.tb_c if p else None, predict.MAE_TB)
        if self.molecule is not None:
            rows.append((tr("Zustand bei 25 °C"), tr(predict.state(tm, tb, tm_b, tb_b))))
        rows += [(tr("Schmelzpunkt"), tm_t), (tr("Siedepunkt"), tb_t)]
        if d:
            for key, label in (("density", "Dichte"), ("flash_point", "Flammpunkt")):
                es = d.entries.get(key) or []
                if es:
                    s = d.summary(key) if key == "flash_point" else None
                    rows.append((tr(label), f"{s.median:.0f} °C" if s else es[0].text))
            for key, es in d.entries.items():
                for e in es:
                    flag = " [" + tr("verminderter Druck") + "]" if e.reduced else ""
                    tips.append(f"{tr(pubchem.HEADINGS[key])}: {e.text}{flag} – {e.source}")
            if d.ghs.statements or d.ghs.signal:
                rows.append(("GHS", " ".join(filter(None, [d.ghs.signal, ", ".join(sorted(d.ghs.statements))]))))
                tips += [f"{k}: {v}" for k, v in sorted(d.ghs.statements.items())]
        self.data.setText(_table(rows) if self.molecule is not None else "–")
        self.data.setToolTip("\n".join(tips[:40]))
        if p is None:
            self.pred.setText("–")
            return
        rows = []
        if p.ok:
            rows += [(tr("Siedepunkt"), f"{p.tb_c:.0f} °C" if p.tb_c is not None else "–"),
                     (tr("Schmelzpunkt"), f"{p.tm_c:.0f} °C" if p.tm_c is not None else "–"),
                     (tr("Kritische Temperatur"), _num(p.tc, "K", 0)), (tr("Kritischer Druck"), _num(p.pc, "bar", 1)),
                     (tr("Kritisches Volumen"), _num(p.vc, "cm³/mol", 0)), (tr("Verdampfungsenthalpie"), _num(p.hvap, "kJ/mol", 1))]
        else:
            rows.append((tr("Gruppenbeiträge"), tr("außerhalb des Gültigkeitsbereichs") + ": " + "; ".join(tr(r) for r in p.reasons)))
        rows += [("logP (Crippen)", _num(p.logp, "", 2)), (tr("Molrefraktion"), _num(p.mr, "cm³/mol", 1)),
                 ("TPSA", _num(p.tpsa, "Å²", 1)), (tr("H-Brücken-Donoren/-Akzeptoren"), f"{p.hbd} / {p.hba}")]
        self.pred.setText(_table(rows) + f"<p style='color:gray'>{tr('Joback und Reid (1987), Siedepunkt mit Korrektur nach Stein und Brown (1994); eigene Prüfung an 226 Stoffen: Fehler im Mittel 17 K (Siedepunkt) und 30 K (Schmelzpunkt).')}</p>")

    def _draw(self, *_) -> None:
        if self.molecule is None:
            self.image.load(QtCore.QByteArray())
            return
        self.image.load(QtCore.QByteArray(core.svg(self.molecule, numbers=self.numbers.isChecked()).encode()))
        self.image.renderer().setAspectRatioMode(QtCore.Qt.AspectRatioMode.KeepAspectRatio)

    # Ausgabe
    def image_of(self, width: int = 840, height: int = 640) -> QtGui.QImage:
        img = QtGui.QImage(width, height, QtGui.QImage.Format.Format_ARGB32)
        img.fill(QtGui.QColor("white"))
        renderer = QtSvg.QSvgRenderer(QtCore.QByteArray(core.svg(self.molecule, width, height, self.numbers.isChecked()).encode()))
        p = QtGui.QPainter(img)
        renderer.render(p)
        p.end()
        return img

    def save_image(self, path: Path) -> bool:
        """Strukturbild als PNG oder SVG (nach Endung) schreiben."""
        if path.suffix.lower() != ".svg":
            return self.image_of(1680, 1280).save(str(path))
        try:
            path.write_text(core.svg(self.molecule, 840, 640, self.numbers.isChecked()), encoding="utf-8")
        except OSError:
            return False
        return True

    def copy_image(self) -> None:
        if self.molecule is not None:
            QtWidgets.QApplication.clipboard().setImage(self.image_of())
            self.status.setText(tr("In die Zwischenablage kopiert."))

    def save_dialog(self) -> None:
        if self.molecule is None:
            return
        name, _ = QtWidgets.QFileDialog.getSaveFileName(self, tr("Als Molfile speichern"),
                                                        (self.molecule.name or "molekuel") + ".mol", "Molfile (*.mol)")
        if name:
            try:
                Path(name).write_text(core.molblock(self.molecule), encoding="utf-8")
            except OSError as e:
                self.status.setText(tr("Speichern fehlgeschlagen: {0}").replace("{0}", str(e)))

    def open_dialog(self) -> None:
        name, _ = QtWidgets.QFileDialog.getOpenFileName(self, tr("Molfile öffnen"), "", "Molfile (*.mol *.sdf)")
        if name:
            self.open_path(Path(name))

    def open_path(self, path) -> None:
        """Molfile oder SDF; bei mehreren Einträgen steht jeder mit Nummer in der Trefferliste."""
        try:
            text = Path(path).read_bytes().decode("utf-8", errors="replace")
        except OSError as e:
            self.status.setText(f"{Path(path).name}: {tr(str(e))}")
            return
        records = [b for b in re.split(r"^\$\$\$\$[^\n]*\n?", text, flags=re.M) if b.strip()] or [text]
        found, error = [], ValueError("Molfile nicht lesbar.")
        # shortcut: höchstens 500 Einträge (Liste und Strukturprüfung laufen im Oberflächenfaden), bei Bedarf seitenweise
        for number, block in enumerate(records[:500], 1):
            try:
                m = core.parse_local(block, "molfile")
            except ValueError as e:
                error = e
                continue
            if not m.name:
                m.name = Path(path).stem if len(records) == 1 else tr(f"Molekül {number}")
            found.append((number, m))
        if not found:
            self.status.setText(f"{Path(path).name}: {tr(str(error))}")
            return
        self.path = Path(path)
        self.query.setText(found[0][1].smiles)
        self._resolved(Path(path).name, [m for _, m in found])
        if len(records) > 1:
            for row, (number, _) in enumerate(found):
                item = self.list.item(row)
                item.setText(f"{number}. {item.text()}")
            self.status.setText(tr(f"{len(found)} von {len(records)} Molekülen gelesen – Auswahl in der Liste."))

    # Projektdatei
    def state(self) -> dict:
        return {"query": self.query.text(), "numbers": self.numbers.isChecked(),
                "molecule": self.molecule.to_dict() if self.molecule else None,
                "props": self.props.to_dict() if self.molecule and self.props else None}  # Stoffdaten reisen mit

    def restore(self, s: dict, path=None) -> None:
        self.query.setText(str(s.get("query", "")))
        self.numbers.setChecked(bool(s.get("numbers", False)))
        m = s.get("molecule")
        try:
            self._show(core.Molecule.from_dict(m) if isinstance(m, dict) else None)
        except (TypeError, ImportError):
            self._show(None)
        p = s.get("props")
        if self.molecule is not None and isinstance(p, dict) and p.get("cid") == self.molecule.cid:
            try:
                self.props = pubchem.Props.from_dict(p)
                self.props.from_cache = True
                self._fill()
            except (TypeError, KeyError, ValueError):
                self.props = None
        self.hits = [self.molecule] if self.molecule else []
        self.list.clear()
        self.list.hide()
