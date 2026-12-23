"""Dialog „Substanz am NMR suchen“ (nicht modal). Rechnen: ``suche.py``; Netz nur auf Klick (PubChem, nur der
InChIKey eines Treffers)."""
from __future__ import annotations

import re
import threading
import time

import shiboken6
from PySide6 import QtCore, QtWidgets as W

from . import core, gruppen, suche
from .. import fragmente, i18n, lookup, ui
from ..i18n import tr, translated_items

HEADERS = ["#", "Übereinstimmung (0–1)", "Einstufung", "gefunden", "fehlt", "überzählig", "C im Datensatz",
           "Lösungsmittel", "Quelle", "Formel (PubChem)", "Name (PubChem)"]
LEVELS = {"voll": "alle Signale passen", "teilweise": "teilweise", "schwach": "schwach"}
FORMULA_CHECK = 20  # Treffer je Formelprüfung (eine Anfrage je Treffer)


def _fmt(values) -> str:
    return ", ".join(f"{v:.2f}" for v in values) or "–"


class SearchDialog(W.QDialog):
    def __init__(self, window, fetch=lookup.fetch_text):
        super().__init__(window, windowTitle=tr("Substanz am NMR suchen"))
        self.resize(1180, 680)
        self.window, self.nmr, self.fetch = window, window.views[0], fetch
        self.hits: list[suche.Hit] = []
        self.compounds: dict[str, lookup.Compound | None] = {}  # InChIKey → PubChem (None: dort unbekannt)
        self.busy = False
        self.mhz = 100.0
        layout = W.QVBoxLayout(self)
        form = W.QGridLayout()
        self.c_edit = W.QPlainTextEdit(placeholderText="180.6 S, 45.0 D, 30.1")
        self.c_edit.setMaximumHeight(62)
        self.h_edit = W.QLineEdit(placeholderText=tr("wahlweise"))
        self.formula = W.QLineEdit(placeholderText=tr("wahlweise, z. B. C13H18O2"))
        self.solvent = W.QComboBox()
        self.solvent.addItem(tr("unbekannt"), "")
        for key in core.SOLVENTS:
            self.solvent.addItem(key, key)
        self.drop = W.QCheckBox(tr("Lösungsmittel/TMS ausnehmen"), checked=True)
        self.mixture = W.QCheckBox(tr("Mischung (übrige Signale zulassen)"))
        form.addWidget(W.QLabel(tr("¹³C (ppm, wahlweise S/D/T/Q)")), 0, 0)
        form.addWidget(self.c_edit, 0, 1, 1, 5)
        form.addWidget(W.QLabel(tr("¹H (ppm)")), 1, 0)
        form.addWidget(self.h_edit, 1, 1, 1, 3)
        form.addWidget(W.QLabel(tr("Summenformel")), 1, 4)
        form.addWidget(self.formula, 1, 5)
        form.addWidget(W.QLabel(tr("Lösungsmittel")), 2, 0)
        form.addWidget(self.solvent, 2, 1)
        form.addWidget(self.drop, 2, 2)
        form.addWidget(self.mixture, 2, 3)
        buttons = W.QHBoxLayout()
        take = W.QPushButton(tr("Aus NMR-Reiter übernehmen"))
        take.clicked.connect(self.take)
        run = W.QPushButton(tr("Suchen"))
        run.setDefault(True)
        run.clicked.connect(self.run)
        buttons.addStretch()
        buttons.addWidget(take)
        buttons.addWidget(run)
        form.addLayout(buttons, 2, 4, 1, 2)
        layout.addLayout(form)
        self.summary = W.QLabel(wordWrap=True, textFormat=QtCore.Qt.TextFormat.PlainText)
        layout.addWidget(self.summary)
        self.table = W.QTableWidget(0, len(HEADERS))
        self.table.setHorizontalHeaderLabels(translated_items(HEADERS))
        self.table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(W.QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(W.QAbstractItemView.SelectionMode.SingleSelection)
        self.table.verticalHeader().hide()
        self.table.horizontalHeader().setSectionResizeMode(W.QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.currentCellChanged.connect(lambda row, *_: self.show_row(row))
        layout.addWidget(self.table, 3)
        self.details = W.QPlainTextEdit(readOnly=True)
        layout.addWidget(self.details, 2)
        footer = W.QDialogButtonBox()
        role = W.QDialogButtonBox.ButtonRole.ActionRole
        self.name_button = footer.addButton(tr("Name und Struktur von PubChem"), role)
        self.name_button.setToolTip(tr("Sendet nur den InChIKey des gewählten Treffers an PubChem."))
        self.name_button.clicked.connect(self.fetch_selected)
        self.formula_button = footer.addButton(tr("Summenformel der ersten {n} prüfen").format(n=FORMULA_CHECK), role)
        self.formula_button.setToolTip(tr("Fragt PubChem nach der Formel der ersten Treffer (gesendet wird nur je ein "
                                          "InChIKey) und blendet abweichende aus."))
        self.formula_button.clicked.connect(self.check_formula)
        self.compare_button = footer.addButton(tr("In den Strukturvergleich"), role)
        self.compare_button.clicked.connect(self.compare)
        footer.addButton(tr("Schließen"), W.QDialogButtonBox.ButtonRole.RejectRole).clicked.connect(self.reject)
        for b in footer.buttons():
            b.setAutoDefault(False)
        take.setAutoDefault(False)
        layout.addWidget(footer)
        self.finished.connect(lambda *_: self.overlay(None))
        self._buttons()
        self.take()

    # ------------------------------------------------------------- Eingabe

    def take(self) -> None:
        """¹³C (alle Peaks, Multiplizität aus DEPT/APT) und ¹H-Signale der Probe in die Felder."""
        try:
            res = gruppen.sample(self.window.nmr_sets(), self.nmr.ds)
        except (ValueError, KeyError, OSError) as exc:
            self.summary.setText(str(exc))
            return
        if res is None or res.c_spec is None:
            self.summary.setText(tr("Kein ¹³C-Spektrum im NMR-Reiter: Liste eintippen oder einfügen."))
            return
        ds = next(d for d in self.nmr.sets if getattr(d, "spec", None) is res.c_spec)
        peaks = ds.peaks or core.pick_peaks(res.c_spec)
        mults = {c.shift: "SDTQ"[c.h] if c.h is not None else "".join("SDTQ"[h] for h in c.allowed or ())
                 for c in res.cs}
        self.c_edit.setPlainText(", ".join(f"{p.ppm:.2f} {mults.get(round(p.ppm, 2), '')}".strip() for p in peaks))
        self.h_edit.setText(", ".join(f"{x:.2f}" for x in dict.fromkeys(round(p.shift, 2) for p in res.hs)))
        self.solvent.setCurrentIndex(max(0, self.solvent.findData(core.solvent_key(res.c_spec.solvent) or "")))
        self.mhz = res.c_spec.mhz
        self.summary.setText(tr("Übernommen aus {p}. Signale prüfen (Fremdsignale löschen), dann suchen.").format(
            p=res.c_spec.path))

    def run(self) -> None:
        self.hits = []
        self.table.setRowCount(0)
        self.details.clear()
        self.overlay(None)
        try:
            c, h = suche.parse_list(self.c_edit.toPlainText()), suche.parse_list(self.h_edit.text())
            excluded = []
            if self.drop.isChecked():
                solvent = self.solvent.currentData()
                c, excluded = suche.split_solvent(c, solvent, self.mhz)
                h, out_h = suche.split_solvent(h, solvent, nucleus="1H")
                excluded += out_h
            W.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
            try:
                self.hits = suche.search(c, h, self.formula.text(), self.mixture.isChecked())
                size = len({s[0] for s in suche.index().spectra})
            finally:
                W.QApplication.restoreOverrideCursor()
        except ValueError as exc:
            self.summary.setText(tr(str(exc)))
            self._buttons()
            return
        self.summary.setText(self.verdict(size, excluded))
        self.table.setRowCount(len(self.hits))
        for i, hit in enumerate(self.hits):
            found = f"{len(hit.matched)}/{len(hit.matched) + len(hit.extra)}"
            solvent = hit.solvent if hit.solvent and hit.solvent != "Unreported" else "–"
            values = (str(i + 1), f"{hit.score:.2f}", tr(LEVELS[hit.level]), found, str(len(hit.missing)),
                      str(len(hit.extra)), str(hit.n_c), solvent, f"NMRShiftDB2 {hit.ident}", "", "")
            for j, text in enumerate(values):
                self.table.setItem(i, j, W.QTableWidgetItem(text))
            self._fill_name(i)
        if self.hits:
            self.table.selectRow(0)
        self._buttons()

    def verdict(self, size: int, excluded: list) -> str:
        lines = []
        if excluded:
            lines.append(tr("Vor der Suche ausgenommen (Lösungsmittel/TMS): {v} ppm").format(v=_fmt(s.ppm for s in excluded)))
        best = self.hits[0].level if self.hits else ""
        if not self.hits:
            lines.append(tr("Kein Treffer: nicht in der Tabelle ({n} Stoffe mit ¹³C). Das heißt nicht, dass die "
                            "Verbindung unbekannt ist.").format(n=size))
        elif self.mixture.isChecked():
            lines.append(tr("Betriebsart Mischung: Treffer erklären nur einen Teil der Signale; übrige Signale zählen "
                            "nicht gegen sie. Jeder Treffer ist ein Vorschlag für eine Komponente."))
        elif best == "voll":
            lines.append(tr("Beim ersten Treffer passen alle Signale. Das ist kein Beweis: ähnliche Stoffe (Isomere, "
                            "Homologe) können dieselbe Liste haben. An Testlisten war so ein Treffer zu 95 % richtig, wenn der "
                            "Stoff in der Tabelle stand; fehlte er, sah gut 1 von 100 Suchen trotzdem so aus."))
        else:
            if best == "teilweise":
                lines.append(tr("„teilweise“ sagt wenig: an Testlisten sahen 4 von 10 Suchen auch dann so aus, wenn der Stoff "
                                "gar nicht in der Tabelle stand."))
            lines.append(tr("Kein Treffer, bei dem alle Signale passen: der Stoff steht womöglich nicht in der Tabelle "
                            "({n} Stoffe mit ¹³C), oder Liste und Datensatz weichen ab.").format(n=size))
        lines.append(tr("Die Übereinstimmung ist eine Rangzahl, keine Wahrscheinlichkeit. Klick auf eine Zeile legt die "
                        "Datensatz-Liste über das ¹³C-Spektrum."))
        if self.formula.text().strip():
            lines.append(tr("Die Tabelle enthält keine Summenformel: ausgeschlossen sind nur Datensätze mit mehr C oder H "
                            "als die Formel. Genau prüft erst der PubChem-Abruf."))
        return "\n".join(lines)

    # ------------------------------------------------------------- Auswahl

    def selected(self) -> suche.Hit | None:
        row = self.table.currentRow()
        return self.hits[row] if 0 <= row < len(self.hits) else None

    def overlay(self, hit: suche.Hit | None) -> None:
        lines = None if hit is None else (f"NMRShiftDB2 {hit.ident}", [p for p, _ in hit.signals])
        if lines != self.nmr.hit_lines:
            self.nmr.hit_lines = lines
            self.nmr.redraw(keep=True)

    def show_row(self, row: int) -> None:
        self._buttons()
        if not 0 <= row < len(self.hits):
            return
        hit = self.hits[row]
        self.overlay(hit)
        c = self.compounds.get(hit.key)
        lines = [f"NMRShiftDB2 {hit.ident} · InChIKey {hit.key}" + (f" · {hit.mhz:g} MHz" if hit.mhz else "")]
        if c:
            lines.append(f"PubChem CID {c.cid} · {c.formula} · {c.name} · {c.smiles}")
        if hit.stereo > 1:
            lines.append(tr("{n} Stereoformen in der Tabelle; ¹³C unterscheidet sie meist nicht.").format(n=hit.stereo))
        lines.append(tr("Zugeordnet (gemessen → Datensatz): ") +
                     (", ".join(f"{q:.2f} → {r:.2f}" for q, r in hit.matched) or "–"))
        lines.append(tr("Fehlt in der Messung: ") + _fmt(hit.missing))
        lines.append(tr("Überzählig in der Messung: ") + _fmt(hit.extra))
        if hit.offset:
            lines.append(tr("Gemeinsamer Versatz Datensatz − Messung: {v} ppm (herausgerechnet)").format(v=f"{hit.offset:+.2f}"))
        if hit.mult_wrong:
            lines.append(tr("Multiplizität passt nicht bei {n} Signalen.").format(n=hit.mult_wrong))
        if hit.h_score is not None:
            lines.append(tr("¹H-Übereinstimmung: {v}").format(v=f"{hit.h_score:.2f}"))
        lines += self.contradictions(c)
        self.details.setPlainText("\n".join(lines))

    def contradictions(self, compound) -> list[str]:
        """Fragmentliste (mit der Formel des Treffers) und IR-Gruppen gegen den Treffer."""
        ir = self.window.views[1]
        ir_result = ir.res if ir.res and self.window.belongs(ir) else None
        out = []
        try:
            res = gruppen.sample(self.window.nmr_sets(), self.nmr.ds)
            rows = fragmente.build(res, ir_result, compound.formula if compound else "")
            out += [f"{r.name} – {r.formula or r.nmr} {r.ir}".strip() for r in rows if r.verdict == fragmente.CONTRA]
            if compound and ir_result:
                from .. import candidates
                from ..ir.status import NO, state

                data = candidates.Measurements(groups=[g for g in ir_result["groups"] if state(g) != NO])
                found = candidates.compare(compound.smiles, compound.name, data,
                                           candidates.parse_candidate(compound.smiles)).findings
                out += [f"IR: {f['text']}" for f in found if f["status"] == "widerspricht"]
        except (ValueError, KeyError, IndexError, OSError) as exc:
            return [tr("Fragmentliste/IR nicht auswertbar: {e}").format(e=exc)]
        head = tr("Widersprüche aus Fragmentliste und IR (Hinweise, keine Beweise):") if out else \
            tr("Fragmentliste und IR melden keinen Widerspruch.") if res or ir_result else ""
        return ["", head, *out] if head else []

    def _fill_name(self, row: int) -> None:
        c = self.compounds.get(self.hits[row].key, False)
        if c is not False:
            self.table.item(row, 9).setText(c.formula if c else "–")
            self.table.item(row, 10).setText(c.name if c else tr("nicht bei PubChem"))

    def _buttons(self) -> None:
        hit = self.selected() is not None and not self.busy
        self.name_button.setEnabled(hit)
        self.compare_button.setEnabled(hit)
        self.formula_button.setEnabled(bool(self.hits and self.formula.text().strip()) and not self.busy)

    # ------------------------------------------------------------- PubChem

    def _load(self, keys: list[str], then) -> None:
        keys = [k for k in dict.fromkeys(keys) if k not in self.compounds]
        got: dict = {}
        errors: list[str] = []

        def work() -> None:
            for i, key in enumerate(keys):
                if i:
                    time.sleep(0.25)  # PubChem: höchstens 5 Anfragen je Sekunde
                try:
                    found = lookup.lookup_inchikey(key, self.fetch)
                    got[key] = found[0] if found else None
                except (ValueError, ConnectionError) as exc:
                    errors.append(str(exc))
                    break

        def done() -> None:
            if not shiboken6.isValid(self):  # Fenster inzwischen durch ein neues ersetzt
                return
            self.busy = False
            self.compounds |= got
            for row in range(len(self.hits)):
                self._fill_name(row)
            self.show_row(self.table.currentRow())
            if errors:
                self.summary.setText(tr("PubChem nicht erreichbar: {e}").format(e=errors[0]))
            else:
                then()

        self.busy = True
        self._buttons()
        thread = threading.Thread(target=work, daemon=True)
        ui.when_finished(thread.is_alive, done)
        thread.start()

    def fetch_selected(self) -> None:
        hit = self.selected()
        if hit:
            self._load([hit.key], lambda: None)

    def check_formula(self) -> None:
        try:
            from ..ms.core import hill, parse_formula

            want = hill(parse_formula(self.formula.text()))
        except ValueError as exc:
            self.summary.setText(tr(str(exc)))
            return
        hits = self.hits[:FORMULA_CHECK]

        def done() -> None:
            if self.hits[:FORMULA_CHECK] != hits:  # inzwischen neu gesucht: die Zeilen gehören zu anderen Treffern
                return
            wrong = 0
            for row, hit in enumerate(hits):
                c = self.compounds.get(hit.key)
                bad = c is not None and hill(parse_formula(re.split(r"[+-]", c.formula)[0])) != want
                wrong += bad
                self.table.setRowHidden(row, bad)
            self.summary.setText(tr("Formelprüfung: {w} der ersten {n} Treffer haben eine andere Formel als {f} und sind "
                                    "ausgeblendet. Weitere Treffer sind ungeprüft.").format(w=wrong, n=len(hits), f=want))

        self._load([h.key for h in hits], done)

    def compare(self) -> None:
        hit = self.selected()
        if not hit:
            return

        def done() -> None:
            c = self.compounds.get(hit.key)
            if not c:
                self.summary.setText(tr("PubChem kennt diesen InChIKey nicht; keine Struktur für den Vergleich."))
                return
            lines = (self.window.candidate_text or self.window.probe_candidate()).splitlines()
            entry = f"{c.smiles} {c.name} (NMRShiftDB2 {hit.ident})"
            self.window.candidate_text = "\n".join(dict.fromkeys([*filter(str.strip, lines), entry]))
            self.window.compare_candidates()

        self._load([hit.key], done)


def open_dialog(window) -> SearchDialog:
    old = getattr(window, "_substance_search", None)
    if old is not None:
        old.close()
        old.deleteLater()
    window._substance_search = dialog = SearchDialog(window)
    i18n.translate_tree(dialog)
    dialog.show()
    return dialog
