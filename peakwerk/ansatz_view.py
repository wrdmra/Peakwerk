"""Dialog „Ansatzrechner“: Tabelle der Komponenten, Reaktionsschema und Mengentext (Kern: ``ansatz``)."""

from __future__ import annotations

import math
from pathlib import Path

from PySide6 import QtCore, QtGui, QtSvg, QtSvgWidgets, QtWidgets

from . import ansatz, ui
from .i18n import KeyComboBox, tr, translated_items
from .lookup import fetch_text

# Spalten der Tabelle: Eingaben zuerst, dann Berechnetes (grau, nicht änderbar)
COLUMNS = ["Rolle", "Name", "Formel", "SMILES", "M / (g/mol)", "ν", "Vorgabe", "Wert", "ρ / (g/mL)", "Gehalt / %",
           "c Lösung / (mol/L)", "n / mmol", "Äq.", "Masse", "Volumen", "theor.", "Ausbeute / %", "Hinweis"]
ROLE, NAME, FORMULA, SMILES, M, NU, GIVEN, VALUE, DENSITY, PURITY, CONC, N, EQ, MASS, VOLUME, THEO, YIELD, NOTE = range(18)
FIELDS = {M: "m", NU: "nu", VALUE: "value", DENSITY: "density", PURITY: "purity", CONC: "conc"}


def parse_number(text: str) -> float | None:
    """Leer → None; sonst positive, endliche Zahl (Komma oder Punkt), sonst ``ValueError``."""
    if not text.strip():
        return None
    value = float(text.strip().replace(",", "."))
    if not (math.isfinite(value) and value >= 0):
        raise ValueError(text)
    return value


class AnsatzDialog(QtWidgets.QDialog):
    def __init__(self, app=None):
        super().__init__(app)
        self.app = app
        self.setWindowTitle(tr("Ansatzrechner …"))
        self.resize(1360, 780)
        self.items: list[ansatz.Row] = []
        self.ref: int | None = None
        self.result = ansatz.Result([])
        self.fetch = fetch_text

        self.entry = QtWidgets.QLineEdit(placeholderText=tr("SMILES, Summenformel, CAS-Nummer oder Name"))
        self.entry.returnPressed.connect(self.add_entry)
        self.role = KeyComboBox()
        self.role.addItems(list(ansatz.ROLES))
        self.add_button = ui.button("Hinzufügen", self.add_entry, "Namen und CAS-Nummern werden erst beim Klick bei "
                                    "PubChem gesucht; gesendet wird nur dieser Text", primary=True)
        top = QtWidgets.QHBoxLayout()
        top.addWidget(self.entry, 1)
        top.addWidget(self.role)
        top.addWidget(self.add_button)

        self.table = QtWidgets.QTableWidget(0, len(COLUMNS))
        self.table.setHorizontalHeaderLabels(translated_items(COLUMNS))
        self.table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.itemChanged.connect(self._edited)

        self.ref_box = QtWidgets.QComboBox()
        self.ref_box.activated.connect(self._ref_chosen)
        self.summary = QtWidgets.QLabel()
        self.summary.setWordWrap(True)
        self.summary.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(QtWidgets.QLabel(tr("Bezug (1.00 Äq.)")))
        row.addWidget(self.ref_box)
        row.addWidget(self.summary, 1)

        self.factor = QtWidgets.QDoubleSpinBox(minimum=0.001, maximum=10000, decimals=3, value=2.0, prefix="× ")
        tools = QtWidgets.QHBoxLayout()
        tools.addWidget(ui.button("Leere Zeile", lambda: self.add_row(ansatz.Row(role=self.role.currentText()))))
        tools.addWidget(ui.button("Zeile entfernen", self.remove_row))
        tools.addWidget(ui.button("Probenmolekül als Produkt", self.add_probe, "Molekül aus dem Molekül-Reiter"))
        tools.addWidget(ui.button("Dichte vorschlagen …", self.suggest_density,
                                  "Angaben aus den PubChem-Stoffdaten der markierten Zeile"))
        tools.addStretch(1)
        tools.addWidget(self.factor)
        tools.addWidget(ui.button("Ansatz skalieren", self.scale))
        tools.addWidget(ui.button("Tabelle kopieren", self.copy_table))
        tools.addWidget(ui.button("CSV speichern …", self.export_csv))

        # Schema
        self.conditions = QtWidgets.QPlainTextEdit(placeholderText=tr("Weitere Bedingungen über dem Pfeil"))
        self.temperature = QtWidgets.QLineEdit(placeholderText=tr("z. B. 80 °C"))
        self.time = QtWidgets.QLineEdit(placeholderText=tr("z. B. 2 h"))
        self.publish = QtWidgets.QCheckBox("Schema als Abbildung in den Publikationsexport")
        form = QtWidgets.QFormLayout()
        form.addRow(tr("Über dem Pfeil"), self.conditions)
        form.addRow(tr("Temperatur"), self.temperature)
        form.addRow(tr("Zeit"), self.time)
        form.addRow("", self.publish)
        self.preview = QtSvgWidgets.QSvgWidget()
        self.preview.setStyleSheet("background: white")
        scroll = QtWidgets.QScrollArea()
        scroll.setWidget(self.preview)
        scroll.setAlignment(QtCore.Qt.AlignmentFlag.AlignCenter)
        scroll.setMinimumWidth(500)
        buttons = QtWidgets.QHBoxLayout()
        buttons.addWidget(ui.button("SVG speichern …", lambda: self.save_scheme("svg")))
        buttons.addWidget(ui.button("PNG speichern …", lambda: self.save_scheme("png")))
        buttons.addWidget(ui.button("Bild kopieren", self.copy_scheme))
        buttons.addStretch(1)
        right = QtWidgets.QVBoxLayout()
        right.addWidget(scroll, 1)
        right.addLayout(buttons)
        scheme = QtWidgets.QWidget()
        lay = QtWidgets.QHBoxLayout(scheme)
        lay.addLayout(form, 1)
        lay.addLayout(right, 3)

        # Text
        self.language = QtWidgets.QComboBox()
        self.language.addItems(["English", "Deutsch"])
        self.text = QtWidgets.QPlainTextEdit(readOnly=True)
        row_text = QtWidgets.QHBoxLayout()
        row_text.addWidget(self.language)
        row_text.addWidget(ui.button("Text kopieren",
                                     lambda: QtWidgets.QApplication.clipboard().setText(self.text.toPlainText())))
        row_text.addWidget(ui.button("In Durchführung übernehmen", self.to_publication,
                                     "An die Durchführung im Publikationsexport anhängen"))
        row_text.addStretch(1)
        text_page = QtWidgets.QWidget()
        lay = QtWidgets.QVBoxLayout(text_page)
        lay.addLayout(row_text)
        lay.addWidget(self.text)

        tabs = QtWidgets.QTabWidget()
        tabs.addTab(scheme, tr("Reaktionsschema"))
        tabs.addTab(text_page, tr("Durchführungstext"))
        self.status = QtWidgets.QLabel()
        self.status.setWordWrap(True)

        lay = QtWidgets.QVBoxLayout(self)
        lay.addLayout(top)
        lay.addWidget(self.table, 1)
        lay.addLayout(row)
        lay.addLayout(tools)
        lay.addWidget(tabs, 1)
        lay.addWidget(self.status)
        for edit in (self.temperature, self.time):
            edit.textChanged.connect(self._draw)
        self.conditions.textChanged.connect(self._draw)
        self.language.currentTextChanged.connect(self._show_text)
        self.refresh()

    # ------------------------------------------------------------- Zeilen
    def add_row(self, row: ansatz.Row) -> None:
        self.items.append(row)
        if self.ref is None and row.role == ansatz.EDUKT:
            self.ref = len(self.items) - 1
        self.refresh()

    def remove_row(self) -> None:
        i = self.table.currentRow()
        if not 0 <= i < len(self.items):
            self.status.setText(tr("Zuerst eine Zeile anklicken."))
            return
        del self.items[i]
        if self.ref is not None:
            self.ref = None if self.ref == i else self.ref - (self.ref > i)
        self.refresh()

    def add_probe(self) -> None:
        m = self.app.probe_molecule()[0] if self.app else None
        if m is None:
            self.status.setText(tr("Im Molekül-Reiter ist noch kein Molekül geladen."))
            return
        self.add_row(self._row_from(m, ansatz.PRODUKT))

    @staticmethod
    def _row_from(m, role: str, name: str = "") -> ansatz.Row:
        return ansatz.Row(role=role, name=name or m.name, formula=m.formula, smiles=m.smiles, cid=m.cid)

    def add_entry(self) -> None:
        """SMILES/InChI lokal, Summenformel direkt, Name/CAS/CID über PubChem im Hintergrund."""
        from .mol import core

        text, role = self.entry.text().strip(), self.role.currentText()
        if not text:
            return
        try:
            how = core.kind(text)
            if how in ("smiles", "inchi", "molfile"):
                m = core.parse_local(text, how)
                self._added(self._row_from(m, role))
                return
            if how == "name":
                try:
                    mass = ansatz.formula_mass(text)
                except ValueError:
                    pass
                else:
                    self._added(ansatz.Row(role=role, formula=text))
                    self.status.setText(tr("Als Summenformel gelesen: M = {m} g/mol").format(m=f"{mass:.2f}"))
                    return
        except ValueError as e:
            self.status.setText(tr(str(e)))
            return
        from .mol.view import cache_dir

        self.add_button.setEnabled(False)
        self.status.setText(tr("Suche bei PubChem …"))
        ui.background(self, lambda: core.resolve(text, self.fetch, cache_dir()),
                      lambda r: self._found(text, role, r))

    def _added(self, row: ansatz.Row) -> None:
        self.add_row(row)
        self.entry.clear()
        self.status.clear()

    def _found(self, text: str, role: str, result) -> None:
        self.add_button.setEnabled(True)
        if isinstance(result, ConnectionError):
            self._added(ansatz.Row(role=role, name=text))
            self.status.setText(tr("Kein Netz: Zeile ohne Stoffdaten angelegt, Formel oder M bitte von Hand eintragen."))
        elif isinstance(result, Exception):
            self.status.setText(tr(str(result)))
        elif not result:
            self.status.setText(tr("Nichts gefunden: {x}").format(x=text))
        else:
            m = result[0]
            if len(result) > 1:
                names = [f"{h.name} · {h.formula} · CID {h.cid}" for h in result]
                chosen = self._choose(tr("Treffer wählen"), names)
                if chosen is None:
                    return
                m = result[chosen]
            self._added(self._row_from(m, role))

    def _choose(self, title: str, entries: list[str]) -> int | None:
        item, ok = QtWidgets.QInputDialog.getItem(self, title, title, entries, 0, False)
        return entries.index(item) if ok else None

    def suggest_density(self) -> None:
        i = self.table.currentRow()
        if not 0 <= i < len(self.items):
            self.status.setText(tr("Zuerst eine Zeile anklicken."))
            return
        row = self.items[i]
        if row.cid is None:
            self.status.setText(tr("Dichtevorschläge gibt es nur für Zeilen, die über PubChem angelegt wurden."))
            return
        from .mol import pubchem
        from .mol.view import cache_dir

        self.status.setText(tr("Suche bei PubChem …"))
        ui.background(self, lambda: pubchem.fetch_props(row.cid, self.fetch, cache_dir()),
                      lambda r: self._density_found(row, r))

    def _density_found(self, row: ansatz.Row, result) -> None:
        if isinstance(result, Exception):
            self.status.setText(tr(str(result)))
            return
        factor = {"kg/m³": 0.001, "kg/m3": 0.001, "g/l": 0.001}
        found = []
        for e in result.entries.get("density") or []:
            unit = e.unit.lower().replace(" ", "")
            if e.value and unit not in ("mg/ml",):
                value = e.value * factor.get(unit, 1.0)
                if unit in ("g/cucm", "g/ml", "g/cm³", "g/cm3", "g/cc") or unit in factor:
                    found.append((value, e))
        if not found or row not in self.items:
            self.status.setText(tr("PubChem nennt keine verwertbare Dichte."))
            return
        chosen = self._choose(tr("Dichte übernehmen (temperaturabhängig, Angabe prüfen)"),
                              [f"{v:g} g/mL — {e.text} ({e.source})" for v, e in found])
        if chosen is None:
            return
        row.density, e = found[chosen]
        row.density_source = f"PubChem, {e.source}: {e.text}".strip()
        self.refresh()
        self.status.setText(tr("Dichte übernommen aus {x}").format(x=row.density_source))

    # ------------------------------------------------------------- Eingaben
    def _edited(self, item: QtWidgets.QTableWidgetItem) -> None:
        i, c, text = item.row(), item.column(), item.text().strip()
        row = self.items[i]
        message = ""
        if c == NAME:
            row.name = text
        elif c == FORMULA:
            row.formula, row.m = text, None
        elif c == SMILES:
            row.smiles, row.cid = text, None
            if text:
                from .mol import core

                try:
                    row.formula, row.m = core.parse_local(text, "smiles").formula, None
                except ValueError as e:
                    message = tr(str(e))
        elif c in FIELDS:
            try:
                value = parse_number(text)
            except ValueError:
                message = tr("Keine gültige Zahl: {x}").format(x=text)
            else:
                if c == NU:
                    row.nu = 1.0 if value is None else value
                else:
                    setattr(row, FIELDS[c], value)
                if c == DENSITY:
                    row.density_source = ""
        else:
            return
        self.refresh()
        self.status.setText(message)

    def _combo_changed(self, i: int, attribute: str, value: str) -> None:
        setattr(self.items[i], attribute, value)
        # verzögert: der Neuaufbau löscht das Auswahlfeld, das gerade sein Signal sendet
        QtCore.QTimer.singleShot(0, self.refresh)

    def _ref_chosen(self, index: int) -> None:
        self.ref = index
        self.refresh()

    def scale(self) -> None:
        try:
            self.items = ansatz.scale(self.items, self.factor.value())
        except ValueError as e:
            self.status.setText(tr(str(e)))
            return
        self.refresh()
        self.status.setText(tr("Ansatz mit Faktor {f} skaliert; isolierte Ausbeuten wurden geleert.")
                            .format(f=f"{self.factor.value():g}"))

    # ------------------------------------------------------------- Anzeige
    def refresh(self) -> None:
        self.result = res = ansatz.calculate(self.items, self.ref)
        current = (self.table.currentRow(), self.table.currentColumn())
        self.table.blockSignals(True)
        self.table.setRowCount(len(self.items))
        for i, (row, out) in enumerate(zip(self.items, res.rows)):
            role = KeyComboBox()
            role.addItems(list(ansatz.ROLES))
            role.setCurrentText(row.role)
            role.currentIndexChanged.connect(lambda _, i=i, b=role: self._combo_changed(i, "role", b.currentText()))
            self.table.setCellWidget(i, ROLE, role)
            given = KeyComboBox()
            for key, text in ansatz.GIVEN.items():
                if key != "ziel" or row.role == ansatz.LOESUNGSMITTEL:
                    given.addItem(text, key)
            given.setCurrentIndex(max(given.findData(row.given), 0))
            given.currentIndexChanged.connect(lambda _, i=i, b=given: self._combo_changed(i, "given", b.currentData()))
            self.table.setCellWidget(i, GIVEN, given)

            product = row.role == ansatz.PRODUKT
            theo = "" if out.theo_n is None else f"{ansatz.sig(out.theo_n)} mmol"
            if out.theo_mass is not None:
                theo += f" / {ansatz.mass_text(out.theo_mass)}"
            mass = out.m if row.m is None else row.m
            cells = {
                NAME: row.name, FORMULA: row.formula, SMILES: row.smiles,
                M: "" if mass is None else f"{mass:.7g}", NU: f"{row.nu:g}",
                VALUE: "" if row.value is None else f"{row.value:.10g}",
                DENSITY: "" if row.density is None else f"{row.density:.10g}",
                PURITY: "" if row.purity is None else f"{row.purity:.10g}",
                CONC: "" if row.conc is None else f"{row.conc:.10g}",
                N: "" if out.n is None else ansatz.sig(out.n),
                EQ: "" if out.eq is None or product else ansatz.eq_text(row, out.eq).removesuffix(" eq"),
                MASS: "" if out.mass is None else ansatz.mass_text(out.mass),
                VOLUME: "" if out.volume is None else ansatz.volume_text(out.volume),
                THEO: theo, YIELD: "" if out.yield_pct is None else f"{out.yield_pct:.1f}",
                NOTE: tr(out.error) if out.error else tr("limitierend") if i in res.limiting else "",
            }
            for c, text in cells.items():
                item = QtWidgets.QTableWidgetItem(text)
                if c >= N:
                    item.setFlags(item.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
                    item.setBackground(QtGui.QColor("#eef0f3"))
                    item.setForeground(QtGui.QColor("#182b40"))
                if c == DENSITY:
                    item.setToolTip(row.density_source)
                if c == M and row.m is None:
                    item.setForeground(QtGui.QColor("#6b7280"))  # aus der Formel
                if c == NOTE:
                    item.setToolTip(text)
                self.table.setItem(i, c, item)
        self.table.blockSignals(False)
        if 0 <= current[0] < len(self.items):
            self.table.setCurrentCell(*current)

        self.ref_box.clear()
        self.ref_box.addItems([f"{i + 1}: {ansatz.label(r)}" for i, r in enumerate(self.items)])
        self.ref_box.setCurrentIndex(-1 if self.ref is None else self.ref)
        parts = []
        if res.limiting:
            parts.append(tr("Limitierend: {x}").format(x=", ".join(ansatz.label(self.items[i]) for i in res.limiting)))
        if res.conc is not None:
            parts.append(tr("Ansatz: {v} Lösungsmittel, c = {c} mol/L").format(
                v=ansatz.volume_text(sum(o.volume or 0 for r, o in zip(self.items, res.rows)
                                         if r.role == ansatz.LOESUNGSMITTEL)), c=ansatz.sig(res.conc)))
        parts += [f"<b>{tr(w)}</b>" for w in res.warnings]
        self.summary.setText(" · ".join(parts))
        self._draw()
        self._show_text()

    def svg(self) -> str:
        return ansatz.scheme_svg(self.items, self.result, self.conditions.toPlainText(), self.temperature.text(),
                                 self.time.text(), self.language.currentText() == "Deutsch")

    def _draw(self, *_) -> None:
        try:
            data = QtCore.QByteArray(self.svg().encode())
        except ValueError as e:
            data = QtCore.QByteArray(b"<svg xmlns='http://www.w3.org/2000/svg' width='10' height='10'/>")
            self.preview.setToolTip(tr(str(e)))
        else:
            self.preview.setToolTip("")
        self.preview.load(data)
        self.preview.resize(self.preview.renderer().defaultSize())

    def _show_text(self, *_) -> None:
        self.text.setPlainText(ansatz.procedure_text(self.items, self.result, self.language.currentText()))
        if self.sender() is self.language:
            self._draw()

    # ------------------------------------------------------------- Ausgabe
    def to_publication(self) -> None:
        text = self.text.toPlainText().strip()
        if not text or self.app is None:
            self.status.setText(tr("Noch keine Mengen zum Übernehmen."))
            return
        old = str(self.app.publication.get("procedure", "")).rstrip()
        self.app.publication = {**self.app.publication, "procedure": f"{old}\n\n{text}" if old else text}
        self.status.setText(tr("An die Durchführung im Publikationsexport angehängt."))

    def copy_table(self) -> None:
        rows = [translated_items(ansatz.HEAD)] + ansatz.table(self.items, self.result)
        QtWidgets.QApplication.clipboard().setText("\n".join("\t".join(r) for r in rows))

    def write_csv(self, path: Path) -> None:
        from .series import _csv

        _csv(path, translated_items(ansatz.HEAD), ansatz.table(self.items, self.result))

    def export_csv(self) -> None:
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, tr("CSV speichern …"), "ansatz.csv", "CSV (*.csv)")
        if path:
            try:
                self.write_csv(Path(path))
            except OSError as e:
                self.status.setText(str(e))

    def save_scheme(self, suffix: str, path: str = "") -> None:
        try:
            svg = self.svg()
            if not path:
                path, _ = QtWidgets.QFileDialog.getSaveFileName(self, tr("Reaktionsschema speichern"),
                                                                f"reaktionsschema.{suffix}",
                                                                f"{suffix.upper()} (*.{suffix})")
            if not path:
                return
            if suffix == "svg":
                Path(path).write_text(svg, encoding="utf-8")
            elif not scheme_image(svg).save(path, "PNG"):
                raise OSError(tr("Datei konnte nicht gespeichert werden: {x}").format(x=path))
        except (OSError, ValueError) as e:
            self.status.setText(tr(str(e)))
            return
        self.status.setText(tr("Gespeichert: {x}").format(x=path))

    def copy_scheme(self) -> None:
        try:
            QtWidgets.QApplication.clipboard().setImage(scheme_image(self.svg()))
        except ValueError as e:
            self.status.setText(tr(str(e)))

    # ------------------------------------------------------------- Sitzung
    def state(self) -> dict:
        return {"rows": [r.to_dict() for r in self.items], "ref": self.ref,
                "conditions": self.conditions.toPlainText(), "temperature": self.temperature.text(),
                "time": self.time.text(), "language": self.language.currentText(),
                "publish_scheme": self.publish.isChecked()}

    def restore(self, state: dict) -> None:
        if not state:
            return
        self.items = [ansatz.Row.from_dict(d) for d in state.get("rows", []) if isinstance(d, dict)]
        ref = state.get("ref")
        self.ref = ref if isinstance(ref, int) and 0 <= ref < len(self.items) else None
        self.conditions.setPlainText(state.get("conditions", ""))
        self.temperature.setText(state.get("temperature", ""))
        self.time.setText(state.get("time", ""))
        self.language.setCurrentText(state.get("language", "English"))
        self.publish.setChecked(bool(state.get("publish_scheme")))
        self.refresh()


def scheme_image(svg: str, factor: int = 3) -> QtGui.QImage:
    """PNG-Fassung des Schemas, weiß hinterlegt, ``factor``-fach aufgelöst."""
    renderer = QtSvg.QSvgRenderer(QtCore.QByteArray(svg.encode()))
    image = QtGui.QImage(renderer.defaultSize() * factor, QtGui.QImage.Format.Format_ARGB32)
    image.fill(QtGui.QColor("white"))
    painter = QtGui.QPainter(image)
    renderer.render(painter)
    painter.end()
    return image
