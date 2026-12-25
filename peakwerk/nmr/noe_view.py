"""Fenster „NOESY/ROESY auswerten“ (aus der 2D-Ansicht): Signale, Referenzpaar, Abstände, Vergleich mit der CIF."""

from __future__ import annotations

from pathlib import Path

from PySide6 import QtCore, QtWidgets

from .. import chem, ui
from ..cif import core as cif_core
from ..i18n import tr, translated_items
from . import core2d, noe

SIGNAL_HEADERS = ["δ (ppm)", "Name", "H-Zahl", "H-Atome (CIF-Namen)"]


class NoesyDialog(QtWidgets.QDialog):
    def __init__(self, panel, parent=None) -> None:
        super().__init__(parent)
        self.panel, self.ds = panel, panel.ds
        spec = self.ds.spec
        self.setWindowTitle(tr("{0} auswerten").format(spec.kind if spec.kind in ("NOESY", "ROESY") else "NOESY/ROESY"))
        self.resize(1150, 700)
        self.pairs: list[noe.Pair] = []
        self.signals: list[noe.Signal] = []
        self.struct = None
        self.smiles = ""
        self._suggested = None
        v = QtWidgets.QVBoxLayout(self)

        hint = [tr("Abstände sind Schätzungen (etwa); Spindiffusion macht große Abstände bei langer Mischzeit zu klein. "
                   "Fehlende Kreuzpeaks sind kein Widerspruch. Die Kristallstruktur muss nicht die Konformation in "
                   "Lösung sein; X–H-Abstände aus Röntgendaten sind zu kurz.")]
        if not noe.phase_sensitive(spec):
            hint.insert(0, tr("<b>Betragsspektrum ohne Vorzeichen:</b> NOE und Austausch sind nicht unterscheidbar, "
                              "die Volumina sind ungenau."))
        if spec.kind not in ("NOESY", "ROESY"):
            hint.insert(0, tr("<b>Das Pulsprogramm sieht nicht nach NOESY oder ROESY aus.</b>"))
        lab = QtWidgets.QLabel("<br>".join(hint))
        lab.setWordWrap(True)
        v.addWidget(lab)

        self.sig_table = QtWidgets.QTableWidget(0, 4)
        self.sig_table.setHorizontalHeaderLabels(translated_items(SIGNAL_HEADERS))
        self.sig_table.horizontalHeader().setStretchLastSection(True)
        self.sig_table.verticalHeader().hide()
        self.sig_table.setColumnWidth(1, 220)
        self.sig_table.itemChanged.connect(lambda _: self.update_result())
        v.addWidget(self.sig_table, 1)

        row = QtWidgets.QHBoxLayout()
        for text, slot in ((tr("Signale neu einlesen"), self.fill), (tr("Zeile hinzufügen"), self._add_row),
                           (tr("Zeile entfernen"), self._remove_row), (tr("CIF wählen …"), self._choose_cif)):
            b = QtWidgets.QPushButton(text)
            b.clicked.connect(lambda _=False, s=slot: s())
            row.addWidget(b)
        self.cif_label = ui.muted("")
        row.addWidget(self.cif_label, 1)
        v.addLayout(row)

        row = QtWidgets.QHBoxLayout()
        row.addWidget(QtWidgets.QLabel(tr("Referenzpaar")))
        self.ref = QtWidgets.QComboBox()
        self.ref.setMinimumWidth(260)
        row.addWidget(self.ref)
        row.addWidget(QtWidgets.QLabel(tr("bekannter Abstand")))
        self.r_ref = QtWidgets.QDoubleSpinBox(decimals=2, minimum=1.5, maximum=6.0, singleStep=0.05, value=2.48,
                                              suffix=" Å")
        self.r_ref.setToolTip(tr("r⁻⁶-Mittel über alle H-Paare der beiden Signale: ein ortho-Paar 2,48 Å, 2H↔2H im "
                                 "para-disubstituierten Ring 2,78 Å. Geminale Paare sind wegen COSY-Anteilen eine "
                                 "schlechte Referenz. Mit Struktur wird der Wert bei Wahl des Paars eingetragen."))
        row.addWidget(self.r_ref)
        row.addWidget(QtWidgets.QLabel(tr("Halbbreite")))
        self.half = QtWidgets.QDoubleSpinBox(decimals=3, minimum=0.005, maximum=0.3, singleStep=0.005, value=0.04,
                                             suffix=" ppm")
        self.half.setToolTip(tr("Halbe Kantenlänge des Integrationsquadrats um jeden Kreuzpeak"))
        row.addWidget(self.half)
        row.addStretch(1)
        v.addLayout(row)
        self.ref.currentIndexChanged.connect(lambda _: self._show_result())
        self.r_ref.valueChanged.connect(lambda _: self._show_result())
        self.half.valueChanged.connect(lambda _: self.update_result())

        self.status = QtWidgets.QLabel()
        self.status.setWordWrap(True)
        v.addWidget(self.status)
        self.table = QtWidgets.QTableWidget(0, len(noe.HEADERS))
        self.table.setHorizontalHeaderLabels(translated_items(noe.HEADERS))
        self.table.verticalHeader().hide()
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.itemSelectionChanged.connect(self._highlight)
        v.addWidget(self.table, 3)

        row = QtWidgets.QHBoxLayout()
        for text, slot in ((tr("Tabelle kopieren"), self._copy), (tr("CSV speichern …"), self._save)):
            b = QtWidgets.QPushButton(text)
            b.clicked.connect(lambda _=False, s=slot: s())
            row.addWidget(b)
        row.addStretch(1)
        close = QtWidgets.QPushButton(tr("Schließen"))
        close.clicked.connect(self.close)
        row.addWidget(close)
        v.addLayout(row)
        self.finished.connect(lambda _: self.panel.highlight([]))
        self._load_probe_cif()
        self.fill()

    # ------------------------------------------------------------ Struktur

    def _load_probe_cif(self) -> None:
        for view in getattr(self.panel.side.window(), "views", []):
            if getattr(view, "lps", None) and getattr(view, "d", None):
                self.set_cif(view.d, view.lps, view.path.name)
                return
        self.cif_label.setText(tr("Keine Kristallstruktur geladen (ohne Vergleich)."))

    def set_cif(self, d, lps, name: str) -> None:
        self.struct = cif_core.structure(d, lps)
        self.cif_label.setText(tr("Struktur: {0}").format(name) if self.struct else tr("Struktur ohne Atomlagen."))

    def _choose_cif(self) -> None:
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, tr("Kristallstruktur"), str(self.ds.spec.path.parent),
                                                     "CIF/SHELX (*.cif *.res *.ins)")
        if not f:
            return
        try:
            self.set_cif(*cif_core.read(Path(f)), Path(f).name)
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, tr("Kristallstruktur"), tr(str(e)))
            return
        self._auto_atoms()
        self.update_result()

    # ------------------------------------------------------------ Signale

    def fill(self) -> None:
        """Signale aus der 1D-Zuordnung derselben Probe, sonst aus den Kreuzpeaks."""
        self.smiles, rows = self.panel.assignment(self.ds)
        if rows:
            signals = [(noe.Signal(r.ppm, r.env.label, r.env.n), r.env.atoms) for r in rows]
        else:
            peaks = self.ds.peaks or core2d.pick_peaks(self.ds.spec, self.ds.level)
            signals = [(s, ()) for s in noe.signals_from_peaks(peaks)]
        self.sig_table.blockSignals(True)
        self.sig_table.setRowCount(0)
        for s, heavy in signals:
            self._append(s, heavy)
        self.sig_table.blockSignals(False)
        self._auto_atoms()
        self.update_result()

    def _append(self, s: noe.Signal, heavy: tuple = ()) -> None:
        r = self.sig_table.rowCount()
        self.sig_table.insertRow(r)
        for c, text in enumerate((f"{s.ppm:.3f}", s.name, str(s.n), s.atoms)):
            item = QtWidgets.QTableWidgetItem(text)
            if c == 0:
                item.setData(QtCore.Qt.ItemDataRole.UserRole, list(heavy))
            self.sig_table.setItem(r, c, item)

    def _auto_atoms(self) -> None:
        """Leere Atomfelder aus Zuordnung und Struktur füllen."""
        if not self.struct or not self.smiles:
            return
        rows = [tuple(self.sig_table.item(r, 0).data(QtCore.Qt.ItemDataRole.UserRole) or ())
                for r in range(self.sig_table.rowCount())]
        try:
            names = noe.auto_atoms(self.struct, chem.parse_smiles(self.smiles), rows)
        except ValueError:
            return
        self.sig_table.blockSignals(True)
        for r, text in enumerate(names):
            if text and not self.sig_table.item(r, 3).text().strip():
                self.sig_table.item(r, 3).setText(text)
        self.sig_table.blockSignals(False)

    def _add_row(self) -> None:
        self.sig_table.blockSignals(True)
        self._append(noe.Signal(0.0))
        self.sig_table.blockSignals(False)

    def _remove_row(self) -> None:
        for r in sorted({i.row() for i in self.sig_table.selectedIndexes()}, reverse=True):
            self.sig_table.removeRow(r)
        self.update_result()

    def read_signals(self) -> list[noe.Signal]:
        out = []
        for r in range(self.sig_table.rowCount()):
            ppm, name, n, atoms = (self.sig_table.item(r, c).text().strip() for c in range(4))
            try:
                ppm_v, n_v = float(ppm.replace(",", ".")), int(n)
            except ValueError:
                raise ValueError(tr("Zeile {0}: δ und H-Zahl müssen Zahlen sein.").format(r + 1)) from None
            if n_v < 1:
                raise ValueError(tr("Zeile {0}: H-Zahl mindestens 1.").format(r + 1))
            out.append(noe.Signal(ppm_v, name, n_v, atoms))
        return out

    # ------------------------------------------------------------ Ergebnis

    def update_result(self) -> None:
        """Volumina neu berechnen (Signale oder Halbbreite geändert), dann Tabelle füllen."""
        old = self.ref.currentText()
        self.pairs = []
        try:
            self.signals = self.read_signals()
            self.pairs = noe.analyse(self.ds.spec, self.signals, self.half.value())
            self._error = ""
        except ValueError as e:
            self.signals, self._error = [], str(e)
        roesy = self.ds.spec.kind == "ROESY"
        found = [p for p in self.pairs if p.found and not (roesy and p.rel > 0)]
        self.ref.blockSignals(True)
        self.ref.clear()
        for p in sorted(found, key=lambda p: (bool(p.notes), -abs(p.v))):  # Vorgabe: stärkster ohne Vorbehalt
            a, b = self.signals[p.a], self.signals[p.b]
            self.ref.addItem(f"{a.ppm:.2f} {a.name} ↔ {b.ppm:.2f} {b.name}", (p.a, p.b))
        self.ref.setCurrentIndex(max(self.ref.findText(old), 0) if found else -1)
        self.ref.blockSignals(False)
        self._show_result()

    def _show_result(self) -> None:
        notes = [self._error] if self._error else []
        roesy = self.ds.spec.kind == "ROESY"
        for p in self.pairs:  # alte Ergebnisse verwerfen
            p.r = p.sr = p.d = None
            p.cls = p.verdict = ""
            p.notes = [n for n in p.notes if n != tr("geminal/vicinal: COSY-Anteil möglich")]
        if self.struct and self.pairs:
            try:
                noe.compare(self.pairs, self.signals, self.struct, roesy)
                notes += [tr("{0:.2f} ppm: H-Zahl {1}, aber {2} H-Atome eingetragen – Abstände stimmen dann nicht.").format(
                    s.ppm, s.n, k) for s in self.signals
                    if (k := len(noe.atom_indices(self.struct, s.atoms))) and k != s.n]
            except ValueError as e:
                notes.append(str(e))
        key = self.ref.currentData()
        if key:
            ref = next(p for p in self.pairs if (p.a, p.b) == tuple(key))
            # neuer Strukturabstand des Referenzpaars wird vorgeschlagen, eine Eingabe von Hand bleibt sonst stehen
            if ref.d and (tuple(key), ref.d) != self._suggested:
                self._suggested = (tuple(key), ref.d)
                self.r_ref.blockSignals(True)
                self.r_ref.setValue(ref.d)
                self.r_ref.blockSignals(False)
            noe.distances(self.pairs, self.signals, ref, self.r_ref.value(), roesy)
        elif self.pairs:
            notes.append(tr("Kein Kreuzpeak gefunden, der als Referenz taugt: Halbbreite oder Signale prüfen."))
        self.rows = noe.shown(self.pairs)
        self.table.setRowCount(len(self.rows))
        for r, cells in enumerate(noe.table_rows(self.rows, self.signals)):
            for c, text in enumerate(cells):
                item = QtWidgets.QTableWidgetItem(text)
                item.setToolTip(text)
                self.table.setItem(r, c, item)
        for c in range(len(noe.HEADERS) - 1):  # Zuschlag für den Zellrand des Stylesheets
            head = self.table.horizontalHeader().sectionSizeHint(c)
            self.table.setColumnWidth(c, max(head, self.table.sizeHintForColumn(c) + 22))
        self.status.setText(" ".join(notes))
        self.status.setVisible(bool(notes))

    def _highlight(self) -> None:
        sel = sorted({i.row() for i in self.table.selectedIndexes()})
        points = []
        for r in sel:
            a, b = self.signals[self.rows[r].a].ppm, self.signals[self.rows[r].b].ppm
            points += [(a, b), (b, a)]
        self.panel.highlight(points)

    def text(self, sep: str = "\t") -> str:
        rows = [translated_items(noe.HEADERS), *noe.table_rows(self.rows, self.signals)]
        quote = lambda c: f'"{c.replace(chr(34), chr(34) * 2)}"' if sep in c or '"' in c else c  # noqa: E731
        return "\n".join(sep.join(map(quote, r)) for r in rows) + "\n"

    def _copy(self) -> None:
        QtWidgets.QApplication.clipboard().setText(self.text())

    def _save(self) -> None:
        f, _ = QtWidgets.QFileDialog.getSaveFileName(self, tr("CSV speichern …"),
                                                     str(Path(ui.settings().value("last_dir", "")) / "noesy.csv"),
                                                     "CSV (*.csv)")
        if f:
            try:
                Path(f).write_text(self.text(";"), encoding="utf-8-sig")
            except OSError as e:
                QtWidgets.QMessageBox.warning(self, tr("Speichern"), str(e))
