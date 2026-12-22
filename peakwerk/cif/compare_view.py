"""Verfeinerungsläufe vergleichen, ohne die geöffnete Struktur zu ersetzen."""

from ..i18n import tr, KeyComboBox, translated_items
import csv
import html
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from .. import ui
from ..nmr.view import _fill, _table
from . import compare, core


def _label():
    label = QtWidgets.QLabel()
    label.setTextFormat(QtCore.Qt.TextFormat.PlainText)
    label.setWordWrap(True)
    return label


class CompareView(QtWidgets.QWidget):
    def __init__(self, owner):
        super().__init__()
        self.owner = owner
        self.meta = {}  # Pfad → {"note": eigene Notiz}
        self.preferred = None  # (Pfad, Begründung); nie automatisch gesetzt
        self.failed = {}  # Pfad → Fehlertext eines fehlgeschlagenen externen Laufs
        self._paths, self._prov = [], []
        self.reference = _label()
        self.status = _label()
        self.runs = KeyComboBox()
        self.runs.setSizeAdjustPolicy(QtWidgets.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.runs.currentIndexChanged.connect(self.refresh)
        self.add = ui.button("Läufe hinzufügen …", self.choose, primary=True)
        self.remove = ui.button("Entfernen", lambda: self.runs.removeItem(self.runs.currentIndex()))
        self.export = ui.button("CSV speichern …", self.save)
        self.metrics = _table(compare.METRIC_HEADERS)
        self.atoms = _table(compare.ATOM_HEADERS)
        self.summary = _label()
        layout = QtWidgets.QVBoxLayout(self)
        layout.addWidget(self.reference)
        controls = QtWidgets.QHBoxLayout()
        controls.addWidget(self.add)
        controls.addWidget(QtWidgets.QLabel("B"))
        controls.addWidget(self.runs, 1)
        controls.addWidget(self.remove)
        controls.addWidget(self.export)
        layout.addLayout(controls)
        layout.addWidget(self.status)
        split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        split.addWidget(self.metrics)
        split.addWidget(ui.column(self.summary, self.atoms))
        split.setSizes([320, 200])
        self.history = _table(["Kennzahl"])
        self.history_notes = _label()
        self.trend = pg.PlotWidget(background="w")
        self.trend.setLabel("bottom", tr("Lauf (Reihenfolge der Liste, 1 = geöffnete Struktur)"))
        self.trend.setLabel("left", tr("R-Wert"))
        self.trend.addLegend()
        self.trend.setMaximumHeight(220)
        self.run_pick = KeyComboBox()
        self.run_pick.currentIndexChanged.connect(lambda _: self._show_run())
        self.run_info = _label()
        self.run_note = QtWidgets.QLineEdit(placeholderText="Eigene Notiz zu diesem Lauf")
        self.run_note.editingFinished.connect(self._save_note)
        self.reason = QtWidgets.QLineEdit(placeholderText="Begründung für den bevorzugten Lauf (Pflicht)")
        self.prefer = ui.button("Als bevorzugt markieren", self._toggle_prefer)
        self.views = QtWidgets.QTabWidget()
        self.views.addTab(split, "A/B")
        self.views.addTab(ui.column(self.history_notes, self.history, self.trend, ui.row("Lauf", self.run_pick, stretch_last=True),
                                    self.run_info, self.run_note, ui.row(self.reason, self.prefer)), "Verlauf aller Läufe")
        layout.addWidget(self.views, 1)
        self.runs.model().rowsRemoved.connect(lambda *_: self.refresh_history())
        self.reset()

    def reset(self):
        self.meta, self.preferred, self.failed = {}, None, {}
        self.runs.clear()
        source = self.owner.path
        self.reference.setText(f"A · {source}" if source else "Zuerst eine Referenzstruktur öffnen.")
        self.add.setEnabled(bool(source))
        self.refresh()

    def choose(self):
        files, _ = QtWidgets.QFileDialog.getOpenFileNames(self, "Verfeinerungen auswählen",
            str(self.owner.path.parent), "Kristallstrukturen (*.cif *.res *.ins)")
        if files:
            self.include(files)

    def include(self, files):
        last = -1
        with QtCore.QSignalBlocker(self.runs):
            for name in files:
                path = Path(name)
                if path == self.owner.path or path.suffix.lower() not in (".cif", ".res", ".ins"):
                    continue
                last = self.runs.findData(str(path))
                if last < 0:
                    last = self.runs.count()
                    self.runs.addItem(str(path), str(path))
            if last >= 0:
                self.runs.setCurrentIndex(last)
        self.refresh()

    def add_result(self, path, error=""):
        """Ergebnis eines externen Laufs übernehmen; mit Fehlertext zählt er als fehlgeschlagen."""
        self.failed.pop(str(path), None)
        if error:
            self.failed[str(path)] = error
        self.include([path])

    def refresh_history(self):
        """Tabelle und Diagramm aller Läufe; Lücken bleiben offen, keine automatische Auswahl."""
        runs = []
        unreadable = []
        if self.owner.path:
            runs.append((self.owner.path.name, (self.owner.d, self.owner.lps)))
        for i in range(self.runs.count()):
            path = Path(self.runs.itemData(i))
            if str(path) in self.failed:  # Werte bleiben Lücken, auch wenn die Eingabedatei lesbar ist
                runs.append((path.name, ({}, [])))
                unreadable.append(f"Lauf {len(runs)} ({path.name}) fehlgeschlagen: {self.failed[str(path)]}")
                continue
            try:
                runs.append((path.name, core.read(path)))
            except (ValueError, RuntimeError, OSError, IndexError, OverflowError) as exc:
                runs.append((path.name, ({}, [])))
                unreadable.append(f"Lauf {len(runs)} ({path.name}) nicht lesbar: {exc}")
        rows, notes = compare.history(runs)
        self._paths = ([str(self.owner.path)] if self.owner.path else []) + [self.runs.itemData(i) for i in range(self.runs.count())]
        self._prov = [compare.provenance(p, d) for p, (_, (d, _)) in zip(self._paths, runs)]
        self.failed = {p: e for p, e in self.failed.items() if p in self._paths}
        if self.preferred and self.preferred[0] not in self._paths:
            self.preferred = None  # bevorzugter Lauf entfernt
        star = lambda p: ("★ " if self.preferred and self.preferred[0] == p else "") + ("✗ " if p in self.failed else "")  # noqa: E731
        self.history.setColumnCount(1 + len(runs))
        self.history.setHorizontalHeaderLabels(translated_items(["Kennzahl", *(f"{star(p)}{k} · {name}" for k, (p, (name, _))
                                                              in enumerate(zip(self._paths, runs), 1))]))
        table = [[name, *(compare.DASH if v is None else f"{v:.{compare.digits(name)}f}" for v in values)]
                 for name, *values in rows]
        table.append(["Programm", *(v or compare.DASH for v, _, _ in self._prov)])
        if self.failed:
            table.append(["Status", *("✗ " + self.failed[p] if p in self.failed else "auswertbar" for p in self._paths)])
        table.append(["Notiz", *(self.meta.get(p, {}).get("note", "") for p in self._paths)])
        _fill(self.history, table)
        index = self.run_pick.currentIndex()
        with QtCore.QSignalBlocker(self.run_pick):
            self.run_pick.clear()
            self.run_pick.addItems([f"{k} · {name}" for k, (name, _) in enumerate(runs, 1)])
            self.run_pick.setCurrentIndex(min(max(index, 0), len(runs) - 1))
        self._show_run()
        same = "Gleiche Reflexzahl, R1-Schwelle und Gewichtung in allen Läufen." if len(runs) > 1 else ""
        self.history_notes.setText(" ".join(map(tr, [*(unreadable + notes or [same]),
                                             "— bedeutet fehlend. Kleinere R-Werte wählen keinen Lauf aus."])).strip())
        self.trend.clear()
        x = np.arange(1, len(runs) + 1)
        for (name, *values), color in zip((r for r in rows if r[0] in ("R1 (Schwelle)", "wR2")), ("#1256ab", "#b9770e")):
            known = np.array([v is not None for v in values])
            # Nur vorhandene Werte übergeben (kein NaN); Linie nur zwischen direkt benachbarten Läufen
            self.trend.plot(x[known], np.array([v for v in values if v is not None], float),
                            connect=np.diff(x[known], append=0) == 1, pen=pg.mkPen(color, width=2),
                            symbol="o", symbolBrush=color, name=name)
        self.trend.getAxis("bottom").setTicks([[(int(k), str(k)) for k in x]])

    def _show_run(self):
        k = self.run_pick.currentIndex()
        for w in (self.run_note, self.reason, self.prefer):
            w.setEnabled(k >= 0)
        if k < 0:
            self.run_info.clear()
            self.run_note.clear()
            return
        version, inputs, log = self._prov[k]
        self.run_info.setText(tr(f"Programm: {version or 'unbekannt'} · Eingabedateien: "
                              f"{', '.join(p.name for p in inputs) or 'keine gleichnamigen gefunden'} · "
                              f"Protokoll: {log.name if log else 'keine .lst gefunden'}"))
        self.run_note.setText(self.meta.get(self._paths[k], {}).get("note", ""))
        mine = bool(self.preferred) and self.preferred[0] == self._paths[k]
        self.prefer.setText(tr("Markierung aufheben" if mine else "Als bevorzugt markieren"))
        self.reason.setText(self.preferred[1] if mine else "")

    def _save_note(self):
        k = self.run_pick.currentIndex()
        if k >= 0 and self.run_note.text().strip() != self.meta.get(self._paths[k], {}).get("note", ""):
            self.meta.setdefault(self._paths[k], {})["note"] = self.run_note.text().strip()
            self.refresh_history()

    def _toggle_prefer(self):
        k = self.run_pick.currentIndex()
        if k < 0:
            return
        if self.preferred and self.preferred[0] == self._paths[k]:
            self.preferred = None
        elif not self.reason.text().strip():
            self.run_info.setText(self.run_info.text() + "\nBitte zuerst eine Begründung eintragen.")
            self.reason.setFocus()
            return
        else:
            self.preferred = (self._paths[k], self.reason.text().strip())
        self.refresh_history()

    def refresh(self):
        self.refresh_history()
        name = self.runs.currentData()
        self.result = None
        self.remove.setEnabled(bool(name))
        self.export.setEnabled(False)
        self.summary.clear()
        _fill(self.metrics, [])
        _fill(self.atoms, [])
        if not name:
            self.status.setText(tr("Weitere CIF-, RES- oder INS-Dateien als Lauf B hinzufügen."))
            return
        if name in self.failed:
            self.status.setText(tr(f"Lauf B ist fehlgeschlagen und wird nicht verglichen. {self.failed[name]}"))
            return
        try:
            candidate = core.read(Path(name))
            self.result = compare.compare((self.owner.d, self.owner.lps), candidate)
        except (ValueError, RuntimeError, OSError, IndexError, OverflowError) as exc:
            self.status.setText(tr(f"Lauf B konnte nicht verglichen werden. {exc}"))
            return
        notes = " ".join(self.result.notes)
        self.status.setText((tr("Prüfen · ") + " ".join(map(tr, self.result.notes)) + " " if notes else "") +
                            tr("Differenz B − A. Gleichen Reflexsatz und Ursprung prüfen. — bedeutet fehlend."))
        _fill(self.metrics, self.result.metrics)
        _fill(self.atoms, self.result.atoms)
        self.summary.setText(tr(f"{len(self.result.atoms)} geänderte oder mehrdeutige Atomnamen · "
                             "Zuordnung nach Namen, einschließlich Nebenlagen"))
        self.export.setEnabled(True)

    def state(self):
        """Notizen und bevorzugter Lauf nach Laufnummer (1 = geöffnete Struktur), damit Projektkopien passen."""
        preferred = self._paths.index(self.preferred[0]) if self.preferred and self.preferred[0] in self._paths else None
        return {"paths": [self.runs.itemData(i) for i in range(self.runs.count())],
                "selected": self.runs.currentIndex(),
                "notes": [self.meta.get(p, {}).get("note", "") for p in self._paths],
                "preferred": preferred, "reason": self.preferred[1] if preferred is not None else "",
                "status": [self.failed.get(self.runs.itemData(i), "") for i in range(self.runs.count())]}

    def restore(self, state):
        if not isinstance(state, dict) or not isinstance(state.get("paths"), list):
            return
        status = state.get("status") if isinstance(state.get("status"), list) else []  # fehlt bis 1.10 Schritt 2
        self.failed = {p: e for p, e in zip(state["paths"], status) if isinstance(p, str) and isinstance(e, str) and e}
        self.include([p for p in state["paths"] if isinstance(p, str)])
        index = state.get("selected")
        if type(index) is int and 0 <= index < self.runs.count():
            self.runs.setCurrentIndex(index)
        notes = state.get("notes") if isinstance(state.get("notes"), list) else []  # fehlt in Sitzungen bis 1.9
        self.meta = {p: {"note": n} for p, n in zip(self._paths, notes) if isinstance(n, str) and n}
        k, reason = state.get("preferred"), state.get("reason")
        if type(k) is int and 0 <= k < len(self._paths) and isinstance(reason, str) and reason.strip():
            self.preferred = (self._paths[k], reason.strip())
        self.refresh_history()

    def report(self):
        if not self.runs.count():
            return ""
        body = f"<h3>{tr('Verlauf der Verfeinerungsläufe')}</h3>"
        if self.preferred:
            k = self._paths.index(self.preferred[0]) + 1
            body += f"<p>{tr(f'Bevorzugt: Lauf {k}')} · {html.escape(Path(self.preferred[0]).name)}. " \
                    f"{tr('Begründung')}: {html.escape(self.preferred[1])}</p>"
        else:
            body += f"<p>{tr('Kein Lauf als bevorzugt markiert.')}</p>"
        body += f"<p>{html.escape(tr(self.history_notes.text()))}</p>" + ui.html_table(self.history)
        if not self.result:
            return body
        paths = (self.owner.path, Path(self.runs.currentData()))
        title = " · ".join(html.escape(f"{letter} · {p.parent.name}/{p.name}") for letter, p in zip("AB", paths))
        body += (f"<h3>{tr('Verfeinerungsvergleich')}</h3><p>{title}</p><p>{html.escape(tr(self.status.text()))}</p>"
                + ui.html_table(self.metrics) + f"<p>{html.escape(tr(self.summary.text()))}</p>")
        if self.result.atoms:
            body += ui.html_table(self.atoms, 50)
            if len(self.result.atoms) > 50:
                body += "<p>Erste 50 Einträge. Vollständige Liste im CSV-Export.</p>"
        return body

    def write_csv(self, path):
        with path.open("w", encoding="utf-8-sig", newline="") as stream:
            writer = csv.writer(stream, delimiter=";")
            writer.writerow(["A", str(self.owner.path)])
            writer.writerow(["B", self.runs.currentData()])
            writer.writerow([self.status.text()])
            writer.writerow(compare.METRIC_HEADERS)
            writer.writerows(self.result.metrics)
            writer.writerow([])
            writer.writerow(compare.ATOM_HEADERS)
            for label, *values in self.result.atoms:
                if label.lstrip().startswith(("=", "+", "-", "@")):
                    label = "'" + label
                writer.writerow([label, *values])

    def save(self):
        name, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Vergleich speichern",
            str(self.owner.path.with_suffix("")) + "-vergleich.csv", "CSV (*.csv)")
        if name:
            try:
                self.write_csv(Path(name))
            except OSError as exc:
                QtWidgets.QMessageBox.warning(self, tr("CSV-Export"), tr(str(exc)))
