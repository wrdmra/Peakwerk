"""MS/MS-Auswertung im MS-Reiter: Fragmenttabelle, Teilstruktur im Strukturbild, Vergleich mit Referenzspektrum."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtSvgWidgets, QtWidgets

from .. import ui
from ..i18n import KeyComboBox, tr
from ..nmr.view import _fill, _table
from . import core, fragments

IONS = [n for n, _, z in core.ADDUCTS if abs(z) == 1]
LABELS = 12  # so viele Fragmente höchstens im Spektrum beschriften (nach Intensität)


class MsmsPanel(QtWidgets.QWidget):
    """Gehört zum MS-Reiter (``owner``): ausgewertet wird dessen gerade gezeigtes Spektrum."""

    def __init__(self, owner) -> None:
        super().__init__()
        self.owner = owner
        self.rows: list[dict] = []
        self.ref: dict | None = None  # {"title", "x", "y"} – Referenz für die gespiegelte Darstellung
        self.scan: int | None = None  # Zeile der MS2-Liste, deren Spektrum gezeigt wird
        self.done = False
        self._labels: list[pg.TextItem] = []
        self.mirror = pg.BarGraphItem(x=[], height=[], width=0.02, brush="#8e44ad", pen=pg.mkPen("#8e44ad"))
        owner.plot.addItem(self.mirror)

        self.smiles = QtWidgets.QLineEdit(placeholderText="SMILES (optional, für Teilstrukturen)")
        self.precursor = QtWidgets.QLineEdit(placeholderText="m/z")
        self.precursor.setMaximumWidth(100)
        self.ion = KeyComboBox()
        self.ion.addItems(IONS)
        self.ppm = QtWidgets.QDoubleSpinBox(decimals=1, minimum=0.1, maximum=500, value=5.0, suffix=" ppm")
        self.mda = QtWidgets.QDoubleSpinBox(decimals=1, minimum=0.0, maximum=500, value=1.0, suffix=" mDa")
        self.mda.setToolTip(tr("Absolute Untergrenze des Toleranzfensters (bei kleinen m/z)"))
        top = ui.row(QtWidgets.QLabel(tr("Struktur")), self.smiles, QtWidgets.QLabel(tr("Vorläufer")), self.precursor,
                     self.ion, self.ppm, self.mda)
        top.setStretchFactor(self.smiles, 1)
        self.note = ui.muted("")
        self.note.setWordWrap(True)
        second = ui.row(ui.button("Fragmente auswerten", self.evaluate, "Mögliche Formeln, Neutralverluste und "
                                  "Teilstrukturen zu den Peaks des gezeigten Spektrums", primary=True),
                        ui.button("Referenz laden …", self.load_reference_dialog,
                                  "MassBank-Datensatz (JSON) oder Peakliste (CSV, MGF) spiegelbildlich anzeigen"),
                        ui.button("MassBank aus Molekül-Reiter", self.take_reference,
                                  "Eines der im Molekül-Reiter gefundenen MassBank-MS/MS-Spektren übernehmen"),
                        ui.button("Referenz entfernen", self.clear_reference), stretch_last=False)
        second.addStretch(1)
        self.table = _table(["m/z", "Int. %", "Mögliche Formel", "Δ ppm", "Neutralverlust", "Mögliche Teilstruktur"])
        self.table.itemSelectionChanged.connect(self._show_structure)
        self.image = QtSvgWidgets.QSvgWidget()
        self.image.setFixedSize(270, 190)
        lower = QtWidgets.QHBoxLayout()
        lower.addWidget(self.table, 1)
        lower.addWidget(self.image, 0, QtCore.Qt.AlignmentFlag.AlignTop)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 6, 0, 0)
        lay.addLayout(top)
        lay.addLayout(second)
        lay.addWidget(self.note)
        lay.addLayout(lower, 1)
        for signal in (self.smiles.textChanged, self.precursor.textChanged, self.ion.currentIndexChanged,
                       self.ppm.valueChanged, self.mda.valueChanged):
            signal.connect(self._outdated)

    # ------------------------------------------------------------ Zustand

    def _outdated(self, *_) -> None:
        if self.done:
            self._clear_result()
            self.note.setText(tr("Eingaben geändert – neu auswerten."))

    def _clear_result(self) -> None:
        self.rows, self.done = [], False
        self.table.setRowCount(0)
        self.image.load(QtCore.QByteArray())
        for t in self._labels:
            self.owner.plot.removeItem(t)
        self._labels = []

    def reset(self) -> None:
        """Neues Spektrum im MS-Reiter: Ergebnis gehört nicht mehr dazu."""
        self._clear_result()
        self.note.setText("")
        self.scan = None
        self._draw_mirror(refit=False)  # den Bildausschnitt setzt der MS-Reiter selbst

    def state(self) -> dict:
        return {"smiles": self.smiles.text(), "precursor": self.precursor.text(), "ion": self.ion.currentText(),
                "ppm": self.ppm.value(), "mda": self.mda.value(), "scan": self.scan, "done": self.done,
                "ref": self.ref}

    def restore(self, s: dict) -> None:
        self.ref = None
        run = self.owner.run
        row = s.get("scan")
        if row is not None and run is not None and row < len(run.ms2_list()):
            self.owner._show_ms2(row)
        self._clear_result()
        if "smiles" in s:  # ältere Sitzungen: vom Probenmolekül Eingetragenes bleibt
            self.smiles.setText(s["smiles"])
        self.precursor.setText(s.get("precursor", ""))
        self.ion.setCurrentText(s.get("ion", "[M+H]+"))
        self.ppm.setValue(s.get("ppm", 5.0))
        self.mda.setValue(s.get("mda", 1.0))
        self.ref = s.get("ref")
        self._draw_mirror()
        self.note.setText("")
        if s.get("done"):
            self.evaluate()

    # ------------------------------------------------------------ Auswerten

    def _precursor(self) -> float | None:
        t = self.precursor.text().strip().replace(",", ".")
        if not t:
            return None
        v = float(t)
        if not (np.isfinite(v) and v > 0):
            raise ValueError("m/z muss positiv sein")
        return v

    def evaluate(self) -> bool:
        self._clear_result()
        peaks = sorted(self.owner.peaks)
        if not peaks:
            self.note.setText(tr("Kein Spektrum mit Peaks: MS2-Spektrum wählen oder Peakliste öffnen."))
            return False
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        try:
            return self._evaluate(peaks)
        except (ValueError, KeyError) as e:
            self.note.setText(tr(str(e)))
            return False
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()

    def _evaluate(self, peaks: list[tuple[float, float]]) -> bool:
        mz = [m for m, _ in peaks]
        inten = [i for _, i in peaks]
        ion, ppm, mda = self.ion.currentText(), self.ppm.value(), self.mda.value()
        smiles = self.smiles.text().strip()
        pre = self._precursor()
        formula = fragments.smiles_formula(smiles) if smiles else self.owner._formula()
        msg = []
        hits = [[] for _ in mz]
        subs = [None for _ in mz]
        if formula:
            parent, charge = fragments.ion_of(formula, ion)
            calc = core.mz(formula, ion)
            if pre is None:
                pre = calc
            elif abs(pre - calc) > max(fragments.tolerance(calc, ppm, mda), 0.005):
                msg.append(tr("Achtung: Der Vorläufer {a} passt nicht zu {b} {c} (berechnet {d}).").format(
                    a=f"{pre:.4f}", b=core.hill(formula), c=ion, d=f"{calc:.4f}"))
            hits = fragments.formula_hits(mz, parent, charge, ppm, mda)
            if smiles:
                subs = fragments.substructure_hits(mz, smiles, ion, ppm, mda)
        else:
            msg.append(tr("Ohne Vorläuferformel nur Neutralverluste aus der m/z-Differenz."))
        top = max(inten) or 1.0
        for (m, i), h, s in zip(peaks, hits, subs):
            best = h[0] if h else None
            loss = best.loss_name if best else (fragments.loss_by_mass(pre, m, ppm, mda) if pre and not formula else "")
            self.rows.append({"mz": m, "rel": 100 * i / top, "hit": best, "others": h[1:6], "loss": loss, "sub": s})
        _fill(self.table, [[f"{r['mz']:.4f}", f"{r['rel']:.1f}", r["hit"].text if r["hit"] else "",
                            f"{r['hit'].ppm:+.1f}" if r["hit"] else "", r["loss"],
                            self._sub_text(r["sub"])] for r in self.rows])
        for k, r in enumerate(self.rows):
            if r["others"]:
                self.table.item(k, 2).setToolTip(tr("Auch möglich:") + " " + ", ".join(
                    f"{c.text} ({c.ppm:+.1f} ppm)" for c in r["others"]))
        self.done = True
        for label, found in ((tr("Mit Formel erklärt"), [bool(h) for h in hits] if formula else None),
                             (tr("Mit Teilstruktur erklärt"), [s is not None for s in subs] if smiles else None)):
            if found is not None:
                share = fragments.explained(inten, found, mz, pre, ppm, mda)
                if share is not None:
                    msg.append(f"{label}: {100 * share:.0f} %")
        if formula:
            msg.append(tr("Anteil der Intensität ohne Vorläuferpeak; mögliche Zuordnungen, keine Identifizierung."))
        if self.ref:
            score, n = fragments.cosine(peaks, self._ref_peaks(), max(ppm, 10.0), max(mda, 5.0))
            msg.append(tr("Kosinus gegen {a}: {b} ({c} gemeinsame Peaks)").format(
                a=self.ref["title"], b=f"{score:.3f}", c=n))
        self.note.setText("  ·  ".join(msg))
        self._draw_labels()
        if self.rows:
            self.table.selectRow(int(np.argmax(inten)))
        return True

    @staticmethod
    def _sub_text(s) -> str:
        if s is None:
            return ""
        extra = f" + {s.carrier}" if s.carrier else ""
        return f"{s.smiles}{extra}  ({tr('Brüche')} {s.bonds_broken}, H {s.h_shift:+d})"

    def _draw_labels(self) -> None:
        picked = sorted((r for r in self.rows if r["hit"]), key=lambda r: -r["rel"])[:LABELS]
        top = max(self.owner.y.max(initial=0.0), 1e-12)
        for r in picked:
            t = pg.TextItem(r["hit"].text, color="#2c3e50", anchor=(0.5, 1.0))
            t.setPos(r["mz"], r["rel"] / 100 * top)
            self.owner.plot.addItem(t, ignoreBounds=True)
            self._labels.append(t)

    def _show_structure(self) -> None:
        sel = self.table.selectionModel().selectedRows()
        smiles = self.smiles.text().strip()
        if not sel or not smiles or sel[0].row() >= len(self.rows):
            return
        s = self.rows[sel[0].row()]["sub"]
        svg = fragments.highlight_svg(smiles, s.atoms if s else ())
        self.image.load(QtCore.QByteArray(svg.encode()))
        self.image.setToolTip(self._sub_text(s))

    # ------------------------------------------------------------ Referenz

    def load_reference_dialog(self) -> None:
        f, _ = QtWidgets.QFileDialog.getOpenFileName(
            self, tr("Referenzspektrum öffnen"), ui.settings().value("last_dir", ""),
            tr("MassBank-Datensatz oder Peakliste (*.json *.csv *.txt *.mgf *.jdx);;Alle (*)"))
        if f:
            self.load_reference(Path(f))

    def load_reference(self, path: Path) -> bool:
        try:
            if path.suffix.lower() == ".json":
                from ..mol.references import parse_massbank

                r = parse_massbank(path.read_text(encoding="utf-8-sig"))
                title, x, y = f"{r.source} ({r.license})", r.x, r.y
            else:
                x, y = core.read_spectrum(path)
                title, x, y = path.name, x.tolist(), y.tolist()
        except (OSError, ValueError, KeyError, TypeError) as e:
            QtWidgets.QMessageBox.warning(self, tr("MS/MS"), tr(str(e)))
            return False
        return self.set_reference(title, x, y)

    def take_reference(self) -> None:
        views = getattr(self.window(), "views", [])
        refs = [r for v in views if type(v).__name__ == "MolView" for r in v.refs.refs if r.kind == "msms"]
        if not refs:
            self.note.setText(tr("Im Molekül-Reiter ist kein MassBank-MS/MS-Spektrum geladen."))
            return
        names = [f"{r.source} – {r.title} ({r.meta.get('collision_energy', '')})" for r in refs]
        name, ok = QtWidgets.QInputDialog.getItem(self, tr("MS/MS"), tr("Referenzspektrum"), names, 0, False)
        if ok:
            r = refs[names.index(name)]
            self.set_reference(f"{r.source} ({r.license})", r.x, r.y)

    def set_reference(self, title: str, x: list[float], y: list[float]) -> bool:
        if not len(x) or not max(y) > 0:
            self.note.setText(tr("Referenzspektrum ohne Peaks."))
            return False
        self.ref = {"title": title, "x": [float(v) for v in x], "y": [float(v) for v in y]}
        self._draw_mirror()
        if self.done:
            self.evaluate()
        elif self.owner.peaks:
            score, n = fragments.cosine(self.owner.peaks, self._ref_peaks())
            self.note.setText(tr("Kosinus gegen {a}: {b} ({c} gemeinsame Peaks)").format(a=title, b=f"{score:.3f}", c=n))
        return True

    def _ref_peaks(self) -> list[tuple[float, float]]:
        low = 0.01 * max(self.ref["y"])  # gleiche Schwelle wie bei den Peaks des gemessenen Spektrums
        return [(x, y) for x, y in zip(self.ref["x"], self.ref["y"]) if y >= low]

    def clear_reference(self) -> None:
        self.ref = None
        self._draw_mirror()
        if self.done:
            self.evaluate()
        else:
            self.note.setText("")

    def _draw_mirror(self, refit: bool = True) -> None:
        """Referenz nach unten gespiegelt, auf die Höhe des gemessenen Basispeaks skaliert."""
        if self.ref and len(self.owner.y):
            top = float(self.owner.y.max(initial=0.0)) or 1.0
            k = top / max(self.ref["y"])
            self.mirror.setOpts(x=self.ref["x"], height=[-v * k for v in self.ref["y"]])
        else:
            self.mirror.setOpts(x=[], height=[])
        if refit:
            self.owner.vb.autoRange()
