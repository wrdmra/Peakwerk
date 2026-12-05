"""IR-Modul: CSV/JCAMP laden, darstellen, Peaks und funktionelle Gruppen bestimmen."""

from __future__ import annotations

import threading
from pathlib import Path

import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from ..nmr.view import BLUE, RED, _fill, _table
from ..plot import make_plot
from . import irlib


class IrView(QtWidgets.QWidget):
    title = "IR"

    def __init__(self) -> None:
        super().__init__()
        self.path: Path | None = None
        self.res: dict | None = None
        self._labels: list[pg.TextItem] = []

        self.plot, self.vb = make_plot("Wellenzahl / cm⁻¹")
        self.curve = self.plot.plot([], [], pen=pg.mkPen(BLUE, width=1.2))
        self.ref_curve = self.plot.plot([], [], pen=pg.mkPen("#e67e22", width=1.2))
        self.ref: Path | None = None
        self._build: threading.Thread | None = None

        side = QtWidgets.QWidget()
        v = QtWidgets.QVBoxLayout(side)
        open_btn = QtWidgets.QPushButton("IR-Spektrum öffnen (CSV, JCAMP) …")
        open_btn.clicked.connect(self.open_dialog)
        v.addWidget(open_btn)
        self.name = QtWidgets.QLabel()
        self.name.setWordWrap(True)
        v.addWidget(self.name)
        f = QtWidgets.QFormLayout()
        self.formula = QtWidgets.QLineEdit(placeholderText="z. B. C8H8O (optional)")
        self.atr = QtWidgets.QCheckBox("ATR-Korrektur")
        self.base = QtWidgets.QCheckBox("Basislinie (Gummiband)")
        self.trans = QtWidgets.QCheckBox("Als Transmission anzeigen")
        self.trans.setChecked(True)
        self.trans.toggled.connect(self.redraw)
        self.prom = QtWidgets.QDoubleSpinBox(decimals=2, minimum=0.01, maximum=0.5, singleStep=0.01, value=0.05)
        f.addRow("Summenformel", self.formula)
        f.addRow("Mindest-Prominenz", self.prom)
        f.addRow(self.atr)
        f.addRow(self.base)
        f.addRow(self.trans)
        v.addLayout(f)
        run = QtWidgets.QPushButton("Analysieren")
        run.clicked.connect(self.analyse)
        v.addWidget(run)
        row = QtWidgets.QHBoxLayout()
        ref_btn = QtWidgets.QPushButton("Referenz überlagern …")
        ref_btn.setToolTip("Zweites Spektrum (z. B. Edukt oder Literatur) einblenden und vergleichen")
        ref_btn.clicked.connect(self.reference_dialog)
        lib_btn = QtWidgets.QPushButton("In NIST-Bibliothek suchen")
        lib_btn.clicked.connect(self.library_search)
        row.addWidget(ref_btn)
        row.addWidget(lib_btn)
        v.addLayout(row)
        self.compare = QtWidgets.QLabel()
        self.compare.setWordWrap(True)
        v.addWidget(self.compare)
        v.addWidget(QtWidgets.QLabel("Funktionelle Gruppen (Modell aus 7209 NIST-Spektren):"))
        self.groups = _table(["Gruppe", "p", "Belegbanden (cm⁻¹)"])
        v.addWidget(self.groups)
        v.addWidget(QtWidgets.QLabel("Peaks:"))
        self.peaks = _table(["cm⁻¹", "Int.", "Form", "wahrscheinlichste Zuordnung"])
        v.addWidget(self.peaks)
        self.notes = QtWidgets.QLabel()
        self.notes.setWordWrap(True)
        v.addWidget(self.notes)

        split = QtWidgets.QSplitter()
        split.addWidget(self.plot)
        split.addWidget(side)
        split.setSizes([1000, 500])
        QtWidgets.QHBoxLayout(self).addWidget(split)

    def open_dialog(self) -> None:
        start = QtCore.QSettings("aprogram", "aprogram").value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "IR-Spektrum öffnen", start,
                                                     "IR-Spektren (*.csv *.txt *.dpt *.jdx *.dx *.jcamp);;Alle (*)")
        if f:
            w = self.window()
            (w.open_path if hasattr(w, "open_path") else self.open_path)(Path(f))

    def open_path(self, path: Path) -> None:
        self.path, self.res, self.ref = path, None, None
        self.compare.setText("")
        self.name.setText(f"<b>{path.name}</b>")
        self.redraw(autorange=True)

    def _load(self):
        try:
            return irlib.load(str(self.path), baseline=self.base.isChecked(), atr=self.atr.isChecked())
        except (Exception, SystemExit) as e:  # ir.py beendet sich bei zu wenigen Punkten mit sys.exit
            QtWidgets.QMessageBox.warning(self, "Datei nicht lesbar", f"{self.path.name}: {e}")
            self.path = None
            return None

    def redraw(self, autorange: bool = False) -> None:
        for t in self._labels:
            self.plot.removeItem(t)
        self._labels = []
        if not self.path:
            return
        data = self._load()
        if data is None:
            return
        xs, ys, _ = data
        tr = self.trans.isChecked()
        y = [100 * (1 - v) for v in ys] if tr else ys  # normierte Absorbanz → „Transmission“ (Peaks nach unten)
        self.plot.setLabel("left", "T (normiert, %)" if tr else "A (normiert)")
        self.curve.setData(xs, y)
        self.ref_curve.setData([], [])
        if self.ref:
            try:
                rx, ry, _ = irlib.load(str(self.ref), baseline=self.base.isChecked())
                self.ref_curve.setData(rx, [100 * (1 - v) for v in ry] if tr else ry)
            except (Exception, SystemExit):
                self.ref = None
        if autorange:
            self.vb.autoRange()
        for p in (self.res or {}).get("peaks", []):
            best = p["candidates"][0]["group"] if p["candidates"] else ""
            t = pg.TextItem(f"{p['cm-1']}" + (f"\n{best}" if best and p["rel_int"] > 0.2 else ""),
                            color=RED, angle=90 if not tr else -90, anchor=(0, 0.5))
            t.setPos(p["cm-1"], 100 * (1 - p["rel_int"]) - 2 if tr else p["rel_int"] + 0.02)
            self.plot.addItem(t, ignoreBounds=True)
            self._labels.append(t)

    def reference_dialog(self) -> None:
        if not self.path:
            QtWidgets.QMessageBox.information(self, "Referenz", "Zuerst die Probe öffnen.")
            return
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Referenzspektrum", str(self.path.parent),
                                                     "IR-Spektren (*.csv *.txt *.dpt *.jdx *.dx *.jcamp);;Alle (*)")
        if f:
            self.set_reference(Path(f))

    def set_reference(self, ref: Path) -> None:
        try:
            r = irlib.compare(str(self.path), str(ref), self.prom.value(),
                              baseline=self.base.isChecked(), atr=self.atr.isChecked())
        except (Exception, SystemExit) as e:
            QtWidgets.QMessageBox.warning(self, "Vergleich fehlgeschlagen", str(e))
            return
        self.ref = ref
        sim = r["similarity"]
        verdict = "sehr ähnlich" if sim >= 0.9 else "ähnlich" if sim >= 0.7 else "verschieden"
        self.compare.setText(
            f"<b>Referenz (orange): {ref.name}</b><br>Korrelation r = {sim:.2f} → {verdict}; "
            f"{len(r['matched'])} gemeinsame Banden<br>"
            f"nur in der Probe: {', '.join(map(str, r['only_a'])) or '—'} cm⁻¹<br>"
            f"nur in der Referenz: {', '.join(map(str, r['only_b'])) or '—'} cm⁻¹"
            + (f"<br><i>{r['warning']}</i>" if r.get("warning") else ""))
        self.redraw()

    def library_search(self) -> None:
        if not self.path:
            return
        if not irlib.library_load():
            if self._build and self._build.is_alive():
                QtWidgets.QMessageBox.information(self, "Bibliothek", "Die Bibliothek wird gerade aufgebaut.")
                return
            b = QtWidgets.QMessageBox.question(
                self, "NIST-Bibliothek fehlt",
                "Die Referenzbibliothek (~500 IR-Spektren von NIST) ist noch nicht auf diesem Rechner.\n"
                "Jetzt im Hintergrund herunterladen? (einmalig ca. 20–30 min, Internet nötig, fortsetzbar)")
            if b == QtWidgets.QMessageBox.StandardButton.Yes:
                self._start_build()
            return
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        try:
            r = irlib.search(str(self.path), 10, self.formula.text().strip() or None,
                             baseline=self.base.isChecked(), atr=self.atr.isChecked())
        except (Exception, SystemExit) as e:
            QtWidgets.QMessageBox.warning(self, "Suche fehlgeschlagen", str(e))
            return
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        d = QtWidgets.QDialog(self)
        d.setWindowTitle("Bibliothekssuche")
        d.resize(800, 420)
        lay = QtWidgets.QVBoxLayout(d)
        lay.addWidget(QtWidgets.QLabel(f"<b>{r['verdict']}</b> · {r['library_size']} Referenzen durchsucht"))
        t = _table(["Name", "CAS", "Formel", "Score", "r", "Peaks"])
        _fill(t, [[h["name"], h["cas"], h["formula"], f"{h['score']:.2f}", f"{h['similarity']:.2f}",
                   f"{h['peak_jaccard']:.2f}"] for h in r["hits"]])
        lay.addWidget(t)
        lay.addWidget(QtWidgets.QLabel("Score = Korrelation + 0,5 · Peak-Überlappung; ab 1,0 mit Abstand ≥ 0,2 "
                                       "zum Zweiten eindeutig (NIST-Blindtest)."))
        d.show()

    def _start_build(self) -> None:
        def run() -> None:
            try:
                irlib.library_build()
            except BaseException:  # noqa: BLE001 – Netzfehler: beim nächsten Mal fortsetzen
                pass

        self._build = threading.Thread(target=run, daemon=True)
        self._build.start()
        self.compare.setText("NIST-Bibliothek wird im Hintergrund aufgebaut …")
        self._timer = QtCore.QTimer(self, interval=5000)
        self._timer.timeout.connect(self._check_build)
        self._timer.start()

    def _check_build(self) -> None:
        if self._build and not self._build.is_alive():
            self._timer.stop()
            n = len(irlib.library_load())
            self.compare.setText(f"NIST-Bibliothek fertig: {n} Spektren." if n else
                                 "Aufbau abgebrochen (Internet?). Erneut versuchen setzt fort.")

    def analyse(self) -> None:
        if not self.path:
            return
        formula = self.formula.text().strip() or None
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        try:
            self.res = irlib.analyze(str(self.path), self.prom.value(), formula,
                                     baseline=self.base.isChecked(), atr=self.atr.isChecked())
        except (Exception, SystemExit) as e:
            QtWidgets.QMessageBox.warning(self, "Analyse fehlgeschlagen", str(e))
            return
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        r = self.res
        _fill(self.groups, [[g["group"], f"{g['p']:.2f}", ", ".join(f"{e['cm-1']} ({e['band']})" for e in g["evidence"])]
                            for g in r["groups"] if g["p"] >= 0.2])
        _fill(self.peaks, [[str(p["cm-1"]), f"{p['rel_int']:.2f}", p["shape"],
                            p["candidates"][0]["group"] if p["candidates"] else "—"] for p in r["peaks"]])
        extra = r.get("absent", []) + r.get("notes", [])
        if "DBE" in r:
            extra.insert(0, f"Doppelbindungsäquivalente (DBE): {r['DBE']:g}")
        self.notes.setText("<br>".join(f"• {n}" for n in extra))
        self.redraw()
