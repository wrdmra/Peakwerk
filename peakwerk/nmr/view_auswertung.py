"""NMR-Oberfläche: PDF, DOSY, Relaxation, Peaklisten, Automatik und Bibliothek."""

from __future__ import annotations

import copy
from pathlib import Path
import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets

from ..i18n import tr
from .. import chem, ui
from ..plot import spread
from . import core
from . import assign2d, dosy, library, purity, relax
from .assign_view import AssignDialog
from . import literature as lit
from .view2d import Dataset2D
from .view_basis import Dataset, _fill, _table


class AuswertungMixin:
    """Methoden von ``NmrView``; der Zustand liegt dort."""

    def write_pdf(self, path: Path) -> None:
        """Bericht für das aktuelle 1D-Spektrum als PDF (A4): Kopfdaten, Spektrum, Zeile für den Experimentalteil,
        Integrale, Multipletts und Peaks."""
        import html

        from .. import abbildung

        ds = self.ds
        s = ds.spec
        img = abbildung.bild(self.plot.getPlotItem(), 170)
        doc = QtGui.QTextDocument()
        doc.addResource(QtGui.QTextDocument.ResourceType.ImageResource, QtCore.QUrl("spektrum.png"), img)

        def table(head: list[str], rows: list[list[str]]) -> str:
            if not rows:
                return ""
            th = "".join(f"<th align='left'>{html.escape(tr(h))}</th>" for h in head)
            body = "".join("<tr>" + "".join(f"<td>{html.escape(tr(c))}</td>" for c in r) + "</tr>" for r in rows)
            return f"<table border='1' cellspacing='0' cellpadding='3' width='100%'><tr>{th}</tr>{body}</table>"

        top = max((abs(p.height) for p in ds.peaks), default=1.0)
        line = self.report.toPlainText() or self.peak_report.toPlainText()
        frags = self._fragments()
        sres, smsg = self._struct_result(ds)
        parts = [
            f"<h2>{html.escape(ds.name)}</h2>",
            f"<p>{html.escape(s.nucleus)}, {s.mhz:.2f} MHz, {html.escape(s.solvent or tr('Lösungsmittel unbekannt'))}, "
            f"{tr('Pulsprogramm')} {html.escape(s.pulprog)}<br>" + (f"{html.escape(s.title)}<br>" if s.title else "")
            + f"{html.escape(ui.created())}</p>",
            "<p><img src='spektrum.png' width='1000'></p>",
            f"<h3>{tr('Experimentalteil')}</h3><p>{html.escape(line)}</p>" if line else "",
            f"<h3>{tr('Integrale')}</h3>" + table(["von", "bis", "Integral"],
                                         [[f"{hi:.3f}", f"{lo:.3f}", self._int_text(raw)] for lo, hi, raw in ds.integrals])
            if ds.integrals else "",
            f"<h3>{tr('Multipletts')}</h3>" + table(["δ", "Typ", "J (Hz)", "H"], [
                [f"{m.center:.3f}" if m.kind != "m" else f"{m.hi:.2f}–{m.lo:.2f}", m.kind,
                 ", ".join(f"{j:.1f}" for j in m.js), "" if m.nh is None else f"{m.nh:.2f}"] for m in ds.mults])
            if ds.mults else "",
            f"<h3>{tr('Peaks')}</h3>" + table(["δ (ppm)", "rel. Höhe"], [[f"{p.ppm:.4f}", f"{p.height / top:.3f}"]
                                                              for p in ds.peaks[:200]]) if ds.peaks else "",
            f"<h3>{tr('Fragmente')}</h3>" + table(["Fragment", "Signale (δ)", "Beleg"], [
                [f.name, ", ".join(f"{ds.mults[i].center:.2f}" for i in f.mult_indices), f.evidence]
                for f in frags]) if frags else "",
            f"<h3>{tr('Strukturabgleich')}</h3><p>{html.escape(tr(smsg))}</p>" + table(["Umgebung", "erwartet (ppm)", "gemessen", "passt"], [
                [f"{r.env.label} ({r.env.n}{'H' if r.env.nucleus == '1H' else ' C'})", f"{r.env.lo:.1f}–{r.env.hi:.1f}",
                 "—" if r.ppm is None else f"{r.ppm:.2f}",
                 "passt" if r.ok else "passt nicht" if r.ok is False else ""] for r in (sres.rows if sres else [])]) if smsg else "",
        ]
        self.report_html = "".join(parts)  # auch für Tests
        doc.setHtml(self.report_html)
        ui.save_pdf(doc, path)

    def residuals_text(self) -> str:
        """Restlösungsmittel des gewählten 1H-Spektrums (nach „Automatisch auswerten“)."""
        ds = self.ds
        if ds is None or ds.spec.nucleus != "1H" or not getattr(ds, "mults", None):
            return "Zuerst ein 1H-Spektrum wählen und automatisch auswerten."
        mw = None
        if self.smiles.text().strip():
            from ..ms import core as ms
            try:
                mw = ms.average_mass(ms.parse_formula(chem.formula(chem.parse_smiles(self.smiles.text()))))
            except ValueError:
                mw = None
        res = purity.quantify(ds.spec, ds.mults, mw)
        tail = "" if mw or not any(not r.doubtful for r in res) else "\n\nFür Gew.-% das SMILES des Produkts eintragen."
        return purity.report(res) + tail

    def _residuals(self) -> None:
        QtWidgets.QMessageBox.information(self, tr("Restlösungsmittel"), tr(self.residuals_text()))

    def dosy_map_source(self):
        ds = self.ds
        if ds is None or not dosy.is_dosy(ds.spec.path):
            raise ValueError("Kein DOSY-Experiment mit difflist geladen.")
        _, delta, big = dosy.parameters(ds.spec.path)
        return ds.spec, ds.peaks or None, delta, big

    def dosy_rows(self):
        ds = self.ds
        if ds is None or not dosy.is_dosy(ds.spec.path):
            raise ValueError("Kein DOSY-Experiment mit difflist geladen.")
        integral = self.int_table.currentRow()
        peak = self.peak_table.currentRow()
        if 0 <= peak < len(ds.peaks) and self.peak_table.isVisibleTo(self):
            return dosy.spectrum_rows(ds.spec, ds.peaks[peak].ppm)
        if 0 <= integral < len(ds.integrals):
            lo, hi, _ = ds.integrals[integral]
            return dosy.spectrum_rows(ds.spec, lo, hi)
        if 0 <= peak < len(ds.peaks):
            return dosy.spectrum_rows(ds.spec, ds.peaks[peak].ppm)
        if len(ds.integrals) == 1:
            lo, hi, _ = ds.integrals[0]
            return dosy.spectrum_rows(ds.spec, lo, hi)
        raise ValueError("Bitte einen Peak oder Integralbereich auswählen.")

    def _t1(self) -> None:
        s = self.ds.spec if self.ds else None
        if s is None or s.series is None or not relax.is_relaxation(s.path) or not self.ds.integrals:
            QtWidgets.QMessageBox.information(self, tr("T1/T2"), tr("Eine T1- oder T2-Messung (Pseudo-2D mit vdlist bzw. vclist) öffnen und "
                                              "Integralbereiche setzen (z. B. „Automatisch“)."))
            return
        fits = relax.t1_regions(s, [(lo, hi) for lo, hi, _ in self.ds.integrals])
        kind = relax.kind(s.path)
        dlg = QtWidgets.QDialog(self, windowTitle="T1 (Inversion Recovery)" if kind == "T1" else "T2 (CPMG)")
        lay = QtWidgets.QVBoxLayout(dlg)
        head = ["Bereich (ppm)", f"{kind} (s)"] + (["A (Inversion)"] if kind == "T1" else [])
        t = _table(head)
        rows = [[f"{f.hi:.2f}–{f.lo:.2f}", f"{f.t1:.3f}"] + ([f"{f.a:.2f}"] if kind == "T1" else []) for f in fits]
        _fill(t, rows)
        t.setMinimumHeight(160)
        lay.addWidget(t)
        plot = pg.PlotWidget()
        plot.setLabel("bottom", tr("Wartezeit t / s" if kind == "T1" else "Echozeit t / s"))
        plot.setLabel("left", tr("I / I0"))
        plot.addLegend()
        tt = np.linspace(0, float(s.delays.max()), 300)
        for k, f in enumerate(fits):
            c = self.OVERLAY_COLORS[k % len(self.OVERLAY_COLORS)]
            plot.plot(s.delays, f.ints / f.i0, pen=None, symbol="o", symbolBrush=c, name=f"{f.hi:.2f}–{f.lo:.2f}")
            plot.plot(tt, relax.curve(f, tt, kind), pen=pg.mkPen(c))
        lay.addWidget(plot)
        copy = QtWidgets.QPushButton("Tabelle kopieren")
        copy.clicked.connect(lambda: QtWidgets.QApplication.clipboard().setText(
            "\n".join("\t".join(r) for r in [head] + rows)))
        lay.addWidget(copy)
        dlg.resize(650, 550)
        self._t1_dialog = dlg  # nicht modal
        dlg.show()

    def _series(self) -> None:
        if not self.ds or not self.ds.integrals:
            QtWidgets.QMessageBox.information(self, tr("Serie"), tr("Zuerst im aktuellen Spektrum Integralbereiche setzen."))
            return
        nuc = self.ds.spec.nucleus
        sets = [d for d in self.sets if isinstance(d, Dataset) and d.spec.nucleus == nuc]
        regs = [(lo, hi) for lo, hi, _ in self.ds.integrals]
        rows = core.series_table([d.spec for d in sets], regs)
        head = ["Spektrum"] + [f"{hi:.2f}–{lo:.2f}" for lo, hi in regs]
        body = [[d.name] + [f"{x:.3f}" for x in r] for d, r in zip(sets, rows)]
        dlg = QtWidgets.QDialog(self, windowTitle=f"Serie ({nuc}): Integrale relativ zu Bereich 1")
        lay = QtWidgets.QVBoxLayout(dlg)
        t = _table(head)
        _fill(t, body)
        lay.addWidget(t)
        copy = QtWidgets.QPushButton("Tabelle kopieren (für Excel)")
        copy.clicked.connect(lambda: QtWidgets.QApplication.clipboard().setText(
            "\n".join("\t".join(r) for r in [head] + body)))
        lay.addWidget(copy)
        dlg.resize(700, 300)
        self._series_dialog = dlg  # nicht modal, neben den Spektren offen lassen
        dlg.show()

    def _sino(self) -> None:
        if not self.ds:
            return
        lo, hi = self._visible()
        snr, nl, nh = core.sino(self.ds.spec, lo, hi)
        self.snr.setText(tr(f"<b>S/N = {snr:.1f}</b> (Signal {hi:.2f} – {lo:.2f} ppm, Rauschen {nh:.2f} – {nl:.2f} ppm)"))

    def _deconvolve(self) -> None:
        if not self.ds:
            return
        lines, _ = core.deconvolve(self.ds.spec, *self._visible())
        if not lines:
            QtWidgets.QMessageBox.information(self, tr("Linienzerlegung"), tr("Im sichtbaren Bereich keine Signale gefunden."))
            return
        self._set(decon=lines)

    def _ligands(self) -> None:
        from .. import liganden_view

        liganden_view.show(self.window())

    def _peaks_from_topspin(self) -> None:
        if not self.ds:
            return
        try:
            peaks = core.read_peaklist(self.ds.spec.path)
        except ValueError as e:
            QtWidgets.QMessageBox.warning(self, tr("Peaks"), tr(str(e)))
            return
        if not peaks:
            QtWidgets.QMessageBox.information(self, tr("Peaks"), tr("Keine TopSpin-Peakliste (pdata/1/peaklist.xml)."))
            return
        self._set(peaks=peaks)

    def _save_peaklist(self) -> None:
        if not self.ds or not self.ds.peaks:
            QtWidgets.QMessageBox.information(self, tr("Peaks"), tr("Zuerst Peaks picken."))
            return
        start = ui.settings().value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Peakliste speichern", str(Path(start) / "peaklist.xml"),
                                                     "TopSpin-Peakliste (*.xml)")
        if f:
            core.write_peaklist(self.ds.spec, self.ds.peaks, Path(f))

    def _save_intrng(self) -> None:
        if not self.ds or not self.ds.integrals:
            QtWidgets.QMessageBox.information(self, tr("Integrale"), tr("Zuerst Integralbereiche setzen."))
            return
        start = ui.settings().value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Integralbereiche speichern", str(Path(start) / "intrng"),
                                                     "TopSpin-Integralbereiche (intrng*)")
        if f:
            core.write_intrng([(lo, hi) for lo, hi, _ in self.ds.integrals], Path(f))

    def _copy_peaks(self) -> None:
        if self.ds:
            QtWidgets.QApplication.clipboard().setText(
                "\n".join(f"{p.ppm:.4f}\t{p.height:.0f}" for p in self.ds.peaks))

    def _remove(self, table: QtWidgets.QTableWidget, items: list) -> None:
        with self._edit("Löschen"):
            for r in sorted({i.row() for i in table.selectedIndexes()}, reverse=True):
                del items[r]
            if self.ds and table is self.int_table:
                self.ds.int_ref = None
            self.redraw()

    def _int_edited(self, item: QtWidgets.QTableWidgetItem) -> None:
        try:
            val = float(item.text().replace(",", "."))
        except ValueError:
            return self.redraw()
        self._calibrate(self.ds.integrals[item.row()][2], val)

    def _mult_edited(self, item: QtWidgets.QTableWidgetItem) -> None:
        if not self.ds or item.column() != 3 or item.row() >= len(self.ds.mults):
            return
        try:
            val = float(item.text().replace(",", "."))
        except ValueError:
            return self.redraw()
        self._calibrate(self.ds.mults[item.row()].integral, val)

    def _auto(self) -> None:
        if not self.ds:
            return
        with self._edit("Multipletts automatisch"):
            self._analyse(self.ds)
            self.redraw()

    def _analyse(self, ds: Dataset) -> None:
        """Multipletts automatisch; eine Kalibrierung von Hand gilt weiter (außer „H aus Integralen“ ist gesetzt).
        Von Hand gesetzte Multipletts bleiben mit ihren Grenzen und ersetzen überlappende automatische."""
        manual = [core.analyse_multiplet(ds.spec, m.lo, m.hi) for m in ds.mults if m.manual]
        ds.mults = [m for m in core.auto_analyse(ds.spec, self.total_h.value() or None)
                    if not any(m.lo <= k.hi and m.hi >= k.lo for k in manual)]
        ds.h_user = bool(self.total_h.value())
        if ds.calibrated and not self.total_h.value():
            for m in ds.mults:
                m.nh = round(m.integral / ds.calibrated, 2)
            ds.h_user = True
        if manual:
            unit = self._unit_of(ds)
            for m in manual:
                m.manual = True
                m.nh = round(m.integral / unit, 2) if unit else None
            ds.mults = sorted(ds.mults + manual, key=lambda m: -m.center)

    def auto_all(self, *_) -> str:
        """Komplettauswertung der Probe des gewählten Experiments: für jedes 1H- und 13C-Spektrum Phase (nur aus FID),
        Basislinie, Referenz, Multipletts+Integrale (1H) bzw. Peaks (13C), dazu Fragmente, Strukturabgleich und
        Bibliothekssuche. Zeigt die Übersicht und gibt sie als Text zurück."""
        _, sets = self._sample_sets()
        todo = [d for d in sets if isinstance(d, Dataset) and d.spec.nucleus in ("1H", "13C")
                and not d.spec.pulprog.lower().startswith(("dept", "apt", "jmod")) and d.spec.series is None]
        todo = sorted({d.spec.nucleus: d for d in reversed(todo)}.values(), key=lambda d: d.spec.nucleus)  # je Kern das erste, 1H vor 13C
        if not todo:
            QtWidgets.QMessageBox.information(self, tr("Alles automatisch"), tr("Zuerst ein 1H- oder 13C-Spektrum öffnen."))
            return ""
        back = self.list.currentRow()
        out = []
        for ds in todo:
            self.list.setCurrentRow(next(i for i, d in enumerate(self.sets) if d is ds))
            s = ds.spec
            if s.from_fid and not s.use_topspin_phase():
                s.autophase()
            s.baseline = True
            s.update()
            old = s.ppm.copy()
            d = core.reference_to_solvent(s)  # verschiebt s.ppm; _shift macht das für die ganze Probe
            s.ppm = old
            if d is not None:
                self._shift(d)
            self._refresh_values()
            if s.nucleus == "1H":
                self._analyse(ds)
                self._auto_integrals()
                line = core.report(s, ds.mults) if ds.mults else ""
                frags = [f"{f.name} ({f.evidence})" for f in self._fragments()]
            else:
                ds.peaks = core.drop_solvent(s, core.pick_peaks(s, snr=8, min_rel=0.02))
                line, frags = core.peak_report(s, ds.peaks), []
            self._assign()  # typische Gruppen je Signal für die Signaltabelle (ruft redraw)
            res, msg = self._struct_result(ds)
            hits = library.search(self.lib_path, s, top=1)
            hint = core.quant_hint(s)
            if s.nucleus == "1H" and (odd := core.nh_hint(ds.mults)):
                hint = ((hint + " ") if hint else "") + odd + "."
            if s.nucleus == "1H" and ds.mults and self._unit_of(ds):
                spread = [f"{ds.mults[k].center:.2f} ppm {a:.1f}–{c:.1f} H"
                          for k, (a, _, c) in core.bound_variants(s, ds.mults, self._unit_of(ds)).items() if c - a >= 0.3]
                if spread:
                    hint = ((hint + " ") if hint else "") + "Überlagert, H-Zahl hängt an den Grenzen: " + "; ".join(spread) + "."
            out.append(f"{s.nucleus}: {line}" + ("\n" + tr("Fragmente") + f": {'; '.join(map(tr, frags)) or tr('keine eindeutigen erkannt')}" if s.nucleus == "1H" else "")
                       + ("\n" + tr("Hinweis") + f": {tr(hint)}" if hint else "")
                       + ("\n" + tr("Strukturabgleich") + f": {msg}" if msg else "")
                       + ("\n" + tr("Bibliothek") + f": {hits[0]['name']} – {tr(hits[0]['verdict'])}" if hits else ""))
        self.list.setCurrentRow(back)
        self.auto_text = "\n\n".join(out)
        dlg = QtWidgets.QDialog(self)
        dlg.setWindowTitle(tr("Alles automatisch – Übersicht"))
        dlg.resize(700, 400)
        box = QtWidgets.QPlainTextEdit(self.auto_text, readOnly=True)
        QtWidgets.QVBoxLayout(dlg).addWidget(box)
        dlg.show()
        self._auto_dialog = dlg
        return self.auto_text

    def goto(self, target: tuple, spec: core.Spectrum | None = None) -> bool:
        """Zum Signal (Kern, ppm) oder Kreuzpeak (Art, F2, F1) springen, z. B. aus dem Kandidatenvergleich.
        ``spec``: das ausgewertete 1D-Spektrum; ohne es das erste passende der gewählten Probe."""
        _, sets = self._sample_sets()
        if len(target) == 2:
            nuc, x = target
            ds = next((d for d in self.sets if isinstance(d, Dataset) and d.spec is spec), None) or next(
                (d for d in sets if isinstance(d, Dataset) and d.spec.nucleus == nuc), None)
        else:
            kind, f2, f1 = target
            ds = next((d for d in sets if isinstance(d, Dataset2D) and d.spec.kind == kind), None)
        if ds is None:
            return False
        self.list.setCurrentRow(self.sets.index(ds))
        if len(target) == 2:
            w = 0.15 if nuc == "1H" else 3.0
            self.vb.setXRange(x - w, x + w, padding=0)
            self._fit_y()
        else:
            s = ds.spec
            w2, w1 = 0.05 * abs(s.f2[0] - s.f2[-1]), 0.05 * abs(s.f1[0] - s.f1[-1])
            self.panel2d.vb.setRange(xRange=(f2 - w2, f2 + w2), yRange=(f1 - w1, f1 + w1), padding=0)
        return True

    def _sample_sets(self) -> tuple[str, list]:
        row = self.list.currentRow()
        if not 0 <= row < len(self.sets):
            return "", []
        sample = self.sets[row].spec.path.parent
        return sample.name, [d for d in self.sets if d.spec.path.parent == sample]

    def assign_sample(self) -> None:
        name, sets = self._sample_sets()
        if not sets:
            QtWidgets.QMessageBox.information(self, tr("Zuordnung"), tr("Zuerst eine Probe öffnen."))
            return
        one = {}
        for d in sets:
            if isinstance(d, Dataset2D):
                one.setdefault(d.spec.kind, d)
            else:
                pp = d.spec.pulprog.lower()
                key = "dept135" if "dept135" in pp else "dept90" if "dept90" in pp else (
                    "skip" if pp.startswith(("dept", "apt", "jmod")) else d.spec.nucleus)
                one.setdefault(key, d)
        h1 = one.get("1H")
        spec = lambda k: one[k].spec if k in one else None  # noqa: E731
        levels = {id(d.spec): d.level for d in sets if isinstance(d, Dataset2D)}
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        try:
            r = assign2d.assign(spec("1H"), spec("13C"), spec("dept135"), spec("dept90"), spec("HSQC"), spec("HMBC"),
                                spec("COSY"), mults=h1.mults if h1 and h1.mults else None, levels=levels)
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        self._dialog = AssignDialog(self, name, r)  # nicht modal: neben den Spektren offen lassen
        self._dialog.show()

    def _match(self) -> None:
        if not self.ds:
            return
        self.ds.lit_text = self.lit_text.toPlainText()
        sigs = lit.parse(self.ds.lit_text)
        self._set(match=lit.match(self.ds.spec, sigs, self.lit_tol.value()) if sigs else None)
        if not sigs:
            self.verdict.setText(tr("Keine Verschiebungen im Text gefunden."))

    def add_to_library(self, name: str | None = None) -> None:
        """Signale des aktuellen Spektrums (Multipletts bzw. Peakliste) mit Lösungsmittel und SMILES ablegen."""
        text = self.report.toPlainText() or self.peak_report.toPlainText()
        if not self.ds or not text:
            QtWidgets.QMessageBox.information(self, tr("Eigene Bibliothek"), tr("Erst Multipletts bzw. Peaks bestimmen."))
            return
        if name is None:
            name, ok = QtWidgets.QInputDialog.getText(self, "Eigene Bibliothek", "Name:", text=self.ds.spec.path.parent.name)
            if not ok or not name.strip():
                return
        s = self.ds.spec
        library.add_entry(self.lib_path, name.strip(), text, s.nucleus, s.solvent or "", self.smiles.text().strip())
        self.verdict.setText(tr(f"„{name.strip()}“ in der eigenen Bibliothek gespeichert ({self.lib_path})."))

    def library_search(self) -> list[dict]:
        """Aktuelles Spektrum gegen alle Einträge desselben Kerns; Doppelklick lädt den Eintrag als Literaturtext."""
        if not self.ds:
            return []
        hits = library.search(self.lib_path, self.ds.spec)
        if not hits:
            QtWidgets.QMessageBox.information(self, tr("Eigene Bibliothek"), tr(f"Keine {self.ds.spec.nucleus}-Einträge vorhanden."))
            return []
        d = QtWidgets.QDialog(self)
        d.setWindowTitle(tr("Eigene Bibliothek"))
        d.resize(650, 350)
        lay = QtWidgets.QVBoxLayout(d)
        t = _table(["Name", "Bewertung", "Signale", "SMILES"])
        _fill(t, [[h["name"], h["verdict"], f"{h['found']} von {h['total']}", h["smiles"]] for h in hits])
        t.cellDoubleClicked.connect(lambda row, _c: (self.load_entry(hits[row]), d.close()))
        lay.addWidget(t)
        lay.addWidget(QtWidgets.QLabel("Doppelklick: als Literaturtext laden und abgleichen."))
        d.show()
        self._lib_dialog = d
        return hits

    def load_entry(self, entry: dict) -> None:
        self.lit_text.setPlainText(entry["text"])
        self._match()

    def library_import(self, f: str | None = None) -> None:
        if f is None:
            f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Literaturzeilen importieren", "", "Text (*.txt);;Alle (*)")
        if not f:
            return
        n = library.import_text(self.lib_path, Path(f).read_text(encoding="utf-8-sig", errors="replace"))
        self.verdict.setText(tr(f"{n} Einträge in die eigene Bibliothek übernommen."))

    def _assign(self) -> None:
        if not self.ds:
            return
        s = self.ds.spec
        if self.ds.mults:
            xs = [m.center for m in self.ds.mults]
        else:
            peaks = self.ds.peaks or core.pick_peaks(s, snr=8, min_rel=0.02)
            xs = lit._cluster([p.ppm for p in peaks], 0.08 if s.nucleus == "1H" else 0.2)
        self._set(assigned=lit.assign(s, xs), text="Zuordnung")
