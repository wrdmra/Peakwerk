"""NMR-Oberfläche: Integrale, Kalibrierung und Signaltabellen."""

from __future__ import annotations

import numpy as np
from PySide6 import QtGui, QtWidgets

from ..i18n import tr
from ..marks import marked
from . import core
from .view_basis import Dataset, GREEN, GREY, RED, _fill


class TabellenMixin:
    """Methoden von ``NmrView``; der Zustand liegt dort."""

    def _auto_integrals(self, regs: list[tuple[float, float]] | None = None) -> None:
        if not self.ds:
            return
        regs_given = regs is not None
        if regs is not None and not regs:
            QtWidgets.QMessageBox.information(self, tr("Integrale"), tr("Keine TopSpin-Integralbereiche (pdata/1/intrng)."))
            return
        ms = [m for m in self.ds.mults if m.nh]
        # gleiche Bereiche und gleiche H-Einheit wie die Multipletts, damit Tabelle und Spektrum übereinstimmen
        auto = regs or [(m.lo, m.hi) for m in self.ds.mults] or core.signal_regions(self.ds.spec)
        regs = regs or core.integration_bounds(self.ds.spec, auto)
        with self._edit("Integrale automatisch"):
            ints = [[lo, hi, core.signal_integral(self.ds.spec, lo, hi)] for lo, hi in regs]
            self.ds.integrals = ints
            if ms and not regs_given:
                self.ds.int_ref = self._unit()
            else:
                self.ds.int_ref = core.proton_unit([r[2] for r in ints], self.total_h.value() or None) if ints else None
            self.redraw()

    def _unit(self) -> float | None:
        return self._unit_of(self.ds) if self.ds else None

    @staticmethod
    def _unit_of(ds: Dataset) -> float | None:
        """Integral pro H: die Kalibrierung von Hand, sonst die der Multiplett-Auswertung (Median, nicht ein
        gerundetes Signal), sonst die der Integraltabelle; ohne Auswertung None."""
        if ds.calibrated:
            return ds.calibrated
        units = [m.integral / m.nh for m in ds.mults if m.nh and m.integral > 0]
        return float(np.median(units)) if units else ds.int_ref

    def _calibrate(self, raw: float, val: float) -> None:
        """Ein Integral (Rohwert ``raw``) soll ``val`` H sein: Integrale und H-Zahlen aller Signale folgen."""
        if not self.ds or val <= 0 or raw <= 0:
            return self.redraw()
        unit = raw / val
        with self._edit("Kalibrierung"):
            self.ds.int_ref = self.ds.calibrated = unit
            for m in self.ds.mults:
                m.nh = round(m.integral / unit, 2)
            self.ds.h_user = True
            self.redraw()

    def calibrate_dialog(self, raw: float | None = None, where: str = "") -> None:
        """H-Zahl für ein Integral eingeben; ohne ``raw`` das in der Signaltabelle gewählte Signal."""
        ds = self.ds
        if not ds:
            return
        if raw is None:
            r = self.sig_table.currentRow()
            if not (ds.mults and 0 <= r < len(ds.mults)):
                QtWidgets.QMessageBox.information(self, tr("Integral kalibrieren"), tr("Zuerst ein Signal in der Tabelle "
                                                  "wählen oder im Modus „Integral“ auf ein Integral klicken."))
                return
            raw, where = ds.mults[r].integral, f"{ds.mults[r].center:.2f} ppm"
        now = raw / ds.int_ref if ds.int_ref else 1.0
        val, ok = QtWidgets.QInputDialog.getDouble(self, "Integral kalibrieren",
                                                   f"Signal {where}: Anzahl H (alle anderen Integrale folgen)",
                                                   round(now), 0.01, 1000, 2)
        if ok:
            self._calibrate(raw, val)

    def _int_text(self, raw: float) -> str:
        ref = self.ds.int_ref if self.ds and self.ds.int_ref else None
        return f"{raw / ref:.2f}" if ref else "1.00"

    def _tables(self) -> None:
        ds = self.ds
        s = ds.spec
        top = max((abs(p.height) for p in ds.peaks), default=1.0)
        _fill(self.peak_table, [[f"{p.ppm:.4f}", f"{p.ppm * s.mhz:.1f}", f"{p.height / top:.3f}",
                                 f"{w:.2f}" if np.isfinite(w := core.fwhm(s, p.ppm)) else "–"] for p in ds.peaks])
        self.peak_report.setPlainText(core.peak_report(s, ds.peaks) if ds.peaks else "")
        if ds.integrals and not ds.int_ref:
            # nach Löschen/Phase dieselbe H-Einheit wie die Multipletts, sonst Bereich 1 = 1
            ds.int_ref = self._unit_of(ds) or ds.integrals[0][2]
        _fill(self.int_table, [[f"{hi:.3f}", f"{lo:.3f}", self._int_text(raw)] for lo, hi, raw in ds.integrals], {2})
        self._qnmr()
        _fill(self.decon_table, [[f"{l.ppm:.4f}", f"{l.fwhm_hz:.2f}", f"{l.eta:.2f}", self._int_text(l.area)]
                                 for l in ds.decon])
        self.report.setPlainText(core.report(s, ds.mults) if ds.mults else "")
        self.nh_hint.setText(tr(core.nh_hint(ds.mults)))
        self.nh_hint.setVisible(bool(self.nh_hint.text()))
        if ds.match:
            r = ds.match
            color = GREEN if r.verdict.startswith("Verbindung") else ("#b9770e" if r.verdict.startswith("Wahr") else RED)
            self.verdict.setText(tr(f"<b style='color:{color};font-size:14px'>{r.verdict}</b><br>{r.detail}"))
            _fill(self.lit_table, [[sg.label(), f"{sg.found_ppm:.3f}" if sg.found_ppm is not None else "—",
                                    f"{sg.n:g}" if sg.n else "", f"{sg.measured_n:.2f}" if sg.measured_n else ""]
                                   for sg in r.signals])
            for row, sg in enumerate(r.signals):
                it = self.lit_table.item(row, 0)
                it.setText(marked(it.text(), "ok" if sg.found else "bad"))
                it.setBackground(QtGui.QColor("#d5f5e3" if sg.found else "#fadbd8"))
        else:
            self.verdict.setText("")
            _fill(self.lit_table, [])
        _fill(self.assign_table, [[f"{x:.2f}", "; ".join(map(tr, g)) or "—"] for x, g in ds.assigned])
        self._frags = self._fragments()
        _fill(self.frag_table, [[tr(f.name), ", ".join(f"{ds.mults[i].center:.2f}" for i in f.mult_indices), f.evidence]
                                for f in self._frags])
        self._struct()
        self._fill_signals()

    def _fill_signals(self) -> None:
        """Signaltabelle: je Multiplett (13C u. a.: je Peak) Lage, Aufspaltung, H und alle Zuordnungen."""
        ds, s = self.ds, self.ds.spec
        res, _ = self._struct_result(ds, False)
        envs = [r for r in (res.rows if res else []) if r.ppm is not None]
        hits = [g for g in (ds.match.signals if ds.match else []) if g.found_ppm is not None]
        names: dict[int, list[str]] = {}
        for f in self._frags:
            for i in f.mult_indices:
                names.setdefault(i, []).append(self._short(f))
        foreign = core.impurities(s, ds.mults) if ds.mults else {}
        tol = 0.02 if s.nucleus == "1H" else 0.3
        if ds.mults:
            sig = [(m.center, m.lo, m.hi, f"{m.center:.3f}" if m.kind != "m" else f"{m.hi:.2f}–{m.lo:.2f}", m.kind,
                    ", ".join(f"{j:.1f}" for j in m.js), "" if m.nh is None else f"{m.nh:.2f}") for m in ds.mults]
        else:
            sig = [(p.ppm, p.ppm, p.ppm, f"{p.ppm:.2f}", "", "", "") for p in ds.peaks]
        rows, colors = [], []
        for k, (x, lo, hi, d, kind, js, nh) in enumerate(sig):
            e = [r for r in envs if abs(r.ppm - x) < 1e-6]
            lits = [g for g in hits if lo - tol <= g.found_ppm <= hi + tol]
            grp = next((g for y, g in ds.assigned if lo - tol <= y <= hi + tol), [])
            env_txt = "; ".join(f"{r.env.label} ({r.env.n}{'H' if r.env.nucleus == '1H' else ' C'})" for r in e)
            frag = ", ".join(names.get(k, [])) or ("Fremdsignal? " + " / ".join(foreign[k]) if k in foreign else "")
            rows.append([d, kind, js, nh, frag, env_txt or ("—" if res else ""),
                         ", ".join(g.label() for g in lits) or ("—" if ds.match else ""), "; ".join(map(tr, grp))])
            # nicht erklärt: kein Fragment, kein Fremdsignal und – falls geprüft – weder Struktur noch Literatur
            checked = res or ds.match
            loose = checked and not names.get(k) and not e and not lits
            colors.append((None if not e else GREEN if all(r.ok for r in e) else RED,
                           None if not ds.match else GREEN if lits else GREY,
                           GREY if k in foreign and not names.get(k) else None, loose))
        _fill(self.sig_table, rows, {3} if ds.mults else set())
        water = core.suppressed_water(s)
        self.sig_table.blockSignals(True)  # Farbe/Tooltip sind keine Änderung der H-Zahl
        unit = self._unit_of(ds)
        for k, (narrow, usual, wide) in (core.bound_variants(s, ds.mults, unit) if ds.mults and unit else {}).items():
            if wide - narrow >= 0.3:  # H-Zahl hängt merklich an der Grenze zum Nachbarsignal
                it = self.sig_table.item(k, 3)
                it.setBackground(QtGui.QColor("#e8eefa"))
                it.setForeground(QtGui.QColor("#1b2a4a"))
                it.setToolTip(tr(f"Überlagert: {narrow:.2f} H (nur Signalbereich) · {usual:.2f} H (übliche Grenzen) · "
                              f"{wide:.2f} H (volle Flanke, in den Nachbarn hinein). Grenzen prüfen und das "
                              "Multiplett bei Bedarf von Hand setzen; es bleibt beim Neuauswerten erhalten."))
        for k, m in enumerate(ds.mults):
            if m.manual:
                it = self.sig_table.item(k, 1)  # Spalte 0 bleibt eine reine ppm-Angabe (Zoom liest sie)
                it.setText(it.text() + " ✎")
                it.setToolTip(tr("Grenzen von Hand gesetzt; bleiben beim erneuten Auswerten erhalten."))
        for k, m in enumerate(ds.mults if water is not None else []):
            if abs(m.center - water) <= core.WATER_WINDOW:  # Integral wahrscheinlich zu klein
                it = self.sig_table.item(k, 3)
                it.setBackground(QtGui.QColor("#fdebd0"))
                it.setForeground(QtGui.QColor("#5a3a00"))  # dunkle Schrift: sonst weiß auf Hellorange (dunkles Design)
                it.setToolTip(tr(f"Nahe am unterdrückten Wasser ({water:.2f} ppm, Pulsprogramm {s.pulprog}): das Signal "
                              "wird mit gesättigt, das Integral ist oft zu klein. Mit einem Signal weiter weg "
                              "kalibrieren."))
        self.sig_table.blockSignals(False)
        for k, (ce, cl, cf, loose) in enumerate(colors):
            for col, c in ((5, ce), (6, cl), (4, cf)):
                if c:
                    it = self.sig_table.item(k, col)
                    it.setForeground(QtGui.QColor(c))
                    if it.text() != "—":
                        it.setText(marked(it.text(), {GREEN: "ok", RED: "bad", GREY: "open"}[c]))
            if loose:  # auffällig: Verunreinigung oder fehlt in der Struktur
                if not colors[k][2]:  # Spalte 0 bleibt eine reine ppm-Angabe, das Zeichen steht beim Fragment
                    cell = self.sig_table.item(k, 4)
                    cell.setText(marked(cell.text() or tr("nicht zugeordnet"), "open"))
                it = self.sig_table.item(k, 0)
                it.setBackground(QtGui.QColor("#fbf3db"))
                it.setForeground(QtGui.QColor("#4a3b00"))
                it.setToolTip(tr("Signal ist keinem Fragment, keiner Strukturumgebung und keiner Literaturangabe "
                              "zugeordnet – Verunreinigung oder fehlt in der Struktur?"))

    def _signal_selected(self) -> None:
        """Gewählte Zeilen der Signaltabelle im Spektrum farbig hinterlegen."""
        if self.ds and self.ds.mults:
            self.ds.frag_hl = sorted({i.row() for i in self.sig_table.selectedIndexes()})
            self._ann_timer.start()
