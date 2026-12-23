"""NMR-Oberfläche: Maus, Referenz, Phase, Basislinie, Neuberechnung und Befehlszeile."""

from __future__ import annotations

import copy
import re
import numpy as np
from PySide6 import QtWidgets

from ..i18n import tr
from . import core
from . import literature as lit
from .view2d import Dataset2D
from .view_basis import Dataset, SI_K


class ProzessMixin:
    """Methoden von ``NmrView``; der Zustand liegt dort."""

    def _range(self, lo: float, hi: float) -> None:
        if not self.ds:
            return
        if self.vb.mode not in ("integral", "mult"):
            return self.redraw()
        with self._edit("Integral anlegen" if self.vb.mode == "integral" else "Multiplett anlegen"):
            if self.vb.mode == "integral":
                self.ds.integrals.append([lo, hi, core.signal_integral(self.ds.spec, lo, hi)])
                self.ds.integrals.sort(key=lambda r: -r[0])
            else:
                m = core.analyse_multiplet(self.ds.spec, lo, hi)
                m.manual = True
                unit = self._unit()
                self.ds.mults.append(m)
                if unit:  # vorhandene Auswertung oder Kalibrierung gilt weiter, nur das neue Signal bekommt H
                    m.nh = round(m.integral / unit, 2)
                else:  # bis der Nutzer eine Zahl einträgt: kleinstes Multiplett = 1 H
                    core.normalise(self.ds.mults, min(self.ds.mults, key=lambda x: x.integral), 1)
                self.ds.mults.sort(key=lambda x: -x.center)
            self.redraw()

    def _click(self, x: float) -> None:
        if self.ds and self.vb.mode in ("integral", "mult"):  # Klick auf ein Integral: kalibrieren
            hit = [(lo, hi, raw) for lo, hi, raw in self.ds.integrals if lo <= x <= hi] or                   [(m.lo, m.hi, m.integral) for m in self.ds.mults if m.lo <= x <= m.hi]
            if hit:
                lo, hi, raw = hit[0]
                self.calibrate_dialog(raw, f"{hi:.2f}–{lo:.2f} ppm")
            return
        if not self.ds or self.vb.mode != "ref":
            return
        s = self.ds.spec
        near = core.pick_peaks(s, x - 0.05 * (1 if s.nucleus == "1H" else 10), x + 0.05 * (1 if s.nucleus == "1H" else 10),
                               snr=5)
        if near:
            x = min(near, key=lambda p: abs(p.ppm - x)).ppm
        key = core.solvent_key(s.solvent)
        default = core.SOLVENTS[key][s.nucleus][0] if key and core.SOLVENTS[key].get(s.nucleus) else 0.0
        val, ok = QtWidgets.QInputDialog.getDouble(self, "Referenz setzen", f"Peak bei {x:.4f} ppm soll sein:",
                                                   default, -1000, 1000, 4)
        if ok:
            self._shift(val - x)

    def _shift(self, d: float) -> None:
        """Referenz um d verschieben – auch bei allen anderen Spektren derselben Probe mit diesem Kern
        (DEPT, 2D-Achsen), damit 1D und 2D zusammenpassen."""
        nuc, sample = self.ds.spec.nucleus, self.ds.spec.path.parent
        n = 0
        for ds in self.sets:
            if ds.spec.path.parent != sample:
                continue
            if isinstance(ds, Dataset2D):
                d2, d1 = (d if ds.spec.nuc2 == nuc else 0.0), (d if ds.spec.nuc1 == nuc else 0.0)
                if d1 or d2:
                    ds.spec.shift(d1, d2)
                    for p in ds.peaks:
                        p.f1, p.f2 = p.f1 + d1, p.f2 + d2
                    for r in ds.regions:  # [f2a, f2b, f1a, f1b, Integral]
                        r[:4] = r[0] + d2, r[1] + d2, r[2] + d1, r[3] + d1
                    n += 1
            elif ds.spec.nucleus == nuc:
                ds.spec.ppm = ds.spec.ppm + d
                for p in ds.peaks:
                    p.ppm += d
                for r in ds.integrals:
                    r[0] += d
                    r[1] += d
                for m in ds.mults:
                    m.lo, m.hi, m.center = m.lo + d, m.hi + d, m.center + d
                for line in ds.decon:
                    line.ppm += d
                ds.match, ds.assigned = None, []
                n += 1
        self.window().statusBar().showMessage(
            tr(f"Referenz um {d:+.4f} ppm verschoben ({n} Spektren der Probe mit {nuc})"), 6000) \
            if isinstance(self.window(), QtWidgets.QMainWindow) else None
        self.undo_stack.invalidate()  # Schnappschüsse tragen die alten ppm-Werte
        self.panel2d.undo_stack.invalidate()
        self.redraw()

    def _ref_solvent(self) -> None:
        if not self.ds:
            return
        s = self.ds.spec
        old = s.ppm.copy()
        d = core.reference_to_solvent(s)
        s.ppm = old
        if d is None:
            QtWidgets.QMessageBox.information(self, tr("Referenz"), tr("Lösungsmittel unbekannt oder kein Signal gefunden."))
            return
        self._shift(d)

    def _phase_changed(self) -> None:
        if not self.ds:
            return
        s = self.ds.spec
        s.ph0, s.ph1 = self.ph0.value(), self.ph1.value()
        self._sync_slider()
        s.update()
        self._refresh_values()

    def _sync_slider(self) -> None:
        self.ph0_slider.blockSignals(True)
        self.ph0_slider.setValue(int(round(self.ph0.value() * 10)) if abs(self.ph0.value()) <= 180 else 0)
        self.ph0_slider.blockSignals(False)

    def _autophase(self) -> str:
        if not self.ds:
            return ""
        spec = copy.copy(self.ds.spec)  # das alte Objekt bleibt für „Rückgängig“ unverändert
        if spec.autophase():
            self._set_phase(spec, "Automatische Phase")
            msg = "automatisch gephast"
        elif spec.pulprog.lower().startswith(core.EDITED):
            msg = "DEPT/APT: Phase nicht geändert"
        else:
            msg = "Phase war schon besser, nicht geändert"
        self._say(msg)
        return msg

    def _topspin_phase(self) -> None:
        if not self.ds:
            return
        spec = copy.copy(self.ds.spec)
        if not spec.restore_topspin_phase():
            return self._say("Keine TopSpin-Phase vorhanden")
        self._set_phase(spec, "TopSpin-Phase")
        self._say("TopSpin-Phase wiederhergestellt")

    def _set_phase(self, spec: core.Spectrum, text: str) -> None:
        with self._edit(text, spec=True):
            self.ds.spec = spec
            self._select(self.list.currentRow())  # Drehfelder nachführen
            self._refresh_values()

    def _baseline(self, on: bool) -> None:
        if self.ds:
            self.ds.spec.baseline = on
            self.ds.spec.update()
            self._refresh_values()

    def _refresh_values(self) -> None:
        """Nach Phase/Basislinie: Integrale neu berechnen, Kurve neu zeichnen."""
        self._reintegrate(self.ds)
        self.undo_stack.invalidate()  # Schnappschüsse tragen Integrale der alten Phase/Basislinie
        self.redraw()

    @staticmethod
    def _reintegrate(ds: Dataset, rescale: bool = False) -> None:
        """Alle Bereiche auf ``ds.spec`` neu integrieren. Von Hand kalibriert gilt die Kalibrierung weiter (mit
        ``rescale``, d. h. neuer Verarbeitung mit anderer Rohskala, im Verhältnis der Gesamtflächen mitskaliert);
        sonst bleibt die Gesamtzahl der H erhalten und verteilt sich nach den neuen Integralen."""
        def raws() -> list[float]:
            return [r[2] for r in ds.integrals] + [m.integral for m in ds.mults]

        old, old_int = raws(), sum(r[2] for r in ds.integrals)
        for r in ds.integrals:
            r[2] = core.signal_integral(ds.spec, r[0], r[1])
        for m, (lo, hi) in zip(ds.mults, core.integration_bounds(ds.spec, [(m.lo, m.hi) for m in ds.mults])):
            m.integral = core.signal_integral(ds.spec, lo, hi)
        if ds.calibrated:
            new = raws()
            # Das kalibrierte Signal ist das, dessen altes Integral eine glatte Eingabe (2 Stellen) ergibt: sein H
            # bleibt exakt. shortcut: nach einer Phasenänderung nicht mehr erkennbar, dann Faktor aus der
            # Gesamtfläche; nachrüsten, wenn die Kalibrierung ihr Signal in der Sitzung mitführt
            hit = [(a, b) for a, b in zip(old, new)
                   if abs(a / ds.calibrated - round(a / ds.calibrated, 2)) < 1e-9 * abs(a / ds.calibrated)]
            a, b = hit[0] if hit else (sum(old), sum(new))
            if rescale and a > 0 and b > 0:
                k = b / a
                ds.calibrated *= k
                for line in ds.decon:
                    line.area *= k
            ds.int_ref = ds.calibrated
            for m in ds.mults:
                m.nh = round(m.integral / ds.calibrated, 2)
            return
        with_h = [m for m in ds.mults if m.nh and m.nh > 0]
        area, n = sum(m.integral for m in with_h), sum(m.nh for m in with_h)
        new_int = sum(r[2] for r in ds.integrals)
        k = None
        if area > 0 and n > 0:
            unit = area / n
            k = unit / ds.int_ref if ds.int_ref else None
            ds.int_ref = unit
            for m in ds.mults:
                m.nh = m.integral / unit  # ungerundet, sonst summiert sich beim Phasenregler der Rundungsfehler
        elif ds.int_ref and old_int > 0 and new_int > 0:
            k = new_int / old_int
            ds.int_ref *= k
        if rescale and k and k > 0:
            for line in ds.decon:
                line.area *= k

    def _reprocess(self) -> None:
        ds = self.ds
        if not ds:
            return
        if ds.spec.derived or ds.spec.series is not None:  # sonst ersetzt das FID-Spektrum die Differenz bzw. Serie
            QtWidgets.QMessageBox.information(self, tr("FID"), tr("Differenzen und Pseudo-2D-Serien lassen sich "
                                              "nicht aus der FID neu verarbeiten."))
            return
        try:
            proc = {"WDW": self.wdw.currentIndex(), "GB": self.gb.value(), "SSB": self.ssb.value(),
                    "SI": 1024 * SI_K[self.si.currentIndex() - 1] if self.si.currentIndex() else 0}
            new = core.load(ds.spec.path, from_fid=True, lb=self.lb.value(), proc=proc)
            if not (np.isfinite(new.real).all() and np.any(new.real)):
                raise ValueError("Die FID enthält keine verwertbaren Daten.")
            # Referenzierung: um so viel ist die jetzige Achse gegenüber ihrer Quelle verschoben
            old = ds.spec
            base = core.load(old.path, from_fid=old.from_fid, lb=old.lb, proc=old.proc)
            new.ppm = new.ppm + (old.ppm[0] - base.ppm[0])
        except Exception as e:
            QtWidgets.QMessageBox.warning(self, tr("FID"), tr(str(e)))
            return
        with self._edit("Aus FID neu verarbeitet", spec=True):
            ds.spec = new
            self._reintegrate(ds, rescale=True)
            for p in ds.peaks:  # Lage bleibt, Höhe vom neuen Spektrum
                p.height = float(np.interp(p.ppm, new.ppm[::-1], new.real[::-1]))
            if ds.match and ds.lit_text:
                ds.match = lit.match(new, lit.parse(ds.lit_text))
            self._select(self.list.currentRow())

    # ------------------------------------------------------------ Kommandozeile (TopSpin-Namen)

    def _commands(self) -> dict:
        """Befehl -> (Funktion(arg), Hilfe). Werte setzen die Felder im Tab Verarbeitung."""
        def num(box):
            def f(a):
                if a is None:
                    return f"= {box.value():g}"
                box.setValue(float(a.replace(",", ".")))
                return f"= {box.value():g}"
            return f

        def si(a):
            if a is None:
                return f"= {self.si.currentText()}"
            k = int(float(a.lower().rstrip("k")) * (1 if a.lower().endswith("k") else 1 / 1024))
            if k not in SI_K:
                raise ValueError(f"SI {a}: möglich sind {', '.join(f'{x}k' for x in SI_K)}")
            self.si.setCurrentIndex(SI_K.index(k) + 1)
            return f"= {k}k"

        def wdw(a):
            if a is None:
                return f"= {self.wdw.currentText()}"
            names = [w.lower() for w in core.WINDOWS]
            a = "keine" if a.lower() in ("no", "none") else a.lower()
            if a not in names:
                raise ValueError(f"WDW {a}: möglich sind no, em, gm, sine, qsine, trap")
            self.wdw.setCurrentIndex(names.index(a))
            return f"= {self.wdw.currentText()}"

        def ft(phase):
            def f(_):
                self._reprocess()  # phast dabei schon; ein zweites Autophasen löschte nur das Rückgängig
                return "aus FID verarbeitet" + (" und gephast" if phase else "")
            return f

        def do(fn, text):
            return lambda _: (fn(), text)[1]

        return {
            "lb": (num(self.lb), "Linienverbreiterung in Hz"), "gb": (num(self.gb), "Gauß-Anteil (GM)"),
            "ssb": (num(self.ssb), "Sinus-Verschiebung"), "si": (si, "Spektrumgröße, z. B. si 64k"),
            "wdw": (wdw, "Fensterfunktion: no, em, gm, sine, qsine, trap"),
            "ph0": (num(self.ph0), "Phase 0. Ordnung (°)"), "ph1": (num(self.ph1), "Phase 1. Ordnung (°)"),
            "ef": (ft(False), "Fenster + FT"), "ft": (ft(False), "Fenster + FT"), "em": (ft(False), "Fenster + FT"),
            "efp": (ft(True), "Fenster + FT + Autophase"), "fp": (ft(True), "Fenster + FT + Autophase"),
            "apk": (lambda _: self._autophase(), "automatische Phase"),
            "abs": (do(lambda: self.bl.setChecked(True), "Basislinie korrigiert"), "Basislinienkorrektur"),
            "sref": (do(self._ref_solvent, "auf Lösungsmittel referenziert"), "Referenz auf Lösungsmittel"),
            "pp": (do(self._pick, "Peaks gepickt"), "Peakpicking im sichtbaren Bereich"),
            "int": (do(self._auto_integrals, "Integrale gesetzt"), "automatische Integrale"),
            "mana": (do(self._auto, "Multipletts bestimmt"), "Multiplettanalyse"),
            "sino": (do(self._sino, "S/N im Tab Verarbeitung"), "Signal/Rauschen"),
            ".all": (do(self.vb.autoRange, "ganzes Spektrum"), "ganzes Spektrum zeigen"),
        }

    def run_command(self, text: str) -> str:
        """Führt einen TopSpin-artigen Befehl aus („lb 1“, „efp“, „si 64k“). Unbekannte Namen werden als Parameter
        des Experiments gesucht und angezeigt (nur lesen). Gibt die Rückmeldung als Text zurück."""
        parts = text.strip().split()
        if not parts:
            return ""
        name, arg = parts[0].lower(), (parts[1] if len(parts) > 1 else None)
        cmds = self._commands()
        if name in ("help", "?"):
            return "Befehle: " + ", ".join(sorted(cmds))
        if not self.ds:
            return "Zuerst ein 1D-Spektrum öffnen."
        if name in cmds:
            try:
                return f"{name} {cmds[name][0](arg)}"
            except ValueError as e:
                return str(e)
        hits = [r for r in self._params if r[1].lower() == name]
        m = re.fullmatch(r"([a-z]+)(\d+)", name)
        if not hits and m:  # d1 = D[1], p1 = P[1] wie in TopSpin
            hits = [(f, f"{n}{m[2]}", (re.search(rf"\[{m[2]}\]=(\S+)", v) or [0, "0"])[1])
                    for f, n, v in self._params if n.lower() == m[1] and v.startswith(("[", "–"))]
        if hits:
            return "  ·  ".join(f"{n} = {v} ({f})" for f, n, v in hits)
        return f"Unbekannt: {name} (help zeigt alle Befehle)"

    def _pick(self) -> None:
        if not self.ds:
            return
        lo, hi = self._visible()
        peaks = core.pick_peaks(self.ds.spec, lo, hi, snr=5, min_rel=self.peak_min.value() / 100,
                                psign=self.psign.currentIndex())
        self._set(peaks=core.drop_solvent(self.ds.spec, peaks) if self.no_solvent.isChecked() else peaks)
