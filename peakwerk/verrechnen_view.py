"""Gemeinsame Oberfläche zum Verrechnen (UV/Vis, Fluoreszenz, Raman): Mixin der Ansichten und Dialog mit Vorschau.

Die Ansicht behält das unveränderte Spektrum (``_raw``) und das Rezept (``calc``, Referenzdatei ``blank``); angezeigt
wird ``verrechnen.apply(_raw, calc)``, danach die Basislinie. Fehlt die Referenz, wird nichts verrechnet."""

from __future__ import annotations

import copy
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets as W

from . import baseline, ui, verrechnen
from .baseline_dialog import BaselineMixin
from .i18n import tr
from .uv import core as uvc


class CorrectionMixin(BaselineMixin):
    """Ansicht mit ``x``, ``y``, ``plot``, ``curve``, ``plot_xy`` und ``analyse``. ``calc_kind``: uv, pl oder raman."""

    calc_kind = "uv"
    BLANK_FILTER = "Spektrum (*.csv *.txt *.dat *.asc *.spc *.jdx *.dx *.jcamp);;Alle (*)"

    def init_calc(self) -> None:
        self.calc: dict | None = None
        self.blank: Path | None = None
        self._raw: tuple[np.ndarray, np.ndarray] | None = None
        self.calc_info: dict = {}
        self.calc_error = ""
        self._last_blank: Path | None = None
        self.calc_hint = ui.Hint()
        self._shade: list = []
        self._before = self.plot.plot([], [], pen=pg.mkPen("#a0a0a0", width=1, style=QtCore.Qt.PenStyle.DashLine))

    def reset_baseline(self) -> None:  # neue Messung: Rezept der vorigen gilt nicht
        super().reset_baseline()
        if not hasattr(self, "calc"):
            return
        self.calc, self.blank, self._raw, self.calc_info, self.calc_error = None, None, None, {}, ""
        if dialog := getattr(self, "_calc_dialog", None):
            dialog.reject()
            self._calc_dialog = None

    # ---- je Ansicht
    def load_reference(self, path: Path, name: str) -> tuple[np.ndarray, np.ndarray]:
        raise NotImplementedError

    def reference_names(self, path: Path) -> list[str]:
        return []

    def calc_blocked(self) -> str:
        return ""

    def calc_params(self, calc: dict) -> None:
        """Werte der Ansicht in das Rezept übernehmen (Fluoreszenz: λex)."""

    # ---- Rechnen
    def raw_data(self) -> tuple[np.ndarray, np.ndarray]:
        if self._raw is not None:
            return self._raw
        x, y = self.baseline_input()  # ohne Verrechnung: self.y bzw. der Stand vor der Basislinie
        return np.asarray(x, float).copy(), np.asarray(y, float).copy()

    def _reference(self, calc: dict, blank: Path | None) -> tuple[np.ndarray, np.ndarray] | None:
        sub = calc.get("sub")
        if not sub:
            return None
        if blank is None or not blank.is_file():
            raise ValueError(tr("Referenz nicht gefunden: {p}").format(p=blank.name if blank else "–"))
        try:
            return self.load_reference(blank, sub.get("spectrum", ""))
        except (OSError, ValueError) as e:
            raise ValueError(tr("Referenz nicht lesbar: {p}").format(p=f"{blank.name} ({tr(str(e))})")) from e

    def compute(self, calc: dict, blank: Path | None):
        """(x, y, info) aus dem unveränderten Spektrum; ValueError, wenn nicht rechenbar."""
        if reason := self.calc_blocked():
            raise ValueError(tr(reason))
        x, y = self.raw_data()
        return verrechnen.apply(x, y, calc, self._reference(calc, blank))

    def recompute(self) -> None:
        if not len(self.raw_data()[0]) or (self.calc is None and self._raw is None):
            return
        x, y = self.raw_data()
        self._raw = (x, y)
        self.calc_info, self.calc_error = {}, ""
        if self.calc:
            self.calc_params(self.calc)
            try:
                x, y, self.calc_info = self.compute(self.calc, self.blank)
            except ValueError as e:  # keine halb verrechneten Werte zeigen
                self.calc_error = tr(str(e))
        for attr in ("_peakfit", "_deconvolution"):
            if dialog := getattr(self, attr, None):
                dialog._clear_items()
                dialog.reject()
                setattr(self, attr, None)
        self.x, self.y = x.copy(), y.copy()
        self._baseline_raw = self.y.copy() if self.baseline_config else None
        self.baseline_changed()

    def set_calc(self, calc: dict | None, blank: Path | None = None, record: bool = True) -> None:
        """Rezept setzen (None = entfernen); ValueError, wenn es nicht rechenbar ist. Die Datei bleibt unverändert."""
        if calc:
            x, y, _ = self.compute(calc, blank)
            if self.baseline_config:
                baseline.estimate(x, y, **self.baseline_config)
        old = (copy.deepcopy(self.calc), self.blank)
        new = (copy.deepcopy(calc) or None, blank)

        def apply(state):
            self.calc, self.blank = copy.deepcopy(state[0]), state[1]
            self.recompute()

        apply(new)
        if blank:
            self._last_blank = blank
        if record:
            self.baseline_undo.push(lambda: apply(new), lambda: apply(old), "Verrechnung")

    def calc_state(self) -> dict:
        return {"calc": copy.deepcopy(self.calc), "blank": str(self.blank) if self.blank else None}

    def restore_calc(self, state: dict, blank: Path | None) -> None:
        calc = state.get("calc")  # fehlt in alten Sitzungen
        if calc is None and "calc" in state and self.calc and len(self.x):  # Rückgängig: Rezept wieder weg
            self.calc, self.blank = None, None
            self.recompute()
        if not isinstance(calc, dict) or not len(self.x):
            return
        self.calc = copy.deepcopy(calc)
        stored = state.get("blank")
        self.blank = blank or (Path(stored) if stored else None)  # fehlende Datei: Rezept behalten, nicht rechnen
        self.recompute()

    # ---- Anzeige
    def calc_lines(self) -> list[str]:
        """Rezept und Befunde als Sätze (Ansicht und Bericht); [] ohne Rezept."""
        if not self.calc:
            return []
        if self.calc_error:
            return [tr("Verrechnung NICHT angewendet, angezeigt ist das unveränderte Spektrum: {e}")
                    .format(e=self.calc_error)]
        lines = describe(self.calc, self.blank, self.calc_info, self.calc_kind)
        if self.baseline_config:
            lines.append(tr("Danach: Basislinie."))
        return lines

    def draw_calc(self) -> None:
        """Hinweistext, Kurve „vorher“ und gesättigte Bereiche; am Ende von ``analyse`` aufrufen."""
        for item in self._shade:
            self.plot.removeItem(item)
        self._shade = []
        applied = bool(self.calc) and not self.calc_error and self._raw is not None
        self._before.setData(*(self.plot_xy(*self._raw) if applied else ([], [])))
        unit = self.x_axis.currentData()
        for lo, hi in self.calc_info.get("saturated", []):
            ends = sorted(uvc.x_from_nm([lo, hi], unit))
            item = pg.LinearRegionItem(ends, movable=False, pen=pg.mkPen(None), brush=pg.mkBrush(220, 60, 60, 40))
            self.plot.addItem(item, ignoreBounds=True)
            self._shade.append(item)
        lines = self.calc_lines()
        self.calc_hint.setText("<br>".join(lines))

    def open_calc(self):
        x, _ = self.raw_data()
        if len(x) < 10:
            W.QMessageBox.information(self, tr("Verrechnen"), tr("Zuerst ein Spektrum laden."))
            return None
        self._calc_dialog = CalcDialog(self)
        self._calc_dialog.show()
        return self._calc_dialog


def describe(calc: dict, blank: Path | None, info: dict, kind: str) -> list[str]:
    unit = "cm⁻¹" if kind == "raman" else "nm"
    lines = []
    if sub := calc.get("sub"):
        name = blank.name if blank else "–"
        if sub.get("spectrum"):
            name += f" [{sub['spectrum']}]"
        lines.append(tr("Referenz abgezogen: Probe − {k} × {name}.").format(k=f"{sub['k']:.4g}", name=name))
        if window := sub.get("window"):
            lines.append(tr("Faktor vorgeschlagen aus {lo}–{hi} {u} (kleinste Quadrate).")
                         .format(lo=f"{window[0]:g}", hi=f"{window[1]:g}", u=unit))
        if info.get("cut"):
            lines.append(tr("Nur der gemeinsame Bereich {lo}–{hi} {u}; keine Extrapolation.")
                         .format(lo=f"{info['range'][0]:.0f}", hi=f"{info['range'][1]:.0f}", u=unit))
    if fit := info.get("scatter"):
        n = f"{fit['n']:.2f}" + ("" if fit["sn"] is None else f" ± {fit['sn']:.2f}")
        lines.append(tr("Streuuntergrund A = a·(λ/{l0})⁻ⁿ abgezogen: n = {n}, a = {a} ± {sa}, Anpassung {lo}–{hi} nm, "
                        "Restfehler (RMS) {r}.").format(l0=f"{fit['lam0']:.0f} nm", n=n, a=f"{fit['a']:.4f}",
                                                        sa=f"{fit['sa']:.4f}", lo=f"{fit['lo']:.0f}",
                                                        hi=f"{fit['hi']:.0f}", r=f"{fit['rms']:.4f}"))
        if fit["offset"]:
            lines.append(tr("Konstanter Versatz b = {b} ± {sb}.").format(b=f"{fit['b']:.4f}", sb=f"{fit['sb']:.4f}"))
        lines += [tr(SCATTER_WARNINGS[w]).format(n=f"{fit['n_free']:.2f}", m=f"{fit['n_other'] or 0:.1f}") for w in fit["warnings"]]
    if res := info.get("ife"):
        ife = calc["ife"]
        lines.append(tr("Innerer Filter korrigiert: F·10^((A_ex + A_em)/2), A_ex = {ex} bei λex = {lam} nm, A_em bis "
                        "{em} (UV/Vis: {uv}, {d} cm); gilt für 1-cm-Küvette, 90°-Geometrie und dieselbe Lösung.")
                     .format(ex=f"{res['a_ex']:.3f}", lam=f"{ife['lam_ex']:.0f}", em=f"{res['a_em']:.3f}",
                             uv=ife.get("uv", "–"), d=f"{ife.get('d', 1.0):g}"))
        if res["over"]:
            lines.append(tr("Warnung: A_ex + A_em bis {m} liegt über {g}; dort überschätzt die Korrektur die Verluste "
                            "(Probe verdünnen).").format(m=f"{res['max']:.2f}", g=f"{verrechnen.IFE_LIMIT:g}"))
        if res["negative"]:
            lines.append(tr("Negative Absorption (Grundlinienrauschen) wurde als 0 gerechnet."))
    if neg := info.get("negative"):
        lines.append(tr("Negative Werte nach dem Abzug: {n} Punkte, Minimum {m} bei {x} {u}.")
                     .format(n=neg[0], m=f"{neg[1]:.4g}", x=f"{neg[2]:.0f}", u=unit))
    if sat := info.get("saturated"):
        where = ", ".join(f"{lo:.0f}–{hi:.0f}" for lo, hi in sat[:4])
        lines.append(tr("Gesättigt (A > 3) bei {w} nm (rot): dort ist die Differenz nicht verlässlich.")
                     .format(w=where))
    return lines


SCATTER_WARNINGS = {
    "bound": "Warnung: freie Anpassung gibt n = {n}, außerhalb 0–4; der Untergrund ist so nicht als Streuung deutbar.",
    "short": "Warnung: Der Bereich ist zu kurz (λ_max/λ_min < 1,2), n und a sind kaum trennbar.",
    "fit": "Warnung: Die Anpassung weicht stärker ab als das Rauschen (Bande im Bereich?).",
    "unsure": "Warnung: n ist sehr unsicher (± > 0,3).",
    "model": "Warnung: n hängt davon ab, ob ein konstanter Versatz zugelassen wird (sonst n = {m}). Die angegebene "
             "Unsicherheit enthält das nicht.",
}


class CalcDialog(W.QDialog):
    def __init__(self, owner: CorrectionMixin) -> None:
        super().__init__(owner)
        self.owner = owner
        self.setWindowTitle(tr("Spektrum verrechnen"))
        self.resize(1100, 640)
        kind = owner.calc_kind
        calc = owner.calc or {}
        x, _ = owner.raw_data()
        lo, hi = float(x.min()), float(x.max())
        unit = " cm⁻¹" if kind == "raman" else " nm"

        def spin(value, decimals=1, mn=lo, mx=hi):
            s = W.QDoubleSpinBox(decimals=decimals, minimum=mn, maximum=mx, suffix=unit)
            s.setValue(value)
            return s

        def box(title, form, on):
            g = W.QGroupBox(tr(title))
            g.setCheckable(True)
            g.setChecked(on)
            g.setLayout(form)
            g.toggled.connect(lambda _: self.preview())
            return g

        left = W.QWidget()
        col = W.QVBoxLayout(left)

        sub = calc.get("sub") or {}
        self.path = (owner.blank if sub else None) or owner._last_blank
        self.file = W.QLabel()
        self.file.setWordWrap(True)
        self.spectrum = W.QComboBox()
        self.k = W.QDoubleSpinBox(decimals=4, minimum=-1000, maximum=1000, singleStep=0.01)
        self.k.setValue(sub.get("k", 1.0))
        self.slider = W.QSlider(QtCore.Qt.Orientation.Horizontal, minimum=0, maximum=2000)
        self.slider.setValue(int(round(self.k.value() * 1000)))
        self.slider.setToolTip(tr("Faktor 0 bis 2"))
        window = sub.get("window")
        self.window_used = window
        self.wlo, self.whi = spin((window or [lo, hi])[0]), spin((window or [lo, hi])[1])
        self.k_note = W.QLabel()
        self.k_note.setWordWrap(True)
        f = W.QFormLayout()
        f.addRow(ui.button(tr("Referenz wählen …"), self.choose))
        f.addRow(self.file)
        f.addRow(tr("Spektrum"), self.spectrum)
        f.addRow(tr("Faktor"), self.k)
        f.addRow(self.slider)
        f.addRow(tr("Bereich von"), self.wlo)
        f.addRow(tr("Bereich bis"), self.whi)
        f.addRow(ui.button(tr("Faktor aus diesem Bereich vorschlagen"), self.suggest))
        f.addRow(self.k_note)
        self.form = f
        self.sub = box("Referenz abziehen (Leerprobe, Lösungsmittel)", f, bool(sub))
        col.addWidget(self.sub)

        self.scatter = self.ife = None
        if kind == "uv":
            sc = calc.get("scatter") or {}
            self.slo = spin(sc.get("lo", hi - 0.25 * (hi - lo)))
            self.shi = spin(sc.get("hi", hi))
            self.offset = W.QCheckBox(tr("Konstanter Versatz"))
            self.offset.setChecked(bool(sc.get("offset")))
            g = W.QFormLayout()
            note = W.QLabel(tr("Bereich ohne Banden wählen; A = a·λ⁻ⁿ mit 0 ≤ n ≤ 4 (Rayleigh)."))
            note.setWordWrap(True)
            g.addRow(note)
            g.addRow(tr("Bereich von"), self.slo)
            g.addRow(tr("Bereich bis"), self.shi)
            g.addRow(self.offset)
            self.scatter = box("Streuuntergrund A = a·λ⁻ⁿ abziehen", g, bool(sc))
            col.addWidget(self.scatter)
            for w in (self.slo, self.shi):
                w.valueChanged.connect(lambda _: self.preview())
            self.offset.toggled.connect(lambda _: self.preview())
        if kind == "pl":
            self.stored_ife = calc.get("ife")
            g = W.QFormLayout()
            self.uv_note = W.QLabel()
            self.uv_note.setWordWrap(True)
            g.addRow(self.uv_note)
            self.same = W.QCheckBox(tr("Gleiche Lösung und Verdünnung"))
            self.same.setToolTip(tr("Die Absorption gehört zu genau der Lösung in der Fluoreszenzküvette"))
            self.same.setChecked(bool(self.stored_ife))
            self.same.toggled.connect(lambda _: self.preview())
            g.addRow(self.same)
            self.ife = box("Inneren Filter korrigieren (F·10^((A_ex + A_em)/2))", g, bool(self.stored_ife))
            col.addWidget(self.ife)
        col.addStretch()

        self.info = W.QLabel()
        self.info.setWordWrap(True)
        self.info.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        self.plot = pg.PlotWidget()
        self.plot.setBackground(None)
        self.plot.addLegend()
        self.plot.setLabel("bottom", tr("ν̃ / cm⁻¹" if kind == "raman" else "λ / nm"))
        self.before = self.plot.plot([], [], pen=pg.mkPen("#a0a0a0", width=1), name=tr("vorher"))
        self.ref_curve = self.plot.plot([], [], pen=pg.mkPen("#d9822b", width=1), name=tr("Referenz × Faktor"))
        self.fit_curve = self.plot.plot([], [], pen=pg.mkPen("#2a9d5c", width=1, style=QtCore.Qt.PenStyle.DashLine),
                                        name=tr("Streuanpassung"))
        self.after = self.plot.plot([], [], pen=pg.mkPen("#2f6fbf", width=1.6), name=tr("nachher"))
        self._shade: list = []

        scroll = W.QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(left)
        scroll.setMinimumWidth(340)
        right = W.QVBoxLayout()
        right.addWidget(self.plot, 1)
        info_scroll = W.QScrollArea()
        info_scroll.setWidgetResizable(True)
        info_scroll.setWidget(self.info)
        info_scroll.setMaximumHeight(170)
        right.addWidget(info_scroll)
        top = W.QHBoxLayout()
        top.addWidget(scroll)
        top.addLayout(right, 1)
        buttons = W.QHBoxLayout()
        buttons.addStretch()
        for label, fn in (("Anwenden", self.apply), ("Verrechnung entfernen", self.remove), ("Abbrechen", self.reject)):
            buttons.addWidget(ui.button(tr(label), fn, primary=label == "Anwenden"))
        lay = W.QVBoxLayout(self)
        lay.addLayout(top, 1)
        lay.addLayout(buttons)

        self.k.valueChanged.connect(self._k_changed)
        self.slider.valueChanged.connect(lambda v: self.k.setValue(v / 1000))
        for w in (self.wlo, self.whi):
            w.valueChanged.connect(lambda _: self.preview())
        self.spectrum.currentIndexChanged.connect(lambda _: self.preview())
        self._set_file(self.path, sub.get("spectrum", ""))

    def _k_changed(self, value: float) -> None:
        self.window_used = None  # von Hand geändert: nicht mehr der Vorschlag
        self.k_note.setText("")
        self.slider.blockSignals(True)
        self.slider.setValue(int(round(value * 1000)))
        self.slider.blockSignals(False)
        self.preview()

    def _set_file(self, path: Path | None, name: str = "") -> None:
        self.path = path
        self.file.setText(ui.breakable(path.name) if path else tr("Keine Referenz gewählt."))
        names = []
        if path and path.is_file():
            try:
                names = self.owner.reference_names(path)
            except (OSError, ValueError):
                names = []
        self.spectrum.blockSignals(True)
        self.spectrum.clear()
        self.spectrum.addItems(names)
        if name in names:
            self.spectrum.setCurrentText(name)
        self.spectrum.blockSignals(False)
        self.form.setRowVisible(self.spectrum, len(names) > 1)
        self.preview()

    def choose(self) -> None:
        start = str(self.path.parent) if self.path else str(ui.settings().value("last_dir", ""))
        f, _ = W.QFileDialog.getOpenFileName(self, tr("Referenz wählen"), start, self.owner.BLANK_FILTER)
        if f:
            self.sub.setChecked(True)
            self._set_file(Path(f))

    def suggest(self) -> None:
        window = sorted((self.wlo.value(), self.whi.value()))
        try:
            if not self.path:
                raise ValueError("Keine Referenz gewählt.")
            rx, ry = self.owner.load_reference(self.path, self.spectrum.currentText())
            x, y = self.owner.raw_data()
            k, se = verrechnen.suggest_factor(x, y, rx, ry, tuple(window))
        except (OSError, ValueError) as e:
            self.k_note.setText(tr(str(e)))
            return
        self.k.setValue(k)
        self.window_used = window
        self.k_note.setText(tr("Vorschlag k = {k} ± {se} (statistisch)").format(k=f"{k:.4f}", se=f"{se:.4f}"))

    def calc(self) -> dict:
        out: dict = {}
        if self.sub.isChecked():
            if not self.path:
                raise ValueError("Keine Referenz gewählt.")
            out["sub"] = {"k": float(self.k.value()), "window": self.window_used,
                          "spectrum": self.spectrum.currentText(), "flag_saturation": self.owner.calc_kind == "uv"}
        if self.scatter is not None and self.scatter.isChecked():
            out["scatter"] = {"lo": self.slo.value(), "hi": self.shi.value(), "offset": self.offset.isChecked()}
        if self.ife is not None and self.ife.isChecked():
            if not self.same.isChecked():
                raise ValueError("Bitte bestätigen, dass Absorption und Emission von derselben Lösung stammen.")
            out["ife"] = self.owner.ife_recipe(self.stored_ife)
        return out

    def _uv_note(self) -> None:
        if self.ife is None:
            return
        try:
            ife = self.owner.ife_recipe(self.stored_ife)
        except ValueError as e:
            self.uv_note.setText(tr(str(e)))
            return
        a_ex = float(np.interp(ife["lam_ex"], ife["x"], ife["y"]) / ife["d"])
        text = tr("Absorption aus „{uv}“ ({d} cm, auf 1 cm umgerechnet). Voraussetzung: 1-cm-Küvette, 90°-Geometrie, "
                  "dieselbe Lösung.").format(uv=ife["uv"], d=f"{ife['d']:g}")
        if ife["lam_ex"] > 0:
            text += " " + tr("A(λex) = {a}.").format(a=f"{a_ex:.4f}")
            entered = self.owner.a.value()
            if entered and abs(entered - a_ex) > 0.05 * max(entered, a_ex):
                text += " " + tr("Warnung: Das Feld A(λex) nennt {b}; andere Verdünnung oder anderes Spektrum?").format(
                    b=f"{entered:.4f}")
        self.uv_note.setText(text)

    def preview(self) -> bool:
        if not hasattr(self, "after"):
            return False
        self._uv_note()
        for item in self._shade:
            self.plot.removeItem(item)
        self._shade = []
        x, y = self.owner.raw_data()
        self.before.setData(x, y)
        self.after.setData([], [])
        self.ref_curve.setData([], [])
        self.fit_curve.setData([], [])
        try:
            calc = self.calc()
            nx, ny, info = self.owner.compute(calc, self.path)
        except (OSError, ValueError) as e:
            self.info.setText(tr(str(e)))
            return False
        self.after.setData(nx, ny)
        if "sub" in calc:
            rx, ry = self.owner.load_reference(self.path, calc["sub"]["spectrum"])
            self.ref_curve.setData(rx, calc["sub"]["k"] * np.asarray(ry, float))
        if fit := info.get("scatter"):
            self.fit_curve.setData(nx, verrechnen.scatter_curve(nx, fit))
            span = pg.LinearRegionItem((fit["lo"], fit["hi"]), movable=False, pen=pg.mkPen(None), brush=pg.mkBrush(40, 160, 90, 30))
            self.plot.addItem(span, ignoreBounds=True)
            self._shade.append(span)
        for lo, hi in info.get("saturated", []):
            span = pg.LinearRegionItem((lo, hi), movable=False, pen=pg.mkPen(None), brush=pg.mkBrush(220, 60, 60, 40))
            self.plot.addItem(span, ignoreBounds=True)
            self._shade.append(span)
        lines = describe(calc, self.path, info, self.owner.calc_kind)
        if "scatter" in calc:
            lines.insert(0, self._shift_line(calc, nx, ny))
        if self.owner.baseline_config:
            lines.append(tr("Die Basislinie wird danach angewendet."))
        self.info.setText("<br>".join(lines))
        return True

    def _shift_line(self, calc: dict, x: np.ndarray, y: np.ndarray) -> str:
        """λmax und Bandkante (Wendetangente) ohne und mit Streuabzug."""
        def read(xs, ys):
            bands = uvc.bands(xs, ys, self.owner.lo.value(), self.owner.rel.value())
            gap = uvc.band_gap(xs, ys, bands[-1].nm) if bands else None
            return (", ".join(f"{b.nm:.0f}" for b in bands) or "–") + " nm", f"{uvc.HC_EV_NM / gap:.0f} nm" if gap else "–"

        bx, by, _ = self.owner.compute({k: v for k, v in calc.items() if k != "scatter"}, self.path)
        (m0, e0), (m1, e1) = read(bx, by), read(x, y)
        return tr("<b>λmax</b> {a} → {b} · <b>Bandkante</b> {c} → {d}").format(a=m0, b=m1, c=e0, d=e1)

    def apply(self) -> None:
        if not self.preview():
            return
        calc = self.calc()
        try:
            self.owner.set_calc(calc or None, self.path if "sub" in calc else None)
        except ValueError as e:
            self.info.setText(tr(str(e)))
            return
        self.accept()

    def remove(self) -> None:
        if self.owner.calc:
            self.owner.set_calc(None)
        self.accept()
