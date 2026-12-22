"""Fenster „Liganden im NMR“: Signale zerlegen, Werte für die Belegung eintragen und ins Nanopartikel-Blatt
übernehmen (``window.blatt["nmr"]``, damit Teil der Sitzung und des Blatt-Berichts). Gerechnet wird in
``liganden`` (Zerlegung, Belegung) und ``partikel`` (Geometrie, Zeilen)."""

from __future__ import annotations

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets

from . import i18n, liganden, ui
from .i18n import tr, KeyComboBox
from .plot import make_plot

SOURCES = (("hand", "von Hand / µmol/L"), ("uv", "UV/Vis des Blatts × Faktor"), ("mass", "Kernmasse je Liter / g/L"))


def source_key(ds, n: dict) -> str | None:
    """Fingerabdruck der übernommenen Werte in diesem Spektrum; None, wenn ein Integralbereich fehlt."""
    values = []
    for region in (n["region_l"], n["region_s"]):
        hit = [v for lo, hi, v in ds.integrals if np.allclose((lo, hi), region, atol=1e-6)]
        if not hit:
            return None
        values.append(hit[0])
    return f"{ds.spec.nucleus} {len(ds.spec.real)} {values[0] / values[1]:.5g} {_region_sum(ds, n['region']):.5g}"


def _region_sum(ds, region) -> float:
    return float(ds.spec.real[ds.spec.window(*region)].sum())


def is_stale(window, n: dict) -> bool:
    """Kein geöffnetes 1D-Spektrum ergibt mehr die übernommenen Werte."""
    view = window.views[0]
    return not any(source_key(d, n) == n.get("key") for d in view.sets
                   if hasattr(d, "integrals") and hasattr(d, "spec"))


def show(window) -> "LigandDialog":
    dlg = getattr(window, "_liganden_dialog", None)
    if dlg is None:
        dlg = window._liganden_dialog = LigandDialog(window)
        i18n.translate_tree(dlg)
    dlg.show()
    dlg.raise_()
    return dlg


class LigandDialog(QtWidgets.QDialog):
    def __init__(self, window) -> None:
        super().__init__(window)
        self.window_ = window
        self.setWindowTitle(tr("Liganden im NMR"))
        self.setWindowFlag(QtCore.Qt.WindowType.WindowMaximizeButtonHint)
        self.resize(1100, 700)
        self.result: liganden.Split | None = None
        self.region: tuple[float, float] | None = None
        old = window.blatt.get("nmr") or {}

        self.narrow = QtWidgets.QSpinBox(minimum=1, maximum=6, value=old.get("narrow", 1))
        self.narrow.setToolTip(tr("Zahl der schmalen Linien im Bereich (freier Ligand, Multiplett); dazu kommt eine "
                                  "breite"))
        self.plot, vb = make_plot("δ / ppm")
        vb.invertX(True)
        self.text = QtWidgets.QLabel(tr("Im NMR-Reiter auf das Ligandensignal zoomen, dann zerlegen."))
        self.text.setWordWrap(True)
        self.text.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)

        def spin(value, decimals=2, top=1e6, suffix="", low=0.0):
            w = QtWidgets.QDoubleSpinBox(decimals=decimals, minimum=low, maximum=top, suffix=suffix)
            w.setValue(value)
            return w

        def number(value):
            return QtWidgets.QSpinBox(minimum=1, maximum=999, value=value)

        self.nr_l, self.h_l = number(old.get("nr_l", 1)), number(old.get("h_l", 2))
        self.nr_s, self.h_s = number(old.get("nr_s", 2)), number(old.get("h_s", 9))
        self.c_s = spin(old.get("c_s", 0.0), 3, suffix=" mmol/L")
        self.u_cs = spin(old.get("u_cs", 1.0), 1, 100, " %")
        self.u_i = spin(old.get("u_i", 3.0), 1, 100, " %")
        self.from_fit = QtWidgets.QCheckBox(tr("Gebundenen Anteil aus der Zerlegung"))
        self.from_fit.setChecked(old.get("from_fit", True))
        self.source = KeyComboBox()
        for key, text in SOURCES:
            self.source.addItem(text, key)
        self.source.setCurrentIndex(self.source.findData(old.get("c_source", "hand")))
        self.c_value = spin(old.get("c_value", 0.0), 4)
        self.u_c = spin(old.get("u_c", 10.0), 1, 100, " %")
        self.u_c.setToolTip(tr("Relative Unsicherheit der Teilchenkonzentration ohne den Durchmesser; 10 % ist eine "
                               "Annahme"))
        self.d_broad = spin(old.get("d_broad", 0.0), 3, 1000)
        self.u_broad = spin(old.get("u_broad", 0.0), 3, 1000)
        self.d_free = spin(old.get("d_free", 0.0), 3, 1000)
        self.u_free = spin(old.get("u_free", 0.0), 3, 1000)

        fit_form = QtWidgets.QFormLayout()
        fit_form.addRow("Schmale Linien", self.narrow)
        q = QtWidgets.QFormLayout()
        for label, w in (("Integral Nr. Ligand", self.nr_l), ("H im Ligandensignal", self.h_l),
                         ("Integral Nr. Standard", self.nr_s), ("H im Standardsignal", self.h_s),
                         ("c Standard", self.c_s), ("u(c Standard)", self.u_cs), ("u je Integral", self.u_i)):
            q.addRow(label, w)
        c = QtWidgets.QFormLayout()
        c.addRow("Quelle", self.source)
        c.addRow("Wert", self.c_value)
        c.addRow("u(Wert)", self.u_c)
        d = QtWidgets.QFormLayout()
        for label, w in (("D breit", self.d_broad), ("u(D breit)", self.u_broad), ("D frei", self.d_free),
                         ("u(D frei)", self.u_free)):
            d.addRow(label, w)
        side = ui.inspector(
            ui.Section("Zerlegung", ui.column(fit_form, ui.button("Sichtbaren Bereich zerlegen", self.decompose,
                                                                  primary=True), self.from_fit)),
            ui.Section("qNMR mit internem Standard", q),
            ui.Section("Teilchenkonzentration", ui.column(c, ui.muted(tr(
                "d, ρ und Material: aus dem Nanopartikel-Blatt")))),
            ui.Section("DOSY (10⁻¹⁰ m²/s, 0 = keine)", d),
            ui.Section("Übernehmen", ui.column(ui.button("Ins Nanopartikel-Blatt", self.take, primary=True),
                                               ui.button("Aus dem Blatt entfernen", self.remove))))
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(8, 6, 0, 0)
        lay.addWidget(ui.column(self.plot, self.text), 1)
        lay.addWidget(side)

    @property
    def ds(self):
        return self.window_.views[0].ds

    def _error(self, text: str) -> None:
        self.text.setText(tr(text))

    def decompose(self) -> None:
        ds = self.ds
        if ds is None:
            return self._error("Zuerst ein 1H-Spektrum im NMR-Reiter öffnen.")
        lo, hi = self.window_.views[0]._visible()
        spec = ds.spec
        self.result = r = liganden.split(spec.ppm, spec.real, lo, hi, self.narrow.value())
        self.region = (lo, hi)
        self.fitted = ds, _region_sum(ds, self.region)
        self.plot.clear()
        sl = spec.window(lo, hi)
        self.plot.plot(spec.ppm[sl], spec.real[sl], pen=pg.mkPen("#333333"))
        if r.x is not None:
            self.plot.plot(r.x, r.curve, pen=pg.mkPen("#e67e22", width=1.5))
            self.plot.plot(r.x, r.broad_curve + r.baseline_curve, pen=pg.mkPen("#2f6fb3", width=1.5))
            self.plot.plot(r.x, r.baseline_curve, pen=pg.mkPen("#999999", style=QtCore.Qt.PenStyle.DashLine))
        self.plot.getPlotItem().getViewBox().autoRange()
        lines = [liganden.split_text(r)]
        if r.ok:
            lines.append(self._dosy(r))
        self.text.setText("\n".join(lines))

    def _dosy(self, r) -> str:
        """Bei einer DOSY-Messung D beider Anteile aus derselben Zerlegung; sonst die eingetragenen Werte."""
        from .nmr import dosy

        spec = self.ds.spec
        if spec.series is not None and dosy.is_dosy(spec.path):
            try:  # shortcut: ohne Formkorrektur von Δ – für den Vergleich breit/frei hebt sie sich weg
                g, delta, big = dosy.parameters(spec.path)
                rows = [spec.phased(row) for row in spec.series]
                rows = [y - np.median(y) for y in rows]
                broad, free = liganden.diffusion(r, spec.ppm, rows, g, delta, big)
                for w, v in zip((self.d_broad, self.u_broad, self.d_free, self.u_free), (*broad, *free)):
                    w.setValue(v * 1e10)
            except ValueError as e:
                return tr(str(e))
        return self._dosy_text()

    def _dosy_text(self) -> str:
        pair = [(d.value() * 1e-10, u.value() * 1e-10) if d.value() else None
                for d, u in ((self.d_broad, self.u_broad), (self.d_free, self.u_free))]
        return liganden.dosy_note(*pair)

    def values(self) -> dict | str:
        """Zu übernehmende Werte oder eine Meldung, was fehlt."""
        ds = self.ds
        ints = ds.integrals if ds else []
        i, j = self.nr_l.value(), self.nr_s.value()
        if not (i <= len(ints) and j <= len(ints)) or i == j:
            return "Zwei verschiedene Integrale aus der Tabelle wählen (Nr. = Zeile)."
        if min(self.c_s.value(), self.c_value.value()) <= 0:
            return "Konzentration des Standards und Teilchenkonzentration eintragen."
        from_fit = self.from_fit.isChecked()
        if from_fit and self.result is None:
            return "Zuerst zerlegen oder den Haken beim gebundenen Anteil entfernen."
        if from_fit and (self.fitted[0] is not ds or self.fitted[1] != _region_sum(ds, self.region)):
            return "Die Zerlegung gehört zu einem anderen Spektrum oder Stand: neu zerlegen."
        lig, std = ints[i - 1], ints[j - 1]
        if lig[2] <= 0 or std[2] <= 0:
            return "Integrale müssen größer als 0 sein."
        n = {"nr_l": i, "nr_s": j, "h_l": self.h_l.value(), "h_s": self.h_s.value(), "i_l": lig[2], "i_s": std[2],
             "region_l": [lig[0], lig[1]], "region_s": [std[0], std[1]],
             "region": list(self.region if from_fit else (lig[0], lig[1])), "narrow": self.narrow.value(),
             "c_s": self.c_s.value(), "u_cs": self.u_cs.value(), "u_i": self.u_i.value(), "from_fit": from_fit,
             "c_source": self.source.currentData(), "c_value": self.c_value.value(), "u_c": self.u_c.value(),
             "d_broad": self.d_broad.value(), "u_broad": self.u_broad.value(), "d_free": self.d_free.value(),
             "u_free": self.u_free.value()}
        if from_fit:
            r = self.result
            n["f"], n["u_f"] = (r.f, r.u) if r.ok else (None, None)
            n["reason"] = "" if r.ok else r.reason
            if r.ok:
                n["note"] = " · ".join([*liganden.split_text(r).split("\n"), self._dosy_text()])
        n["key"] = source_key(ds, n)
        return n

    def take(self) -> bool:
        n = self.values()
        if isinstance(n, str):
            self._error(n)
            return False
        self.window_.blatt["nmr"] = n
        self._sheet()
        return True

    def remove(self) -> None:
        if self.window_.blatt.pop("nmr", None) is not None:
            self._sheet()

    def _sheet(self) -> None:
        self.window_.nanoparticle_sheet()
        self.window_._blatt_dialog.refresh()
