"""Oberfläche zu „Auswerten wie zuletzt“ (Z1): „Wie bei der vorigen Probe“, das Fenster „Vorlagen …“ und die
Vorgabe für neue Dateien. Gerechnet und abgelegt wird in ``vorlagen.py``."""
from __future__ import annotations

import contextlib
import copy

import numpy as np
from PySide6 import QtCore, QtWidgets as W

from . import session, ui, vorlagen
from .i18n import tr, translate_tree

_ANALYSE_IR = ("prom", "baseline", "atr", "baseline_config", "analysed")


def _method(index: int) -> str | None:
    return session.KEYS.get(index)


# ------------------------------------------------------------------ Was die Datei hergibt

def _extent(view, method: str) -> tuple[float, float] | None:
    """Datenbereich in der Einheit, in der die Bereiche der Methode stehen."""
    if method in ("ir", "uv", "pl", "raman", "xrd"):
        x = view.baseline_input()[0]
    elif method in ("chrom", "decay"):
        x = view.t
    elif method == "cd":
        x = view.x
    elif method == "ms":
        x = view.run.rt if view.run is not None else []  # Sekunden wie die Bereiche im Chromatogramm
    else:
        return None
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return (float(x.min()), float(x.max())) if len(x) else None


def _items(combo, data: bool = True) -> list:
    return [combo.itemData(i) if data else combo.itemText(i) for i in range(combo.count())
            if combo.model().index(i, 0).flags() & QtCore.Qt.ItemFlag.ItemIsEnabled]


def _choices(view, method: str) -> dict:
    out = {k: _items(getattr(view, k)) for k in ("x_axis", "y_axis") if hasattr(view, k)}
    if method == "chrom":
        out["channel"] = _items(view.channel, False)
    elif method == "cv":
        out["cycle"] = list(range(view.cycle.minimum(), view.cycle.maximum() + 1))
        out["convention"] = _items(view.convention)
    elif method == "xrd":
        out["anode"] = _items(view.anode, False)
    elif method == "dls":
        out |= {"basis": _items(view.basis), "fit": _items(view.fit), "view": _items(view.mode)}
    return out


def _file_values(view, method: str) -> dict:
    """Messparameter, die die geöffnete Datei selbst nennt (mit denselben Lesern wie beim Öffnen)."""
    if method == "raman":
        from .raman import core

        return {"laser": lam} if (lam := core.file_laser(view.path)) else {}
    if method == "xrd":
        from .xrd import core

        info = core.read(view.path, core.ANODES[view.anode.currentText()], view.spectrum or None)[2]
        return {"anode": info["anode"]} if info.get("anode") else {}
    if method == "decay":
        from .decay import core
    elif method == "cd":
        from .cd import core
    else:
        return {}
    return {"unit": unit} if (unit := core.file_unit(view.path)) else {}


# ------------------------------------------------------------------ Anwenden

@contextlib.contextmanager
def _step(window, index: int, text: str):
    """Alles darin ist genau ein Rückgängig-Schritt."""
    rec = window.history.recorders[str(index)]
    rec.stack.frozen = True
    try:
        yield rec
    finally:
        rec.stack.frozen = False
    rec.commit(text)


def _apply_view(window, index: int, settings: dict, text: str) -> list[str]:
    method, view = _method(index), window.views[index]
    if not view.path:
        return [tr("In diesem Reiter ist keine Datei geöffnet.")]
    state = view.state()
    # 2θ aus d bzw. Q ohne λ im Kopf: eine andere Anode müsste die Werte neu umrechnen, das geht nur von Hand
    fixed = []
    if method == "xrd" and view._lam_assumed and settings.get("anode") not in (None, state["anode"]):
        settings = {k: v for k, v in settings.items() if k != "anode"}
        fixed = [tr("Anode: 2θ wurde aus d bzw. Q berechnet, bitte von Hand wählen.")]
    new, problems = vorlagen.merge(method, state, settings, _extent(view, method), _choices(view, method),
                                   _file_values(view, method))
    problems = fixed + problems
    if new == state:
        return problems
    res = None
    if method == "ir" and view.res is not None:
        if any(new.get(k) != state.get(k) for k in _ANALYSE_IR):
            new["peaks"] = None  # neu rechnen, die Bandenauswahl gehörte zu den alten Einstellungen
        else:
            res = copy.deepcopy(view.res)
    old = copy.deepcopy(state), copy.deepcopy(view.res) if method == "ir" else None
    with _step(window, index, text) as rec:
        try:
            rec._put((new, res))
        except Exception as exc:  # unbrauchbarer Wert aus einer Vorlagendatei: alles zurück
            rec._put(old)
            problems.append(tr("Vorlage nicht angewendet: {e}").format(e=exc))
    return problems


def _apply_nmr(window, settings: dict, text: str, datasets: list) -> list[str]:
    from .nmr import core

    v = window.views[0]
    problems = []
    with _step(window, 0, text):
        for ds in datasets:
            spec = ds.spec
            name = f"{spec.path.parent.name}/{spec.path.name}"
            proc = settings.get("proc")
            if isinstance(proc, dict):
                proc = {k: proc[k] for k in ("WDW", "GB", "SSB", "SI") if k in proc}
                lb = settings.get("lb")
                if not (spec.from_fid and spec.lb == lb and all(spec.proc.get(k) == x for k, x in proc.items())):
                    try:
                        if spec.derived or spec.series is not None:
                            raise ValueError(tr("keine FID"))
                        new = core.load(spec.path, from_fid=True, lb=lb, proc=proc)
                        if not (np.isfinite(new.real).all() and np.any(new.real)):
                            raise ValueError(tr("Die FID enthält keine verwertbaren Daten."))
                        base = core.load(spec.path, from_fid=spec.from_fid, lb=spec.lb, proc=spec.proc)
                        new.ppm = new.ppm + (spec.ppm[0] - base.ppm[0])  # Referenzierung bleibt
                        new.baseline = spec.baseline
                        new.update()
                        ds.spec = spec = new
                        v._reintegrate(ds, rescale=True)
                        for p in ds.peaks:
                            p.height = float(np.interp(p.ppm, new.ppm[::-1], new.real[::-1]))
                    except Exception as exc:
                        problems.append(tr("{n}: Verarbeitung nicht übertragen: {e}").format(n=name, e=exc))
            baseline = settings.get("baseline")
            if isinstance(baseline, bool) and baseline != spec.baseline:
                spec = copy.copy(spec)
                spec.baseline = baseline
                spec.update()
                ds.spec = spec
                v._reintegrate(ds)
            if regions := settings.get("integrals"):
                keep, lost = vorlagen.regions_inside(regions, (float(spec.ppm.min()), float(spec.ppm.max())))
                problems += [f"{name}: {x}" for x in lost]
                if keep:
                    ds.integrals = [[lo, hi, core.signal_integral(spec, lo, hi)] for lo, hi in keep]
                    ds.int_ref = ds.calibrated or core.proton_unit([r[2] for r in ds.integrals],
                                                                   v.total_h.value() or None)
        if v.ds:
            v._select(v.list.currentRow())  # Drehfelder und Plot nachführen
            v.redraw(keep=True)
    return problems


def _marked(v) -> list:
    """Markierte 1D-Spektren, sonst das angezeigte."""
    from .nmr.view import Dataset

    rows = sorted(i.row() for i in v.list.selectedIndexes())
    found = [v.sets[r] for r in rows if isinstance(v.sets[r], Dataset)]
    return found or ([v.ds] if v.ds else [])


def apply(window, index: int, settings: dict, text: str = "Vorlage angewendet") -> list[str]:
    """Einstellungen auf den Reiter (NMR: die markierten Spektren) übertragen; gibt Meldungen zurück."""
    window.history.commit()
    if index == 0:
        targets = _marked(window.views[0])
        return _apply_nmr(window, settings, text, targets) if targets else [tr("In diesem Reiter ist keine Datei "
                                                                               "geöffnet.")]
    return _apply_view(window, index, settings, text)


def current(window, index: int) -> dict | None:
    """Einstellungen des Reiters (NMR: des angezeigten Spektrums); None ohne Datei."""
    view = window.views[index]
    if index == 0:
        return vorlagen.extract_nmr(view.ds.spec, view.ds.integrals) if view.ds else None
    return vorlagen.extract(_method(index), view.state()) if view.path else None


def _tell(window, problems: list[str], done: str) -> None:
    if problems:
        W.QMessageBox.information(window, tr("Vorlagen"), "\n".join(problems))
    else:
        window.statusBar().showMessage(done, 4000)


def wie_vorige(window) -> None:
    window.history.commit()
    index = window.tabs.currentIndex()
    method = _method(index)
    settings = None
    if method == "nmr":
        from .nmr.view import Dataset

        v = window.views[0]
        targets = _marked(v)
        if targets:
            first = v.sets.index(targets[0])
            source = next((d for d in reversed(v.sets[:first]) if isinstance(d, Dataset) and d not in targets), None)
            if source:
                settings = vorlagen.extract_nmr(source.spec, source.integrals)
    elif method:
        settings = getattr(window, "_vorlage_zuletzt", {}).get(method)
    if method is None:
        W.QMessageBox.information(window, tr("Vorlagen"), tr("In diesem Reiter gibt es nichts zu übertragen."))
    elif settings is None:
        W.QMessageBox.information(window, tr("Vorlagen"), tr("Noch keine vorige Probe in diesem Reiter."))
    else:
        _tell(window, apply(window, index, settings, "Wie bei der vorigen Probe"),
              tr("Einstellungen der vorigen Probe übernommen."))


# ------------------------------------------------------------------ neue Datei (aus dem Verlauf)

def neue_datei(window, index: int, before: tuple, after: tuple) -> None:
    """Im Reiter wurde eine andere Messung geladen: vorige Einstellungen merken, Vorgabe anwenden. Sitzungen setzen
    den Verlauf neu auf und kommen hier nicht vorbei."""
    method = _method(index)
    if method is None:
        return
    if method == "nmr":
        old = {id(row[0]) for row in before[2][1]}
        targets = [row[0] for row in after[2][1] if id(row[0]) not in old and not row[0].spec.derived]
        if not targets or (settings := vorlagen.default("nmr")) is None:
            return
        problems = _apply_nmr(window, settings, "Vorgabe angewendet", targets)
    else:
        was, now = before[2][0], after[2][0]
        if not now.get("path") or now.get("path") == was.get("path"):
            return
        if was.get("path"):
            if not hasattr(window, "_vorlage_zuletzt"):
                window._vorlage_zuletzt = {}
            window._vorlage_zuletzt[method] = vorlagen.extract(method, was)
        if (settings := vorlagen.default(method)) is None:
            return
        problems = _apply_view(window, index, settings, "Vorgabe angewendet")
    window.statusBar().showMessage(" · ".join(problems) or tr("Vorgabe angewendet."), 15000)


@contextlib.contextmanager
def ohne_vorgabe(window, index: int):
    """Öffnen mit eigenen Einstellungen (Messreihe): keine Vorgabe darüberlegen."""
    window.history.commit()
    rec = window.history.recorders[str(index)]
    hook, rec.changed = rec.changed, None
    try:
        yield
        window.history.commit()
    finally:
        rec.changed = hook


# ------------------------------------------------------------------ Fenster

_LABELS = {
    "lb": "Linienverbreiterung LB", "proc": "Verarbeitung", "baseline": "Basislinienkorrektur",
    "integrals": "Integralbereiche", "prom": "Banden-Schwelle", "atr": "ATR-Korrektur",
    "baseline_config": "Basislinie", "analysed": "Auswerten", "x_axis": "x-Achse", "y_axis": "y-Achse",
    "adduct": "Addukt", "method": "Methode", "elements": "Elemente", "tol": "Toleranz", "iso": "Isotopenmuster",
    "lc": "LC-Zeitbereiche", "lo": "Untere Grenze", "hi": "Obere Grenze", "rel": "Schwelle relativ",
    "d": "Schichtdicke", "gap_mode": "Tauc-Auswertung", "km": "Kubelka-Munk", "tauc_range": "Tauc-Bereich",
    "calc": "Streuanpassung", "t_from": "Zeit von (min)", "t_to": "Zeit bis (min)", "min_pct": "Mindestfläche (%)",
    "snr": "S/N mindestens", "t0": "Totzeit t0", "width_method": "Breitenmethode", "chiral": "Chiral",
    "channel": "Kanal", "normalize": "Normiert", "offset": "Versatz", "kind": "Messart", "rate": "Heizrate",
    "min_loss": "Mindeststufe (%)", "endo_up": "Endotherm nach oben", "exo": "Exo-Richtung", "anode": "Anode",
    "min_rel": "Mindestintensität (%)", "instr": "Gerätebreite", "k": "Scherrer-K", "raman": "Raman-Hilfe",
    "ref": "Referenzpotential", "ref_name": "Referenz", "convention": "Konvention", "area": "Elektrodenfläche",
    "cycle": "Zyklus", "unit": "Einheit", "n": "n", "model": "Modell",
    "multiplet": "Multipletts", "laser": "Laser", "base": "Basislinie abziehen", "width": "Basislinienbreite",
    "grow": "Moleküle vervollständigen", "h": "H-Atome", "labels": "Beschriftung", "minor": "Nebenlagen",
    "bond_width": "Bindungsdicke", "cell": "Elementarzelle", "hb": "H-Brücken", "poly": "Polyeder",
    "style": "Darstellung", "packing": "Packung", "t": "Temperatur (°C)", "eta": "Viskosität", "lam": "Wellenlänge",
    "theta": "Streuwinkel", "fit": "Anpassung", "view": "Ansicht", "basis": "Gewichtung", "cum": "Summenkurve",
    "err": "Fehlerbalken", "label": "Beschriftung",
}


def _describe(settings: dict) -> str:
    def text(value):
        if isinstance(value, float):
            return f"{value:g}"
        if isinstance(value, dict):
            return ", ".join(f"{k} {text(x)}" for k, x in value.items() if x not in (None, [], ""))
        if isinstance(value, list):
            return "; ".join(text(x) for x in value)
        return tr("ja") if value is True else tr("nein") if value is False else "–" if value is None else str(value)

    return "\n".join(f"{tr(_LABELS.get(k, k))}: {text(v)}" for k, v in settings.items())


class VorlagenDialog(W.QDialog):
    def __init__(self, window) -> None:
        super().__init__(window)
        self.window_ = window
        self.setWindowTitle(tr("Vorlagen"))
        self.resize(560, 420)
        lay = W.QVBoxLayout(self)
        self.method = W.QComboBox()
        for index, key in session.KEYS.items():
            self.method.addItem(window.tabs.tabText(index), index)
        lay.addWidget(self.method)
        mid = W.QHBoxLayout()
        self.list = W.QListWidget()
        mid.addWidget(self.list, 1)
        self.info = W.QPlainTextEdit(readOnly=True)
        mid.addWidget(self.info, 1)
        lay.addLayout(mid)
        self.standard = W.QCheckBox(tr("Als Vorgabe für neue Dateien"))
        lay.addWidget(self.standard)
        row = W.QHBoxLayout()
        self.save_button = ui.button("Aktuelle Einstellungen speichern …", self.save)
        self.rename_button = ui.button("Umbenennen …", self.rename)
        self.delete_button = ui.button("Löschen", self.delete)
        self.apply_button = ui.button("Anwenden", self.apply, primary=True)
        for b in (self.save_button, self.rename_button, self.delete_button, self.apply_button):
            row.addWidget(b)
        lay.addLayout(row)
        self.method.setCurrentIndex(max(0, self.method.findData(window.tabs.currentIndex())))
        self.method.currentIndexChanged.connect(lambda _: self.refresh())
        self.list.currentTextChanged.connect(lambda _: self._selected())
        self.standard.clicked.connect(self.set_default)
        self.refresh()
        translate_tree(self)

    def key(self) -> str:
        return session.KEYS[self.method.currentData()]

    def name(self) -> str | None:
        item = self.list.currentItem()
        return item.data(QtCore.Qt.ItemDataRole.UserRole) if item else None

    def refresh(self, select: str | None = None) -> None:
        data = vorlagen.load()
        default = data["vorgabe"].get(self.key())
        self.list.clear()
        for n in vorlagen.names(self.key()):
            item = W.QListWidgetItem(f"{n}  ({tr('Vorgabe')})" if n == default else n)
            item.setData(QtCore.Qt.ItemDataRole.UserRole, n)
            self.list.addItem(item)
            if n == select:
                self.list.setCurrentItem(item)
        if self.list.currentRow() < 0 and self.list.count():
            self.list.setCurrentRow(0)
        self._selected()

    def _selected(self) -> None:
        name, loaded = self.name(), current(self.window_, self.method.currentData()) is not None
        self.info.setPlainText(_describe(vorlagen.get(self.key(), name) or {}) if name else "")
        self.standard.setChecked(bool(name) and vorlagen.load()["vorgabe"].get(self.key()) == name)
        self.save_button.setEnabled(loaded)
        self.apply_button.setEnabled(bool(name) and loaded)
        for w in (self.rename_button, self.delete_button, self.standard):
            w.setEnabled(bool(name))

    def _change(self, fn, select: str | None = None) -> None:
        try:
            fn()
        except (ValueError, OSError) as exc:
            W.QMessageBox.warning(self, tr("Vorlagen"), str(exc))
        self.refresh(select)

    def _ask(self, text: str = "") -> str:
        name, ok = W.QInputDialog.getText(self, tr("Vorlagen"), tr("Name der Vorlage"), text=text)
        return name.strip() if ok else ""

    def save(self, _checked=False) -> None:
        settings = current(self.window_, self.method.currentData())
        if settings is None or not (name := self._ask()):
            return
        if vorlagen.get(self.key(), name) is not None and W.QMessageBox.question(
                self, tr("Vorlagen"), tr("Die Vorlage „{n}“ überschreiben?").format(n=name)
        ) != W.QMessageBox.StandardButton.Yes:
            return
        self._change(lambda: vorlagen.save(self.key(), name, settings), name)

    def rename(self, _checked=False) -> None:
        old = self.name()
        if old and (new := self._ask(old)):
            self._change(lambda: vorlagen.rename(self.key(), old, new), new)

    def delete(self, _checked=False) -> None:
        name = self.name()
        if name and W.QMessageBox.question(self, tr("Vorlagen"), tr("Die Vorlage „{n}“ löschen?").format(n=name)
                                           ) == W.QMessageBox.StandardButton.Yes:
            self._change(lambda: vorlagen.delete(self.key(), name))

    def set_default(self, on: bool) -> None:
        name = self.name()
        self._change(lambda: vorlagen.set_default(self.key(), name if on else None), name)

    def apply(self, _checked=False) -> None:
        settings = vorlagen.get(self.key(), self.name() or "")
        if settings is not None:
            _tell(self.window_, apply(self.window_, self.method.currentData(), settings),
                  tr("Vorlage angewendet."))


def dialog(window) -> None:
    window.history.commit()
    d = VorlagenDialog(window)
    d.exec()
    d.deleteLater()
