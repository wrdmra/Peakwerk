"""Vorlagen je Methode (Z1 „Auswerten wie zuletzt“), ohne Oberfläche: aus dem Zustand eines Reiters
(``state()`` wie in der Sitzung) NUR die Einstellungen ziehen, auf einen anderen Zustand übertragen, ablegen.

Positivliste: was hier nicht steht (Ergebnisse, Pfade, Namen, Einwaagen, Konzentrationen, Zuordnungen,
Strukturen, freie Texte), wird nie übertragen.
"""
from __future__ import annotations

import copy
import json
from pathlib import Path

from .i18n import tr

_AXES = ("x_axis", "y_axis")  # nur, wenn von Hand gewählt (axes_by_user); sonst gibt die Datei die Achsen vor
FIELDS = {
    "nmr": ("lb", "proc", "baseline", "integrals"),  # je Spektrum, siehe extract_nmr
    "ir": ("prom", "baseline", "atr", "baseline_config", "analysed", *_AXES),  # analysed: nur „auswerten“
    "ms": ("adduct", "method", "elements", "tol", "iso", "lc", *_AXES),
    "uv": ("lo", "rel", "d", "gap_mode", "km", "tauc_range", "baseline_config", "calc", *_AXES),
    "chrom": ("t_from", "t_to", "min_pct", "snr", "t0", "width_method", "chiral", "method", "channel", "normalize",
              "offset", *_AXES),
    "thermal": ("min_loss", "rel", "endo_up", "exo", *_AXES),
    "xrd": ("anode", "min_rel", "instr", "k", "tol", "baseline_config", *_AXES),
    "pl": ("lo", "rel", "raman", "baseline_config", "calc", *_AXES),
    "cv": ("rel", "offset", "convention", "area", "cycle", *_AXES),
    "decay": ("unit", "n", "model", "lo", "hi", *_AXES),
    "epr": ("rel", "multiplet", *_AXES),
    "raman": ("laser", "base", "width", "lo", "rel", "baseline_config", "calc", *_AXES),
    "cd": ("unit", "d", "lo", "rel", "y_axis"),
    "cif": ("grow", "h", "labels", "minor", "bond_width", "cell", "hb", "poly", "style", "packing"),
    "dls": ("t", "eta", "n", "lam", "theta", "fit", "view", "basis", "cum", "err", "label"),
}
# shortcut: Verrechnung nur die Streuanpassung (Bereich); Abzug, Referenz und Innerfilter hängen an Probe und Datei
# Nie übertragen: Größen, die je Messung neu sind (EPR-Frequenz, Heizrate, TGA/DSC-Art) oder aus den Daten der Probe
# stammen können (CV-Referenzpotential). Die folgenden beschreiben die Messung: nennt die Datei sie, gewinnt die Datei,
# sonst werden sie übertragen und das gemeldet. (Name, Einheit)
MEASURE = {
    "dls": {"t": ("Temperatur", "°C"), "eta": ("Viskosität", "mPa·s"), "n": ("Brechungsindex", ""),
            "lam": ("Wellenlänge", "nm"), "theta": ("Streuwinkel", "°")},
    "raman": {"laser": ("Laser", "nm")},
    "xrd": {"anode": ("Anode", ""), "instr": ("Gerätebreite", "°")},
    "decay": {"unit": ("Zeiteinheit", "")},
    "cd": {"unit": ("Einheit", ""), "d": ("Schichtdicke", "cm")},
    "uv": {"d": ("Schichtdicke", "cm")},
    "cv": {"offset": ("Offset zum Vakuum", "eV"), "area": ("Elektrodenfläche", "cm²")},
}


def extract(method: str, state: dict) -> dict:
    """Einstellungen aus ``state()``."""
    out = {}
    for key in FIELDS[method]:
        if key in _AXES and not state.get("axes_by_user"):
            continue
        if key not in state:
            continue
        value = state[key]
        if key in ("analysed", "channel") and not value:  # nicht ausgewertet, keine Spaltenwahl: nichts zu übertragen
            continue
        if key == "calc":
            value = {"scatter": value["scatter"]} if value and value.get("scatter") else None
        elif key == "lc":
            if not value:
                continue
            value = {k: value[k] for k in ("range", "ppm", "bg") if k in value}
        out[key] = copy.deepcopy(value)
    return out


def extract_nmr(spec, integrals) -> dict:
    """Einstellungen eines 1D-Spektrums: Verarbeitung (nur aus der FID), Basislinie, Integralbereiche."""
    out = {"baseline": bool(spec.baseline), "integrals": [[float(r[0]), float(r[1])] for r in integrals]}
    if spec.from_fid:
        out |= {"lb": spec.lb, "proc": copy.deepcopy(spec.proc)}
    return out


def _inside(a, b, extent) -> bool:
    if extent is None:
        return True
    lo, hi = extent
    slack = 1e-6 * max(abs(hi - lo), 1.0)
    return lo - slack <= min(a, b) and max(a, b) <= hi + slack


def regions_inside(regions, extent) -> tuple[list, list[str]]:
    """Bereiche innerhalb der Datei und je Bereich außerhalb eine Meldung."""
    keep, problems = [], []
    for a, b in regions:
        if _inside(a, b, extent):
            keep.append([a, b])
        else:
            problems.append(tr("Bereich {a:g}–{b:g} liegt außerhalb der Daten ({c:g}–{d:g}).")
                            .format(a=a, b=b, c=extent[0], d=extent[1]))
    return keep, problems


def _same_kind(a, b) -> bool:
    """Passt der Typ aus der Datei zum Feld des Reiters? (Vorlagendatei kann von Hand verändert sein.)"""
    number = lambda x: isinstance(x, (int, float)) and not isinstance(x, bool)  # noqa: E731
    if number(b):
        return number(a)
    if isinstance(b, (bool, str, list, dict)):
        return isinstance(a, type(b))
    return True  # None im Zustand: nichts zu vergleichen


def merge(method: str, state: dict, settings: dict, extent: tuple[float, float] | None = None,
          choices: dict | None = None, file: dict | None = None) -> tuple[dict, list[str]]:
    """``settings`` in eine Kopie von ``state`` übertragen. ``extent``: Datenbereich der Datei; ``choices``: je
    Schlüssel die hier wählbaren Werte; ``file``: Messparameter, die diese Datei selbst nennt. Was nicht passt, bleibt
    wie es ist und wird gemeldet; aus der Vorlage übernommene Messparameter stehen ebenfalls in den Meldungen."""
    new, problems, choices = copy.deepcopy(state), [], choices or {}
    skip, file, measure = set(), file or {}, MEASURE.get(method, {})

    def show(key, value):
        unit = measure[key][1]
        text = f"{value:g}" if isinstance(value, (int, float)) else str(value)
        return f"{text} {unit}".strip()

    def drop(field, message, **values):
        skip.add(field)
        problems.append(tr(message).format(**values))

    for key in FIELDS[method]:  # Positivliste gilt auch für Vorlagen aus der Datei
        if key not in settings:
            continue
        value = settings[key]
        if key in choices and value not in choices[key]:
            drop(key, "{key} = {value} gibt es bei dieser Datei nicht.", key=key, value=value)
        elif key not in ("calc", "tauc_range", "baseline_config", "lc", "channel") and not _same_kind(value, state.get(key)):
            drop(key, "{key}: Wert in der Vorlage ist unbrauchbar.", key=key)
    for key, value in file.items():
        if key not in measure or key not in settings:
            continue
        theirs = settings[key]
        same = (abs(float(theirs) - value) < 1e-6 if isinstance(value, float) and _same_kind(theirs, value)
                else theirs == value)
        skip.add(key)  # die Datei gilt
        if not same:
            problems.append(tr("{name}: Datei {a}, Vorlage {b} – Datei behalten").format(
                name=tr(measure[key][0]), a=show(key, value), b=show(key, theirs)))
            if method == "decay":
                skip.update(("lo", "hi"))  # Grenzen in einer anderen Einheit
    for key in FIELDS[method]:
        if key not in settings or key in skip:
            continue
        value = copy.deepcopy(settings[key])
        if key == "lo" and method in ("uv", "pl", "raman", "cd") and extent and value >= extent[1]:
            drop(key, "Untere Grenze {a:g} liegt außerhalb der Daten ({c:g}–{d:g}).", a=value, c=extent[0],
                 d=extent[1])
            continue
        if key in ("lo", "hi") and method == "decay" and not _inside(value, value, extent):
            drop(key, "Fitgrenze {a:g} liegt außerhalb der Daten ({c:g}–{d:g}).", a=value, c=extent[0], d=extent[1])
            continue
        if key == "t_from" and method == "chrom" and extent and value >= extent[1]:
            drop(key, "Zeitfenster ab {a:g} min liegt außerhalb der Daten.", a=value)
            continue
        if key == "t_to" and value and extent and value > extent[1] + 1e-3:
            drop(key, "Zeitfenster bis {a:g} min liegt außerhalb der Daten.", a=value)
            continue
        if key == "tauc_range" and value and extent and extent[0] > 0:
            if not _inside(*value, (1239.84198 / extent[1], 1239.84198 / extent[0])):
                drop(key, "Tauc-Bereich liegt außerhalb der Daten.")
                continue
        if key == "baseline_config" and value:
            if value.get("method") == "anchors":  # Stützpunkte sind Messwerte dieser Probe
                drop(key, "Basislinie mit Stützpunkten wird nicht übertragen (Punkte gehören zur Probe).")
                continue
            value["exclude"], lost = regions_inside(value.get("exclude") or [], extent)
            value["anchors"] = []
            problems += lost
        if key == "calc":
            scatter = (value or {}).get("scatter")
            if scatter and not _inside(scatter["lo"], scatter["hi"], extent):
                drop(key, "Streuanpassung {a:g}–{b:g} liegt außerhalb der Daten.", a=scatter["lo"], b=scatter["hi"])
                continue
            calc = {k: v for k, v in (state.get("calc") or {}).items() if k != "scatter"}
            value = calc | ({"scatter": scatter} if scatter else {}) or None
        if key == "lc":
            if not state.get("lc"):
                drop(key, "Zeitbereich: die Datei ist kein LC-MS-Lauf.")
                continue
            lc = dict(state["lc"])
            if "ppm" in value:
                lc["ppm"] = value["ppm"]
            for part in ("range", "bg"):
                if value.get(part) and not _inside(*value[part], extent):
                    problems.append(tr("Zeitbereich liegt außerhalb des Laufs."))
                elif part in value:
                    lc[part] = value[part]
            value = lc
        if key in measure and value != state.get(key):
            problems.append(tr("{name} aus Vorlage: {a}").format(name=tr(measure[key][0]), a=show(key, value)))
        new[key] = value
    if any(key in settings and key not in skip for key in _AXES):
        new["axes_by_user"] = True
    return new, problems


# ------------------------------------------------------------------ Ablage

def storage_path() -> Path:
    from PySide6.QtCore import QStandardPaths

    return Path(QStandardPaths.writableLocation(QStandardPaths.StandardLocation.AppLocalDataLocation)) / "vorlagen.json"


def _read() -> dict:
    """ValueError, wenn die Datei da, aber unbrauchbar ist."""
    try:
        data = json.loads(storage_path().read_text(encoding="utf-8"))
    except FileNotFoundError:
        return {"vorlagen": {}, "vorgabe": {}}
    except (OSError, ValueError) as exc:
        raise ValueError(str(exc)) from exc
    ok = (isinstance(data, dict) and isinstance(data.get("vorlagen"), dict) and isinstance(data.get("vorgabe"), dict)
          and all(isinstance(names, dict) and all(isinstance(v, dict) for v in names.values())
                  for names in data["vorlagen"].values()))
    if not ok:
        raise ValueError("unerwarteter Aufbau")
    return data


def load() -> dict:
    """Zum Lesen; eine kaputte Datei zählt als leer und bleibt unangetastet."""
    try:
        return _read()
    except ValueError:
        return {"vorlagen": {}, "vorgabe": {}}


def _change(edit) -> None:
    from . import fileio

    try:
        data = _read()
    except ValueError as exc:  # nie überschreiben, was wir nicht lesen können
        raise ValueError(tr("Die Vorlagendatei ist beschädigt und bleibt unverändert: {p}")
                         .format(p=storage_path())) from exc
    edit(data)
    storage_path().parent.mkdir(parents=True, exist_ok=True)
    fileio.write_text(storage_path(), json.dumps(data, indent=1, ensure_ascii=False))


def names(method: str) -> list[str]:
    return sorted(load()["vorlagen"].get(method) or {}, key=str.lower)


def get(method: str, name: str) -> dict | None:
    return (load()["vorlagen"].get(method) or {}).get(name)


def save(method: str, name: str, settings: dict) -> None:
    _change(lambda d: d["vorlagen"].setdefault(method, {}).__setitem__(name, settings))


def rename(method: str, old: str, new: str) -> None:
    def edit(d):
        own = d["vorlagen"][method]
        if new != old and new in own:
            raise ValueError(tr("Eine Vorlage mit diesem Namen gibt es schon."))
        own[new] = own.pop(old)
        if d["vorgabe"].get(method) == old:
            d["vorgabe"][method] = new

    _change(edit)


def delete(method: str, name: str) -> None:
    def edit(d):
        d["vorlagen"].get(method, {}).pop(name, None)
        if d["vorgabe"].get(method) == name:
            del d["vorgabe"][method]

    _change(edit)


def set_default(method: str, name: str | None) -> None:
    def edit(d):
        if name:
            d["vorgabe"][method] = name
        else:
            d["vorgabe"].pop(method, None)

    _change(edit)


def default(method: str) -> dict | None:
    data = load()
    name = data["vorgabe"].get(method)
    return (data["vorlagen"].get(method) or {}).get(name) if isinstance(name, str) else None


# ------------------------------------------------------------------ Messreihe

def to_series(method: str, settings: dict, own: dict) -> dict:
    """Die Schlüssel der Vorlage, die auch die Vorlage der Messreihe ``own`` kennt."""
    values = {k: v for k, v in settings.items() if k not in MEASURE.get(method, {})}  # die Reihe behält ihre eigenen
    if method == "raman" and "base" in values:
        values["use_base"] = values.pop("base")
    if method == "nmr":
        values = {}  # shortcut: die Reihe rechnet 1H ohne Bereiche und Verarbeitung; nachrüsten mit series._nmr
    return {k: copy.deepcopy(v) for k, v in values.items() if k in own and _same_kind(v, own[k])}
