"""Probenübersicht (Roadmap X3) ohne Oberfläche: eine Zeile je Probe, Kennwerte aller Methoden mit Mittelwert ±
Streuung und n. Gerechnet wird nichts neu: Werte, Schlüssel und Toleranzen kommen aus ``series``, die Statistik aus
``wiederholung``. Eine Probe ist eine Gruppe (vom Nutzer bestätigte Wiederholungen) oder eine einzelne Messprobe."""
from __future__ import annotations

import re
from pathlib import Path
from typing import NamedTuple

from . import series, spalten, vergleich, wiederholung
from .series import LABELS, tr

MISSING, PENDING, FAILED, OK = "nicht gemessen", "nicht ausgewertet", "nicht auswertbar", "ok"
# Kennwerte, die als Text nebeneinanderstehen (nicht gemittelt, nicht auftragbar)
def _ir_groups(r: dict) -> str:
    """Vorhandene Gruppen, dahinter die nicht entscheidbaren (ohne die, deren Fehlen das IR nie belegt)."""
    from .ir.status import BLIND

    text = ", ".join(tr(g) for g, _ in r["groups"]) or tr("keine")
    unsure = ", ".join(tr(g) for g in r.get("open", []) if g not in BLIND)
    return text + (f" ({tr('nicht entscheidbar')}: {unsure})" if unsure else "")


TEXT = {"ir:groups": ("IR: Gruppen", _ir_groups),
        "nmr:line": ("¹H-NMR: Experimentalzeile", lambda r: r["line"])}


class Cell(NamedTuple):
    state: str  # OK, MISSING, PENDING, FAILED
    text: str
    value: float | None = None  # Mittelwert, zum Sortieren, Filtern und Auftragen
    sd: float | None = None
    n: int = 0
    note: str = ""  # Grund, Kennzeichnungen, Einzelwerte (Tooltip)
    old: bool = False  # veraltet: Datei, Einstellung oder Programmstand haben sich geändert
    members: tuple = ()  # Messproben mit Datei dieser Methode (zum Öffnen)


def probes(ser: dict) -> list[tuple[str, list[dict]]]:
    out: dict[str, list[dict]] = {}
    for s in ser["samples"]:
        out.setdefault(s.get("group") or s["name"], []).append(s)
    return list(out.items())


def take_choices(ser: dict, compare: dict) -> None:
    """Segment, Übergang, Redoxpaar und Einwaage je Probe aus „Proben vergleichen“ übernehmen (gleiche Datei), damit
    Übersicht, Vergleich und Reiter dieselben Werte zeigen. Dateien, die nicht im Vergleich sind, bleiben unberührt."""
    chosen = {}
    for kind, method in (("tga", "thermal"), ("dsc", "thermal"), ("cv", "cv")):
        for entry in (compare.get(kind) or {}).get("samples") or []:
            if entry.get("path"):
                chosen[method, str(Path(entry["path"]))] = entry
    for s in ser["samples"]:
        for method in ("thermal", "cv"):
            path = s["files"].get(method)
            entry = chosen.get((method, str(Path(path)))) if path else None
            if entry is None:
                continue
            own = dict((s.get("template") or {}).get(method) or {})
            for key in ("segment", "pick", "mass"):
                if entry.get(key) in (None, 0.0) if key == "mass" else entry.get(key) is None:
                    if key != "mass":
                        own.pop(key, None)
                else:
                    own[key] = entry[key]
            if own:
                s.setdefault("template", {})[method] = own
            elif s.get("template"):
                s["template"].pop(method, None)


def _differently_chosen(m: str, what: str, members: list[dict]) -> bool:
    """Wie im Vergleich: verschieden gewähltes Segment bzw. Übergang/Redoxpaar wird nicht gemittelt."""
    if m not in ("thermal", "cv"):
        return False
    results = [s["results"][m] for s in members]
    kind = "cv" if m == "cv" else "dsc"
    found = vergleich.mixed_groups(kind, [{"group": "g", "on": True, **r} for r in results]).get("g", set())
    picked = m == "cv" or what.startswith("main_")
    return "segment" in found or (picked and "pick" in found)


def columns(ser: dict) -> list[tuple[str, str]]:
    """Alle wählbaren Kennwerte: Textangaben der ausgewerteten Methoden und die Kennwerte der Messreihe."""
    have = {m for s in ser["samples"] for m in s.get("results", {})}
    own = [("syn:" + f["name"], spalten.label(f)) for f in spalten.fields(ser)]
    return own + [(k, label) for k, (label, _) in TEXT.items() if k.split(":")[0] in have] + series.trend_keys(ser)


def chosen(ser: dict, cols: list[tuple[str, str]] | None = None) -> list[str]:
    """Gewählte Spalten; ohne Wahl alle Kennwerte ohne Lage (λmax, Bandlücke, DLS …) und die IR-Gruppen."""
    keys = [k for k, _ in (columns(ser) if cols is None else cols)]
    if ser.get("columns") is not None:
        return [k for k in ser["columns"] if k in keys]
    own = [k for k in keys if k.startswith("syn:")]
    keys = [k for k in keys if not k.startswith("syn:")]
    plain = [k for k in keys if "@" not in k and k != "nmr:line" and not re.match(r"dls:(mode|d10|d90)", k)
             and not re.match(r"dls:\w+_(vol|num)", k) and not k.startswith("xrd:main_")]
    return own + (plain or keys[:6])


def _reason(what: str, result: dict) -> str:
    """Warum zu einem ausgewerteten Ergebnis der Kennwert fehlt."""
    if what == "lmax_main":
        return "keine Bande oder Detektor gesättigt" if "bands" in result else "nicht bestimmbar"
    if what.startswith("tauc"):
        return "keine ansteigende Kante für die Tauc-Gerade"
    if what == "gap":
        return "keine Bandkante bestimmbar"
    if what in ("dep", "dem"):
        return "braucht Konzentration, Schichtdicke und Einheit"
    if what == "dh":
        return "braucht die Einwaage"
    if what in ("zavg", "pdi"):
        return "keine auswertbare Korrelationsfunktion in der Datei"
    return "kein Wert bestimmbar"


def table(ser: dict, keys: list[str], files: dict | None = None) -> list[tuple[str, list[Cell]]]:
    """(Probe, Zellen in der Reihenfolge ``keys``). ``files``: Zwischenspeicher für die Dateiprüfung."""
    files = {} if files is None else files
    samples = ser["samples"]
    index = {id(s): i for i, s in enumerate(samples)}
    values = {k: [v for _, v in series.trend(ser, k)] for k in keys if k not in TEXT and not k.startswith("syn:")}
    stale: dict[tuple[int, str], str] = {}
    out = []
    for name, members in probes(ser):
        cells = []
        for key in keys:
            m, what = key.split(":", 1)
            if m == "syn":
                text, value, sd, n, note = spalten.summary(spalten.field(ser, what), members)
                cells.append(Cell(OK if n else MISSING, text, value, sd, n, note, members=tuple(members)))
                continue
            what = what.partition("@")[0]
            has = [s for s in members if s["files"].get(m)]
            used = [s for s in has if not s.get("excluded")]
            if not has:
                cells.append(Cell(MISSING, tr(MISSING)))
                continue
            if not used:
                cells.append(Cell(MISSING, tr("ausgenommen"), members=tuple(has)))
                continue
            ready = [s for s in used if m in s.get("results", {})]
            if not ready:
                errors = [st for s in used if (st := s.get("status", {}).get(m)) not in (None, OK)]
                state = FAILED if errors else PENDING
                reason = "; ".join(dict.fromkeys(tr(e) for e in errors))
                cells.append(Cell(state, tr(state), note=reason, members=tuple(has)))
                continue
            notes = []
            old = False
            for s in ready:
                if (id(s), m) not in stale:
                    stale[id(s), m] = series.stale(ser, s, m, files)
                if why := stale[id(s), m]:
                    old = True
                    notes.append(f"{s['name']}: " + tr(why))
                if count := s["results"][m].get("of"):
                    notes.append(f"{s['name']}: " + tr(f"Datei mit {count} Messungen, ausgewertet ist die erste"))
            own = any(LABELS[m] in series.deviations(ser, s) for s in ready)
            if own:
                notes.append(tr("eigene Einstellung, weicht von der Reihe ab"))
            for s in used:
                if s not in ready:
                    st = s.get("status", {}).get(m)
                    notes.append(f"{s['name']}: " + tr(st or PENDING))
            mark = (" ⟳" if old else "")
            if key in TEXT:
                texts = list(dict.fromkeys(TEXT[key][1](s["results"][m]) for s in ready))
                cells.append(Cell(OK, " | ".join(texts) + mark, n=len(ready), note="\n".join(notes), old=old,
                                  members=tuple(has)))
                continue
            vals = [values[key][index[id(s)]] for s in ready]
            stat = wiederholung.stats(vals)
            if not stat.n:
                at = "@" in key
                reason = "kein Signal an dieser Lage" if at else _reason(what, ready[0]["results"][m])
                cells.append(Cell(FAILED, tr(FAILED) + mark, note="\n".join([tr(reason), *notes]), old=old,
                                  members=tuple(has)))
                continue
            if _differently_chosen(m, what, ready):
                cells.append(Cell(FAILED, tr(FAILED) + mark, note="\n".join(
                    [tr("Segment, Übergang oder Redoxpaar verschieden gewählt, keine Mittelwerte"), *notes]),
                    old=old, members=tuple(has)))
                continue
            fmt = series.TREND_FMT.get(what, ".4g")
            if wiederholung.outliers(vals):
                mark += " *"
                notes.append(tr("Ausreißer?"))
            if own:
                mark += " ◆"
            if stat.n > 1:
                notes.append(tr("Einzelwerte") + ": " + "; ".join(
                    f"{s['name']}: {format(v, fmt)}" for s, v in zip(ready, vals) if v is not None))
            if definition := _definition(m, what, ready):
                if len(definition) > 1:
                    mark += " ≠"
                    notes.append(tr("verschiedene Definitionen") + ": " + ", ".join(sorted(definition)))
            # ohne Streuung steht n nur dabei, wenn mehr als eine Messung einbezogen ist
            text = wiederholung.fmt(stat, fmt, count=len(used) > 1)
            cells.append(Cell(OK, text + mark, stat.mean, stat.sd, stat.n, "\n".join(notes), old, tuple(has)))
        out.append((name, cells))
    return out


def _definition(m: str, what: str, members: list[dict]) -> set[str]:
    """Angaben, ohne die ein Kennwert nicht vergleichbar ist: Strahlung (PXRD), Bezug (CV)."""
    key = {"xrd": "anode", "cv": "ref_name", "thermal": "seg_kind"}.get(m)
    if not key or (m == "xrd" and what in ("main_d", "size", "rel")) or (m == "cv" and what == "depeak"):
        return set()
    return {s["results"][m].get(key) or "–" for s in members}


def mixed_columns(ser: dict, keys: list[str]) -> dict[str, set[str]]:
    """Spalten, deren Definition zwischen den Proben wechselt: Kennzeichnung im Kopf, Warnung beim Auftragen."""
    out = {}
    for key in keys:
        m, what = key.split(":", 1)
        if m == "syn":
            continue
        found = _definition(m, what.partition("@")[0], [s for s in ser["samples"] if m in s.get("results", {})])
        if len(found) > 1:
            out[key] = found
    return out


def matches(cell: Cell | None, name: str, expression: str) -> bool:
    """Filter: „>5“, „<= 3“, „2..4“ auf den Wert; sonst Teilzeichenkette im Text (Probe ohne gewählte Spalte)."""
    text = expression.strip()
    if not text:
        return True
    if cell is None:
        return text.lower() in name.lower()
    num = r"\s*(-?\d+(?:[.,]\d+)?)\s*"
    value = lambda s: float(s.replace(",", "."))  # noqa: E731
    if found := re.fullmatch(num + r"\.\." + num, text):
        return cell.value is not None and value(found[1]) <= cell.value <= value(found[2])
    if found := re.fullmatch(r"(<=|>=|<|>|=)" + num, text):
        if cell.value is None:
            return False
        a, b = cell.value, value(found[2])
        return {"<": a < b, "<=": a <= b, ">": a > b, ">=": a >= b, "=": abs(a - b) < 1e-9}[found[1]]
    return text.lower() in cell.text.lower()


def pairs(ser: dict, kx: str, ky: str) -> tuple[list[tuple[str, Cell, Cell]], list[tuple[str, str]]]:
    """Proben mit beiden Werten und, mit Grund, die ohne."""
    points, missing = [], []
    labels = dict(columns(ser))

    def usable(k: str, c: Cell) -> bool:  # Textspalten sind Kategorien
        return c.value is not None or (is_category(ser, k) and c.state == OK)

    for name, (a, b) in table(ser, [kx, ky]):
        if usable(kx, a) and usable(ky, b):
            points.append((name, a, b))
        else:
            missing.append((name, "; ".join(f"{tr(labels.get(k, k))}: {c.text or tr('keine Angabe')}"
                                            for k, c in ((kx, a), (ky, b)) if not usable(k, c))))
    return points, missing


def is_category(ser: dict, key: str) -> bool:
    """Eigene Textspalte: wird als Kategorie aufgetragen."""
    f = spalten.field(ser, key[4:]) if key.startswith("syn:") else None
    return bool(f) and f["kind"] == spalten.TEXT


# ------------------------------------------------------------------ Füllen aus der Fundliste

_GENERIC = set("nmr dls ir ftir atr uv vis uvvis pl fluoreszenz xrd pxrd xrpd raman cd cv tga dsc sta hplc gc lc uplc "
               "ms epr cif lebensdauer lifetime decay tcspc "
               "chrom thermal daten data messdaten messungen raw spektren spectra".split())
_STRIP = _GENERIC - {"sta"}
SUPPORTED = set(series.METHODS) | {"tga", "dsc"}


class Proposal(NamedTuple):
    path: Path
    method: str
    probe: str
    note: str = ""


def _words(text: str) -> list[str]:
    return [w for w in re.split(r"[^a-zäöü0-9]+", text.lower()) if w]


RULES = ("folder", "first", "until", "regex")


def rule_name(path: Path, rule: str, arg, fallback: str) -> tuple[str, bool]:
    """Probenname nach der Namensregel des Nutzers; (Name, Regel hat gepasst). Zahlenordner (Bruker-Experimente)
    zählen nicht als Name. ``regex``: erste Klammer, sonst der ganze Treffer. ValueError bei ungültigem Muster."""
    stem = path.stem if not path.is_dir() else (path.parent.name if path.name.isdigit() else path.name)
    if rule == "first":
        name = stem[:max(int(arg), 1)]
    elif rule == "until":
        name = stem.split(arg)[0] if arg and arg in stem else ""
    elif rule == "regex":
        try:
            found = re.search(arg, stem) if arg else None
        except re.error as e:
            raise ValueError(f"Ungültiges Muster: {e}") from None
        name = (found[1] if found and found.re.groups else found[0]) if found else ""
    else:
        return fallback, True
    name = (name or "").strip(" _-")
    return (name, True) if name else (fallback, False)


def probe_name(root: Path, path: Path, is_experiment: bool = False) -> str:
    """Vorschlag aus Ordner und Dateiname: der tiefste Ordner unter dem Methodenordner (ohne Zahlenordner der
    Experimente), sonst der Dateiname ohne Methodenwörter."""
    try:
        parts = list(path.relative_to(root).parts)
    except ValueError:
        parts = [path.name]
    file = parts.pop() if not path.is_dir() or is_experiment else ""
    for part in reversed(parts):
        if part.isdigit():
            continue
        words = _words(part)
        if words and all(w in _GENERIC for w in words):
            break  # Methodenordner: darüber liegt keine Probe mehr
        return part
    if path.is_dir():
        return path.name if not path.name.isdigit() else path.parent.name
    stem = Path(file or path.name).stem
    kept = [t for t in re.split(r"([ _-]+)", stem) if t.lower() not in _STRIP]
    return "".join(kept).strip(" _-") or stem


def propose(root: Path, funde: list) -> tuple[list[Proposal], list[tuple[Path, str]]]:
    """``ordner.scan(root).funde`` → Vorschläge und was nicht übernommen wird (mit Grund)."""
    from .nmr import core

    root = Path(root)
    out, skipped = [], []
    for f in funde:
        method = {"tga": "thermal", "dsc": "thermal"}.get(f.method, f.method)
        if method not in series.METHODS:
            skipped.append((f.path, "Methode nicht in der Übersicht" if f.method else f.reason))
            continue
        path, note = f.path, "" if f.sure else f.reason
        if method == "nmr" and path.is_dir():
            h1 = [e for e in core.experiments(path) if not core.is_2d(e) and series._is_1h(e)]
            if not h1:
                skipped.append((path, "kein ¹H-Experiment"))
                continue
            if len(h1) > 1:
                note = tr(f"¹H-NMR: {len(h1)} Experimente, verwendet {h1[0].name}")
            path = h1[0]
        out.append(Proposal(path, method, probe_name(root, path, method == "nmr" and path.is_dir()), note))
    # „x (1)“, „x (2)“ derselben Methode: Vorschlag, sie derselben Probe zuzuordnen
    for method in {p.method for p in out}:
        idx = [i for i, p in enumerate(out) if p.method == method]
        for name, members in wiederholung.suggest([out[i].probe for i in idx]).items():
            for k in members:
                out[idx[k]] = out[idx[k]]._replace(probe=name)
    return sorted(out, key=lambda p: (p.probe.lower(), series.METHODS.index(p.method))), skipped


def assign(ser: dict, proposals: list[Proposal], repeat: bool = False) -> int:
    """Bestätigte Zuordnungen übernehmen. Zwei Dateien einer Methode an derselben Probe: mit ``repeat`` als
    Wiederholung in eine Gruppe, sonst als eigene Probe „Name (2)“. Schon zugeordnete Dateien bleiben unberührt."""
    series.fill(ser)
    known = {str(p) for s in ser["samples"] for p in s["files"].values()}
    added = 0
    for p in proposals:
        path, name = str(p.path), p.probe.strip()
        if path in known or not name:
            continue
        members = [s for s in ser["samples"] if (s.get("group") or s["name"]) == name]
        target = next((s for s in members if not s["files"].get(p.method)), None)
        if target is None:
            taken = {s["name"] for s in ser["samples"]} | {s.get("group") for s in ser["samples"]}
            new = name
            if members or new in taken:
                k = 2
                while f"{name} ({k})" in taken:
                    k += 1
                new = f"{name} ({k})"
            group = ""
            if members and repeat:
                group = name
                for s in members:
                    s["group"] = name
            elif members:  # eigene Probe: freie Stelle in einer früher angelegten „Name (k)“ zuerst
                target = next((s for s in ser["samples"] if re.fullmatch(re.escape(name) + r" \(\d+\)", s["name"])
                               and not s.get("group") and not s["files"].get(p.method)), None)
            if target is None:
                target = {"name": new, "files": {}, "excluded": False, "note": "", "status": {}, "results": {},
                          "stamp": {}, "temperature": None, "k": None, "group": group}
                ser["samples"].append(target)
        target["files"][p.method] = path
        if p.method == "nmr" and target.get("temperature") is None:
            target["temperature"] = series.temperature(path)
        if p.note:
            target["note"] = "; ".join(x for x in (target.get("note"), p.note) if x)
        known.add(path)
        added += 1
    return added
