"""Auswertung speichern und laden (JSON, Endung .aprog): Verarbeitung, Referenz, Peaks, Integrale,
Multipletts, Literaturtext, 2D-Schwellen und -Peaks, IR-Einstellungen. Die Spektren selbst werden
beim Laden wieder aus den Bruker-Ordnern gelesen."""

from __future__ import annotations

import copy
import json
import re
import shutil
import stat
import tempfile
from dataclasses import asdict
from pathlib import Path

from . import fileio, series, vergleich
from .nmr import core, core2d, dosy, relax
from .nmr import literature as lit
from .nmr.view import Dataset
from .nmr.view2d import Dataset2D
from . import tabelle

VERSION = 1
METHODS = ((2, "ms", ()), (3, "uv", ("blank",)), (4, "chrom", ()), (5, "thermal", ()), (6, "xrd", ("ref",)),
           (7, "pl", ("ref", "ex", "blank")), (8, "cv", ()), (9, "decay", ("irf",)), (10, "epr", ()),
           (11, "raman", ("blank",)), (12, "cd", ()), (13, "cif", ()), (14, "dls", ()))
KEYS = {0: "nmr", 1: "ir", **{i: key for i, key, _ in METHODS}}  # Reiter → Schlüssel; NMR: gewählter Probenordner
ROLES = ("Probe", "Referenz", "unklar")


def suggest(path, name: str, batch: str = "") -> str:
    """Vorschlag beim Import: Probe, wenn Probenname und Charge als ganze Wörter in Datei- oder den zwei
    Ordnernamen darüber stehen, sonst unklar. Ohne Probenname wie bis 1.7 immer Probe."""
    words = lambda s: f" {' '.join(re.findall(r'[0-9a-z]+', s.lower()))} "  # noqa: E731  DM-7 ≠ DM-70
    if path is None or not words(name).strip():
        return "Probe"
    where = words(" ".join(Path(path).parts[-3:]))
    return "Probe" if all(words(x) in where for x in (name, batch) if words(x).strip()) else "unklar"


def temporary(path) -> bool:
    """Aus einem Archiv in den Temp-Ordner entpackt (WinRAR ``Rar$…``, 7-Zip ``7z…``, Explorer ``Temp1_….zip``):
    verschwindet beim Schließen des Archivs."""
    try:
        parts = Path(path).resolve().relative_to(Path(tempfile.gettempdir()).resolve()).parts[:-1]
    except (ValueError, OSError):
        return False
    return any(re.match(r"(?i)(rar\$|7z|temp\d+_.*\.zip$)", x) for x in parts)


def to_dict(window, base: Path) -> dict:
    nmr, diffs, where = [], [], {}  # where: id(Dataset) → Index in der gespeicherten nmr-Liste
    for d in window.views[0].sets:
        if isinstance(d, Dataset2D):
            s = d.spec
            nmr.append({"type": "2d", "path": str(s.path), "from_ser": s.from_ser, "sym": s.sym, "level": d.level,
                        "f1_0": float(s.f1[0]), "f2_0": float(s.f2[0]),
                        "peaks": [[p.f2, p.f1, p.height, p.volume] for p in d.peaks], "regions": d.regions})
        else:
            s = d.spec
            if s.derived:
                diffs.append(d)  # nur als Rezept (Quellen per Index), unten
                continue
            where[id(d)] = len(nmr)
            nmr.append({"type": "1d", "path": str(s.path), "from_fid": s.from_fid, "lb": s.lb, "proc": s.proc, "ph0": s.ph0,
                        "ph1": s.ph1, "baseline": s.baseline, "ppm0": float(s.ppm[0]),
                        "peaks": [[p.ppm, p.height] for p in d.peaks], "integrals": d.integrals,
                        "int_ref": d.int_ref, "mults": [asdict(m) for m in d.mults], "h_user": d.h_user,
                        "calibrated": d.calibrated, "lit_text": d.lit_text, "decon": [asdict(x) for x in d.decon]})
    # shortcut: Differenz aus einer Differenz oder ohne Rezept wird nicht gespeichert, bei Bedarf Rezept verketten
    nmr_diff = [{"a": where[id(d.diff[0])], "b": where[id(d.diff[1])], "k": d.diff[2],
                 "peaks": [[p.ppm, p.height] for p in d.peaks], "integrals": d.integrals, "int_ref": d.int_ref,
                 "mults": [asdict(m) for m in d.mults], "h_user": d.h_user, "calibrated": d.calibrated}
                for d in diffs if d.diff and id(d.diff[0]) in where and id(d.diff[1]) in where]
    ir = window.views[1]
    v = window.views[0]
    row = v.list.currentRow()  # Differenzen stehen nach dem Laden hinten: Zeile in dieser Reihenfolge merken
    stored = [d for d in v.sets if d not in diffs] + [d for d in diffs if d.diff and id(d.diff[0]) in where and id(d.diff[1]) in where]
    current = stored.index(v.sets[row]) if 0 <= row < len(v.sets) and v.sets[row] in stored else row
    qnmr ={k: sb.value() for k, sb in v.q.items()} | {"purity": v.q_purity.value()}
    data = {"version": VERSION, "nmr": nmr, "nmr_diff": nmr_diff, "current": current, "qnmr": qnmr,
            "smiles": v.smiles.text(), "sim_struct": v.sim_struct.isChecked(),
            "candidates": window.candidate_text,
            "candidate_choice": window.candidate_choice,
            "series": window.series,
            "vergleich": copy.deepcopy(window.vergleich),  # Kopie: Speichern schreibt die Pfade um
            "blatt": copy.deepcopy(window.blatt),  # Nanopartikel-Blatt
            "karte": copy.deepcopy(window.karte),  # Karte aus einer Reihe
            "publication": window.publication,
            "ir": ir.state(), "table_tools": window.table_tool_state(),
            "ms": window.views[2].state(), "uv": window.views[3].state(), "chrom": window.views[4].state(),
            "thermal": window.views[5].state(),
            "xrd": window.views[6].state(),
            "pl": window.views[7].state(),
            "cv": window.views[8].state(),
            "decay": window.views[9].state(),
            "epr": window.views[10].state(),
            "raman": window.views[11].state(),
            "cd": window.views[12].state(),
            "cif": window.views[13].state(),
            "dls": window.views[14].state(), "dc": window.views[15].state(), "mol": window.views[16].state(),
            "roles": {k: r for i, k in KEYS.items() if (r := window.decided(window.views[i]))},
            "sample": window.sample, "tab": window.tabs.currentIndex(), "base": str(base)}
    # Leseregeln der Tabellen mitspeichern; als Quelle in _sources wandern ihre Pfade mit Projektkopien mit
    data["tabellen"] = [{"path": st[k], "rez": rez} for st, k in _sources(data)
                        if st[k] and (rez := tabelle.REGELN.get(tabelle.key(st[k])))]
    return data


def save(window, path: Path) -> None:
    path = Path(path)
    data = to_dict(window, path.parent)
    root = path.parent.resolve()
    if (root / "Messdaten").is_dir():
        sources = list(_sources(data))
        if all(Path(st[k]).resolve().is_relative_to(root / "Messdaten") for st, k in sources):
            data.update(portable=True, base=".")
            for st, k in sources:
                st[k] = Path(st[k]).resolve().relative_to(root).as_posix()
    fileio.write_text(path, json.dumps(data, indent=1, ensure_ascii=False))


def _sources(data):
    """Alle Messpfade als (Behälter, Schlüssel); gemeinsam für Kopie, Pfadauflösung und Wiederherstellung."""
    for experiment in data["nmr"]:
        yield experiment, "path"
    for entry in data.get("tabellen") or []:
        if entry.get("path"):
            yield entry, "path"
    for key in ("path", "ref"):
        if (data.get("ir") or {}).get(key):
            yield data["ir"], key
    for _, method, extras in METHODS:
        for key in ("path", *extras):
            if (data.get(method) or {}).get(key):
                yield data[method], key
    for overlay in (data.get("chrom") or {}).get("overlays") or []:  # überlagerte Chromatogramme
        if overlay.get("path"):
            yield overlay, "path"
    for slot in ((data.get("blatt") or {}).get("slots") or {}).values():  # Nanopartikel-Blatt
        for key in ("path", "ref"):
            if slot.get(key):
                yield slot, key
    for f in (data.get("karte") or {}).get("files") or []:  # Karte aus einer Reihe
        if f.get("path"):
            yield f, "path"
    for entry in (data.get("vergleich") or {}).values():  # Proben vergleichen
        for s in entry.get("samples") or []:
            if s.get("path"):
                yield s, "path"
    cif = data.get("cif") or {}
    if cif.get("reflections"):
        yield cif, "reflections"
    runs = (cif.get("comparison") or {}).get("paths")
    if isinstance(runs, list):
        yield from ((runs, i) for i, p in enumerate(runs) if isinstance(p, str) and p)
    for s in (data.get("series") or {}).get("samples") or []:  # Messreihe (2.0): Dateien je Probe
        files = s.get("files") if isinstance(s, dict) else None
        if isinstance(files, dict):  # alle Methoden der Reihe (NMR, IR, HPLC/GC, UV, Thermo, PXRD)
            yield from ((files, m) for m, p in list(files.items()) if isinstance(p, str) and p)


def _reject_links(directory, names):
    for name in names:
        entry = Path(directory) / name
        info = entry.lstat()
        if stat.S_ISLNK(info.st_mode) or getattr(info, "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT:
            raise ValueError(f"Verknüpfung im Messordner: {entry}")
    return []


def project_overview(window) -> tuple[int, int, list[str]]:
    """Vor dem Kopieren: Anzahl vorhandener Quellen, Größe in Byte, fehlende Pfade wie gespeichert."""
    found, missing = set(), []
    for state, key in _sources(to_dict(window, Path("."))):
        p = Path(state[key])
        if p.exists():
            found.add(p.resolve())
        elif state[key] not in missing:
            missing.append(state[key])
    files = [f for p in found for f in ([p] if p.is_file() else p.rglob("*"))]
    return len(found), sum(f.stat().st_size for f in files if f.is_file()), missing


def _apply_choices(data, exclude, replace) -> None:
    """Fehlende Quellen neu zuordnen oder bewusst aus der Kopie nehmen."""
    for state, key in list(_sources(data)):
        if state[key] in replace:
            state[key] = str(replace[state[key]])
        elif state[key] in exclude:
            state[key] = None
    new_index, kept = {}, []
    for i, e in enumerate(data["nmr"]):
        if e["path"]:
            new_index[i] = len(kept)
            kept.append(e)
    data["nmr"] = kept
    data["nmr_diff"] = [dict(e, a=new_index[e["a"]], b=new_index[e["b"]]) for e in data.get("nmr_diff") or []
                        if e["a"] in new_index and e["b"] in new_index]  # Differenz ohne Quelle fällt weg
    cif = data.get("cif") or {}
    if cif and not cif.get("path"):  # ohne Struktur sind Reflexe und Vergleichsläufe wertlos
        cif.update(reflections=None, comparison={"paths": [], "selected": -1})
    cmp = cif.get("comparison") or {}
    old = cmp.get("paths")
    if isinstance(old, list) and None in old:
        sel = cmp.get("selected")
        cmp["paths"] = [p for p in old if p is not None]
        keep = type(sel) is int and 0 <= sel < len(old) and old[sel] is not None
        cmp["selected"] = sum(p is not None for p in old[:sel]) if keep else (0 if cmp["paths"] else -1)
        if isinstance(cmp.get("status"), list) and len(cmp["status"]) == len(old):  # wie paths, ohne Struktur
            cmp["status"] = [s for s, p in zip(cmp["status"], old) if p is not None]
        kept = [True] + [p is not None for p in old]  # Notizen und Markierung nach Laufnummer, 0 = Struktur
        notes, pref = cmp.get("notes"), cmp.get("preferred")
        if isinstance(notes, list) and len(notes) == len(kept):
            cmp["notes"] = [n for n, k in zip(notes, kept) if k]
        if type(pref) is int and 0 <= pref < len(kept):
            cmp["preferred"] = sum(kept[:pref]) if kept[pref] else None
            cmp["reason"] = cmp.get("reason", "") if kept[pref] else ""


def export_project(window, folder: Path, exclude=(), replace=None) -> Path:
    """Unabhängige Kopie. Gleicher Elternordner bedeutet bei NMR dieselbe Probe.
    ``exclude``/``replace``: gespeicherte Pfade, die wegfallen oder durch eine neue Datei ersetzt werden."""
    folder = folder.resolve()
    if folder.exists():
        raise FileExistsError(f"Bitte einen neuen Ordnernamen wählen. {folder} existiert bereits.")
    data = to_dict(window, Path("."))
    data["portable"] = True
    _apply_choices(data, set(exclude), dict(replace or {}))
    parents = {}
    with tempfile.TemporaryDirectory(dir=folder.parent) as tmp:
        root = Path(tmp)
        for state, key in _sources(data):
            src = Path(state[key]).resolve(strict=True)
            group = parents.setdefault(src.parent, len(parents) + 1)
            rel = Path("Messdaten") / str(group) / (src.parent.name or "Probe") / src.name
            dest = root / rel
            if not dest.exists():
                dest.parent.mkdir(parents=True, exist_ok=True)
                if src.is_dir():
                    if folder.is_relative_to(src) or not (src / "acqus").is_file():
                        raise ValueError(f"Ungeeigneter Messordner oder Ziel im Experiment: {src}")
                    shutil.copytree(src, dest, ignore=_reject_links)
                else:
                    shutil.copy2(src, dest)
                    partner = {".par": ".spc", ".spc": ".par", ".dsc": ".dta", ".dta": ".dsc"}.get(src.suffix.lower())
                    if partner:  # Bruker EPR: Parameter und Werte liegen in zwei Dateien
                        from .epr.core import _sibling
                        if other := _sibling(src, partner):
                            shutil.copy2(other, dest.parent / other.name)
            state[key] = rel.as_posix()
        (root / "Auswertung.aprog").write_text(json.dumps(data, indent=1, ensure_ascii=False), encoding="utf-8")
        root.rename(folder)
    return folder / "Auswertung.aprog"


def _find(p: str, old_base: str, new_base: Path) -> Path:
    """Pfad wie gespeichert; sonst relativ zum Speicherort (Ordner samt Auswertung verschoben)."""
    q = Path(p)
    if q.exists():
        return q
    try:
        return new_base / q.relative_to(old_base)
    except ValueError:
        return q


def _read(path: Path) -> dict:
    data = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(data, dict) or not isinstance(data.get("nmr"), list):
        raise ValueError("Keine gültige Peakwerk-Auswertung.")
    if data.get("version", VERSION) != VERSION:
        raise ValueError("Nicht unterstützte Version der Auswertung.")
    return data


def external_references(path: Path) -> list[str]:
    """Absolute Pfade in einer Projektkopie. Kopien bis 1.6.0 verwiesen so auf Reflexe und Vergleichsläufe."""
    try:
        data = _read(Path(path))
    except (OSError, ValueError):
        return []  # load() meldet den Fehler
    if not data.get("portable"):
        return []
    return list(dict.fromkeys(st[k] for st, k in _sources(data) if Path(st[k]).anchor))


def load(window, path: Path, exclude=(), replace=None) -> list[str]:
    """Lädt die Auswertung in ``window``; gibt Fehlermeldungen für nicht gefundene Experimente zurück.
    ``exclude``/``replace`` wie bei export_project, für externe Verweise einer Projektkopie."""
    path = Path(path)
    data = _read(path)
    notes = []
    if data.get("portable"):
        replace = {k: str(v) for k, v in (replace or {}).items()}
        _apply_choices(data, set(exclude), replace)
        root = path.parent.resolve()
        for state, key in _sources(data):
            if Path(state[key]).anchor:  # alte Kopie: Quelle blieb außerhalb, nicht still übernehmen
                if state[key] not in replace.values():
                    notes.append(f"{state[key]}: liegt außerhalb der Projektkopie")
                continue
            source = (root / state[key]).resolve()
            if not source.is_relative_to(root / "Messdaten"):
                raise ValueError("Messdaten liegen außerhalb des Projektordners.")
            state[key] = str(source)
        data["base"] = str(root)
    with window.session_views(int(data.get("tab", 0))):
        return notes + _restore(window, data, path)


def _restore(window, data: dict, path: Path) -> list[str]:
    old_base = data.get("base", str(path.parent))
    for state, key in _sources(data):  # verschobene Ordner: auch Reflexe und Vergleichsläufe wiederfinden
        state[key] = str(_find(state[key], old_base, path.parent))
    for entry in data.get("tabellen") or []:  # vor den Reitern: sie lesen ihre Dateien mit diesen Regeln
        if entry.get("path") and isinstance(entry.get("rez"), dict):
            tabelle.REGELN[tabelle.key(entry["path"])] = entry["rez"]
    v = window.views[0]
    errors = []
    made = []  # je gespeichertem nmr-Eintrag das Dataset (1D), sonst None; Quellen der Differenzen
    for e in data["nmr"]:
        made.append(None)
        p = _find(e["path"], old_base, path.parent)
        try:
            if e["type"] == "2d":
                s2 = core2d.load(p, from_ser=e["from_ser"])
                if e.get("sym"):
                    s2 = core2d.symmetrize(s2)
                s2.shift(e["f1_0"] - s2.f1[0], e["f2_0"] - s2.f2[0])
                d2 = Dataset2D(s2, level=e["level"], peaks=[core2d.CrossPeak(*x) for x in e["peaks"]],
                               regions=e.get("regions", []))
                v.add(d2)
            else:
                if core.is_nmr_jcamp(p):
                    s = core.read_jcamp(p)
                elif dosy.is_dosy(p):
                    s = dosy.load(p)
                elif relax.is_relaxation(p):
                    s = relax.load(p)
                else:
                    s = core.load(p, from_fid=e["from_fid"], lb=e.get("lb"), proc=e.get("proc"), phase=False)
                s.ph0, s.ph1, s.baseline = e["ph0"], e["ph1"], e["baseline"]
                s.update()
                s.ppm = s.ppm + (e["ppm0"] - s.ppm[0])
                d = Dataset(s, peaks=[core.Peak(*x) for x in e["peaks"]], integrals=e["integrals"],
                            int_ref=e["int_ref"], mults=[core.Multiplet(**m) for m in e["mults"]],
                            h_user=e["h_user"], calibrated=e.get("calibrated"), lit_text=e.get("lit_text", ""),
                            decon=[core.Line(**x) for x in e.get("decon", [])])
                if d.lit_text:
                    sigs = lit.parse(d.lit_text)
                    d.match = lit.match(s, sigs) if sigs else None
                v.add(d)
                made[-1] = d
        except Exception as ex:  # fehlende/verschobene Daten: Rest trotzdem laden
            errors.append(f"{p}: {ex}")
    for e in data.get("nmr_diff") or []:  # fehlt in Sitzungen bis 2.3
        try:
            a, b = made[e["a"]], made[e["b"]]
            if a is None or b is None:
                errors.append("Differenz weggelassen: Quellspektrum fehlt")
                continue
            spec, k = core.difference(a.spec, b.spec, e["k"])
            v.add(Dataset(spec, peaks=[core.Peak(*x) for x in e["peaks"]], integrals=e["integrals"],
                          int_ref=e["int_ref"], mults=[core.Multiplet(**m) for m in e["mults"]],
                          h_user=e["h_user"], calibrated=e.get("calibrated"), diff=(a, b, k)))
        except Exception as ex:
            errors.append(f"Differenz weggelassen: {ex}")
    if v.sets:
        v.list.setCurrentRow(min(max(data.get("current", 0), 0), len(v.sets) - 1))
    q = data.get("qnmr") or {}
    for k, sb in v.q.items():
        if k in q:
            sb.setValue(q[k])
    if "purity" in q:
        v.q_purity.setValue(q["purity"])
    v.smiles.setText(data.get("smiles", ""))
    v._sim_ok()
    v.sim_struct.setChecked(bool(data.get("sim_struct", False)) and v.sim_struct.isEnabled())
    v._struct()
    ir = data.get("ir") or {}
    iv = window.views[1]
    def found(state: dict, key: str = "path") -> Path | None:
        """Gespeicherten Pfad wiederfinden (auch nach Verschieben); fehlt er, Fehlermeldung statt Abbruch."""
        if not state.get(key):
            return None
        q = _find(state[key], old_base, path.parent)
        if q.exists():
            return q
        errors.append(f"{q}: nicht gefunden")
        return None

    p, ref = found(ir), found(ir, "ref")
    iv.restore(ir, p, ref)
    if p and not iv.path:
        errors.append(f"{p}: IR-Spektrum nicht lesbar")
    elif p and ir.get("analysed") and iv.res is None:
        errors.append(f"{p}: IR-Auswertung fehlgeschlagen")
    if ref and not iv.ref:
        errors.append(f"{ref}: IR-Referenz nicht lesbar")
    for i, key, extra in METHODS:
        st = data.get(key) or {}
        p = found(st)
        window.views[i].restore(st, p, *(found(st, k) for k in extra))
        if p and not window.views[i].path:
            errors.append(f"{p}: Messung nicht lesbar")
    window.views[15].restore(data.get("dc", {}))
    window.views[16].restore(data.get("mol") or {})  # fehlt bis 2.10
    window.restore_table_tools(data.get("table_tools") or {})
    roles = data.get("roles") if isinstance(data.get("roles"), dict) else {}  # fehlt in alten Sitzungen
    for i, k in KEYS.items():
        if roles.get(k) in ROLES:
            window.set_role(window.views[i], roles[k])
    window.sample = data.get("sample") if isinstance(data.get("sample"), dict) else {}
    window.candidate_text = str(data.get("candidates") or "")
    choice = data.get("candidate_choice")  # fehlt bis 1.11
    window.candidate_choice = {"use_2d": bool(choice.get("use_2d")),
                               "notes": {str(k): str(v) for k, v in (choice.get("notes") or {}).items()}
                               } if isinstance(choice, dict) and isinstance(choice.get("notes", {}), dict) else {}
    window.publication = data.get("publication") if isinstance(data.get("publication"), dict) else {}
    ser = data.get("series")  # fehlt bis 1.12
    window.series = ser if isinstance(ser, dict) and isinstance(ser.get("samples"), list) else series.new()
    window.series.setdefault("template", series.new()["template"])
    window.series.setdefault("reference", "")
    cmp = data.get("vergleich")  # fehlt bis 2.12
    window.vergleich = {}
    for method, entry in (cmp if isinstance(cmp, dict) else {}).items():
        if method not in vergleich.METHODS or not isinstance(entry, dict):
            continue
        samples = [s for s in entry.get("samples") or [] if isinstance(s, dict) and s.get("path")]
        errors += [f"{s['path']}: nicht gefunden" for s in samples if not Path(s["path"]).exists()]
        if samples:
            window.vergleich[method] = {**entry, "samples": [
                {"spectrum": "", "name": Path(s["path"]).stem, "on": True, "color": i, **s,
                 "group": str(s.get("group") or "")} for i, s in enumerate(samples)]}
            if not isinstance(window.vergleich[method].get("repeat", {}), dict):
                del window.vergleich[method]["repeat"]
    card = data.get("karte")  # fehlt bis 2.15
    window.karte = dict(card) if isinstance(card, dict) else {}
    files = window.karte.get("files")
    window.karte["files"] = [f for f in files if isinstance(f, dict) and isinstance(f.get("path"), str) and f["path"]
                             ] if isinstance(files, list) else []
    errors += [f"{f['path']}: nicht gefunden" for f in window.karte["files"] if not Path(f["path"]).exists()]
    if not window.karte["files"] and len(window.karte) == 1:
        window.karte = {}
    sheet = data.get("blatt")  # fehlt bis 2.12
    window.blatt = dict(sheet) if isinstance(sheet, dict) else {}
    slots = window.blatt.get("slots")
    window.blatt["slots"] = {k: v for k, v in slots.items() if isinstance(v, dict) and v.get("path")
                             } if isinstance(slots, dict) else {}
    errors += [f"{v['path']}: nicht gefunden" for v in window.blatt["slots"].values() if not Path(v["path"]).exists()]
    if not window.blatt["slots"] and len(window.blatt) == 1:
        window.blatt = {}
    return errors
