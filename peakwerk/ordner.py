"""Ordner nach Messungen durchsuchen und beobachten (Roadmap W4), ohne Oberfläche. Nur lesen, nur Dateianfänge,
keine Verknüpfungen, nichts aus der Cloud herunterladen. Methodenkürzel wie die Unterpakete (``nmr``, ``ir`` …)."""

from __future__ import annotations

import importlib
import os
import re
import stat
import time
from dataclasses import dataclass, field
from pathlib import Path

from . import tabelle

MAX_DEPTH = 4
MAX_FILES = 10_000  # shortcut: feste Obergrenze, bei Bedarf einstellbar machen
HEAD = 256 * 1024
# nur online (OneDrive u. a.): Lesen würde herunterladen
OFFLINE = 0x1000 | 0x40000 | 0x400000  # OFFLINE, RECALL_ON_OPEN, RECALL_ON_DATA_ACCESS
HIDDEN = 0x2 | 0x4  # versteckt, System
SESSION = ".aprog"
BACKUP = re.compile(r"\d{8}-\d{6}-\{?[0-9a-f-]{36}\}?\.aprog", re.I)  # automatische Sicherung des Programms
SNIFFERS = ("nmr", "ir", "ms", "uv", "chrom", "thermal", "xrd", "pl", "cv", "decay", "epr", "raman", "cd", "cif",
            "dls", "dc", "mol")
BY_SUFFIX = {".mzxml": "ms", ".mzml": "ms", ".cif": "cif", ".res": "cif", ".ins": "cif", ".fcf": "cif", ".hkl": "cif",
             ".xy": "xrd", ".spa": "ir", ".jdf": "nmr"}
JCAMP = (".jdx", ".dx", ".jcamp")
# Endungen von Messdateien, die ohne erkannten Inhalt trotzdem genannt werden
UNREAD = (".spc", ".raw", ".cdf", ".mgf", ".dsc", ".dta", ".par", ".mpt", ".mol", ".sdf", ".xrdml", ".brml", ".ras",
          ".rasx")

R_EMPTY = "leer"
R_LOCKED = "nicht lesbar (gesperrt oder keine Berechtigung)"
R_CLOUD = "nur online (Cloud), nicht heruntergeladen"
R_RANGE = "Methode nur aus dem Zahlenbereich geraten"
R_UNKNOWN = "Methode nicht erkannt"
R_NOTABLE = "keine Zahlentabelle erkannt"
R_BIG = "Arbeitsmappe zu groß zum Prüfen"
R_JCAMP = "JCAMP ohne erkennbaren Datentyp"
R_SESSION = "gespeicherte Auswertung"
R_3D = "3D-Experiment wird nicht gelesen"


@dataclass
class Fund:
    path: Path
    method: str | None
    sure: bool = True
    reason: str = ""
    experiments: int = 0  # > 0: Bruker-Messung(en), Ordner als Ganzes


@dataclass
class Result:
    funde: list[Fund] = field(default_factory=list)
    skipped: list[tuple[Path, str]] = field(default_factory=list)
    experiments: list[Path] = field(default_factory=list)  # einzelne Bruker-Experimentordner
    others: int = 0  # Dateien, die keine Messung sind
    truncated: bool = False
    too_deep: bool = False
    cancelled: bool = False


@dataclass
class Entry:
    path: Path
    size: int
    mtime: int
    attributes: int
    is_dir: bool = False  # Messung als Ordner (Bruker, Varian)


def _list(folder: Path) -> list[os.DirEntry]:
    with os.scandir(folder) as it:
        return sorted(it, key=lambda e: e.name.lower())


def walk(root: Path, result: Result, cancel=None, max_depth: int = MAX_DEPTH, max_files: int = MAX_FILES,
         dirs: list[Path] | None = None):
    """Messungsordner und Dateien unter ``root`` (Tiefe höchstens ``max_depth``). Bruker- und Varian-Ordner sind eine
    Messung und werden nicht weiter durchsucht; Verknüpfungen, Junctions und Verstecktes bleiben außen vor."""
    count = 0
    stack = [(Path(root), 0)]
    while stack:
        folder, depth = stack.pop()
        try:
            entries = _list(folder)
        except OSError:
            result.skipped.append((folder, R_LOCKED))
            continue
        names = {e.name.lower() for e in entries}
        if "acqus" in names or {"fid", "procpar"} <= names:
            if "acqu3s" in names:
                result.skipped.append((folder, R_3D))
            else:
                yield Entry(folder, 0, 0, 0, True)
            continue
        if dirs is not None:
            dirs.append(folder)
        subs = []
        for e in entries:
            if cancel is not None and cancel.is_set():
                result.cancelled = True
                return
            try:
                if e.is_symlink() or e.is_junction():
                    continue
                st = e.stat(follow_symlinks=False)
                attributes = getattr(st, "st_file_attributes", 0)
                if e.name.startswith((".", "~$")) or attributes & HIDDEN:
                    continue
                if stat.S_ISDIR(st.st_mode):
                    if depth < max_depth:
                        subs.append((Path(e.path), depth + 1))
                    else:
                        result.too_deep = True
                    continue
            except OSError:
                result.skipped.append((Path(e.path), R_LOCKED))
                continue
            count += 1
            if count > max_files:
                result.truncated = True
                return
            if not _companion(e.name.lower(), names):
                yield Entry(Path(e.path), st.st_size, st.st_mtime_ns, attributes)
        stack.extend(reversed(subs))


def _companion(name: str, names: set[str]) -> bool:
    """Begleitdatei einer anderen Messung (EPR-Parameter, SHELX-Dateien zur CIF) oder automatische Sicherung."""
    stem, _, ext = name.rpartition(".")
    if ext == "aprog":
        return bool(BACKUP.fullmatch(name)) or name + ".lock" in names
    mains = {"dta": ("dsc",), "par": ("spc",), "res": ("cif",), "ins": ("cif", "res"),
             "hkl": ("cif", "res", "ins"), "fcf": ("cif", "res", "ins")}.get(ext, ())
    return any(f"{stem}.{m}" in names for m in mains)


def _sniffed(path: Path, keys) -> str | None:
    for key in keys:
        sniff = getattr(importlib.import_module(f"peakwerk.{key}.core"), "sniff", None)
        if sniff is not None and sniff(path):
            return key
    return None


def _table(path: Path, head: bytes, size: int, templates) -> Fund:
    if rez := tabelle.REGELN.get(tabelle.key(path)):
        return Fund(path, rez["method"])
    # Geräteexporte; die IR-Prüfung liest die ganze Datei, daher nur bei kleinen
    if method := _sniffed(path, ("cv", "uv", "dls") + (("ir",) if size <= HEAD else ())):
        return Fund(path, method)
    try:
        if path.suffix.lower() == ".xlsx":
            if size > HEAD:
                return Fund(path, None, False, R_BIG)
            text = tabelle.lines(path)
        else:
            text = tabelle.decode(head).splitlines()
            if size > len(head):
                text = text[:-1]  # angeschnittene Zeile
        if text and text[0].strip() == "A,B,Anteil A,Anteil B,Phase":
            return Fund(path, "dc")
        for template in templates:
            if rez := tabelle.from_template(text, template):
                return Fund(path, rez["method"])
        rez = tabelle.guess(text)
        rows = [tabelle.split(line, rez["sep"]) for line in text[:rez["skip"] + 5]]
        if not rez["y"] or sum(sum(map(_is_number, r, [rez["dec"]] * len(r))) >= 2 for r in rows[rez["skip"]:]) < 2:
            return Fund(path, None, False, R_NOTABLE)
    except (OSError, ValueError, IndexError, KeyError):
        return Fund(path, None, False, R_NOTABLE)
    if rez["named"]:
        return Fund(path, rez["named"])
    return Fund(path, rez["method"], False, R_RANGE if rez["method"] else R_UNKNOWN)


def _is_number(cell: str, dec: str) -> bool:
    value = tabelle.number(cell, dec)
    return value == value  # nicht NaN


def classify(entry: Entry, result: Result, templates=()) -> Fund | None:
    """Methode einer Messung, None wenn die Datei keine ist. Nicht Lesbares landet in ``result.skipped``."""
    path, suffix = entry.path, entry.path.suffix.lower()
    if entry.is_dir:
        return Fund(path, "nmr", experiments=1 if (path / "acqus").is_file() else 0)
    measurement = (suffix in BY_SUFFIX or suffix in JCAMP or suffix in UNREAD or suffix in tabelle.SUFFIXES
                   or suffix == SESSION or suffix in (".gz", ".ft", ".ft1", ".ft2", ".fid")
                   or bool(re.fullmatch(r"\.\d+", suffix)))  # OPUS .0, .1 …
    if not measurement:
        result.others += 1
        return None
    if entry.size == 0:
        result.skipped.append((path, R_EMPTY))
        return None
    if entry.attributes & OFFLINE:
        method = BY_SUFFIX.get(suffix)
        return Fund(path, method, False, R_CLOUD)
    if suffix == SESSION:
        return Fund(path, "session", False, R_SESSION)
    try:
        with open(path, "rb") as f:
            head = f.read(HEAD)
    except OSError:
        result.skipped.append((path, R_LOCKED))
        return None
    if suffix in tabelle.SUFFIXES and suffix != ".xy":
        return _table(path, head, entry.size, templates)
    if method := _sniffed(path, SNIFFERS):
        return Fund(path, method)
    if method := BY_SUFFIX.get(suffix):
        return Fund(path, method)
    if suffix in JCAMP:
        from .nmr import core

        return Fund(path, "nmr") if core.is_nmr_jcamp(path) else Fund(path, "ir", False, R_JCAMP)
    if suffix in UNREAD:
        return Fund(path, None, False, R_UNKNOWN)
    result.others += 1
    return None


def _group(funde: list[Fund]) -> list[Fund]:
    """Bruker-Experimente nebeneinander sind eine Probe: ein Eintrag für den Ordner darüber (wie beim Öffnen)."""
    by_parent: dict[Path, list[Fund]] = {}
    for f in funde:
        if f.experiments:
            by_parent.setdefault(f.path.parent, []).append(f)
    out, done = [], set()
    for f in funde:
        same = by_parent.get(f.path.parent, []) if f.experiments else []
        if len(same) < 2:
            out.append(f)
        elif f.path.parent not in done:
            done.add(f.path.parent)
            out.append(Fund(f.path.parent, "nmr", experiments=len(same)))
    return out


def scan(root: Path, cancel=None, templates=(), max_depth: int = MAX_DEPTH, max_files: int = MAX_FILES) -> Result:
    result = Result()
    funde = []
    for entry in walk(root, result, cancel, max_depth, max_files):
        if f := classify(entry, result, templates):
            funde.append(f)
            if f.experiments:
                result.experiments.append(f.path)
    result.funde = _group(funde)
    return result


def only_bruker(root: Path, result: Result) -> bool:
    """Reiner NMR-Probenordner, den der NMR-Reiter schon vollständig liest: öffnet ohne Rückfrage."""
    from .nmr import core

    known = [f for f in result.funde if f.method is not None]
    if not result.experiments or result.truncated or any(not f.experiments for f in known):
        return False
    return set(core.experiments(root)) == set(result.experiments)


def _signature(entry: Entry) -> tuple[int, int] | None:
    """(Größe, Änderungszeit); bei Messordnern über alle Dateien. None: noch nichts Lesbares da."""
    if not entry.is_dir:
        return (entry.size, entry.mtime) if entry.size else None
    if not any((entry.path / n).is_file() and (entry.path / n).stat().st_size for n in ("fid", "ser")):
        return None
    stats = [p.stat() for p in entry.path.rglob("*") if p.is_file()]
    return sum(s.st_size for s in stats), max(s.st_mtime_ns for s in stats)


class Watch:
    """Neue Messungen seit dem Anlegen. Gemeldet wird erst, wenn Größe und Änderungszeit bei zwei Kontrollen im
    Abstand von mindestens ``gap`` Sekunden gleich sind.
    shortcut: Geräte, die länger als ``gap`` zwischen zwei Schreibvorgängen pausieren (lange NMR-Messungen), werden
    zu früh gemeldet; dann ist eine Fertig-Kennung des Herstellers nötig."""

    def __init__(self, root: Path, templates=(), gap: float = 3.0) -> None:
        self.root, self.templates, self.gap = Path(root), templates, gap
        self.dirs: list[Path] = []
        self.known: set[Path] | None = None
        self.pending: dict[Path, tuple[tuple[int, int], float]] = {}

    def poll(self, cancel=None, now: float | None = None) -> list[Fund]:
        now = time.monotonic() if now is None else now
        result, dirs, new = Result(), [], []
        entries = list(walk(self.root, result, cancel, dirs=dirs))
        if result.cancelled:
            return []
        self.dirs = dirs
        if self.known is None:  # erster Durchgang: Vorhandenes ist nicht neu
            self.known = {e.path for e in entries}
            return []
        for entry in entries:
            if entry.path in self.known:
                continue
            try:
                signature = _signature(entry)
            except OSError:
                continue
            old = self.pending.get(entry.path)
            if signature is None or old is None or old[0] != signature:
                if signature is not None:
                    self.pending[entry.path] = (signature, now)
                continue
            if now - old[1] < self.gap:
                continue
            found = Result()
            fund = classify(entry, found, self.templates)
            if any(reason == R_LOCKED for _, reason in found.skipped):
                continue  # das Gerät hält die Datei noch: nächstes Mal
            del self.pending[entry.path]
            self.known.add(entry.path)
            if fund:
                new.append(fund)
        return new
