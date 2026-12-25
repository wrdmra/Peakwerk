"""Datenpaket für ein Forschungsdatenarchiv (Roadmap Z7), ohne Oberfläche: je Probe Rohdaten (unverändert), Kurven
als CSV und JCAMP-DX, Struktur, Kennwerte und Einstellungen; dazu README und SHA-256-Prüfsummen. Aus den
Kopien lassen sich persönliche Angaben entfernen; Originale werden nur gelesen. Es wird nichts hochgeladen.
Aufbau und Archivvorgaben: docs/FORMATE.md."""
from __future__ import annotations

import csv
import getpass
import hashlib
import io
import json
import os
import re
import tempfile
import zipfile
from dataclasses import dataclass, field
from pathlib import Path

from . import __version__, series, spalten, uebersicht
from .series import LABELS, tr

CHECKSUMS = "pruefsummen.sha256"
# Zahlenblöcke: nie als Text anfassen, auch wenn zufällig kein Nullbyte darin steht
BINARY_NAMES = re.compile(r"(fid|ser|\d[ri]+)$", re.I)
BINARY_SUFFIXES = {".pdf", ".png", ".jpg", ".jpeg", ".tif", ".tiff", ".bmp", ".gif", ".zip", ".7z", ".gz", ".xlsx",
                   ".docx", ".pptx", ".spa", ".spc", ".dta", ".jdf", ".raw", ".opus", ".wdf", ".bin", ".sqlite3"}
# Wörter, die als Ordner-, Datei- oder Benutzername nichts verraten und beim Ersetzen Messdaten beschädigen würden
GENERIC = uebersicht._GENERIC | set(
    "bruker topspin peakwerk signal time sample probe name operator user owner parameter parameters none unknown test "
    "data daten temp tmp users appdata local roaming documents dokumente desktop downloads onedrive programme title "
    "root nmrsu nmr labor entfernt proton carbon chloroform cdcl3 dmso dmso-d6 d2o meod cd3od methanol acetone acetone-d6 thf c6d6 cd3cn "
    "wavelength intensity absorbance temperature weight".split())
COMPANIONS = (".dsc", ".dta", ".par", ".spc")  # EPR: Kopf und Daten in zwei Dateien
JCAMP_UNITS = {"ir": ("INFRARED SPECTRUM", "1/CM", "ARBITRARY UNITS"),
               "raman": ("RAMAN SPECTRUM", "1/CM", "ARBITRARY UNITS"),
               "uv": ("UV/VIS SPECTRUM", "NANOMETERS", "ABSORBANCE"),
               "xrd": ("X-RAY DIFFRACTION", "2THETA (DEGREES)", "COUNTS")}
Y_LABELS = {"nmr": "I / a.u.", "ir": "A (normiert 0-1)", "cv": "I (Einheit der Messdatei)"}


@dataclass
class Entry:
    path: str  # im Paket, mit „/“
    size: int
    source: Path | None = None  # unveränderte Kopie dieser Datei
    data: bytes | None = None  # erzeugter oder bereinigter Inhalt
    changed: bool = False
    warning: str = ""
    selected: bool = True


@dataclass
class Plan:
    entries: list[Entry] = field(default_factory=list)
    needles: dict[str, str] = field(default_factory=dict)  # bekannte persönliche Zeichenkette → Ersatz
    too_short: list[str] = field(default_factory=list)
    problems: list[str] = field(default_factory=list)
    anonymous: bool = True


# ------------------------------------------------------------------ persönliche Zeichenketten

def _usable(word: str) -> bool:
    return len(word) >= 3 and word.lower() not in GENERIC and not re.fullmatch(r"[\d\W_]+", word)


def add_needle(plan: Plan, text: str, replacement: str = "entfernt", asked: bool = False) -> None:
    """``asked``: vom Nutzer genannt, gilt auch für allgemeine Wörter und Zahlen."""
    text = (text or "").strip().strip("<>\"'").strip()
    if not text or not asked and (re.fullmatch(r"[\d\W_]+", text) or text.lower() in GENERIC):
        return
    if len(text) < 3:
        if text not in plan.too_short:
            plan.too_short.append(text)
        return
    if not any(text.lower() == known.lower() for known in plan.needles):
        plan.needles[text] = replacement


def matcher(needles):
    """Regex über alle Zeichenketten, ohne Groß/Klein. Kurze (3 Zeichen) nur als ganzes Wort."""
    parts = [re.escape(n) if len(n) > 3 else rf"(?<![A-Za-z0-9]){re.escape(n)}(?![A-Za-z0-9])"
             for n in sorted(needles, key=len, reverse=True)]
    return re.compile("|".join(parts), re.I) if parts else None


PATHS = re.compile(r"(?:(?<![A-Za-z])[A-Za-z]:[\\/]|\\\\(?=\w)|(?<![\w.])/(?:home|Users|disk\d*|opt|u|data|mnt|media|"
                   r"Volumes|export|net)/)[^\n\r\"'<>;,|]*")
MAIL = re.compile(r"[\w.+-]+@[\w-]+(?:\.[\w-]+)*")
KEYVALUE = re.compile(r"^(\s*\"?(?:operator|user(?: ?name)?|owner|author|analyst|sample(?: ?(?:name|id|description))?|"
                      r"comments?|title|file ?name|file ?path|bediener|benutzer(?:name)?|probe(?:nname)?|kommentar|"
                      r"laborjournal)\"?\s*(?:[:=\t,;])\s*\"?)([^,;\t\"\r\n]+)(\"?[,;\t]*\s*)$", re.I)
JCAMP_PERSONAL = ("TITLE", "OWNER", "ORIGIN", "SAMPLEDESCRIPTION", "NAMES", "SOURCEREFERENCE", "COMMENT", "$USERA1",
                  "$USERA2", "$USERA3", "$USERA4", "$USERA5", "$OPERATOR")
AUDIT = re.compile(r"(\(\s*\d+\s*,\s*<[^>]*>\s*,\s*<)([^>]*)(>\s*,\s*<)([^>]*)(>)")

USERID = re.compile(r"(\buser ?(?:id|name)?\s*[:=]\s*<?)([^\s<>,;:=]+)", re.I)  # „ICON-NMR User ID: …“ im Protokoll, mitten in der Zeile
HOME = re.compile(r"[\\/](?:home|Users|data)[\\/]([^\\/\s<>]+)|([^\\/\s<>]+)[\\/]nmr(?=[\\/\s>]|$)", re.I)  # Benutzer im Pfad


def _jcamp_key(line: str) -> str:
    return line[2:].split("=", 1)[0].replace(" ", "").replace("_", "").upper()


def harvest(plan: Plan, text: str) -> None:
    """Namen, die erst im Dateiinhalt stehen: Besitzer, Rechnername, Bediener, Titel."""
    for line in text.splitlines():
        for name in [m[2] for m in USERID.finditer(line)] + [m[1] or m[2] for m in HOME.finditer(line)]:
            if _usable(name):
                add_needle(plan, name)
        if line.startswith("##OWNER="):
            add_needle(plan, line[8:])
        elif line.startswith("$$"):
            for found in MAIL.findall(line):
                for part in found.split("@"):
                    add_needle(plan, part)
        elif found := AUDIT.search(line):
            add_needle(plan, found[2])
            add_needle(plan, found[4])
        elif found := KEYVALUE.match(line):
            if _usable(found[2].strip()):
                add_needle(plan, found[2])


def clean_text(text: str, name: str, probe: str, find, needles: dict[str, str]) -> str:
    """Persönliches aus einer Textdatei; ``probe``: Ersatzname der Probe, ``find``: ``matcher(needles)``."""
    lower = {n.lower(): r for n, r in needles.items()}

    def scrub(part: str) -> str:
        part = find.sub(lambda m: lower.get(m[0].lower(), "entfernt"), part) if find else part
        return MAIL.sub("entfernt", PATHS.sub("entfernt", USERID.sub(r"\1entfernt", part)))

    if name.lower() == "title":  # Bruker-Titel: freier Text, vollständig ersetzen
        return probe + "\n" if text.strip() else text
    lines = text.splitlines(keepends=True)
    if Path(name).suffix.lower() in (".mol", ".sdf") and len(lines) > 3:
        lines[:3] = [re.sub(r"[^\r\n]+", "", x) for x in lines[:3]]
    parameters = "Parameter file" in text[:200]  # Bruker acqus/procs: TITLE und ORIGIN beschreiben das Gerät
    out = []
    for line in lines:
        body = line.rstrip("\r\n")
        end = line[len(body):]
        if body.startswith("$$"):
            body = "$$ entfernt"
        elif body.startswith("##") and "=" in body:
            key = _jcamp_key(body)
            head, value = body.split("=", 1)
            if key == "AUDITTRAIL":
                pass
            elif key in JCAMP_PERSONAL and value.strip() and not (parameters and key in ("TITLE", "ORIGIN")):
                value = (" <entfernt>" if value.strip().startswith("<") else
                         f" {probe}" if key == "TITLE" else " entfernt")
                if key.startswith("$USERA") and body.split("=", 1)[1].strip() == "<>":
                    value = " <>"
            elif key not in ("$SOLVENT", "$PULPROG", "$PROBHD", "$NUC1", "$NUC2"):
                value = scrub(value)
            body = f"{head}={value}"
        else:
            body = AUDIT.sub(lambda m: f"{m[1]}entfernt{m[3]}entfernt{m[5]}", body)
            body = KEYVALUE.sub(lambda m: m[1] + ("entfernt" if _usable(m[2].strip()) else m[2]) + m[3], body)
            body = scrub(re.sub(r"\$(Owner|Author|Locker):[^$]*\$", r"$\1: entfernt $", body))
        out.append(body + end)
    return "".join(out)


def decode(raw: bytes, path: Path) -> tuple[str, str] | None:
    """(Text, Kodierung) oder None für Binärdateien."""
    if BINARY_NAMES.match(path.name) or path.suffix.lower() in BINARY_SUFFIXES:
        return None
    if raw.startswith((b"\xff\xfe", b"\xfe\xff")):
        try:
            return raw.decode("utf-16"), "utf-16"
        except UnicodeDecodeError:
            return None
    if b"\0" in raw:
        return None
    try:
        return raw.decode("utf-8"), "utf-8"
    except UnicodeDecodeError:
        return raw.decode("latin-1"), "latin-1"


def hits(raw: bytes, find) -> list[str]:
    """Bekannte Zeichenketten in beliebigen Bytes, auch als UTF-16."""
    if not find:
        return []
    found: dict[str, None] = {}
    seen = set()
    for codec, data in (("latin-1", raw), ("utf-8", raw), ("utf-16-le", raw), ("utf-16-le", raw[1:]),
                        ("utf-16-be", raw)):
        text = data.decode(codec, errors="ignore")
        if text not in seen:
            seen.add(text)
            for m in find.finditer(text):
                found[m[0]] = None
    return list(found)


# ------------------------------------------------------------------ Rohdaten

def _safe(name: str) -> str:
    return re.sub(r'[<>:"/\\|?*\x00-\x1f]+', "_", name).strip(" .") or "Probe"


def _files(folder: Path) -> list[Path]:
    """Alle Dateien eines Ordners, ohne Verknüpfungen (die könnten überall hin zeigen)."""
    out = []
    for root, dirs, names in os.walk(folder):
        dirs[:] = sorted(d for d in dirs if not (Path(root) / d).is_symlink() and not (Path(root) / d).is_junction())
        out += [Path(root) / n for n in sorted(names) if not (Path(root) / n).is_symlink()]
    return out


def raw_files(method: str, path: Path, assigned: set[str], anonymous: bool) -> list[tuple[str, Path]]:
    """(Name im Probenordner, Quelldatei). ``assigned``: Messpfade anderer Proben."""
    from .nmr import core

    if method == "nmr" and path.is_dir():
        if (path / "acqus").is_file() or (path / "procpar").is_file():
            siblings = [e for e in core.experiments(path.parent)
                        if e.parent == path.parent and str(e) not in assigned and e != path]
            experiments = [path, *(siblings if (path / "acqus").is_file() else [])]
        else:
            experiments = core.experiments(path) or [path]
        out = []
        for i, exp in enumerate(sorted(experiments), 1):
            # nmrXiv: Probenordner / Experimentordner
            label = exp.name if exp.name.isdigit() or not anonymous else f"nmr_{i}"
            out += [(f"{label}/{p.relative_to(exp).as_posix()}", p) for p in _files(exp)]
        return out
    stem = method if anonymous else path.stem
    if path.is_dir():
        return [(f"{method}/{stem}{path.suffix}/{p.relative_to(path).as_posix()}", p) for p in _files(path)]
    found = [path]
    if method == "epr" and path.suffix.lower() in COMPANIONS:
        found += [p for p in sorted(path.parent.iterdir())
                  if p != path and p.stem == path.stem and p.suffix.lower() in COMPANIONS and p.is_file()]
    return [(f"{method}/{stem}{p.suffix}", p) for p in found]


# ------------------------------------------------------------------ Kurven, Struktur, Kennwerte

def _csv(head: list[str], rows) -> bytes:
    out = io.StringIO()
    w = csv.writer(out, delimiter=";", lineterminator="\n")
    w.writerow(head)
    for row in rows:  # Formelzeichen am Anfang darf Excel nicht ausführen
        w.writerow(["'" + c if isinstance(c, str) and c[:1] in ("=", "+", "@") else c for c in row])
    return out.getvalue().encode("utf-8-sig")


def curves(method: str, path: str, p: dict, result: dict | None, title: str) -> dict[str, bytes]:
    """CSV und, wo das Format passt, JCAMP-DX der Messung, gelesen wie bei der Auswertung."""
    from . import exporters, projektbericht

    spec = None
    if method == "nmr":
        from .nmr import core

        exp = next((e for e in core.experiments(Path(path)) if not core.is_2d(e) and series._is_1h(e)), None)
        if exp is None:
            raise ValueError("kein ¹H-Experiment")
        spec = core.load(exp)
        core.reference_to_solvent(spec)
        spec.title = title
        x, y, bottom, left = spec.ppm, spec.real, "δ / ppm", Y_LABELS["nmr"]
    else:
        x, y, bottom, left, *_ = projektbericht.curve(method, path, p, result)
        left = Y_LABELS.get(method, left)
    out = {f"{method}.csv": _csv([bottom, left], zip((f"{v:.10g}" for v in x), (f"{v:.10g}" for v in y)))}
    if method not in JCAMP_UNITS and method not in ("nmr", "ms"):
        return out
    with tempfile.TemporaryDirectory() as tmp:
        target = Path(tmp) / f"{method}.jdx"
        if spec is not None:
            core.write_jcamp(spec, target)
        elif method == "ms":
            exporters.write_jcamp_ms(target, x, y, title)
        else:
            kind, xunit, yunit = JCAMP_UNITS[method]
            exporters.write_jcamp_xy(target, x, y, title, kind, xunit, yunit)
        out[target.name] = target.read_bytes()
    return out


def structure(smiles: str, name: str) -> tuple[dict[str, bytes], str]:
    """(struktur.smi und struktur.mol, InChIKey). ValueError bei unlesbarem SMILES."""
    from .mol import core

    m = core.parse_local(smiles, "smiles")
    m.name = name
    return {"struktur.smi": f"{m.smiles}\n".encode(), "struktur.mol": core.molblock(m).encode()}, m.inchikey


def _unit(label: str) -> tuple[str, str]:
    """„λ(+) (nm) bei 3 nm“ → (Größe, Einheit)."""
    found = re.search(r" \(([^()+−]+(?:\([^()]*\))?)\)(?=$| bei )", label)
    if found:
        return label[:found.start()] + label[found.end():], found[1]
    return label, "m/z" if label.endswith("m/z") else ""


def values(ser: dict, names: list[str], anonymous: bool, sources: dict[str, str]) -> dict[str, list[list[str]]]:
    """Je Probe die Zeilen (Größe, Wert, Unsicherheit, n, Einheit, Herkunft) aus der Probenübersicht.
    ``sources``: Methode → Beschreibung der Dateien im Paket, je Probe mit Schlüssel „Probe\\0Methode“."""
    columns = [(k, label) for k, label in uebersicht.columns(ser)
               if not (anonymous and k.startswith("syn:") and spalten.field(ser, k[4:])["kind"] != spalten.NUMBER)]
    keys = [k for k, _ in columns]
    out: dict[str, list[list[str]]] = {}
    for name, cells in uebersicht.table(ser, keys):
        if name not in names:
            continue
        rows = out[name] = []
        for (key, label), cell in zip(columns, cells):
            if cell.state != uebersicht.OK:
                continue
            method = key.split(":")[0]
            quantity, unit = _unit(tr(label))
            origin = (tr("eingetragen, ohne Messdatei") if method == "syn" else
                      f"Peakwerk {__version__}, {LABELS[method]}: {sources.get(name + chr(0) + method, '–')}")
            if cell.old:
                origin += "; " + tr("veraltet")
            value = f"{cell.value:.10g}" if cell.value is not None else cell.text
            sd = "" if cell.sd is None else f"{cell.sd:.4g}"
            rows.append([quantity, value, sd, str(cell.n), unit,
                         origin + ("; " + tr("Mittelwert, Unsicherheit = Standardabweichung") if sd else "")])
    return out


# ------------------------------------------------------------------ Plan

def plan(ser: dict, names: list[str], smiles: dict[str, str] | None = None, anonymous: bool = True,
         extra: list[str] | None = None) -> Plan:
    """Alles, was ins Paket käme; geschrieben wird noch nichts. ``extra``: weitere zu entfernende Begriffe."""
    result = Plan(anonymous=anonymous)
    series.fill(ser)
    groups = dict(uebersicht.probes(ser))
    names = [n for n in groups if n in names]
    public = {n: f"Verbindung {i}" if anonymous else n for i, n in enumerate(names, 1)}
    folders, taken = {}, set()
    for n in names:
        folder, k = _safe(public[n]), 2
        while folder.lower() in taken:
            folder, k = f"{_safe(public[n])} ({k})", k + 1
        taken.add(folder.lower())
        folders[n] = folder
    assigned = {str(Path(p)) for s in ser["samples"] for p in s["files"].values()}

    raws: list[tuple[str, str, str, Path, Path]] = []  # Probe, Messprobe-Ordner, Name, Quelle, Messpfad
    for n in names:
        for i, s in enumerate(groups[n], 1):
            sub = folders[n] + (f"/{tr('Messung')} {i}" if len(groups[n]) > 1 else "")
            for m, p in s["files"].items():
                if not p:
                    continue
                if not Path(p).exists():
                    result.problems.append(f"{public[n]} · {LABELS[m]}: " + tr("Datei nicht gefunden"))
                    continue
                raws += [(n, sub, rel, q, Path(p))
                         for rel, q in raw_files(m, Path(p), assigned - {str(Path(p))}, anonymous)]

    texts: dict[Path, tuple[bytes, tuple[str, str] | None]] = {}
    for *_, q, _root in raws:
        if q not in texts:
            raw = q.read_bytes()
            texts[q] = raw, decode(raw, q)
    if anonymous:
        for word in extra or []:
            add_needle(result, word, asked=True)
        add_needle(result, getpass.getuser())
        add_needle(result, os.environ.get("COMPUTERNAME", ""))
        add_needle(result, Path.home().name)
        for n, s in ((n, s) for n in groups for s in groups[n]):  # auch nicht gewählte Proben verraten Namen
            replacement = public.get(n, "entfernt")
            for text in (n, s["name"], s.get("group") or ""):
                add_needle(result, text, replacement)
            add_needle(result, s.get("note") or "")
            for f in spalten.fields(ser):
                if f["kind"] == spalten.TEXT:
                    add_needle(result, str(s.get("extra", {}).get(f["name"]) or ""))
            for m, p in s["files"].items():
                if not p:
                    continue
                path = Path(p)
                if m == "nmr" and path.name.isdigit():
                    path = path.parent
                for part in (path.stem if path.is_file() else path.name, path.parent.name, path.parent.parent.name):
                    if _usable(part):
                        add_needle(result, part, replacement)
        for _raw, decoded in texts.values():
            if decoded:
                harvest(result, decoded[0])
        for q, (_raw, decoded) in texts.items():
            if decoded and q.name.lower() == "title":
                for line in decoded[0].splitlines():
                    if _usable(line.strip()):
                        add_needle(result, line)
    find = matcher(result.needles)

    def cleaned(text: str, name: str, probe: str) -> str:
        return clean_text(text, name, probe, find, result.needles) if anonymous else text

    def generated(path: str, data: bytes, probe: str = "") -> None:
        if anonymous and find:  # erzeugte Dateien tragen schon Ersatznamen; Reste aus Werten und Einstellungen
            text = data.decode("utf-8-sig")
            lower = {k.lower(): v for k, v in result.needles.items()}
            text = PATHS.sub("entfernt", find.sub(lambda m: lower.get(m[0].lower(), "entfernt"), text))
            data = text.encode("utf-8-sig" if data.startswith(b"\xef\xbb\xbf") else "utf-8")
        result.entries.append(Entry(path, len(data), data=data))

    used: dict[str, None] = {}
    sources: dict[str, list[str]] = {}
    for n, sub, rel, q, root in raws:
        probe = public[n]
        lower = {k.lower(): v for k, v in result.needles.items()}
        if anonymous and find:  # auch Datei- und Ordnernamen im Paket
            rel = "/".join(_safe(find.sub(lambda m: lower.get(m[0].lower(), "entfernt"), part))
                           for part in rel.split("/"))
        path, k = f"{sub}/{rel}", 2
        while path.lower() in used:
            stem, suffix = os.path.splitext(f"{sub}/{rel}")
            path, k = f"{stem} ({k}){suffix}", k + 1
        used[path.lower()] = None
        method = next(m for s in groups[n] for m, p in s["files"].items() if p and Path(p) == root)
        sources.setdefault(n + "\0" + method, []).append(path)
        raw, decoded = texts[q]
        entry = Entry(path, len(raw), source=q)
        if anonymous:
            if decoded:
                new = cleaned(decoded[0], q.name, probe)
                if new != decoded[0]:
                    data = new.encode(decoded[1], errors="replace")
                    entry = Entry(path, len(data), data=data, changed=True)
                if left := hits(entry.data if entry.data is not None else raw, find):
                    entry.warning = tr("Noch enthalten") + ": " + ", ".join(left[:3])
            elif left := hits(raw, find):
                entry.warning = tr("Binärdatei enthält") + ": " + ", ".join(left[:3])
            elif not BINARY_NAMES.match(q.name):
                entry.warning = tr("Binärdatei: Angaben darin lassen sich nicht sicher entfernen")
            entry.selected = not entry.warning
        result.entries.append(entry)

    rows = values(ser, names, anonymous, {k: ", ".join(_folders(v)) for k, v in sources.items()})
    for n in names:
        keys: list[str] = []
        for i, s in enumerate(groups[n], 1):
            sub = folders[n] + (f"/{tr('Messung')} {i}" if len(groups[n]) > 1 else "")
            settings = {}
            for m, p in s["files"].items():
                if not p or not Path(p).exists():
                    continue
                settings[m] = series.template_for(ser, s).get(m, {})
                try:
                    made = curves(m, p, settings[m], s.get("results", {}).get(m), public[n])
                except Exception as e:  # noqa: BLE001 – eine unlesbare Messung darf das Paket nicht verhindern
                    result.problems.append(f"{public[n]} · {LABELS[m]}: " + tr("keine Kurve") + f" ({tr(str(e))})")
                    continue
                for name, data in made.items():
                    generated(f"{sub}/kurven/{name}", data)
            generated(f"{sub}/einstellungen.json", json.dumps(
                {"programm": f"Peakwerk {__version__}", "methoden": settings},
                ensure_ascii=False, indent=1).encode())
        text = (smiles or {}).get(n, "").strip()
        if text:
            try:
                made, key = structure(text, public[n])
            except ValueError as e:
                result.problems.append(f"{public[n]}: " + tr(str(e)))
            else:
                for name, data in made.items():
                    generated(f"{folders[n]}/{name}", data)
                keys = [["InChIKey", key, "", "", "", tr("aus SMILES berechnet (RDKit)")]]
        table = keys + rows.get(n, [])
        if table:
            head = [tr(h) for h in ("Größe", "Wert", "Unsicherheit", "n", "Einheit", "Herkunft")]
            generated(f"{folders[n]}/kennwerte.csv", _csv(head, table))
        if not rows.get(n):
            result.problems.append(f"{public[n]}: " + tr("keine Kennwerte (Reihe noch nicht ausgewertet?)"))
    generated("README.txt", _readme([folders[n] for n in names], anonymous).encode("utf-8-sig"))
    return result


def _folders(paths: list[str]) -> list[str]:
    """Bruker: nicht jede Datei nennen, nur den Experimentordner."""
    out: dict[str, None] = {}
    for p in paths:
        parts = p.split("/")
        cut = next((i for i, x in enumerate(parts[:-1]) if x.isdigit() or re.fullmatch(r"nmr_\d+", x)), None)
        out[p if cut is None else "/".join(parts[:cut + 1])] = None
    return list(out)


def _readme(folders: list[str], anonymous: bool) -> str:
    lines = [tr("Datenpaket, erzeugt mit Peakwerk") + f" {__version__}", "",
             tr("Proben") + ": " + ", ".join(folders), "",
             tr("Je Probenordner:"),
             "  <n>/            " + tr("NMR-Rohdaten (Bruker-Experimentordner)"),
             "  <methode>/      " + tr("Rohdateien der übrigen Methoden"),
             "  kurven/         " + tr("Kurven als CSV (Trennzeichen ;, Einheiten im Kopf) und, wo möglich, JCAMP-DX"),
             "  struktur.mol, struktur.smi",
             "  kennwerte.csv   " + tr("Werte mit Einheit, Unsicherheit und Herkunft"),
             "  einstellungen.json", "",
             f"{CHECKSUMS}: " + tr("SHA-256 aller Dateien (Prüfen: sha256sum -c)"), "",
             tr("Persönliche Angaben wurden aus den Kopien entfernt.") if anonymous else
             tr("Persönliche Angaben wurden nicht entfernt."),
             tr("Die Lizenz wird beim Hochladen ins Archiv gewählt.")]
    return "\r\n".join(lines) + "\r\n"


# ------------------------------------------------------------------ Schreiben

class Cancelled(Exception):
    pass


def inside_sources(target: Path, ser: dict) -> bool:
    """Ziel in einem Messdatenordner (dort wird nie geschrieben)."""
    target = Path(target).resolve()
    for s in ser["samples"]:
        for m, p in s["files"].items():
            if not p:
                continue
            folder = Path(p).resolve()
            folder = folder.parent if m == "nmr" and folder.name.isdigit() or not folder.is_dir() else folder
            if target.parent == folder or folder in target.parents:
                return True
    return False


def write(plan_: Plan, target: Path, as_zip: bool, progress=lambda done, total: True) -> list[tuple[str, str]]:
    """Schreibt die gewählten Einträge nach ``target`` (darf nicht existieren) und gibt die Fundstellen der
    Kontrollsuche zurück (Datei, Zeichenkette). ``progress`` → False bricht ab; Angefangenes wird gelöscht."""
    target = Path(target)
    chosen = [e for e in plan_.entries if e.selected]
    if target.exists():
        raise ValueError("Ziel existiert bereits.")
    sums: list[str] = []

    def contents():
        for i, e in enumerate(chosen):
            if not progress(i, len(chosen)):
                raise Cancelled
            data = e.data if e.data is not None else e.source.read_bytes()
            # shortcut: je Datei ganz im Speicher; stückweise, wenn Rohdaten über einige 100 MB vorkommen
            sums.append(f"{hashlib.sha256(data).hexdigest()}  {e.path}\n")
            yield e.path, data
        yield CHECKSUMS, "".join(sums).encode()

    created: list[Path] = []
    part = None
    try:
        if as_zip:
            handle, name = tempfile.mkstemp(suffix=".teil", dir=target.parent)
            os.close(handle)
            part = Path(name)
            with zipfile.ZipFile(part, "w", zipfile.ZIP_DEFLATED) as z:
                for path, data in contents():
                    z.writestr(path, data)
            os.rename(part, target)  # überschreibt unter Windows nichts
            part = None
        else:
            target.mkdir()
            created.append(target)
            for path, data in contents():
                file = target / path
                for folder in reversed(file.parents):
                    if target in folder.parents and not folder.exists():
                        folder.mkdir()
                        created.append(folder)
                with open(file, "xb") as f:
                    created.append(file)
                    f.write(data)
    except BaseException:
        if part is not None:
            part.unlink(missing_ok=True)
        for p in reversed(created):  # nur selbst Angelegtes
            try:
                p.rmdir() if p.is_dir() else p.unlink()
            except OSError:
                pass
        raise
    return control(target, plan_.needles) if plan_.anonymous else []


def control(target: Path, needles) -> list[tuple[str, str]]:
    """Kontrollsuche über das geschriebene Paket: Dateinamen und Inhalte, auch UTF-16."""
    find = matcher(needles)
    target = Path(target)
    if target.is_file():
        with zipfile.ZipFile(target) as z:
            found = [(n, h) for n in z.namelist() for h in hits(n.encode(), find) + hits(z.read(n), find)]
    else:
        found = [(rel, h) for p in _files(target) for rel in [p.relative_to(target).as_posix()]
                 for h in hits(rel.encode(), find) + hits(p.read_bytes(), find)]
    return list(dict.fromkeys(found))
