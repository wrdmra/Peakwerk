"""Projektbericht (Roadmap Y7): ausgewählte Proben der Übersicht als Word-Dokument. Die Zahlen kommen aus
``uebersicht.table``, die Zeilen aus ``series.method_lines``, das Schreiben aus ``publication_export.write_docx``.
Gerechnet wird nichts neu; nur die Abbildungen werden aus dem jetzigen Stand der Messdateien gezeichnet."""
from __future__ import annotations

import json
import os
import re
import tempfile
from datetime import date
from pathlib import Path

import numpy as np

from . import __version__, publication_export, series, spalten, uebersicht
from .series import LABELS, tr

PER_TABLE = 5  # Kennwertspalten je Tabellenblock (A4 hochkant); weitere folgen in einem neuen Block
TEXT_WIDTH = 9638  # Twips zwischen den Rändern von write_docx
MAX_MM = 165.0
NO_CURVE = {"cif"}


# ------------------------------------------------------------------ Abbildungen

def curve(method: str, path: str, p: dict, result: dict | None) -> tuple:
    """(x, y, x-Achse, y-Achse, x gespiegelt, (x log, y log)) der Messung, gelesen wie bei der Auswertung."""
    path = Path(path)
    flip, log = False, (False, False)
    if method == "nmr":
        from .nmr import core

        exp = next((e for e in core.experiments(path) if not core.is_2d(e) and series._is_1h(e)), None)
        if exp is None:
            raise ValueError("kein ¹H-Experiment")
        s = core.load(exp)
        core.reference_to_solvent(s)
        return s.ppm, s.real, "δ / ppm", "I", True, log
    if method == "chrom":
        from .chrom import core

        x, y = core.load(path, p.get("channel", 1))
        labels = "t / min", "Signal"
    elif method == "thermal":
        from .thermal import core

        raw, kind, segs = core.read(path)
        i = p.get("segment")
        x, y = core.cut(raw, segs[core.default_segment(segs) if i is None or not 0 <= i < len(segs) else i])
        kind = (result or {}).get("kind") or kind or core.guess_kind(y)
        labels = "T / °C", tr("Masse / %") if kind == "TGA" else tr("Wärmestrom")
    elif method == "ms":
        from .ms import core, lcms

        try:
            x, y = lcms.read_run(path).spectrum()
        except ValueError:
            x, y = core.read_spectrum(path)
        labels = "m/z", tr("Intensität")
    elif method == "epr":
        from .epr import core

        x, y, _ = core.read(path)
        labels = "B / mT", tr("Signal")
    elif method == "decay":
        from .decay import core

        x, y = core.load(path)
        log = (False, True)
        labels = f"t / {core.file_unit(path) or 'ns'}", tr("Zählwerte")
    else:
        from . import vergleich

        basis = ""
        if method == "dls":
            from .dls import core

            dist = core.load(path).dist
            basis = next((b for b in ("intensity", "volume", "number") if b in dist), "")
        x, y, meta = vergleich.read(method, path, basis=basis, settings=p)
        labels = {"ir": ("ν̃ / cm⁻¹", "A"), "uv": ("λ / nm", "A"), "pl": ("λ / nm", tr("Intensität")),
                  "raman": ("Δν̃ / cm⁻¹", tr("Intensität")), "cd": ("λ / nm", "CD"), "cv": ("E / V", "I"),
                  "xrd": ("2θ / °", tr("Intensität")), "dls": ("d / nm", tr("Anteil"))}[method]
        flip, log = method == "ir", (method == "dls", False)
    return x, y, *labels, flip, log


def thin(x: np.ndarray, y: np.ndarray, blocks: int = 3000) -> tuple[np.ndarray, np.ndarray]:
    """Je Block nur Minimum und Maximum, in der ursprünglichen Reihenfolge: Spitzen bleiben, und das Zeichnen von
    65 000 Punkten dauert nicht Sekunden (3000 Blöcke sind feiner als die Bildpunkte bei 85 mm und 600 dpi)."""
    size = len(x) // blocks
    if size < 3:
        return x, y
    part = y[: len(y) // size * size].reshape(-1, size)
    start = np.arange(len(part)) * size
    keep = np.unique(np.concatenate([start + part.argmin(1), start + part.argmax(1),
                                     np.arange(len(part) * size, len(y)), [0, len(y) - 1]]))
    return x[keep], y[keep]


def figure(plot, stil, method: str, path: str, p: dict, result: dict | None) -> bytes:
    """PNG im gespeicherten Abbildungsstil; ``plot``: unsichtbares ``pg.PlotWidget``, wird wiederverwendet."""
    from . import abbildung
    from .ms import core as mscore

    x, y, bottom, left, flip, log = curve(method, path, p, result)
    x, y = np.asarray(x, float), np.asarray(y, float)
    keep = np.isfinite(x) & np.isfinite(y)
    for values, is_log in zip((x, y), log):
        keep &= values > 0 if is_log else True
    x, y = x[keep], y[keep]
    sticks = method == "ms" and mscore.is_centroid(x)
    x, y = thin(x, y)
    if sticks:  # Strichspektrum: jeder Peak von null aus, nicht untereinander verbunden
        x, y = np.repeat(x, 3), np.column_stack([0 * y, y, 0 * y]).ravel()
    if len(x) < 2:
        raise ValueError("keine Kurve in der Datei")
    item = plot.getPlotItem()
    item.clear()
    item.setLogMode(*log)
    item.invertX(flip)
    item.setLabel("bottom", bottom)
    item.setLabel("left", left)
    item.showAxis("left", method != "nmr")  # nach setLabel, das die Achse einblendet; NMR ohne Intensitätsachse
    item.plot(x, y, pen="#174762")
    # Bereich ausdrücklich: die Vorgabe von pyqtgraph hängt an der (nicht vorhandenen) Fenstergröße
    ranges = {}
    for axis, values, is_log, pad in (("x", x, log[0], 0.01), ("y", y, log[1], 0.05)):
        values = np.log10(values) if is_log else values
        lo, hi = float(values.min()), float(values.max())
        margin = (hi - lo or 1.0) * pad
        lo, hi = lo - margin, hi + margin
        ranges[axis] = (10**lo, 10**hi) if is_log else (lo, hi)  # ``rendern`` erwartet Zahlen wie an der Achse
    return abbildung.rendern([item], stil, "png", bereich=ranges)


# ------------------------------------------------------------------ Inhalt

def cleaner(ser: dict, paths: bool):
    """Ordnerpfade (sie enthalten Benutzernamen) auch aus Fehlermeldungen und Einstellungen entfernen."""
    if paths:
        return lambda text: text
    folders = set()
    for s in ser["samples"]:
        for p in s["files"].values():
            folder = str(Path(p).parent)
            if folder not in (".", Path(p).anchor):
                folders |= {folder, folder.replace("\\", "/"), folder.replace("\\", "\\\\")}
    known = sorted(folders, key=len, reverse=True)
    # übrige absolute Pfade: Laufwerk, Netzfreigabe oder Heimatordner bis zum letzten Trenner
    other = re.compile(r"(?:(?<![A-Za-z])[A-Za-z]:[\\/]|\\\\|/(?:home|Users)/)(?:[^\\/'\"\n;|]*[\\/]+)*")

    def clean(text: str) -> str:
        for folder in known:
            text = re.sub(re.escape(folder) + r"[\\/]+", "", text)
        return other.sub("", text)

    return clean


def file_name(path: str, paths: bool) -> str:
    p = Path(path)
    # Bruker-Experimente heißen nur „1“: der Ordner darüber gehört zum Namen
    return str(p) if paths else f"{p.parent.name}/{p.name}" if p.name.isdigit() else p.name


def members_of(ser: dict, names: list[str]) -> list[tuple[str, list[dict]]]:
    found = dict(uebersicht.probes(ser))
    return [(n, found[n]) for n in names if n in found]


def figure_jobs(ser: dict, names: list[str], methods: list[str]) -> list[tuple[dict, str]]:
    return [(s, m) for _, members in members_of(ser, names) for s in members for m in series.METHODS
            if m in methods and m not in NO_CURVE and s["files"].get(m)]


def table_blocks(ser: dict, names: list[str], keys: list[str], files: dict) -> list:
    """Die Zellen der Übersicht, Anmerkungen (sonst Tooltips) nummeriert darunter."""
    rows = dict(uebersicht.table(ser, keys, files))
    labels = dict(uebersicht.columns(ser))
    mixed = uebersicht.mixed_columns(ser, keys)
    head = [tr(labels[k]) + (" ≠" if k in mixed else "") for k in keys]
    blocks, notes = [], []
    for start in range(0, len(keys), PER_TABLE):
        part = range(start, min(start + PER_TABLE, len(keys)))
        out = [[tr("Probe")] + [head[i] for i in part]]
        for name in names:
            row = [name]
            for i in part:
                cell = rows[name][i]
                text = cell.text or tr("nicht angegeben")
                if cell.note:
                    notes.append(f"[{len(notes) + 1}] {name} · {head[i]}: " + cell.note.replace("\n", "; "))
                    text += f" [{len(notes)}]"
                row.append(text)
            out.append(row)
        first = min(2000, TEXT_WIDTH // (len(part) + 1))
        blocks.append(("table", out, [first] + [(TEXT_WIDTH - first) // len(part)] * len(part)))
    if not keys:
        blocks.append(("p", tr("Keine Kennwerte gewählt.")))
    blocks.append(("p", tr("⟳ veraltet · ◆ eigene Einstellung · ≠ verschiedene Definition · * möglicher Ausreißer · "
                           "[n] Anmerkung unter der Tabelle"), 17))
    blocks += [("p", f"{tr(labels[k])} ≠: {tr('verschiedene Definitionen')}: {', '.join(sorted(mixed[k]))}", 17, False,
                None, 0) for k in keys if k in mixed]
    return blocks + [("p", note, 17, False, None, 0) for note in notes]


def probe_blocks(ser: dict, name: str, members: list[dict], figures: dict, files: dict, paths: bool) -> list:
    blocks = [("p", name, 28, True, 0)]
    for s in members:
        if len(members) > 1:
            blocks.append(("p", s["name"], 24, False, 1))
        if s.get("excluded"):
            blocks.append(("p", tr("Von der Auswertung der Reihe ausgenommen.")))
        own = series.deviations(ser, s)
        for m in series.METHODS:
            path = s["files"].get(m)
            if not path:
                continue
            blocks.append(("p", LABELS[m], 22, False, 2, 60, True))
            result = s.get("results", {}).get(m)
            status = s.get("status", {}).get(m)
            state = tr(status) if status not in (None, "ok") else tr("ausgewertet") if result else tr(uebersicht.PENDING)
            if not Path(path).exists() and status != "Datei nicht gefunden":
                state += " · " + tr("Datei nicht gefunden")
            blocks.append(("p", f"{tr('Datei')}: {file_name(path, paths)} · {tr('Status')}: {state}", 18, False, None, 60))
            if result:
                blocks += [("p", t) for t in series.method_lines(m, result)]
                if why := series.stale(ser, s, m, files):
                    blocks.append(("p", f"⟳ {tr('veraltet')}: {tr(why)}", 18))
                if count := result.get("of"):
                    blocks.append(("p", tr(f"Datei mit {count} Messungen, ausgewertet ist die erste"), 18))
            if LABELS[m] in own:
                blocks.append(("p", "◆ " + tr("eigene Einstellung, weicht von der Reihe ab"), 18))
            drawn = figures.get((s["name"], m))
            if isinstance(drawn, str):
                blocks.append(("p", f"{tr('Abbildung nicht erstellt')}: {tr(drawn)}", 18))
            elif drawn:
                png, width, height = drawn
                label = f"{s['name']} · {LABELS[m]}"
                if result and series.stale(ser, s, m, files):
                    label += " · " + tr("Abbildung aus dem jetzigen Stand, nicht dem der Zahlen")
                scale = min(1.0, MAX_MM / width)
                blocks += [("img", png, label, int(width * scale * 36000), int(height * scale * 36000)),
                           ("p", label, 18)]
    return blocks


def appendix_blocks(ser: dict, names: list[str], keys: list[str], files: dict, paths: bool) -> list:
    rows = [[tr(h) for h in ("Probe", "Methode", "Datei", "Programm", "Stand")]]
    changed = []
    for name, members in members_of(ser, names):
        for s in members:
            who = name if len(members) == 1 else f"{name}\n{s['name']}"
            for m in series.METHODS:
                path = s["files"].get(m)
                if not path:
                    continue
                result = s.get("results", {}).get(m)
                sig = s.get("sig", {}).get(m) or {}
                version = (f"Peakwerk {sig['version']}" if sig.get("version") else tr("nicht erfasst")) if result else "–"
                state = (tr(series.stale(ser, s, m, files)) or tr("aktuell")) if result else \
                    tr(s.get("status", {}).get(m) or uebersicht.PENDING)
                if s.get("excluded"):
                    state += " · " + tr("ausgenommen")
                rows.append([who, LABELS[m], file_name(path, paths), version, state])
                base = ser["template"].get(m, {})
                now = series.template_for(ser, s).get(m, {})
                then = sig.get("set", now) if result else now
                diff = [f"{k} = {json.dumps(then.get(k), ensure_ascii=False)} ({tr('Reihe')}: "
                        f"{json.dumps(base.get(k), ensure_ascii=False)})"
                        for k in sorted({*then, *base}) if then.get(k) != base.get(k)]
                if diff:
                    changed.append(f"◆ {s['name']} · {LABELS[m]}: " + "; ".join(diff))
    own = [spalten.label(spalten.field(ser, k[4:])) for k in keys if k.startswith("syn:")]
    used = [m for m in series.METHODS if any(s["files"].get(m) for _, ms in members_of(ser, names) for s in ms)]
    settings = [[tr("Methode"), tr("Einstellungen der Reihe")]] + [
        [LABELS[m], json.dumps(ser["template"].get(m, {}), ensure_ascii=False) if ser["template"].get(m) else "–"]
        for m in used]
    blocks = [("p", tr("Anhang: Herkunft und Einstellungen"), 28, True, 0),
              ("p", tr("Bei mehreren Messproben je Probe ist die Zahl der Übersicht ihr Mittelwert; die Einzelwerte "
                       "stehen in den Anmerkungen zur Tabelle."), 18),
              ("table", rows, [1900, 1300, 3038, 1500, 1900])]
    if own:
        blocks.append(("p", tr("Eigene Spalten (eingetragen oder importiert, ohne Messdatei)") + ": " + ", ".join(own), 18))
    blocks += [("p", tr("Einstellungen"), 24, False, 1), ("table", settings, [1900, TEXT_WIDTH - 1900]),
               ("p", tr("Abweichungen einzelner Proben"), 24, False, 1)]
    return blocks + [("p", c, 18) for c in changed or [tr("keine")]]


def content(ser: dict, names: list[str], keys: list[str], figures: dict, appendix: bool = True,
            paths: bool = False) -> list:
    """Blöcke für ``write_docx``. ``figures``: (Messprobe, Methode) → (PNG, Breite mm, Höhe mm) oder Fehlertext."""
    files: dict = {}
    keys = [k for k in keys if k in dict(uebersicht.columns(ser))]
    names = [n for n, _ in members_of(ser, names)]
    missing = [f"{s['name']} · {LABELS[m]}: {file_name(p, paths)}" for _, members in members_of(ser, names)
               for s in members for m, p in s["files"].items() if p and not Path(p).exists()]
    blocks = [("p", tr("Projektbericht"), 36, False, 0),
              ("p", f"{date.today():%d.%m.%Y} · Peakwerk {__version__} · {len(names)} {tr('Proben')}")]
    if missing:
        blocks.append(("p", tr("Nicht gefundene Dateien") + ":", 22, False, None, 0, True))
        blocks += [("p", x, 18, False, None, 0) for x in missing]
    blocks.append(("p", tr("Kennwerte"), 28, False, 0))
    blocks += table_blocks(ser, names, keys, files)
    for name, members in members_of(ser, names):
        blocks += probe_blocks(ser, name, members, figures, files, paths)
    if appendix:
        blocks += appendix_blocks(ser, names, keys, files, paths)
    clean = cleaner(ser, paths)
    return [(b[0], [[clean(c) for c in row] for row in b[1]], b[2]) if b[0] == "table"
            else (b[0], clean(b[1]), *b[2:]) if b[0] == "p" else b for b in blocks]


def save(path: Path, blocks: list) -> None:
    """Erst vollständig daneben schreiben, dann ersetzen: eine alte Datei bleibt bei jedem Fehler unversehrt."""
    handle, tmp = tempfile.mkstemp(suffix=".tmp", dir=Path(path).parent)
    os.close(handle)
    try:
        publication_export.write_docx(Path(tmp), blocks)
        os.replace(tmp, path)
    finally:
        Path(tmp).unlink(missing_ok=True)
