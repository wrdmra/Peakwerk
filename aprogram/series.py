"""Messreihen (Roadmap 2.0.0): mehrere Proben mit NMR, IR und HPLC/GC nach einer gemeinsamen Vorlage auswerten,
gegen eine frei wählbare Referenz vergleichen und berichten. Rechenkern ohne Oberfläche.

Die Reihe ist ein JSON-fähiges dict und wird mit der Auswertung (.aprog) gespeichert:
``{"samples": [{"name", "files": {"nmr", "ir", "chrom"}, "excluded", "note", "status", "results", "stamp"}],
"reference": Name oder "", "template": {Methode: Parameter}}``. Nach jeder Probe ruft ``run`` ``save`` auf;
ein abgebrochener Lauf setzt fort und überspringt Methoden, deren Datei und Vorlage unverändert ausgewertet sind.
"""
from __future__ import annotations

import csv
import hashlib
import html
import json
import re
from collections.abc import Callable
from pathlib import Path

from . import __version__

METHODS = ("nmr", "ir", "chrom")
LABELS = {"nmr": "¹H-NMR", "ir": "IR", "chrom": "HPLC/GC"}
TEMPLATE = {"nmr": {"total_h": 0}, "ir": {"prom": 0.05, "baseline": False, "atr": False},
            "chrom": {"t_from": 0.0, "t_to": 0.0, "min_pct": 0.05, "snr": 10.0}}  # t_to 0 = bis zum Ende
IR_EXT = {".jdx", ".dx", ".jcamp", ".spa"}
TABLE_EXT = {".csv", ".txt", ".asc", ".tsv"}
SHIFT_TOL, RT_TOL, PCT_TOL = 0.03, 0.1, 0.5  # ppm, min, Flächen-%-Punkte


def new() -> dict:
    return {"samples": [], "reference": "", "template": json.loads(json.dumps(TEMPLATE))}


def _kind(path: Path) -> str | None:
    """IR oder Chromatogramm an Endung und Namen. shortcut: CSV/TXT nur mit „ir“ bzw. „hplc“/„gc“/„chrom“ im
    Namen; sonst in der Liste von Hand zuordnen."""
    words = set(re.split(r"[^a-z0-9]+", path.stem.lower()))
    if path.suffix.lower() in IR_EXT:
        return "ir"
    if path.suffix.lower() in TABLE_EXT:
        if words & {"hplc", "gc", "lc", "uplc", "chrom"}:
            return "chrom"
        if words & {"ir", "ftir", "atr"}:
            return "ir"
    return None


def _is_1h(exp: Path) -> bool:
    try:
        return "<1H>" in (exp / "acqus").read_text(errors="replace").split("##$NUC1=", 1)[1][:12]
    except (OSError, IndexError):
        return False


def scan(folder: Path) -> list[dict]:
    """Je Unterordner eine Probe: NMR, wenn darin Bruker-Experimente liegen; IR- und Chromatogrammdateien direkt
    im Unterordner. Doppelte Dateien einer Methode bleiben offen (Hinweis), statt eine zu raten."""
    from .nmr import core

    out = []
    for sub in sorted(p for p in Path(folder).iterdir() if p.is_dir()):
        files, notes = {}, []
        h1 = [e for e in core.experiments(sub) if not core.is_2d(e) and _is_1h(e)]
        if h1:
            files["nmr"] = str(h1[0])  # das Experiment selbst: so übernimmt es auch die Projektkopie
        if len(h1) > 1:
            notes.append(f"¹H-NMR: {len(h1)} Experimente, verwendet {h1[0].name}")
        found = {}
        for f in sorted(sub.iterdir()):
            if f.is_file() and (k := _kind(f)):
                found.setdefault(k, []).append(f)
        for k, fs in found.items():
            if len(fs) == 1:
                files[k] = str(fs[0])
            else:
                notes.append(f"{LABELS[k]}: mehrere Dateien ({', '.join(f.name for f in fs)}), bitte zuordnen")
        out.append({"name": sub.name, "files": files, "excluded": False, "note": "; ".join(notes),
                    "status": {}, "results": {}, "stamp": {}})
    return out


def _stamp(method: str, path: str, template: dict) -> str:
    p = Path(path)
    mtime = max([q.stat().st_mtime for q in p.rglob("*") if q.is_file()] or [0]) if p.is_dir() else p.stat().st_mtime
    return hashlib.sha1(json.dumps([method, str(p), mtime, template.get(method)], sort_keys=True).encode()).hexdigest()


def _nmr(path: str, p: dict) -> dict:
    from .nmr import core

    exp = next((e for e in core.experiments(Path(path)) if not core.is_2d(e) and _is_1h(e)), None)
    if exp is None:
        raise ValueError("kein ¹H-Experiment")
    s = core.load(exp)
    core.reference_to_solvent(s)
    mults = core.auto_analyse(s, int(p.get("total_h") or 0) or None)
    return {"experiment": exp.name, "line": core.report(s, mults) if mults else "",
            "signals": [[round(m.center, 3), m.kind, m.nh] for m in mults]}


def _ir(path: str, p: dict) -> dict:
    from .ir import irlib

    r = irlib.analyze(path, p.get("prom", 0.05), baseline=bool(p.get("baseline")), atr=bool(p.get("atr")))
    return {"groups": [[g["group"], round(g["p"], 2)] for g in r["groups"] if g["p"] >= 0.5],
            "bands": [p["cm-1"] for p in sorted(r["peaks"], key=lambda q: -q["rel_int"])[:8]]}


def _chrom(path: str, p: dict) -> dict:
    from .chrom import core

    t, y = core.load(Path(path))
    peaks = core.find(t, y, p.get("t_from", 0.0), p.get("t_to") or None, p.get("min_pct", 0.05), p.get("snr", 10.0))
    main = core.main_peak(peaks)
    return {"peaks": [[round(q.rt, 3), round(q.pct, 2)] for q in peaks],
            "main": [round(main.rt, 3), round(main.pct, 2)] if main else None}


EVALUATE = {"nmr": _nmr, "ir": _ir, "chrom": _chrom}


def evaluate(sample: dict, template: dict) -> tuple[dict, dict]:
    """Vorschau oder Einzelauswertung einer Probe: (Ergebnisse, Status je Methode). Ändert ``sample`` nicht."""
    results, status = {}, {}
    for m in METHODS:
        path = sample["files"].get(m)
        if not path:
            status[m] = "fehlt"
        elif not Path(path).exists():
            status[m] = "Datei nicht gefunden"
        else:
            try:
                results[m] = EVALUATE[m](path, template.get(m, {}))
                status[m] = "ok"
            except (Exception, SystemExit) as exc:  # defekte Messungen sollen die Reihe nicht abbrechen
                status[m] = f"Fehler: {exc}"
    return results, status


def run(series: dict, progress: Callable[[int, int, str], bool] | None = None,
        save: Callable[[], None] | None = None, only: list[str] | None = None) -> int:
    """Alle einbezogenen Proben (oder ``only``) auswerten; unveränderte, bereits ausgewertete Methoden werden
    übersprungen. ``progress(i, n, name)`` gibt False zurück, um abzubrechen; ``save`` sichert nach jeder Probe.
    Gibt die Zahl der neu ausgewerteten Methoden zurück."""
    todo = [s for s in series["samples"] if not s.get("excluded") and (only is None or s["name"] in only)]
    done = 0
    for i, s in enumerate(todo):
        if progress and progress(i, len(todo), s["name"]) is False:
            break
        for m in METHODS:
            path = s["files"].get(m)
            try:
                stamp = _stamp(m, path, series["template"]) if path and Path(path).exists() else ""
            except OSError:
                stamp = ""
            if stamp and s.get("stamp", {}).get(m) == stamp and m in s.get("status", {}):
                continue  # Fortsetzen: gleiche Datei, gleiche Vorlage, schon ausgewertet (auch mit Fehler)
            results, status = evaluate({"files": {m: path}}, series["template"])
            s.setdefault("results", {}).pop(m, None)
            s["results"].update(results)
            s.setdefault("status", {})[m] = status[m]
            s.setdefault("stamp", {})[m] = stamp
            done += status[m] != "fehlt"
        if save:
            save()
    return done


def _reference(series: dict) -> dict | None:
    return next((s for s in series["samples"] if s["name"] == series.get("reference")), None)


def checks(series: dict, sample: dict) -> list[str]:
    """Offene Prüfungen einer Probe: fehlende/fehlerhafte Messungen, Hinweise, Abweichungen von der Referenz."""
    out = [sample["note"]] if sample.get("note") else []
    if sample.get("excluded"):
        return out + ["ausgenommen"]
    for m in METHODS:
        st = sample.get("status", {}).get(m)
        if st is None:
            out.append(f"{LABELS[m]}: " + ("noch nicht ausgewertet" if sample["files"].get(m) else "fehlt"))
        elif st != "ok":
            out.append(f"{LABELS[m]}: {st}")
    ref = _reference(series)
    if ref is None or ref is sample:
        return out
    a, b = ref.get("results", {}), sample.get("results", {})
    if "nmr" in a and "nmr" in b:
        extra = [x for x, *_ in b["nmr"]["signals"] if all(abs(x - y) > SHIFT_TOL for y, *_ in a["nmr"]["signals"])]
        lost = [y for y, *_ in a["nmr"]["signals"] if all(abs(x - y) > SHIFT_TOL for x, *_ in b["nmr"]["signals"])]
        if extra:
            out.append("¹H: zusätzliche Signale " + ", ".join(f"{x:.2f}" for x in extra) + " ppm")
        if lost:
            out.append("¹H: fehlende Signale " + ", ".join(f"{x:.2f}" for x in lost) + " ppm")
    if "ir" in a and "ir" in b:
        ga, gb = {g for g, _ in a["ir"]["groups"]}, {g for g, _ in b["ir"]["groups"]}
        if gb - ga:
            out.append("IR: zusätzlich " + ", ".join(sorted(gb - ga)))
        if ga - gb:
            out.append("IR: fehlt " + ", ".join(sorted(ga - gb)))
    if "chrom" in a and "chrom" in b:
        new = [(rt, pct) for rt, pct in b["chrom"]["peaks"]
               if pct >= PCT_TOL and all(abs(rt - r) > RT_TOL for r, _ in a["chrom"]["peaks"])]
        if new:
            out.append("HPLC/GC: neue Peaks " + ", ".join(f"{rt:.2f} min ({pct:.1f} %)" for rt, pct in new))
        if a["chrom"]["main"] and b["chrom"]["main"] and abs(a["chrom"]["main"][1] - b["chrom"]["main"][1]) >= PCT_TOL:
            out.append(f"HPLC/GC: Hauptpeak {b['chrom']['main'][1]:.1f} % statt {a['chrom']['main'][1]:.1f} %")
    return out


TABLE_HEAD = ["Probe", "Referenz", "¹H-NMR", "Signale", "IR-Gruppen", "Hauptpeak (min)", "Hauptpeak (%)", "Peaks",
              "Offene Prüfungen"]


def table(series: dict) -> list[list[str]]:
    rows = []
    for s in series["samples"]:
        r, st = s.get("results", {}), s.get("status", {})
        nmr, ir, ch = r.get("nmr"), r.get("ir"), r.get("chrom")
        cell = lambda m, text: text if m in r else (st.get(m) or ("—" if not s["files"].get(m) else "offen"))  # noqa: E731
        rows.append([s["name"], "ja" if s["name"] == series.get("reference") else "",
                     cell("nmr", nmr["line"] if nmr else ""), cell("nmr", str(len(nmr["signals"])) if nmr else ""),
                     cell("ir", ", ".join(g for g, _ in ir["groups"]) if ir else ""),
                     cell("chrom", f"{ch['main'][0]:.2f}" if ch and ch["main"] else "–"),
                     cell("chrom", f"{ch['main'][1]:.1f}" if ch and ch["main"] else "–"),
                     cell("chrom", str(len(ch["peaks"])) if ch else ""),
                     "; ".join(checks(series, s)) or "keine"])
    return rows


def files(series: dict) -> list[list[str]]:
    """Verzeichnis der verwendeten Messdateien mit Prüfsumme, Programmversion und Auswerteparametern."""
    rows = []
    for s in series["samples"]:
        for m in METHODS:
            path = s["files"].get(m)
            if not path:
                continue
            p = Path(path)
            parts = sorted(q for q in p.rglob("*") if q.is_file()) if p.is_dir() else [p] if p.exists() else []
            digest = hashlib.sha256()
            for q in parts:
                digest.update(q.relative_to(p).as_posix().encode() if p.is_dir() else b"")
                digest.update(q.read_bytes())
            rows.append([s["name"], LABELS[m], str(p), str(sum(q.stat().st_size for q in parts)) if parts else "fehlt",
                         digest.hexdigest()[:16] if parts else "", f"aprogram {__version__}",
                         json.dumps(series["template"].get(m, {}), ensure_ascii=False, sort_keys=True),
                         s.get("status", {}).get(m, "nicht ausgewertet")])
    return rows


FILES_HEAD = ["Probe", "Methode", "Datei", "Bytes", "SHA-256 (gekürzt)", "Programm", "Parameter", "Status"]


def _csv(path: Path, head: list[str], rows: list[list[str]]) -> None:
    with open(path, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f, delimiter=";")
        w.writerow(head)
        w.writerows([[("'" + c) if c[:1] in "=+-@" else c for c in map(str, r)] for r in rows])


def sample_report(series: dict, sample: dict) -> str:
    esc = html.escape
    r = sample.get("results", {})
    body = [f"<h2>{esc(sample['name'])}</h2>",
            f"<p>Referenz der Reihe: {esc(series.get('reference') or 'keine')}. Programm aprogram {__version__}.</p>"]
    if sample.get("excluded"):
        body.append("<p><b>Von der Auswertung der Reihe ausgenommen.</b></p>")
    for m in METHODS:
        st = sample.get("status", {}).get(m, "nicht ausgewertet" if sample["files"].get(m) else "fehlt")
        body.append(f"<h3>{LABELS[m]}</h3><p>Datei: {esc(sample['files'].get(m) or '—')} · Status: {esc(st)}</p>")
        if m == "nmr" and "nmr" in r:
            body.append(f"<p>{esc(r['nmr']['line'])}</p>")
        elif m == "ir" and "ir" in r:
            body.append("<p>Gruppen (p ≥ 0,5): " + esc(", ".join(f"{g} ({p:.2f})" for g, p in r["ir"]["groups"]) or "keine")
                        + "<br>Stärkste Banden: " + esc(", ".join(map(str, r["ir"]["bands"]))) + " cm⁻¹</p>")
        elif m == "chrom" and "chrom" in r:
            body.append("<p>" + esc(", ".join(f"{rt:.2f} min {pct:.1f} %" for rt, pct in r["chrom"]["peaks"])) + "</p>")
        body.append(f"<p><small>Parameter: {esc(json.dumps(series['template'].get(m, {}), ensure_ascii=False))}</small></p>")
    body.append("<h3>Offene Prüfungen</h3><ul>" + "".join(f"<li>{esc(c)}</li>" for c in checks(series, sample))
                + "</ul>" if checks(series, sample) else "<h3>Offene Prüfungen</h3><p>keine</p>")
    return "<html><head><meta charset='utf-8'></head><body>" + "".join(body) + "</body></html>"


def write_reports(series: dict, folder: Path) -> list[Path]:
    """Probenberichte (HTML), Vergleichstabelle und Dateiverzeichnis (CSV) in einen neuen Ordner schreiben."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=False)
    out = []
    for k, s in enumerate(series["samples"], 1):
        safe = "".join(c if c.isalnum() or c in "-_." else "_" for c in s["name"]) or "probe"
        p = folder / f"{k:02d}_{safe}.html"
        p.write_text(sample_report(series, s), encoding="utf-8")
        out.append(p)
    _csv(folder / "vergleich.csv", TABLE_HEAD, table(series))
    _csv(folder / "messdateien.csv", FILES_HEAD, files(series))
    return out + [folder / "vergleich.csv", folder / "messdateien.csv"]
