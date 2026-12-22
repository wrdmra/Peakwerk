"""Messreihen (Roadmap 2.0.0): mehrere Proben mit NMR, IR, HPLC/GC, UV/Vis, Thermoanalyse und PXRD nach einer gemeinsamen Vorlage auswerten,
gegen eine frei wählbare Referenz vergleichen und berichten. Rechenkern ohne Oberfläche.

Die Reihe ist ein JSON-fähiges dict und wird mit der Auswertung (.aprog) gespeichert:
``{"samples": [{"name", "files": {Methode: Pfad}, "excluded", "note", "status", "results", "stamp"}],
"reference": Name oder "", "template": {Methode: Parameter}}``. Nach jeder Probe ruft ``run`` ``save`` auf;
ein abgebrochener Lauf setzt fort und überspringt Methoden, deren Datei und Vorlage unverändert ausgewertet sind.
"""
from __future__ import annotations

import csv
import hashlib
import html
import json
import re
import sys
from collections.abc import Callable
from pathlib import Path

from . import __version__, wiederholung

METHODS = ("nmr", "ir", "chrom", "uv", "thermal", "xrd")
LABELS = {"nmr": "¹H-NMR", "ir": "IR", "chrom": "HPLC/GC", "uv": "UV/Vis", "thermal": "Thermoanalyse", "xrd": "PXRD"}
TEMPLATE = {"nmr": {"total_h": 0}, "ir": {"prom": 0.05, "baseline": False, "atr": False},
            "chrom": {"t_from": 0.0, "t_to": 0.0, "min_pct": 0.05, "snr": 10.0,  # t_to 0 = bis zum Ende
                      "channel": 1, "quant": None, "dilution": 1.0, "istd_conc": 0.0},
            "uv": {"lo": 200.0, "rel": 0.05},
            "thermal": {"kind": "auto", "min_loss": 0.5, "rate": 10.0, "mass": 0.0, "endo_up": False, "rel": 0.1},
            "xrd": {"anode": "Cu Kα", "min_rel": 2.0, "instr": 0.0, "k": 0.9}}
IR_EXT = {".jdx", ".dx", ".jcamp", ".spa"}
TABLE_EXT = {".csv", ".txt", ".asc", ".tsv", ".xy", ".dat"}
KEYWORDS = {"chrom": {"hplc", "gc", "lc", "uplc", "chrom"}, "ir": {"ir", "ftir", "atr"}, "uv": {"uv", "vis", "uvvis"},
            "thermal": {"tga", "dsc", "sta", "dta"}, "xrd": {"xrd", "pxrd", "xrpd"}}
SHIFT_TOL, RT_TOL, PCT_TOL = 0.03, 0.1, 0.5  # ppm, min, Flächen-%-Punkte
UV_TOL, T_TOL, TT_TOL, LOSS_TOL, XRD_REL = 3.0, 10.0, 0.2, 2.0, 10.0  # nm, °C, ° 2θ, Gew.-%-Punkte, % Intensität


def fill(series: dict) -> dict:
    """Alte Sitzungen (vor 2.4) kennen UV, Thermo und PXRD nicht: fehlende Vorlagenschlüssel mit Standard füllen."""
    tpl = series.setdefault("template", {})
    for m, defaults in TEMPLATE.items():
        for k, v in defaults.items():
            tpl.setdefault(m, {}).setdefault(k, v)
    for sample in series.get("samples", []):
        if "temperature" not in sample:
            sample["temperature"] = temperature(sample.get("files", {}).get("nmr"))
        sample.setdefault("k", None)
        sample["group"] = str(sample.get("group") or "")
    if not isinstance(series.get("repeat", {}), dict):
        del series["repeat"]
    return series


def new() -> dict:
    return {"samples": [], "reference": "", "template": json.loads(json.dumps(TEMPLATE))}


def _kind(path: Path) -> str | None:
    """Methode an Endung und Namen. shortcut: Tabellen (CSV/TXT/XY) nur mit Schlüsselwort im Namen („ir“, „hplc“,
    „uv“, „tga“/„dsc“, „xrd“ …); sonst in der Liste von Hand zuordnen."""
    words = set(re.split(r"[^a-z0-9]+", path.stem.lower()))
    if path.suffix.lower() in IR_EXT:
        return "ir"
    if path.suffix.lower() in TABLE_EXT:
        return next((m for m, kw in KEYWORDS.items() if words & kw), None)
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
                    "status": {}, "results": {}, "stamp": {}, "temperature": temperature(files.get("nmr")), "k": None,
                    "group": ""})
    return out


def _stamp(method: str, path: str, template: dict) -> str:
    p = Path(path)
    mtime = max([q.stat().st_mtime for q in p.rglob("*") if q.is_file()] or [0]) if p.is_dir() else p.stat().st_mtime
    # Version: nach einem Update neu rechnen, sonst stünden alte Ergebnisse unter der neuen Programmversion im Bericht
    return hashlib.sha1(json.dumps([method, str(p), mtime, template.get(method), __version__], sort_keys=True).encode()).hexdigest()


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
    from .ir import analyze

    r = analyze(path, p.get("prom", 0.05), baseline=bool(p.get("baseline")), atr=bool(p.get("atr")))
    return {"groups": [[g["group"], round(g["p"], 2)] for g in r["groups"] if g["p"] >= 0.5],
            "bands": [p["cm-1"] for p in sorted(r["peaks"], key=lambda q: -q["rel_int"])[:8]]}


def _chrom(path: str, p: dict) -> dict:
    from .chrom import core

    t, y = core.load(Path(path), p.get("channel", 1))
    peaks = core.find(t, y, p.get("t_from", 0.0), p.get("t_to") or None, p.get("min_pct", 0.05), p.get("snr", 10.0))
    main = core.main_peak(peaks)
    out = {"peaks": [[round(q.rt, 3), round(q.pct, 2)] for q in peaks],
           "main": [round(main.rt, 3), round(main.pct, 2)] if main else None}
    if method := p.get("quant"):
        from .chrom import quant

        out["content"] = [[r.name, r.value, r.half, method["unit"], "; ".join(r.notes)] for r in
                          quant.quantify(method, peaks, p.get("dilution", 1.0), p.get("istd_conc", 0.0))]
    return out


def _uv(path: str, p: dict) -> dict:
    from .uv import core

    # shortcut: Absorption/%T wie in der Oberfläche; Kubelka-Munk und Tauc nur dort, Kante als Wendetangente
    x, y = core.load(Path(path))
    bands = core.bands(x, y, p.get("lo", 200.0), p.get("rel", 0.05))
    gap = core.band_gap(x, y, bands[-1].nm) if bands else None  # langwelligste Bande
    return {"bands": [[round(b.nm, 1), round(b.a, 4)] for b in bands], "gap": None if gap is None else round(gap, 3)}


def _thermal(path: str, p: dict) -> dict:
    from .thermal import core

    t, y, kind = core.load(Path(path))
    kind = p.get("kind") if p.get("kind") in ("TGA", "DSC") else kind or core.guess_kind(y)
    if kind == "TGA":
        r = core.tga(t, y, p.get("min_loss", 0.5))
        return {"kind": "TGA", "steps": [[round(s.start, 1), round(s.end, 1), round(s.onset, 1), round(s.dtg_peak, 1),
                                          round(s.loss, 2)] for s in r.steps],
                "td5": None if r.td5 is None else round(r.td5, 1), "residue": round(r.residue, 2),
                "t_end": round(r.t_end, 1)}
    unit = core.signal_unit(Path(path))
    mass = 0.0 if unit == "W/g" else p.get("mass", 0.0)
    ev = core.dsc(t, y, p.get("rate", 10.0), mass, bool(p.get("endo_up")), p.get("rel", 0.1), unit)
    return {"kind": "DSC", "events": [[e.kind, round(e.onset, 1), round(e.peak, 1), round(e.end, 1),
                                       None if e.enthalpy is None else round(e.enthalpy, 1)] for e in ev]}


def _xrd(path: str, p: dict) -> dict:
    from .xrd import core

    lam = core.ANODES.get(p.get("anode", "Cu Kα"), core.ANODES["Cu Kα"])
    tt, y = core.load(Path(path), lam)
    refl = core.reflexes(tt, y, lam, p.get("min_rel", 2.0), p.get("instr", 0.0), p.get("k", 0.9))
    return {"reflexes": [[round(r.two_theta, 3), round(r.d, 4), round(r.rel, 1), round(r.fwhm, 3)] for r in refl]}


EVALUATE = {"nmr": _nmr, "ir": _ir, "chrom": _chrom, "uv": _uv, "thermal": _thermal, "xrd": _xrd}


def evaluate(sample: dict, template: dict, methods: tuple[str, ...] | None = None) -> tuple[dict, dict]:
    """Vorschau oder Einzelauswertung einer Probe: (Ergebnisse, Status je Methode). Ändert ``sample`` nicht.
    Ohne ``methods``: NMR, IR, HPLC/GC und jede Methode mit Datei."""
    results, status = {}, {}
    template = fill({"template": dict(template)})["template"]
    for m in methods or tuple(m for m in METHODS if m in METHODS[:3] or sample["files"].get(m)):
        path = sample["files"].get(m)
        if not path:
            status[m] = "fehlt"
        elif not Path(path).exists():
            status[m] = "Datei nicht gefunden"
        else:
            try:
                results[m] = EVALUATE[m](path, template[m])
                status[m] = "ok"
            except (Exception, SystemExit) as exc:  # defekte Messungen sollen die Reihe nicht abbrechen
                status[m] = f"Fehler: {exc}"
    return results, status


def template_for(series: dict, sample: dict) -> dict:
    """Vorlage der Reihe, je Methode überlagert mit der Einstellung der Probe (``sample["template"]``, optional)."""
    own = sample.get("template") or {}
    return {m: {**v, **own.get(m, {})} for m, v in series["template"].items()}


def deviations(series: dict, sample: dict) -> list[str]:
    """Namen der Methoden, deren Einstellung für die Probe von der Reihe abweicht."""
    own = template_for(series, sample)
    return [LABELS[m] for m, v in series["template"].items() if own[m] != v and m in LABELS]


def run(series: dict, progress: Callable[[int, int, str], bool] | None = None,
        save: Callable[[], None] | None = None, only: list[str] | None = None) -> int:
    """Alle einbezogenen Proben (oder ``only``) auswerten; unveränderte, bereits ausgewertete Methoden werden
    übersprungen. ``progress(i, n, name)`` gibt False zurück, um abzubrechen; ``save`` sichert nach jeder Probe.
    Gibt die Zahl der neu ausgewerteten Methoden zurück."""
    fill(series)
    todo = [s for s in series["samples"] if not s.get("excluded") and (only is None or s["name"] in only)]
    done = 0
    for i, s in enumerate(todo):
        if progress and progress(i, len(todo), s["name"]) is False:
            break
        tpl = template_for(series, s)
        for m in active(series):
            path = s["files"].get(m)
            try:
                stamp = _stamp(m, path, tpl) if path and Path(path).exists() else ""
            except OSError:
                stamp = ""
            if stamp and s.get("stamp", {}).get(m) == stamp and m in s.get("status", {}):
                continue  # Fortsetzen: gleiche Datei, gleiche Vorlage, schon ausgewertet (auch mit Fehler)
            results, status = evaluate({"files": {m: path}}, tpl, (m,))
            s.setdefault("results", {}).pop(m, None)
            s["results"].update(results)
            s.setdefault("status", {})[m] = status[m]
            s.setdefault("stamp", {})[m] = stamp
            done += status[m] != "fehlt"
        if save:
            save()
    return done


def active(series: dict) -> tuple[str, ...]:
    """Methoden der Reihe: NMR, IR, HPLC/GC immer, UV/Thermo/PXRD nur, wenn eine Probe eine Datei dafür hat."""
    return tuple(m for m in METHODS if m in METHODS[:3] or any(s["files"].get(m) for s in series["samples"]))


def _unmatched(a: list[float], b: list[float], tol: float) -> list[float]:
    return [x for x in a if all(abs(x - y) > tol for y in b)]


def tr(text: str) -> str:
    """Übersetzen nur, wenn die Oberfläche geladen ist: die Stapelauswertung bleibt ohne Qt (dort deutsch)."""
    i18n = sys.modules.get(f"{__package__}.i18n")
    return i18n.tr(text) if i18n else text


def line(m: str, r: dict) -> str:
    """Kurzfassung eines UV-, Thermo- oder PXRD-Ergebnisses für Tabelle, Bericht und Vorschau."""
    if m == "uv":
        gap = tr(f"; Kante {r['gap']:.2f} eV") if r["gap"] else ""
        return "λmax " + (", ".join(f"{nm:.0f}" for nm, _ in r["bands"]) or tr("keine")) + " nm" + gap
    if m == "thermal" and r["kind"] == "TGA":
        td5 = f"Td5 {r['td5']:.0f} °C; " if r["td5"] else ""
        return (f"TGA: {td5}" + ", ".join(tr(f"−{s[4]:.1f} % bei {s[3]:.0f} °C") for s in r["steps"])
                + tr(f"; Rest {r['residue']:.1f} % bei {r['t_end']:.0f} °C"))
    if m == "thermal":
        return "DSC: " + (", ".join(f"{'endo' if e[0] == 'endo' else 'exo'} {e[2]:.1f} °C" for e in r["events"]) or tr("keine"))
    if m == "xrd":
        top = sorted(r["reflexes"], key=lambda q: -q[2])[:8]
        return tr(f"{len(r['reflexes'])} Reflexe, stärkste 2θ: ") + ", ".join(f"{q[0]:.2f}°" for q in top)
    return ""


def _reference(series: dict) -> dict | None:
    return next((s for s in series["samples"] if s["name"] == series.get("reference")), None)


def content_text(r: dict) -> str:
    """Gehalte eines HPLC/GC-Ergebnisses: 'Coffein 0.51 ± 0.02 mg/mL (Warnung)'."""
    if not r.get("content"):
        return ""
    from .chrom.quant import number

    return "; ".join(f"{name} " + number(value, half, unit)
                     + (f" ({note})" if note else "") for name, value, half, unit, note in r["content"])


def checks(series: dict, sample: dict) -> list[str]:
    """Offene Prüfungen einer Probe: fehlende/fehlerhafte Messungen, Hinweise, Abweichungen von der Referenz."""
    out = [sample["note"]] if sample.get("note") else []
    if sample.get("excluded"):
        return out + [tr("ausgenommen")]
    for m in active(series):
        st = sample.get("status", {}).get(m)
        if st is None:
            out.append(f"{LABELS[m]}: " + tr("noch nicht ausgewertet" if sample["files"].get(m) else "fehlt"))
        elif st != "ok":
            out.append(f"{LABELS[m]}: {tr(st)}")
    for name, _value, _half, _unit, note in sample.get("results", {}).get("chrom", {}).get("content") or []:
        if note:
            out.append(f"HPLC/GC: {name} {tr(note)}")
    ref = _reference(series)
    if ref is None or ref is sample:
        return out
    a, b = ref.get("results", {}), sample.get("results", {})
    if "nmr" in a and "nmr" in b:
        extra = [x for x, *_ in b["nmr"]["signals"] if all(abs(x - y) > SHIFT_TOL for y, *_ in a["nmr"]["signals"])]
        lost = [y for y, *_ in a["nmr"]["signals"] if all(abs(x - y) > SHIFT_TOL for x, *_ in b["nmr"]["signals"])]
        if extra:
            out.append(tr("¹H: zusätzliche Signale " + ", ".join(f"{x:.2f}" for x in extra) + " ppm"))
        if lost:
            out.append(tr("¹H: fehlende Signale " + ", ".join(f"{x:.2f}" for x in lost) + " ppm"))
    if "ir" in a and "ir" in b:
        ga, gb = {g for g, _ in a["ir"]["groups"]}, {g for g, _ in b["ir"]["groups"]}
        if gb - ga:
            out.append(tr("IR: zusätzlich " + ", ".join(map(tr, sorted(gb - ga)))))
        if ga - gb:
            out.append(tr("IR: fehlt " + ", ".join(map(tr, sorted(ga - gb)))))
    if "chrom" in a and "chrom" in b:
        new = [(rt, pct) for rt, pct in b["chrom"]["peaks"]
               if pct >= PCT_TOL and all(abs(rt - r) > RT_TOL for r, _ in a["chrom"]["peaks"])]
        if new:
            out.append(tr("HPLC/GC: neue Peaks " + ", ".join(f"{rt:.2f} min ({pct:.1f} %)" for rt, pct in new)))
        if a["chrom"]["main"] and b["chrom"]["main"] and abs(a["chrom"]["main"][1] - b["chrom"]["main"][1]) >= PCT_TOL:
            out.append(tr(f"HPLC/GC: Hauptpeak {b['chrom']['main'][1]:.1f} % statt {a['chrom']['main'][1]:.1f} %"))
    if "uv" in a and "uv" in b:
        pa, pb = [x for x, _ in a["uv"]["bands"]], [x for x, _ in b["uv"]["bands"]]
        if extra := _unmatched(pb, pa, UV_TOL):
            out.append(tr("UV/Vis: zusätzliche Banden " + ", ".join(f"{x:.0f}" for x in extra) + " nm"))
        if lost := _unmatched(pa, pb, UV_TOL):
            out.append(tr("UV/Vis: fehlende Banden " + ", ".join(f"{x:.0f}" for x in lost) + " nm"))
    if "thermal" in a and "thermal" in b:
        out += _thermal_checks(a["thermal"], b["thermal"])
    if "xrd" in a and "xrd" in b:
        ra = [x for x, _, rel, _ in a["xrd"]["reflexes"] if rel >= XRD_REL]
        rb = [x for x, _, rel, _ in b["xrd"]["reflexes"] if rel >= XRD_REL]
        if extra := _unmatched(rb, ra, TT_TOL):
            out.append(tr("PXRD: zusätzliche Reflexe " + ", ".join(f"{x:.2f}" for x in extra) + "° 2θ"))
        if lost := _unmatched(ra, rb, TT_TOL):
            out.append(tr("PXRD: fehlende Reflexe " + ", ".join(f"{x:.2f}" for x in lost) + "° 2θ"))
    return out


def _thermal_checks(a: dict, b: dict) -> list[str]:
    if a["kind"] != b["kind"]:
        return [f"Thermoanalyse: {b['kind']} statt {a['kind']}"]
    out = []
    if a["kind"] == "TGA":  # Stufen über die Temperatur des DTG-Maximums zuordnen
        sa, sb = {x[3]: x[4] for x in a["steps"]}, {x[3]: x[4] for x in b["steps"]}
        if extra := _unmatched(list(sb), list(sa), T_TOL):
            out.append(tr("TGA: zusätzliche Stufen bei " + ", ".join(f"{x:.0f}" for x in extra) + " °C"))
        if lost := _unmatched(list(sa), list(sb), T_TOL):
            out.append(tr("TGA: fehlende Stufen bei " + ", ".join(f"{x:.0f}" for x in lost) + " °C"))
        for t, loss in sa.items():
            near = [(abs(t - u), v) for u, v in sb.items() if abs(t - u) <= T_TOL]
            if near and abs(min(near)[1] - loss) >= LOSS_TOL:
                out.append(tr(f"TGA: Stufe {t:.0f} °C verliert {min(near)[1]:.1f} % statt {loss:.1f} %"))
    else:
        pa, pb = [(e[0], e[2]) for e in a["events"]], [(e[0], e[2]) for e in b["events"]]
        for k, label in (("endo", "endotherme"), ("exo", "exotherme")):
            ta, tb = [t for kk, t in pa if kk == k], [t for kk, t in pb if kk == k]
            if extra := _unmatched(tb, ta, T_TOL):
                out.append(tr(f"DSC: zusätzliche {label} Signale " + ", ".join(f"{x:.0f}" for x in extra) + " °C"))
            if lost := _unmatched(ta, tb, T_TOL):
                out.append(tr(f"DSC: fehlende {label} Signale " + ", ".join(f"{x:.0f}" for x in lost) + " °C"))
    return out


# ------------------------------------------------------------------ Trend über die Reihe

def _main_band(bands: list) -> float | None:
    """λmax der stärksten Bande, unabhängig von ihrer Lage, mit derselben Sättigungsgrenze wie im Vergleich."""
    if not bands:
        return None
    from .uv.core import SATURATION

    nm, a = max(bands, key=lambda b: b[1])
    return nm if a <= SATURATION else None


# Kennwerte je Methode: (Toleranz für „gleiche Stelle“, Funktion Ergebnis → [(Lage, {Kennwert: Wert})]) und
# Kennwerte ohne Lage (Ergebnis → {Kennwert: Wert}). Ein Trend-Schlüssel ist "methode:kennwert" oder "methode:kennwert@lage".
POSITIONAL = {
    "ir": (10.0, lambda r: [(b, {"band": b}) for b in r["bands"]]),  # Toleranz wie im Vergleich
    "nmr": (SHIFT_TOL, lambda r: [(c, {"integral": nh}) for c, _, nh in r["signals"]]),
    "chrom": (RT_TOL, lambda r: [(rt, {"pct": pct}) for rt, pct in r["peaks"]]),
    "uv": (UV_TOL, lambda r: [(nm, {"lmax": nm, "abs": a}) for nm, a in r["bands"]]),
    "thermal": (T_TOL, lambda r: [(s[3], {"loss": s[4], "onset": s[2]}) for s in r.get("steps", [])]
                + [(e[2], {"peak": e[2], "onset": e[1], "dh": e[4]}) for e in r.get("events", [])]),
    "xrd": (TT_TOL, lambda r: [(x, {"2theta": x, "rel": rel, "fwhm": w}) for x, _, rel, w in r["reflexes"]]),
}
GLOBAL = {
    "chrom": lambda r: {"main_pct": r["main"][1], "main_rt": r["main"][0]} if r["main"] else {},
    "uv": lambda r: {"gap": r["gap"], "lmax_main": _main_band(r["bands"])},
    "thermal": lambda r: {"td5": r["td5"], "residue": r["residue"]} if r["kind"] == "TGA" else {},
}
WHAT = {"integral": "Integral (H)", "pct": "Fläche (%)", "main_pct": "Hauptpeak (%)", "main_rt": "Hauptpeak (min)",
        "lmax": "λmax (nm)", "lmax_main": "λmax der stärksten Bande (nm)",
        "band": "Bande (cm⁻¹)", "abs": "Absorption", "gap": "Bandlücke (eV)", "loss": "Masseverlust (%)",
        "onset": "Onset (°C)", "peak": "Peak (°C)", "dh": "ΔH (J/g)", "td5": "Td5 (°C)", "residue": "Rückstand (%)",
        "2theta": "2θ (°)", "rel": "rel. Intensität (%)", "fwhm": "Halbwertsbreite (°)"}
UNIT_POS = {"ir": "cm⁻¹", "nmr": "ppm", "chrom": "min", "uv": "nm", "thermal": "°C", "xrd": "° 2θ"}


def trend_keys(series: dict) -> list[tuple[str, str]]:
    """Alle Kennwerte, die die ausgewerteten Proben hergeben: (Schlüssel, Anzeigename). Lagen aller Proben werden
    innerhalb der Toleranz zusammengefasst."""
    keys: dict[str, str] = {}
    for m in METHODS:
        tol, pos = POSITIONAL.get(m, (0, None))
        found: dict[str, list[float]] = {}
        for s in series["samples"]:
            if s.get("excluded") or m not in s.get("results", {}):
                continue
            r = s["results"][m]
            for what in (GLOBAL.get(m, lambda _: {})(r)):
                keys[f"{m}:{what}"] = f"{LABELS[m]}: {WHAT[what]}"
            for x, vals in pos(r) if pos else []:
                for what in vals:
                    found.setdefault(what, []).append(x)
        for what, xs in found.items():
            centers: list[float] = []
            for x in sorted(xs):
                if not centers or x - centers[-1] > tol:
                    centers.append(x)
            for c in centers:
                keys[f"{m}:{what}@{c:.2f}"] = f"{LABELS[m]}: {WHAT[what]} bei {c:.2f} {UNIT_POS[m]}"
    return sorted(keys.items())


def trend(series: dict, key: str) -> list[tuple[str, float | None]]:
    """Wert des Kennwerts ``key`` je Probe in Listenreihenfolge; ``None`` bei ausgenommener Probe, fehlender
    Messung oder wenn die Stelle (±Toleranz) in der Probe nicht vorkommt."""
    head, _, at = key.partition("@")
    m, _, what = head.partition(":")
    out = []
    for s in series["samples"]:
        r = None if s.get("excluded") else s.get("results", {}).get(m)
        val = None
        if r is not None and at:
            tol, pos = POSITIONAL[m]
            near = [(abs(x - float(at)), vals[what]) for x, vals in pos(r) if what in vals and abs(x - float(at)) <= tol]
            val = min(near, key=lambda q: q[0])[1] if near else None
        elif r is not None and m in GLOBAL:
            val = GLOBAL[m](r).get(what)
        out.append((s["name"], None if val is None else float(val)))
    return out


# Nachkommastellen ohne Streuung, wie in den Tabellen der Reiter bzw. des Vergleichs
TREND_FMT = {"lmax": ".1f", "lmax_main": ".1f", "band": ".0f", "gap": ".2f", "integral": ".2f", "pct": ".2f", "main_pct": ".1f", "main_rt": ".2f",
             "2theta": ".2f", "onset": ".1f", "peak": ".1f", "td5": ".0f"}
REPLICATE_HEAD = ["Gruppe", "Wiederholt", "Kennwert", "Mittelwert ± SD", "Δ Referenzgruppe", "Einzelwerte"]


def replicates(series: dict) -> list[list[str]]:
    """Statistik der Probengruppen (``sample["group"]``): je Gruppe und Kennwert Mittelwert ± SD (n), Δ gegen die
    Gruppe der Referenzprobe (sonst die erste) mit fortgepflanzter Streuung und alle Einzelwerte, auch die
    ausgenommenen."""
    samples = series["samples"]
    groups = list(dict.fromkeys(s["group"] for s in samples if s.get("group")))
    if not groups:
        return []
    ref = _reference(series)
    ref_members = [i for i, s in enumerate(samples)
                   if ref and (s is ref or ref.get("group") and s.get("group") == ref["group"])] \
        or [i for i, s in enumerate(samples) if s.get("group") == groups[0]]
    everyone = {**series, "samples": [{**s, "excluded": False} for s in samples]}  # ausgenommene mit auflisten
    keys = [(key, label, [v for _, v in trend(everyone, key)]) for key, label in trend_keys(everyone)]
    rows = []
    for group in groups:
        members = [i for i, s in enumerate(samples) if s.get("group") == group]
        kind = tr(wiederholung.repeat_text(series.get("repeat"), group))
        for key, label, values in keys:
            used = [None if samples[i].get("excluded") else values[i] for i in members]
            stat = wiederholung.stats(used)
            if not any(values[i] is not None for i in members):
                continue
            fmt = TREND_FMT.get(key.partition("@")[0].partition(":")[2], ".4g")
            delta = ""
            if members != ref_members:
                base = wiederholung.stats([None if samples[i].get("excluded") else values[i] for i in ref_members])
                delta = wiederholung.fmt(wiederholung.difference(stat, base), fmt, sign=True, count=False)
            flagged = wiederholung.outliers(used)
            single = []
            for j, i in enumerate(members):
                mark = tr("ausgeschlossen") if samples[i].get("excluded") else tr("Ausreißer?") if j in flagged else ""
                value = "–" if values[i] is None else format(values[i], fmt)
                single.append(f"{samples[i]['name']}: {value}" + (f" ({mark})" if mark else ""))
            rows.append([group, kind, tr(label), wiederholung.fmt(stat, fmt), delta, "; ".join(single)])
    return rows


TABLE_HEAD = ["Probe", "Referenz", "¹H-NMR", "Signale", "IR-Gruppen", "Hauptpeak (min)", "Hauptpeak (%)", "Peaks",
              "UV/Vis", "Thermoanalyse", "PXRD", "Offene Prüfungen", "Temperatur (K)", "k (1/s)", "Gehalt (HPLC/GC)", "Gruppe",
              "Wiederholt"]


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
                     *(cell(m, line(m, r[m]) if m in r else "") for m in ("uv", "thermal", "xrd")),
                     "; ".join(checks(series, s)) or "keine",
                     str(s.get("temperature") or ""), str(s.get("k") or ""),
                     content_text(ch) if ch else "", s.get("group", ""),
                     wiederholung.repeat_text(series.get("repeat"), s["group"]) if s.get("group") else ""])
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
                         digest.hexdigest()[:16] if parts else "", f"Peakwerk {__version__}",
                         json.dumps(template_for(series, s).get(m, {}), ensure_ascii=False, sort_keys=True),
                         s.get("status", {}).get(m, "nicht ausgewertet"),
                         "ja" if LABELS[m] in deviations(series, s) else ""])
    return rows


FILES_HEAD = ["Probe", "Methode", "Datei", "Bytes", "SHA-256 (gekürzt)", "Programm", "Parameter", "Status",
              "Einstellung weicht von der Reihe ab"]


def _csv(path: Path, head: list[str], rows: list[list[str]]) -> None:
    with open(path, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f, delimiter=";")
        w.writerow([tr(c) for c in head])
        w.writerows([[("'" + c) if c.startswith(("=", "+", "-", "@")) else c for c in (tr(str(v)) for v in r)] for r in rows])


def sample_report(series: dict, sample: dict, include_head=False) -> str:
    esc = html.escape
    r = sample.get("results", {})
    body = [f"<h2>{esc(sample['name'])}</h2>",
            "<p>" + esc(tr(f"Referenz der Reihe: {series.get('reference') or tr('keine')}. Programm Peakwerk {__version__}.")) + "</p>"]
    if sample.get("excluded"):
        body.append(f"<p><b>{tr('Von der Auswertung der Reihe ausgenommen.')}</b></p>")
    for m in active(series):
        st = sample.get("status", {}).get(m, "nicht ausgewertet" if sample["files"].get(m) else "fehlt")
        body.append(f"<h3>{LABELS[m]}</h3><p>{tr('Datei')}: {esc(sample['files'].get(m) or '—')} · Status: {esc(tr(st))}</p>")
        if m == "nmr" and "nmr" in r:
            body.append(f"<p>{esc(r['nmr']['line'])}</p>")
        elif m == "ir" and "ir" in r:
            body.append(f"<p>{tr('Gruppen (p ≥ 0,5)')}: " + esc(", ".join(f"{tr(g)} ({p:.2f})" for g, p in r["ir"]["groups"]) or tr("keine"))
                        + f"<br>{tr('Stärkste Banden')}: " + esc(", ".join(map(str, r["ir"]["bands"]))) + " cm⁻¹</p>")
        elif m == "chrom" and "chrom" in r:
            body.append("<p>" + esc(", ".join(f"{rt:.2f} min {pct:.1f} %" for rt, pct in r["chrom"]["peaks"])) + "</p>")
            if r["chrom"].get("content"):
                body.append(f"<p>{tr('Gehalt (95 %)')}: {esc(content_text(r['chrom']))}</p>")
        elif m in r:
            body.append(f"<p>{esc(line(m, r[m]))}</p>")
        body.append(f"<p><small>{tr('Parameter')}: {esc(json.dumps(template_for(series, sample).get(m, {}), ensure_ascii=False))}</small></p>")
    if group := sample.get("group"):
        rows = [r for r in replicates(series) if r[0] == group]
        body.append(f"<h3>{tr('Wiederholmessungen')}: {esc(group)}</h3><p>{tr('Wiederholt')}: "
                    + esc(tr(wiederholung.repeat_text(series.get("repeat"), group))) + "</p><table border='1'><tr>"
                    + "".join(f"<th>{esc(tr(h))}</th>" for h in REPLICATE_HEAD[2:]) + "</tr>"
                    + "".join("<tr>" + "".join(f"<td>{esc(c)}</td>" for c in r[2:]) + "</tr>" for r in rows) + "</table>")
    if dev := deviations(series, sample):
        body.append(f"<p><b>{tr('Einstellung weicht von der Reihe ab')}:</b> {esc(', '.join(dev))}</p>")
    title = f"<h3>{tr('Offene Prüfungen')}</h3>"
    body.append(title + "<ul>" + "".join(f"<li>{esc(c)}</li>" for c in checks(series, sample)) + "</ul>"
                if checks(series, sample) else title + f"<p>{tr('keine')}</p>")
    if include_head:
        from . import reporthead
        import base64
        head = reporthead.active()
        lines = reporthead.lines(head)
        logo, _ = reporthead.logo(head)
        header = "<br>".join(esc(line) for line in lines)
        if logo:
            mime = "png" if logo.extension == "png" else "jpeg"
            data = base64.b64encode(logo.data).decode("ascii")
            header = f'<img style="max-height:25mm;max-width:100%" src="data:image/{mime};base64,{data}"><br>' + header
        if header:
            body.insert(0, f"<header>{header}</header>")
        # shortcut: HTML hat keine feste Seiteneinteilung; Seitenzahlen im PDF verwenden.
        if head.footer_text.strip():
            body.append(f"<footer>{esc(head.footer_text)}</footer>")
    return "<html><head><meta charset='utf-8'></head><body>" + "".join(body) + "</body></html>"


def write_reports(series: dict, folder: Path, pdf=False, include_head=False) -> list[Path]:
    """Probenberichte (HTML), Vergleichstabelle und Dateiverzeichnis (CSV) in einen neuen Ordner schreiben."""
    fill(series)
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=False)
    out = []
    for k, s in enumerate(series["samples"], 1):
        safe = "".join(c if c.isalnum() or c in "-_." else "_" for c in s["name"]) or "probe"
        if pdf:
            from PySide6.QtGui import QTextDocument
            from .ui import save_pdf
            p = folder / f"{k:02d}_{safe}.pdf"
            doc = QTextDocument()
            doc.setHtml(sample_report(series, s, include_head=False))
            save_pdf(doc, p)
        else:
            p = folder / f"{k:02d}_{safe}.html"
            p.write_text(sample_report(series, s, include_head=include_head), encoding="utf-8")
        out.append(p)
    _csv(folder / "vergleich.csv", TABLE_HEAD, table(series))
    _csv(folder / "messdateien.csv", FILES_HEAD, files(series))
    out += [folder / "vergleich.csv", folder / "messdateien.csv"]
    if rows := replicates(series):
        _csv(folder / "wiederholungen.csv", REPLICATE_HEAD, rows)
        out.append(folder / "wiederholungen.csv")
    return out


def temperature(path):
    """Temperatur in K aus acqus (TE bzw. TEMP), falls angegeben."""
    if not path:
        return None
    try:
        text = (Path(path) / "acqus").read_text(errors="replace")
    except OSError:
        return None
    for key in ("TE", "TEMP"):
        match = re.search(r"^##\$" + key + r"=\s*([-+0-9.eE]+)", text, re.M)
        if match:
            try:
                value = float(match[1])
                if value > 0:
                    return value
            except ValueError:
                pass
    return None


def arrhenius_rows(series):
    import math
    rows = []
    for sample in series["samples"]:
        if sample.get("excluded"):
            continue
        t, k = sample.get("temperature"), sample.get("k")
        if k is None:
            continue
        if t is None:
            raise ValueError("Temperatur fehlt für eine Probe mit k.")
        if not math.isfinite(t) or not math.isfinite(k) or t <= 0 or k <= 0:
            raise ValueError("Temperatur und k müssen positiv sein.")
        rows.append((t, k))
    if len(rows) < 3:
        raise ValueError("Mindestens drei Proben mit Temperatur und k erforderlich.")
    return rows
