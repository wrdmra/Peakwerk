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
from importlib import import_module
from pathlib import Path

from . import __version__, vergleich, wiederholung

METHODS = ("nmr", "ir", "chrom", "uv", "thermal", "xrd", "dls", "pl", "raman", "cd", "cv",
           "ms", "epr", "decay", "cif")
LABELS = {"nmr": "¹H-NMR", "ir": "IR", "chrom": "HPLC/GC", "uv": "UV/Vis", "thermal": "Thermoanalyse", "xrd": "PXRD",
          "dls": "DLS", "pl": "Fluoreszenz", "raman": "Raman", "cd": "CD", "cv": "CV",
          "ms": "MS", "epr": "EPR", "decay": "Lebensdauer", "cif": "CIF"}
TEMPLATE = {"nmr": {"total_h": 0}, "ir": {"prom": 0.05, "baseline": False, "atr": False},
            "chrom": {"t_from": 0.0, "t_to": 0.0, "min_pct": 0.05, "snr": 10.0,  # t_to 0 = bis zum Ende
                      "channel": 1, "quant": None, "dilution": 1.0, "istd_conc": 0.0},
            "uv": {"lo": 200.0, "rel": 0.05},
            "thermal": {"kind": "auto", "min_loss": 0.5, "rate": 10.0, "mass": 0.0, "endo_up": False, "rel": 0.1},
            "xrd": {"anode": "Cu Kα", "min_rel": 2.0, "instr": 0.0, "k": 0.9},
            # Vorgaben wie in den Reitern (DLS: Kumulantenanalyse aus g2)
            "dls": {"t": 25.0, "eta": 0.8872, "n": 1.33, "lam": 633.0, "theta": 173.0},
            "pl": {"lo": 0.0, "rel": 0.1},
            "raman": dict(vergleich.DEFAULTS["raman"]),
            "cd": dict(vergleich.DEFAULTS["cd"]),
            "cv": {k: vergleich.DEFAULTS["cv"][k] for k in ("ref", "ref_name", "cycle", "rel")},
            "ms": {}, "epr": {"nu": 9.4, "rel": 0.1, "multiplet": True}, "decay": {"n": 1}, "cif": {}}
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
        own = tpl.setdefault(m, {})
        for k, v in defaults.items():
            own.setdefault(k, v)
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


def file_key(path) -> list[int]:
    """[Änderungszeit in ns, Größe] der Messung (Ordner: über alle Dateien darin)."""
    p = Path(path)
    stats = [q.stat() for q in p.rglob("*") if q.is_file()] if p.is_dir() else [p.stat()]
    return [max((s.st_mtime_ns for s in stats), default=0), sum(s.st_size for s in stats)]


def _stamp(method: str, path: str, template: dict) -> str:
    # Version: nach einem Update neu rechnen, sonst stünden alte Ergebnisse unter der neuen Programmversion im Bericht
    return hashlib.sha1(json.dumps([method, str(path), file_key(path), template.get(method), __version__],
                                   sort_keys=True).encode()).hexdigest()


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
    from .ir.status import OPEN, YES, state

    return {"groups": [[g["group"], round(g["p"], 2)] for g in r["groups"] if state(g) == YES],
            "open": [g["group"] for g in r["groups"] if state(g) == OPEN],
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
    out = {"bands": [[round(b.nm, 1), round(b.a, 4)] for b in bands], "gap": None if gap is None else round(gap, 3)}
    for key, direct in (("tauc_d", True), ("tauc_i", False)):  # wie im Reiter: automatischer Bereich, ohne Kubelka-Munk
        t = core.tauc(x, y, direct)
        out[key] = None if t is None else round(t.eg, 3)
    return out


def _thermal(path: str, p: dict) -> dict:
    from .thermal import core

    raw, kind, segs = core.read(Path(path))  # Segment wie im Reiter und im Vergleich; Wahl je Probe
    i = p.get("segment")
    i = core.default_segment(segs) if i is None or not 0 <= i < len(segs) else i
    t, y = core.cut(raw, segs[i])
    if len(t) < 10:
        raise ValueError(f"Segment zu kurz in {path}")
    choice = {"seg_kind": f"{segs[i].kind} {sum(s.kind == segs[i].kind for s in segs[:i + 1])}",
              "own_segment": p.get("segment") is not None}
    kind = p.get("kind") if p.get("kind") in ("TGA", "DSC") else kind or core.guess_kind(y)
    if kind == "TGA":
        r = core.tga(t, y, p.get("min_loss", 0.5))
        return {"kind": "TGA", "steps": [[round(s.start, 1), round(s.end, 1), round(s.onset, 1), round(s.dtg_peak, 1),
                                          round(s.loss, 2)] for s in r.steps],
                "td5": None if r.td5 is None else round(r.td5, 1), "residue": round(r.residue, 2),
                "t_end": round(r.t_end, 1), **choice,
                "values": {"dtg_max": max(r.steps, key=lambda s: s.loss).dtg_peak} if r.steps else {}}
    unit = core.signal_unit(Path(path))
    mass = 0.0 if unit == "W/g" else p.get("mass", 0.0)
    cfg = vergleich.config("dsc", {**p, "mass": mass}, {"unit_w": unit})
    ev, main = vergleich.choices("dsc", t, y, cfg)  # alle Übergänge und der gewählte, sonst die Vorgabe
    values = {} if main is None else {"main_onset": main.onset, "main_peak": main.peak, "main_dh": main.enthalpy}
    return {"kind": "DSC", **choice, "own_pick": p.get("pick") is not None, "at": main and main.peak,
            "values": values, "events": [[e.kind, round(e.onset, 1), round(e.peak, 1), round(e.end, 1),
                                       None if e.enthalpy is None else round(e.enthalpy, 1)] for e in ev]}


def _xrd(path: str, p: dict) -> dict:
    from .xrd import core

    lam = core.wavelength_of(p.get("anode", "Cu Kα"))
    tt, y, info = core.read(Path(path), lam)
    anode = info.get("anode") or p.get("anode", "Cu Kα")
    lam = core.wavelength_of(anode)  # die λ der Datei gilt vor der Vorlage
    refl = core.reflexes(tt, y, lam, p.get("min_rel", 2.0), p.get("instr", 0.0), p.get("k", 0.9))
    values = {}
    if refl:  # stärkster Reflex wie im Vergleich
        top = max(refl, key=lambda r: r.rel)
        values = {"main_2theta": top.two_theta, "main_d": top.d, "main_fwhm": top.fwhm, "size": top.size_nm}
    return {"reflexes": [[round(r.two_theta, 3), round(r.d, 4), round(r.rel, 1), round(r.fwhm, 3) or None] for r in refl],
            "values": values, "anode": anode}


def _dls(path: str, p: dict) -> dict:
    from .dls import core

    d = core.load(Path(path))
    values = {}
    for basis, short in (("intensity", "int"), ("volume", "vol"), ("number", "num")):
        s = core.stats(d.d, d.dist[basis]) if basis in d.dist else None
        if s:
            values |= {f"mode_{short}": s.mode, f"mean_{short}": s.mean, f"d10_{short}": s.d10,
                       f"d50_{short}": s.d50, f"d90_{short}": s.d90}
    if d.tau is not None and (cu := core.cumulants(d.tau, d.g2, p["t"], p["eta"], p["n"], p["lam"], p["theta"])):
        values |= {"zavg": cu.z, "pdi": cu.pdi}
    return {"values": values}


def _curve(method: str, path: str, p: dict) -> dict:
    """PL, Raman, CD, CV: dieselbe Kennwertfunktion wie „Proben vergleichen“ (``vergleich.values``)."""
    x, y, meta = vergleich.read(method, Path(path), settings=p)
    if method == "pl":
        from .pl import core

        em = core.maxima(x, y, p["lo"], p["rel"])
        top = max(em, key=lambda b: b.a, default=None)
        return {"values": {"max": top and top.nm, "fwhm": top and core.fwhm(x, y, top.nm)}}
    cfg = vergleich.config(method, p, meta)
    keys = {"raman": ("band", "idig"), "cd": ("lp", "dep", "lm", "dem"), "cv": ("ehalf", "depeak")}[method]
    out = {"values": dict(zip(keys, vergleich.values(method, x, y, cfg=cfg)))}
    if method == "cv":
        main = vergleich.choices("cv", x, y, cfg)[1]
        out |= {"ref_name": p["ref_name"] if p["ref"] else "", "own_pick": p.get("pick") is not None,
                "at": main and main.e_half}
    return out


def _ms(path: str, p: dict) -> dict:
    from .ms import core, lcms

    try:  # wie im Reiter: Lauf mit Zeitachse, sonst einzelnes Spektrum
        x, y = lcms.read_run(Path(path)).spectrum()
    except ValueError:
        x, y = core.read_spectrum(Path(path))
    peaks = core.pick(x, y)
    return {"values": {"ms_base": max(peaks, key=lambda q: q[1])[0]} if peaks else {}}


def _epr(path: str, p: dict) -> dict:
    from .epr import core

    b, y, info = core.read(Path(path))
    nu = info.get("nu_ghz") or p["nu"]  # Frequenz aus dem Dateikopf geht vor, wie im Reiter
    nu = round(nu, 4)  # Stellen des Eingabefelds
    found = core.lines(b, y, nu, p["rel"])
    hf = core.hyperfine(found, nu) if p["multiplet"] else None
    values = {}
    if found:
        values = {"g": max(found, key=lambda q: q.amp).g, "giso": hf and hf.g_iso, "a_mt": hf and hf.a_mt}
    return {"values": values, "nu": nu, "assumed": not info.get("nu_ghz")}


def _decay(path: str, p: dict) -> dict:
    from .decay import core

    t, y = core.load(Path(path))
    k = int(y.argmax())  # Fitbereich wie im Reiter: ab Maximum, auf drei Stellen; ohne IRF
    r = core.fit(t, y, p["n"], None, round(float(t[k]), 3), round(float(t[-1]), 3))
    if r is None:
        return {"values": {}}
    unit = core.file_unit(Path(path)) or "ns"
    factor = {"ps": 1e-3, "ns": 1.0, "µs": 1e3, "us": 1e3, "ms": 1e6, "s": 1e9}[unit]
    return {"values": {"tau": (r.taus[0] if len(r.taus) == 1 else r.tau_amp) * factor, "chi2": r.chi2}}


def _cif(path: str, p: dict) -> dict:
    from .cif import core

    d = core.load(Path(path))
    keys = {"a": "_cell_length_a", "b": "_cell_length_b", "c": "_cell_length_c", "alpha": "_cell_angle_alpha",
            "beta": "_cell_angle_beta", "gamma": "_cell_angle_gamma", "vol": "_cell_volume"}
    values = {k: core.number(core.get(d, [tag])) for k, tag in keys.items()}
    values["rho"] = core.density(d)
    return {"values": values}


EVALUATE = {"nmr": _nmr, "ir": _ir, "chrom": _chrom, "uv": _uv, "thermal": _thermal, "xrd": _xrd, "dls": _dls,
            **{m: (lambda path, p, m=m: _curve(m, path, p)) for m in ("pl", "raman", "cd", "cv")},
            "ms": _ms, "epr": _epr, "decay": _decay, "cif": _cif}


def _measurements(m: str, path: str) -> int:
    """Zahl der Messungen in der Datei (Formate mit Auswahl im Reiter)."""
    if m == "ir":
        from .ir import opus as reader
    elif m in ("xrd", "ms", "epr"):
        reader = import_module(f".{m}.core", __package__)
    else:
        return 1
    return len(reader.measurements(Path(path)))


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
                if (count := _measurements(m, path)) > 1:  # ausgewertet ist die erste; die Übersicht weist darauf hin
                    results[m]["of"] = count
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
    methods = active(series)
    done = 0
    for i, s in enumerate(todo):
        if progress and progress(i, len(todo), s["name"]) is False:
            break
        for job in jobs(series, s, methods):
            done += apply(s, job, work(job))
        if save:
            save()
    return done


def jobs(series: dict, sample: dict, methods: tuple[str, ...]) -> list[dict]:
    """Was für die Probe neu zu lesen ist, als Kopie: ``work`` rechnet damit auch in einem Hintergrundfaden."""
    tpl = template_for(series, sample)
    out = []
    for m in methods:
        path = sample["files"].get(m)
        try:
            stamp = _stamp(m, path, tpl) if path and Path(path).exists() else ""
        except OSError:
            stamp = ""
        if stamp and sample.get("stamp", {}).get(m) == stamp and m in sample.get("status", {}):
            continue  # Fortsetzen: gleiche Datei, gleiche Vorlage, schon ausgewertet (auch mit Fehler)
        out.append({"method": m, "path": path, "template": json.loads(json.dumps(tpl)), "stamp": stamp})
    return out


def work(job: dict) -> tuple[dict, str, list | None]:
    """Einen Auftrag auswerten: (Ergebnisse, Status, Dateischlüssel). Ändert keine Reihe."""
    m, path = job["method"], job["path"]
    try:
        key = file_key(path) if path else None  # vor dem Lesen: spätere Änderungen fallen auf
    except OSError:
        key = None
    results, status = evaluate({"files": {m: path}}, job["template"], (m,))
    return results, status[m], key


def apply(sample: dict, job: dict, done: tuple) -> bool:
    """Ergebnis von ``work`` in die Probe übernehmen; True, wenn etwas ausgewertet wurde."""
    m, (results, status, key) = job["method"], done
    sample.setdefault("results", {}).pop(m, None)
    sample["results"].update(results)
    sample.setdefault("status", {})[m] = status
    sample.setdefault("stamp", {})[m] = job["stamp"]
    if key is not None:
        sample.setdefault("sig", {})[m] = {"file": key, "set": job["template"].get(m), "version": __version__}
    return status != "fehlt"


def stale(series: dict, sample: dict, method: str, keys: dict | None = None) -> str:
    """Warum das gespeicherte Ergebnis nicht mehr sicher zur Datei passt; "" wenn es passt. ``keys``: Zwischenspeicher
    für ``file_key`` innerhalb eines Neuzeichnens."""
    path = sample.get("files", {}).get(method)
    if not path or not Path(path).exists():
        return "Datei nicht gefunden"
    sig = sample.get("sig", {}).get(method)
    if not sig:
        return "Stand nicht prüfbar (ältere Sitzung)"
    keys = {} if keys is None else keys
    try:
        if path not in keys:
            keys[path] = file_key(path)
    except OSError:
        return "Datei nicht gefunden"
    if keys[path] != sig.get("file"):
        return "Datei geändert"
    if template_for(series, sample).get(method) != sig.get("set"):
        return "Einstellung geändert"
    return "" if sig.get("version") == __version__ else "mit anderer Programmversion ausgewertet"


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
    if m in ("dls", "pl", "raman", "cd", "cv", "ms", "epr", "decay", "cif"):
        return "; ".join(f"{tr(WHAT[k])} {format(v, TREND_FMT.get(k, '.4g'))}"
                         for k, v in r["values"].items() if v is not None) or tr("keine")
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
        # „nicht entscheidbar“ ist kein Fehlen: nur melden, was dem anderen Spektrum sicher fehlt
        new, lost = gb - ga - set(a["ir"].get("open", [])), ga - gb - set(b["ir"].get("open", []))
        if new:
            out.append(tr("IR: zusätzlich " + ", ".join(map(tr, sorted(new)))))
        if lost:
            out.append(tr("IR: fehlt " + ", ".join(map(tr, sorted(lost)))))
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
    "uv": lambda r: {"gap": r["gap"], "lmax_main": _main_band(r["bands"]),
                     **{k: r[k] for k in ("tauc_d", "tauc_i") if k in r}},
    "thermal": lambda r: ({"td5": r["td5"], "residue": r["residue"]} if r["kind"] == "TGA" else {}) | r.get("values", {}),
    **{m: (lambda r: r.get("values", {})) for m in ("xrd", "dls", "pl", "raman", "cd", "cv",
                                                    "ms", "epr", "decay", "cif")},
}
# Gleiche Spalte nur bei gleicher Definition: DLS je Gewichtung, Bandlücke je Bestimmungsart ein eigener Schlüssel
_DLS = {f"{a}_{b}": f"{n} {t} (nm)" for a, n in (("mode", "Modus"), ("mean", "Mittelwert"), ("d10", "D10"),
                                                  ("d50", "D50"), ("d90", "D90"))
        for b, t in (("int", "nach Intensität"), ("vol", "nach Volumen"), ("num", "nach Anzahl"))}
WHAT = {"integral": "Integral (H)", "pct": "Fläche (%)", "main_pct": "Hauptpeak (%)", "main_rt": "Hauptpeak (min)",
        "lmax": "λmax (nm)", "lmax_main": "λmax der stärksten Bande (nm)",
        "band": "Bande (cm⁻¹)", "abs": "Absorption", "gap": "Bandkante, Wendetangente (eV)", "loss": "Masseverlust (%)",
        "onset": "Onset (°C)", "peak": "Peak (°C)", "dh": "ΔH (J/g)", "td5": "Td5 (°C)", "residue": "Rückstand (%)",
        "2theta": "2θ (°)", "rel": "rel. Intensität (%)", "fwhm": "Halbwertsbreite (°)",
        "tauc_d": "Bandlücke Tauc direkt (eV)", "tauc_i": "Bandlücke Tauc indirekt (eV)", **_DLS,
        "zavg": "Z-Average (nm)", "pdi": "PDI", "max": "Emissionsmaximum (nm)",
        "idig": "ID/IG", "lp": "λ(+) (nm)", "dep": "Δε(+)", "lm": "λ(−) (nm)", "dem": "Δε(−)", "ehalf": "E½ (V)",
        "depeak": "ΔEp (mV)", "dtg_max": "DTG-Maximum (°C)", "main_onset": "Übergang: Onset (°C)",
        "main_peak": "Übergang: Peak (°C)", "main_dh": "Übergang: ΔH (J/g)", "main_2theta": "stärkster Reflex 2θ (°)", "main_d": "stärkster Reflex d (Å)",
        "main_fwhm": "stärkster Reflex FWHM (°)", "size": "Kristallitgröße (nm)",
        "ms_base": "Basispeak m/z", "g": "g der stärksten Linie", "giso": "g iso (Multiplett)",
        "a_mt": "Kopplung a (mT)", "tau": "τ (ns)", "chi2": "reduziertes χ²", "a": "a (Å)", "b": "b (Å)",
        "c": "c (Å)", "alpha": "α (°)", "beta": "β (°)", "gamma": "γ (°)", "vol": "Zellvolumen (Å³)",
        "rho": "Röntgendichte (g/cm³)"}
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
             "2theta": ".2f", "onset": ".1f", "peak": ".1f", "td5": ".0f", "tauc_d": ".2f", "tauc_i": ".2f",
             **{k: ".1f" for k in _DLS}, "zavg": ".1f", "pdi": ".3f", "max": ".1f", "fwhm": ".3g", "idig": ".2f",
             "lp": ".1f", "dep": ".2f", "lm": ".1f", "dem": ".2f", "ehalf": ".3f", "depeak": ".0f",
             "dtg_max": ".1f", "main_onset": ".1f", "main_peak": ".1f", "main_dh": ".1f", "main_2theta": ".2f", "main_d": ".3f", "main_fwhm": ".3f", "size": ".0f",
             "ms_base": ".4f", "g": ".4f", "giso": ".4f", "a_mt": ".3f", "tau": ".4g", "chi2": ".2f",
             "a": ".4f", "b": ".4f", "c": ".4f", "alpha": ".3f", "beta": ".3f", "gamma": ".3f", "vol": ".1f",
             "rho": ".3f"}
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
              "Wiederholt", "DLS, Fluoreszenz, Raman, CD, CV, MS, EPR, Lebensdauer, CIF"]


def table_head(series: dict) -> list[str]:
    from . import spalten

    return TABLE_HEAD + [spalten.label(f) for f in spalten.fields(series)]


def table(series: dict) -> list[list[str]]:
    from . import spalten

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
                     wiederholung.repeat_text(series.get("repeat"), s["group"]) if s.get("group") else "",
                     " | ".join(f"{LABELS[m]}: {line(m, r[m]) if m in r else st.get(m) or 'offen'}"
                                for m in METHODS[6:] if s["files"].get(m)),
                     *(spalten.show(f, s.get("extra", {}).get(f["name"])) for f in spalten.fields(series))])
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
        w.writerows([[("'" + c) if c.startswith(("=", "+", "-", "@")) and not re.fullmatch(r"[+-]\d+([.,]\d+)?", c) else c for c in (tr(str(v)) for v in r)] for r in rows])


def method_lines(m: str, r: dict) -> list[str]:
    """Ergebnis einer Methode als Textzeilen (Probenbericht und Projektbericht)."""
    if m == "nmr":
        return [r["line"] or tr("keine Multipletts, keine Experimentalzeile")]
    if m == "ir":
        from .ir.status import BLIND

        out = [f"{tr('Gruppen (p ≥ 0,5)')}: " + (", ".join(f"{tr(g)} ({p:.2f})" for g, p in r["groups"]) or tr("keine"))]
        if unsure := ", ".join(tr(g) for g in r.get("open", []) if g not in BLIND):
            out.append(f"{tr('nicht entscheidbar')}: {unsure}")
        return out + [f"{tr('Stärkste Banden')}: " + ", ".join(map(str, r["bands"])) + " cm⁻¹"]
    if m == "chrom":
        out = [", ".join(f"{rt:.2f} min {pct:.1f} %" for rt, pct in r["peaks"]) or tr("keine")]
        return out + ([f"{tr('Gehalt (95 %)')}: {content_text(r)}"] if r.get("content") else [])
    return [line(m, r)]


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
        if m in r:
            body.append("<p>" + "<br>".join(esc(t) for t in method_lines(m, r[m])) + "</p>")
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
    _csv(folder / "vergleich.csv", table_head(series), table(series))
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
