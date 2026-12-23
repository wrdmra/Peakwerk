"""Proben vergleichen (alle Methoden mit Kurven) ohne GUI: Spektren laden, normieren und die Wertetabelle
mit Differenz zur ersten Probe. Die Kennzahlen kommen aus denselben Funktionen wie in den Methodenreitern."""

from __future__ import annotations

import numpy as np

from . import wiederholung
from .cd import core as cd
from .chrom import core as chrom
from .cv import core as cv
from .dls import core as dls
from .ir import irlib, opus
from .pl import core as pl
from .raman import core as raman
from .thermal import core as thermal
from .uv import core as uv
from .xrd import core as xrd

# TGA und DSC sind eigene Reiter: beide Größen nie auf einer Achse
METHODS = {"dls": "DLS", "uv": "UV/Vis", "ir": "IR", "pl": "Fluoreszenz", "xrd": "PXRD", "raman": "Raman", "cd": "CD",
           "tga": "TGA", "dsc": "DSC", "chrom": "HPLC/GC", "cv": "CV"}
# Vorgaben der Einstellungen, die Werte ändern: wie die Bedienelemente der Einzelreiter (test_vergleich_methoden)
DEFAULTS = {
    "xrd": {"anode": "Cu Kα", "min_rel": 2.0, "instr": 0.0, "k": 0.9},
    "raman": {"laser": 532.0, "use_base": True, "width": 150.0, "lo": 100.0, "rel": 0.05},
    "cd": {"unit": "mdeg", "conc": 0.0, "d": 1.0, "lo": 190.0, "rel": 0.05},
    "tga": {"min_loss": 0.5},
    "dsc": {"rate": 10.0, "endo_up": False, "rel": 0.1},
    "chrom": {"t_from": 0.0, "t_to": 0.0, "min_pct": 0.05, "snr": 10.0},
    "cv": {"ref": 0.0, "ref_name": "Fc/Fc⁺", "cycle": 1, "rel": 0.1, "area": 0.0, "conv": "iupac"},
}
NONE = "–"


def spectrum_names(method: str, path) -> list[str]:
    """Messungen einer Datei mit mehreren (UV/Vis, HPLC/GC-Kanäle, PXRD-Scans, OPUS-Blöcke), sonst []."""
    if method == "chrom":
        return [n for _, n in chrom.channels(path)]
    if method in ("xrd", "ir"):
        return [e[0] for e in (xrd if method == "xrd" else opus).measurements(path)]
    return [n for n, _, _ in uv.spectra(path)] if method == "uv" else []


def preselected(names: list[str]) -> list[str]:
    """Alles außer Geräte-Basislinien („Baseline 100%T“)."""
    return [n for n in names if "baseline" not in n.lower()]


def config(method: str, settings: dict | None, meta: dict | None = None) -> dict:
    """Vorgaben, darüber die gespeicherten Einstellungen (Sitzung), darüber die Angaben der Datei."""
    base = DEFAULTS.get(method, {})
    out = dict(base)
    for k, v in (settings or {}).items():
        if k in base and isinstance(v, (int, float) if not isinstance(base[k], str) else str):
            out[k] = v
    for k in ("mass", "pick"):  # je Probe
        if k in (settings or {}):
            out[k] = settings[k]
    return {**out, **(meta or {})}


def read(method: str, path, spectrum: str = "", basis: str = "", settings: dict | None = None,
         segment: int | None = None) -> tuple[np.ndarray, np.ndarray, dict]:
    """x, y und Angaben aus der Datei (Wellenlänge, Laser, Einheit, Zeit) wie im Einzelreiter; ``segment`` nur
    TGA/DSC (None: Vorgabe des Reiters). ``ValueError`` bei unlesbarer Datei."""
    c = config(method, settings)
    if spectrum and method in ("uv", "pl", "ir", "raman", "xrd"):  # Spalte/Unterspektrum, z. B. aus der Karte
        from . import karte

        if hit := karte.pick(method, path, spectrum):
            if method == "ir" and np.ptp(hit[1]) > 0:  # wie irlib.load: 0–1
                hit = hit[0], (hit[1] - hit[1].min()) / np.ptp(hit[1])
            return (*hit, {"anode": c["anode"], "lam": xrd.ANODES[c["anode"]]} if method == "xrd" else {})
    try:
        if method == "xrd":
            x, y, info = xrd.read(path, xrd.ANODES.get(c["anode"], xrd.ANODES["Cu Kα"]), spectrum)
            anode = info.get("anode") or (c["anode"] if c["anode"] in xrd.ANODES else "Cu Kα")
            return np.asarray(x, float), np.asarray(y, float), {"anode": anode, "lam": xrd.ANODES[anode]}
        if method == "raman":
            x, y = raman.load(path, c["laser"])
            return np.asarray(x, float), np.asarray(y, float), {}
        if method == "cd":
            x, y = cd.load(path)
            unit = cd.file_unit(path)
            return x, y, {"unit": unit} if unit else {}
        if method in ("tga", "dsc"):
            raw, kind, segs = thermal.read(path)
            i = thermal.default_segment(segs) if segment is None or not 0 <= segment < len(segs) else segment
            seg = segs[i]
            nth = sum(s.kind == seg.kind for s in segs[:i + 1])  # „2. Aufheizen“ ist in jeder Datei dasselbe
            x, y = thermal.cut(raw, seg)
            if len(x) < 10:
                raise ValueError(f"Segment zu kurz in {path}")
            kind = kind or thermal.guess_kind(y)
            if kind != method.upper():
                raise ValueError(f"Datei ist eine {kind}-Messung: TGA und DSC werden getrennt verglichen.")
            return x, y, {"time": thermal.cut_time(raw, seg), "unit_w": thermal.signal_unit(path), "segment": i,
                          "segments": segs, "seg_kind": f"{seg.kind} {nth}"}
        if method == "chrom":
            cols = chrom.channels(path)
            column = next((j for j, n in cols if n == spectrum), cols[0][0] if cols else 1)
            x, y = chrom.load(path, column)
            return x, y, {"sig": chrom.signal_unit(path, column)}
        if method == "cv":
            x, y = cv.load(path)  # Messreihenfolge behalten: die Kurve ist keine Funktion von E
            return x, y, {"factor": cv.current_factor(path)}
        if method == "dls":
            d = dls.load(path)
            if basis not in d.dist:
                raise ValueError("Gewichtung nicht in der Datei")
            x, y = d.d, d.dist[basis]
        elif method == "uv":
            x, y = uv.load(path, spectrum or None)
        elif method == "pl":
            x, y = pl.load(path)
        else:
            with opus.selected(path, spectrum):
                x, y, _ = irlib.load(str(path))
    except SystemExit as e:  # der IR-Leser beendet sich bei unlesbaren Daten
        raise ValueError(str(e)) from e
    x, y = np.asarray(x, float), np.asarray(y, float)
    o = np.argsort(x, kind="stable")
    return x[o], y[o], {}


def load(method: str, path, spectrum: str = "", basis: str = "", settings: dict | None = None
         ) -> tuple[np.ndarray, np.ndarray]:
    """x (außer CV aufsteigend) und y wie im jeweiligen Reiter. ``ValueError`` bei unlesbarer Datei."""
    return read(method, path, spectrum, basis, settings)[:2]


def dls_std(path, basis: str) -> np.ndarray | None:
    """Standardabweichung je Klasse (nach d sortiert wie ``load``), wenn die Datei sie enthält und nicht normiert
    werden muss."""
    try:
        d = dls.load(path)
    except (OSError, ValueError):
        return None
    return d.std[basis][np.argsort(d.d, kind="stable")] if basis in d.std else None


def bases(paths) -> list[str]:
    """Gewichtungen, die in den DLS-Dateien vorkommen, in der Reihenfolge Intensität, Volumen, Anzahl."""
    found = set()
    for p in paths:
        try:
            found |= set(dls.load(p).dist)
        except (OSError, ValueError):
            pass
    return [k for k in dls.BASES if k in found]


def factor(x: np.ndarray, y: np.ndarray, norm: str, at: float) -> float | None:
    """Normierfaktor; None, wenn an der Stelle nichts zu normieren ist (außerhalb oder Wert ≤ 0)."""
    if norm == "none":
        return 1.0
    if norm == "max":
        v = float(np.max(y))
    elif x[0] <= at <= x[-1]:
        v = float(np.interp(at, x, y))
    else:
        return None
    return 1 / v if v > 0 else None


def _num(v: float | None, fmt: str) -> str:
    return NONE if v is None else format(v, fmt)


def _delta(v: float | None, ref: float | None, fmt: str) -> str:
    return NONE if v is None or ref is None else format(v - ref, "+z" + fmt)  # z: kein „-0.0“


# (Spaltenkopf, Zahlenformat); Formate wie in den Tabellen der Reiter
COLUMNS = {"dls": (("Modus / nm", ".1f"), ("Mittelwert / nm", ".1f"), ("D10 / nm", ".1f"), ("D50 / nm", ".1f"),
                   ("D90 / nm", ".1f")),
           "uv": (("λmax / nm", ".1f"), ("Bandkante / nm", ".0f")),
           "pl": (("Maximum / nm", ".1f"), ("FWHM / nm", ".0f")),
           "xrd": (("2θ / °", ".2f"), ("d / Å", ".3f"), ("FWHM / °", ".3f"), ("Kristallit / nm", ".0f")),
           "raman": (("Stärkste Bande / cm⁻¹", ".0f"), ("ID/IG", ".2f")),
           "cd": (("λ(+) / nm", ".1f"), ("Δε(+)", ".2f"), ("λ(−) / nm", ".1f"), ("Δε(−)", ".2f")),
           "tga": (("Td5 / °C", ".0f"), ("DTG-Max / °C", ".1f"), ("Rest / %", ".1f")),
           "dsc": (("Onset / °C", ".1f"), ("Peak / °C", ".1f"), ("ΔH / J g⁻¹", ".1f")),
           "chrom": (("tR / min", ".3f"), ("Fläche / %", ".2f")),
           "cv": (("E1/2 / V", ".3f"), ("ΔEp / mV", ".0f"))}


def raman_y(x: np.ndarray, y: np.ndarray, c: dict) -> np.ndarray:
    """Wie im Reiter: Fluoreszenz-Untergrund abgezogen, wenn eingestellt."""
    return y - raman.baseline(x, y, c["width"]) if c["use_base"] else y


def dsc_mass(c: dict) -> float:
    return 0.0 if c.get("unit_w") == "W/g" else float(c.get("mass") or 0.0)


def _new_values(method: str, x: np.ndarray, y: np.ndarray, c: dict) -> list[float | None]:
    if method == "xrd":
        r = xrd.reflexes(x, y, c.get("lam", xrd.ANODES[c["anode"]]), c["min_rel"], c["instr"], c["k"])
        if not r:
            return [None] * 4
        top = max(r, key=lambda p: p.rel)
        return [top.two_theta, top.d, top.fwhm, top.size_nm]
    if method == "raman":
        yc = raman_y(x, y, c)
        bands = raman.bands(x, yc, c["lo"], c["rel"])
        carbon = raman.carbon(x, yc)
        return [max(bands, key=lambda b: b.rel).nu if bands else None, carbon["ID/IG"] if carbon else None]
    if method == "cd":
        de = cd.to_delta_eps(y, c["unit"], c["conc"] * 1e-6, c["d"])
        bands = cd.cotton(x, y if de is None else de, c["lo"], c["rel"])
        out: list[float | None] = []
        for sign in (1, -1):
            b = max((b for b in bands if sign * b.value > 0), key=lambda b: sign * b.value, default=None)
            out += [b.nm, b.value if de is not None else None] if b else [None, None]
        return out
    if method == "tga":
        r = thermal.tga(x, y, c["min_loss"])
        main = max(r.steps, key=lambda s: s.loss, default=None)
        return [r.td5, main.dtg_peak if main else None, r.residue]
    if method == "dsc":
        e = choices(method, x, y, c)[1]
        return [e.onset, e.peak, e.enthalpy] if e else [None] * 3
    if method == "chrom":
        p = chrom.main_peak(chrom.find(x, y, c["t_from"], c["t_to"] or None, c["min_pct"], c["snr"]))
        return [p.rt, p.pct] if p else [None, None]
    main = choices(method, x, y, c)[1]
    return [round(main.e_half - c["ref"], 3) + 0.0, main.dep_mv] if main else [None, None]


# Gewählter Übergang bzw. Redoxpaar gilt als derselbe, wenn er höchstens so weit entfernt liegt (°C bzw. V).
# shortcut: feste Fenster, einstellbar machen, wenn Peaks stärker wandern oder dichter liegen
PICK_TOL = {"dsc": 10.0, "cv": 0.1}


def position(method: str, item) -> float:
    """Lage eines wählbaren Eintrags: Peaktemperatur (DSC) bzw. E1/2 ohne Bezug (CV)."""
    return item.peak if method == "dsc" else item.e_half


def choices(method: str, x: np.ndarray, y: np.ndarray, c: dict) -> tuple[list, object]:
    """Wählbare Übergänge (DSC) bzw. Redoxpaare (CV) wie im Einzelreiter und der geltende: ``c["pick"]`` (Lage),
    sonst die Vorgabe; None, wenn die Probe dort nichts hat."""
    if method == "dsc":
        items = thermal.dsc(x, y, c["rate"], dsc_mass(c), c["endo_up"], c["rel"], c.get("unit_w", ""))
        # Vorgabe: erstes Endotherm (Schmelzpunkt wie in der Experimentalzeile), sonst erstes Ereignis
        main = next((e for e in items if e.kind == "endo"), items[0] if items else None)
    else:
        cycle = min(int(c["cycle"]), max(1, len(cv.sweeps(x)) // 2))
        items = [p for p in cv.couples(cv.peaks(x, y, c["rel"], cycle)) if p.e_half is not None]
        ref, pairs = c["ref"], items
        if ref and c["ref_name"].startswith("Fc"):  # internes Ferrocen (± 50 mV) ist nicht die Probe
            pairs = [p for p in items if abs(p.e_half - ref) > 0.05] or items
        main = max(pairs, key=lambda p: abs(p.ipa or 0), default=None)
    if (pick := c.get("pick")) is not None:
        main = min((i for i in items if abs(position(method, i) - pick) <= PICK_TOL[method]),
                   key=lambda i: abs(position(method, i) - pick), default=None)
    return items, main


def mixed_groups(method: str, entries: list[dict]) -> dict[str, set[str]]:
    """Gruppen, deren Mitglieder verschieden gewählt sind (Segment, Übergang, Redoxpaar): darüber wird nicht
    gemittelt. Gruppe → {"segment", "pick"}. Ohne eigene Wahl ändert sich nichts."""
    out: dict[str, set[str]] = {}
    for name, members in grouped(entries):
        on = [e for e in members if e["on"]]
        if not name or len(on) < 2:
            continue
        if any(e.get("own_segment") for e in on) and len({e.get("seg_kind") for e in on}) > 1:
            out.setdefault(name, set()).add("segment")
        if any(e.get("own_pick") for e in on):
            at = [e.get("at") for e in on]
            if None in at or max(at) - min(at) > PICK_TOL[method]:
                out.setdefault(name, set()).add("pick")
    return out


def values(method: str, x: np.ndarray, y: np.ndarray, lo: float = 0.0, cfg: dict | None = None
           ) -> list[float | None]:
    """Kennzahlen einer Kurve in der Reihenfolge von ``COLUMNS``; ``lo`` nur Fluoreszenz (Auswerten ab), ``cfg`` nur
    die übrigen Methoden (``config``)."""
    if method in DEFAULTS:
        return _new_values(method, x, y, cfg if cfg is not None else config(method, None))
    if method == "dls":
        s = dls.stats(x, y)
        return [s.mode, s.mean, s.d10, s.d50, s.d90] if s else [None] * 5
    if method == "uv":
        b = uv.bands(x, y)
        if not b:
            return [None, None]
        top, last = max(b, key=lambda b: b.a), b[-1]
        # Über der Sättigungsgrenze sind Maxima nur Rauschspitzen des Detektors: lieber kein Wert als ein falscher
        eg = uv.band_gap(x, y, last.nm) if last.a <= uv.SATURATION else None  # langwelligste Bande, wie im Reiter
        return [top.nm if top.a <= uv.SATURATION else None, 1239.84 / eg if eg else None]
    em = pl.maxima(x, y, lo, 0.1)
    if not em:
        return [None, None]
    top = max(em, key=lambda b: b.a)
    return [top.nm, pl.fwhm(x, y, top.nm)]


def table(method: str, samples: list[tuple[str, np.ndarray, np.ndarray]], lo: float = 0.0,
          vals: list | None = None, apart: set[int] = frozenset()) -> tuple[list[str], list[list[str]]]:
    """Eine Zeile je Probe (Name, x, y); Δ gegen die erste. ``vals``: schon gerechnete Kennwerte; ``apart``: Spalten,
    die zwischen den Proben nicht vergleichbar sind (PXRD mit verschiedener Strahlung)."""
    cols = COLUMNS[method]
    head = ["Probe"] + [h for c, _ in cols for h in (c, "Δ " + c)]
    rows, ref = [], None
    for k, (name, x, y) in enumerate(samples):
        v = values(method, x, y, lo) if vals is None else vals[k]
        row = [name]
        for i, (_, fmt) in enumerate(cols):
            row += [_num(v[i], fmt), "" if ref is None else NONE if i in apart else _delta(v[i], ref[i], fmt)]
        rows.append(row)
        ref = ref or v
    return head, rows


def ir_peaks(x: np.ndarray, y: np.ndarray, prom: float = 0.05) -> list[dict]:
    """Banden wie in der IR-Analyse (``irlib.peaks``, Vorgabe-Prominenz des Reiters)."""
    return irlib.peaks(x.tolist(), y.tolist(), prom)


def ir_table(samples: list[tuple[str, np.ndarray, np.ndarray]], tol: float = 10.0, top: int = 10,
             peaks: list | None = None) -> tuple[list[str], list[list[str]]]:
    """Zeile je Bande: die ``top`` stärksten jeder Probe, zugeordnet zur ersten innerhalb ``tol`` cm⁻¹ (je Bande
    höchstens eine, kleinster Abstand zuerst). Gesucht wird in allen Banden, damit eine nur schwächer gewordene
    Bande nicht als verschwunden gilt. „neu“: in der ersten Probe keine; „fehlt“: in dieser Probe keine."""
    peaks = peaks or [ir_peaks(x, y) for _, x, y in samples]  # Blatt: Banden aus dem IR-Reiter
    strong = [{p["cm-1"] for p in sorted(pk, key=lambda p: -p["rel_int"])[:top]} for pk in peaks]
    head = ["Probe 1 / cm⁻¹"] if len(samples) < 2 else [f"{samples[0][0]} / cm⁻¹"]
    for name, _, _ in samples[1:]:
        head += [f"{name} / cm⁻¹", f"Δ {name} / cm⁻¹"]
    if not samples:
        return head, []
    ref = [p["cm-1"] for p in peaks[0]]
    match: list[dict[int, int]] = []  # je weitere Probe: Bande der ersten → eigene Bande
    new: list[list] = []  # [Lage, {Probe: Lage}] ohne Partner in der ersten
    for k in range(1, len(samples)):
        other = [p["cm-1"] for p in peaks[k]]
        m: dict[int, int] = {}
        for _, a, b in sorted((abs(a - b), a, b) for a in ref for b in other if abs(a - b) <= tol):
            if a not in m and b not in m.values():
                m[a] = b
        match.append(m)
        for b in other:
            if b in strong[k] and b not in m.values():
                row = next((r for r in new if k not in r[1] and abs(r[0] - b) <= tol), None)
                if row:
                    row[1][k] = b
                else:
                    new.append([b, {k: b}])
    lines = [(a, a, {k + 1: m[a] for k, m in enumerate(match) if a in m}) for a in ref
             if a in strong[0] or any(m.get(a) in strong[k + 1] for k, m in enumerate(match))]
    lines += [(pos, None, found) for pos, found in new]
    rows = []
    for _, a, found in sorted(lines, key=lambda t: -t[0]):
        row = [str(a) if a is not None else NONE]
        for k in range(1, len(samples)):
            b = found.get(k)
            if a is None:
                row += [str(b) if b is not None else NONE, "neu" if b is not None else ""]
            else:
                row += [str(b) if b is not None else "fehlt", f"{b - a:+d}" if b is not None else NONE]
        rows.append(row)
    return head, rows


# ------------------------------------------------------------------ Wiederholmessungen (W2)

OUT = "ausgeschlossen"
OUTLIER = "Ausreißer?"


def grouped(entries: list[dict]) -> list[tuple[str, list[dict]]]:
    """Einträge ``{name, x, y, group, on}`` in Listenreihenfolge zu (Gruppe, Mitglieder) zusammenfassen; ohne Gruppe
    steht jede eingeblendete Messung für sich, ausgeblendete ohne Gruppe fehlen."""
    out: dict[object, tuple[str, list[dict]]] = {}
    for i, e in enumerate(entries):
        g = e.get("group", "")
        if g or e["on"]:
            out.setdefault(g or i, (g, []))[1].append(e)
    return list(out.values())


def group_stats(method: str, members: list[dict], lo: float = 0.0, apart: set[int] = frozenset()
                ) -> tuple[list, list]:
    """(Kennwerte je Messung, Statistik je Spalte über die eingeblendeten)."""
    vals = [e["v"] if "v" in e else values(method, e["x"], e["y"], lo, e.get("cfg")) for e in members]
    mixed = any(e.get("mixed") for e in members)  # verschiedene Wahl je Probe: kein Mittelwert
    stat = [wiederholung.stats([] if mixed or i in apart and len(members) > 1 else
                               [v[i] for v, e in zip(vals, members) if e["on"]])
            for i in range(len(COLUMNS[method]))]
    return vals, stat


def group_table(method: str, entries: list[dict], lo: float = 0.0, repeat: dict | None = None,
                apart: set[int] = frozenset()) -> tuple[list[str], list[list[str]]]:
    """Tabelle mit Gruppen: je Gruppe eine Zeile Mittelwert ± SD (n) und darunter die Einzelwerte, auch die
    ausgeschlossenen. Kennwerte je Messung, dann gemittelt. Δ gegen die erste Zeile (Gruppe oder Messung)."""
    cols = COLUMNS[method]
    head = ["Probe", "Messung", "Status", "Wiederholt"] + [h for c, _ in cols for h in (c, "Δ " + c)]
    rows, ref = [], None
    for name, members in grouped(entries):
        vals, stat = group_stats(method, members, lo, apart)
        mixed = any(e.get("mixed") for e in members)
        used = [[v[i] for v, e in zip(vals, members) if e["on"] and not mixed] for i in range(len(cols))]
        kind = wiederholung.repeat_text(repeat, name) if name else ""
        row = [name or members[0]["name"], "Mittelwert ± SD" if name else "", "", kind]
        for i, (_, f) in enumerate(cols):
            if not name:
                delta = "" if ref is None else NONE if i in apart else _delta(stat[i].mean, ref[i].mean, f)
                if ref is not None and i not in apart and ref[i].sd is not None:
                    delta = wiederholung.fmt(wiederholung.difference(stat[i], ref[i]), f, sign=True, count=False)
                row += [_num(stat[i].mean, f), delta]
                continue
            d = "" if ref is None else NONE if i in apart else wiederholung.fmt(
                wiederholung.difference(stat[i], ref[i]), f, sign=True, count=False)
            row += [wiederholung.fmt(stat[i], f), d]
        rows.append(row)
        ref = ref or stat
        if not name:
            continue
        flagged = [{[k for k, e in enumerate(members) if e["on"]][j] for j in wiederholung.outliers(used[i])}
                   for i in range(len(cols))]
        for k, (e, v) in enumerate(zip(members, vals)):
            status = OUT if not e["on"] else OUTLIER if any(k in f for f in flagged) else ""
            row = [name, e["name"], status, kind]
            for i, (_, f) in enumerate(cols):
                row += [_num(v[i], f) + (" *" if k in flagged[i] else ""), ""]
            rows.append(row)
    return head, rows


def _clusters(positions: list[float], tol: float) -> list[float]:
    """Lagen, die höchstens ``tol`` über der ersten ihrer Gruppe liegen, zu ihrem Mittel zusammenfassen."""
    out: list[list[float]] = []
    for p in sorted(positions):
        if out and p - out[-1][0] <= tol:
            out[-1].append(p)
        else:
            out.append([p])
    return [float(np.mean(c)) for c in out]


def ir_group_table(entries: list[dict], tol: float = 10.0, top: int = 10, repeat: dict | None = None
                   ) -> tuple[list[str], list[list[str]]]:
    """IR mit Gruppen: je Bande eine Zeile, je Gruppe die mittlere Lage ± SD (n), Δ gegen die erste Gruppe und dahinter
    jede Einzelmessung. Banden sind die ``top`` stärksten jeder einbezogenen Messung, zugeordnet innerhalb ``tol``."""
    groups = grouped(entries)
    members = [e for _, ms in groups for e in ms]
    peaks = [ir_peaks(e["x"], e["y"]) for e in members]
    strong = [p["cm-1"] for e, pk in zip(members, peaks) if e["on"]
              for p in sorted(pk, key=lambda p: -p["rel_int"])[:top]]
    centers = _clusters(strong, tol)
    found: list[list[float | None]] = []  # je Messung: Lage zu jeder Zentrumslage
    for pk in peaks:
        m: list[float | None] = [None] * len(centers)
        taken: set[float] = set()
        for _, i, p in sorted((abs(c - q["cm-1"]), i, q["cm-1"]) for i, c in enumerate(centers) for q in pk
                              if abs(c - q["cm-1"]) <= tol):
            if m[i] is None and p not in taken:
                m[i] = p
                taken.add(p)
        found.append(m)
    head = ["Bande / cm⁻¹"]
    cells: list[list[str]] = [[f"{c:.0f}"] for c in centers]
    kinds, ref, k = ["Wiederholt"], None, 0
    for name, ms in groups:
        label = name or ms[0]["name"]
        vals = found[k:k + len(ms)]
        k += len(ms)
        stat = [wiederholung.stats([v[i] for v, e in zip(vals, ms) if e["on"]]) for i in range(len(centers))]
        head.append(f"{label}: Mittel" if name else f"{label} / cm⁻¹")
        kinds.append(wiederholung.repeat_text(repeat, name) if name else "")
        for i in range(len(centers)):
            cells[i].append(wiederholung.fmt(stat[i], ".0f", count=bool(name)) if stat[i].n else "fehlt")
        if ref is not None:
            head.append(f"Δ {label} / cm⁻¹")
            kinds.append("")
            for i in range(len(centers)):
                cells[i].append(wiederholung.fmt(wiederholung.difference(stat[i], ref[i]), ".0f", sign=True,
                                                 count=False))
        ref = ref or stat
        for j, (e, v) in enumerate(zip(ms, vals) if name else []):
            head.append(f"{e['name']} (ausgeschlossen)" if not e["on"] else f"{e['name']} / cm⁻¹")
            kinds.append("")
            for i in range(len(centers)):
                used = [x[i] if f["on"] else None for x, f in zip(vals, ms)]
                flag = " *" if j in wiederholung.outliers(used) else ""
                cells[i].append(("fehlt" if v[i] is None else f"{v[i]:.0f}") + flag)
    rows = cells[::-1]
    return head, ([kinds] + rows if any(kinds[1:]) else rows)


# ------------------------------------------------------------------ Darstellung (Achsen wie in den Reitern)

_UNIT = {"uA": "µA", "mA/cm2": "mA cm⁻²"}


def to_shown(method: str, x: np.ndarray, y: np.ndarray, c: dict, xunit: str, yunit: str, f: float = 1.0
             ) -> tuple[np.ndarray, np.ndarray, str] | str:
    """(x, y, Achsenbeschriftung) in den gewählten Achsen; ``f`` Normierfaktor (bezogen auf die Grundgröße).
    Ein Text, wenn die Kurve so nicht gezeigt werden kann (Grund)."""
    y = y * f
    if method == "xrd":
        names = {"2theta": "2θ / °", "d": "d / Å", "Q": "Q / Å⁻¹"}
        sx = xrd.x_values(x, names[xunit], c["lam"])
        if yunit == "norm":
            y = 100 * y / (float(y.max()) or 1.0)
        mode = {"sqrt": "√Counts", "log": "logarithmisch"}.get(yunit, "Counts")
        label = {"int": "Intensität", "norm": "normiert (max = 100)", "sqrt": "√Counts", "log": "logarithmisch"}[yunit]
        top = float(y.max()) if len(y) else 0.0
        return sx, xrd.y_values(y, mode, 1.0 if top > 100 else max(top, 1e-12) * 1e-3), label
    if method == "raman":
        if yunit == "norm":
            y = y / (float(y[x >= c["lo"]].max(initial=0.0)) or 1.0)
        if xunit == "nm":
            if not c["laser"] or 1e7 / c["laser"] <= float(x.max()):
                return "Braucht die Laserwellenlänge"
            x = raman.scattered_nm(x, c["laser"])
        return x, y, "Intensität (normiert)" if yunit == "norm" else "Intensität / a. u."
    if method == "cd":
        shown = cd.shown(y, c["unit"], yunit, c["conc"] * 1e-6, c["d"])
        return "Braucht Konzentration und Schichtdicke" if shown is None else (x, shown, cd.Y_UNITS[yunit])
    if method in ("tga", "dsc"):
        if xunit == "time":
            if c.get("time") is None:
                return "Die Datei hat keine Zeitspalte."
            x = c["time"]
        elif xunit == "K":
            x = x + thermal.KELVIN
        if method == "tga":
            if yunit == "mg":
                if not c.get("mass"):
                    return "Nur mit Einwaage"
                y = thermal.mass_mg(y, c["mass"])
            return x, y, "Masse / " + ("mg" if yunit == "mg" else "%")
        mass, unit_w = dsc_mass(c), c.get("unit_w", "")
        if unit_w == "mW" and yunit == "W/g" and not mass:
            return "Nur mit Einwaage"
        if yunit == "mW" and unit_w != "mW" and not mass:
            return "Nur mit Einwaage"
        return x, thermal.heat_flow(y, mass, yunit), "Wärmestrom / " + yunit + (" (exo ↓)" if c["endo_up"] else " (exo ↑)")
    if method == "chrom":
        if xunit == "s":
            x = x * 60
        if yunit == "norm":
            y = 100 * y / (float(np.abs(y).max()) or 1.0)
        return x, y, "Signal (normiert, max = 100)" if yunit == "norm" else "Signal" + (f" / {c['sig']}" if c["sig"] else "")
    # CV
    a = 1000.0 if xunit == "mV" else 1.0
    factor, scale, label = c.get("factor"), 1.0, "I"
    if factor is not None:
        # „automatisch“: eine Einheit für alle Kurven (``top_a`` = größter Strombetrag aller Proben in A)
        unit = cv.auto_unit(c.get("top_a", float(np.abs(y).max(initial=0)) * factor)) if yunit == "auto" else yunit
        unit = _UNIT.get(unit, unit)
        if unit == "mA cm⁻²" and c["area"] <= 0:
            return "Nur mit Elektrodenfläche"
        scale = cv.current_scale(unit, factor, c["area"])
        label = f"j / {unit}" if unit == "mA cm⁻²" else f"I / {unit}"
    us = c["conv"] == "us"
    return a * (x - c["ref"]), y * scale * (-1 if us else 1), label + (" (kathodisch positiv)" if us else "")
