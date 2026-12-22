"""Proben vergleichen (DLS, UV/Vis, IR, Fluoreszenz) ohne GUI: Spektren laden, normieren und die Wertetabelle
mit Differenz zur ersten Probe. Die Kennzahlen kommen aus denselben Funktionen wie in den Methodenreitern."""

from __future__ import annotations

import numpy as np

from . import wiederholung
from .dls import core as dls
from .ir import irlib
from .pl import core as pl
from .uv import core as uv

METHODS = {"dls": "DLS", "uv": "UV/Vis", "ir": "IR", "pl": "Fluoreszenz"}
NONE = "–"


def spectrum_names(method: str, path) -> list[str]:
    """Spektren einer Datei mit mehreren Messspalten (nur UV/Vis), sonst []."""
    return [n for n, _, _ in uv.spectra(path)] if method == "uv" else []


def preselected(names: list[str]) -> list[str]:
    """Alles außer Geräte-Basislinien („Baseline 100%T“)."""
    return [n for n in names if "baseline" not in n.lower()]


def load(method: str, path, spectrum: str = "", basis: str = "") -> tuple[np.ndarray, np.ndarray]:
    """x aufsteigend und y wie im jeweiligen Reiter. ``ValueError`` bei unlesbarer Datei."""
    try:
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
            x, y, _ = irlib.load(str(path))
    except SystemExit as e:  # der IR-Leser beendet sich bei unlesbaren Daten
        raise ValueError(str(e)) from e
    x, y = np.asarray(x, float), np.asarray(y, float)
    o = np.argsort(x, kind="stable")
    return x[o], y[o]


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
    return NONE if v is None or ref is None else format(v - ref, "+" + fmt)


# (Spaltenkopf, Zahlenformat); Formate wie in den Tabellen der Reiter
COLUMNS = {"dls": (("Modus / nm", ".1f"), ("Mittelwert / nm", ".1f"), ("D10 / nm", ".1f"), ("D50 / nm", ".1f"),
                   ("D90 / nm", ".1f")),
           "uv": (("λmax / nm", ".1f"), ("Bandkante / nm", ".0f")),
           "pl": (("Maximum / nm", ".1f"), ("FWHM / nm", ".0f"))}


def values(method: str, x: np.ndarray, y: np.ndarray, lo: float = 0.0) -> list[float | None]:
    """Kennzahlen einer Kurve in der Reihenfolge von ``COLUMNS``; ``lo`` nur Fluoreszenz (Auswerten ab)."""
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


def table(method: str, samples: list[tuple[str, np.ndarray, np.ndarray]], lo: float = 0.0
          ) -> tuple[list[str], list[list[str]]]:
    """Eine Zeile je Probe (Name, x, y); Δ gegen die erste."""
    cols = COLUMNS[method]
    head = ["Probe"] + [h for c, _ in cols for h in (c, "Δ " + c)]
    rows, ref = [], None
    for name, x, y in samples:
        v = values(method, x, y, lo)
        row = [name]
        for i, (_, fmt) in enumerate(cols):
            row += [_num(v[i], fmt), "" if ref is None else _delta(v[i], ref[i], fmt)]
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


def group_table(method: str, entries: list[dict], lo: float = 0.0, repeat: dict | None = None
                ) -> tuple[list[str], list[list[str]]]:
    """Tabelle mit Gruppen: je Gruppe eine Zeile Mittelwert ± SD (n) und darunter die Einzelwerte, auch die
    ausgeschlossenen. Kennwerte je Messung, dann gemittelt. Δ gegen die erste Zeile (Gruppe oder Messung)."""
    cols = COLUMNS[method]
    head = ["Probe", "Messung", "Status", "Wiederholt"] + [h for c, _ in cols for h in (c, "Δ " + c)]
    rows, ref = [], None
    for name, members in grouped(entries):
        vals = [values(method, e["x"], e["y"], lo) for e in members]
        used = [[v[i] for v, e in zip(vals, members) if e["on"]] for i in range(len(cols))]
        stat = [wiederholung.stats(u) for u in used]
        kind = wiederholung.repeat_text(repeat, name) if name else ""
        row = [name or members[0]["name"], "Mittelwert ± SD" if name else "", "", kind]
        for i, (_, f) in enumerate(cols):
            if not name:
                delta = "" if ref is None else _delta(stat[i].mean, ref[i].mean, f)
                if ref is not None and ref[i].sd is not None:
                    delta = wiederholung.fmt(wiederholung.difference(stat[i], ref[i]), f, sign=True, count=False)
                row += [_num(stat[i].mean, f), delta]
                continue
            d = "" if ref is None else wiederholung.fmt(wiederholung.difference(stat[i], ref[i]), f, sign=True,
                                                         count=False)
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
