"""Thermoanalyse ohne GUI: TGA (Massenverluststufen, Onset, Td5 %, Rückstand) und DSC (Schmelz-/Kristallisations-
peaks mit Onset, Peaktemperatur und Enthalpie), Zeile für den Experimentalteil."""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .. import tabelle


def _cells(line: str) -> list[str]:
    sep = "\t" if "\t" in line else ";" if ";" in line else "," if "," in line else None
    cells = [c.strip().strip('"') for c in line.split(sep)]
    return cells if sep == "," else [c.replace(",", ".") for c in cells]


@dataclass
class Segment:
    kind: str  # 'heizen' / 'kühlen' / 'isotherm'
    start: int  # Zeilenbereich [start, stop) in den Rohdaten
    stop: int
    t_from: float  # °C
    t_to: float
    rate: float | None  # K/min (Betrag), None ohne Zeitspalte

    def label(self) -> str:
        r = "" if self.rate is None or self.kind == "isotherm" else f", {self.rate:.1f} K/min"
        return f"{self.kind} {self.t_from:.0f}→{self.t_to:.0f} °C{r}"


HEAT_REL = 0.25  # |dT/dt| unter 25 % der typischen (90.-Perzentil) Rate = isotherm
MIN_FRAC = 0.02  # Abschnitte unter 2 % der Punkte (mind. 5) gelten als Rauschzacke und werden dem Nachbarn zugeschlagen


def _classify(t0: float, t1: float, span: float) -> str:
    d = t1 - t0
    return "isotherm" if abs(d) < max(1.0, 0.02 * span) else "heizen" if d > 0 else "kühlen"


def segments(T: np.ndarray, time: np.ndarray | None = None, seg: np.ndarray | None = None,
             time_per_min: float = 1.0) -> list[Segment]:
    """Segmente des Temperaturprogramms. Mit Segmentspalte ``seg`` an deren Wertwechseln, sonst über das Vorzeichen
    der Rate dT/dt (Zeitspalte, sonst Punktindex; Spanne ±max(5, n/100) Punkte glättet Rauschen)."""
    # shortcut: Schwellen für Rate/Rauschzacken sind Erfahrungswerte aus synthetischen Daten, mit echter Gerätedatei prüfen
    T = np.asarray(T, dtype=float)
    n = len(T)
    span = float(np.ptp(T))
    if seg is not None and np.isfinite(seg).all():
        cuts = [0, *(int(i) + 1 for i in np.nonzero(np.diff(seg))[0]), n]
        runs = [[a, b] for a, b in zip(cuts[:-1], cuts[1:])]
    else:
        x = np.arange(n, dtype=float)
        if time is not None and np.isfinite(time).all() and (np.diff(time) > 0).all():
            x = np.asarray(time, dtype=float)
        k = max(5, n // 100)
        i = np.arange(n)
        i0, i1 = np.clip(i - k, 0, n - 1), np.clip(i + k, 0, n - 1)
        d = (T[i1] - T[i0]) / (x[i1] - x[i0])
        typ = np.percentile(np.abs(d), 90)
        lab = np.where(np.abs(d) < HEAT_REL * typ, 0, np.sign(d)).astype(int)
        cuts = [0, *(int(j) + 1 for j in np.nonzero(np.diff(lab))[0]), n]
        runs = [[a, b, int(lab[a])] for a, b in zip(cuts[:-1], cuts[1:])]
        minlen = max(5, int(MIN_FRAC * n))
        while len(runs) > 1:
            j = min(range(len(runs)), key=lambda q: runs[q][1] - runs[q][0])
            if runs[j][1] - runs[j][0] >= minlen:
                break
            nb = j - 1 if j == len(runs) - 1 or (j > 0 and runs[j - 1][1] - runs[j - 1][0] >= runs[j + 1][1] - runs[j + 1][0]) else j + 1
            lo, hi = sorted((j, nb))
            runs[lo:hi + 1] = [[runs[lo][0], runs[hi][1], runs[nb][2]]]
            for q in range(len(runs) - 2, -1, -1):  # gleiche Nachbarn verschmelzen
                if runs[q][2] == runs[q + 1][2]:
                    runs[q:q + 2] = [[runs[q][0], runs[q + 1][1], runs[q][2]]]
    out = []
    for r in runs:
        a, b = r[0], r[1]
        rate = None
        if time is not None and np.isfinite(time[[a, b - 1]]).all() and time[b - 1] > time[a]:
            rate = abs(float(T[b - 1] - T[a]) / float(time[b - 1] - time[a])) * time_per_min
        out.append(Segment(_classify(T[a], T[b - 1], span), a, b, float(T[a]), float(T[b - 1]), rate))
    return out


def default_segment(segs: list[Segment]) -> int:
    """Erstes Aufheizen, sonst das erste Segment."""
    return next((i for i, s in enumerate(segs) if s.kind == "heizen"), 0)


def read(path: Path) -> tuple[np.ndarray, str, list[Segment]]:
    """Rohdaten (Temperatur, Signal; Zeilenreihenfolge der Datei), Art und Segmente des Temperaturprogramms.
    Spalten über die Kopfzeile (Temp…, Mass/Weight/TG…, DSC/Heat flow…, optional Time/Zeit und Seg…), sonst die
    ersten beiden."""
    t_col, y_col, kind, rows = 0, 1, "", []
    time_col = seg_col = None
    tpm = 1.0
    header = False
    kelvin = False
    spalten = tabelle.kopf(path)
    text = tabelle.read_text(path)
    b = tabelle.block(text)
    for line in text.splitlines() if b is None else b.head:
        cells = _cells(line)
        try:
            # mit Kopfzeile bleiben leere Zellen als Lücke stehen, sonst verrutschen die Spalten
            vals = [float(c) if c else np.nan for c in cells if c or header]
        except ValueError:
            low = [c.lower() for c in cells]
            t = [i for i, c in enumerate(low) if re.search(r"temp|°c|\bt\b", c)]
            m = [i for i, c in enumerate(low) if re.search(r"mass|weight|gewicht|masse|\btg\b|%", c) and i not in t]
            d = [i for i, c in enumerate(low) if re.search(r"dsc|heat ?flow|wärmestrom|mw|w/g", c) and i not in t]
            if t and (m or d):
                t_col, y_col, kind = t[0], (m or d)[0], "TGA" if m else "DSC"
                col = tabelle.column(spalten, t_col)
                kelvin = col.unit == "K" or bool(re.search(r"[\[(/]\s*k\b|\bkelvin\b", low[t_col])) and "°c" not in low[t_col]
                header = True
                tm = [i for i, c in enumerate(low) if re.search(r"time|zeit", c) and i not in t]
                sg = [i for i, c in enumerate(low) if re.match(r"seg", c) and i not in t]
                time_col, seg_col = (tm or [None])[0], (sg or [None])[0]
                tpm = 60.0 if time_col is not None and re.search(r"[/\[(]\s*s\b|\bsec", low[time_col]) else 1.0
            continue
        if len(vals) > max(t_col, y_col) and math.isfinite(vals[t_col]) and math.isfinite(vals[y_col]):
            rows.append((vals[t_col], vals[y_col],
                         vals[time_col] if time_col is not None and len(vals) > time_col else np.nan,
                         vals[seg_col] if seg_col is not None and len(vals) > seg_col else np.nan))
    a = np.array(rows, dtype=float).reshape(-1, 4)
    if b is not None and b.a.shape[1] > max(t_col, y_col):
        more = np.full((len(b.a), 4), np.nan)
        for k, col in enumerate((t_col, y_col, time_col, seg_col)):
            if col is not None and col < b.a.shape[1]:
                more[:, k] = b.a[:, col]
        a = np.concatenate([a, more])
    if len(a) < 10:
        raise ValueError(f"Keine Temperatur- und Signalspalte in {path}")
    segs = segments(a[:, 0], a[:, 2] if np.isfinite(a[:, 2]).all() else None,
                    a[:, 3] if np.isfinite(a[:, 3]).all() else None, tpm)
    a[:, 2] /= tpm  # Zeit in min
    if kelvin:
        a[:, 0] -= KELVIN
    return a[:, :3], kind, segs


def signal_unit(path: Path) -> str:
    """DSC-Signal laut Spaltenkopf: „mW“, „W/g“ oder "" (dann wie bisher: mit Einwaage mW, ohne W/g)."""
    return next((s.unit for s in tabelle.kopf(path) if s.q == "heatflow"), "")


def cut(a: np.ndarray, seg: Segment) -> tuple[np.ndarray, np.ndarray]:
    """Segment aus den Rohdaten, aufsteigend nach Temperatur sortiert (Kühlen wird dafür umgedreht)."""
    b = a[seg.start:seg.stop]
    b = b[np.argsort(b[:, 0], kind="stable")]
    return b[:, 0], b[:, 1]


def cut_time(a: np.ndarray, seg: Segment) -> np.ndarray | None:
    """Zeit (min) zu den Punkten von ``cut`` (gleiche Reihenfolge); None ohne vollständige Zeitspalte."""
    b = a[seg.start:seg.stop]
    if b.shape[1] < 3 or not np.isfinite(b[:, 2]).all():
        return None
    return b[np.argsort(b[:, 0], kind="stable"), 2]


def load(path: Path, segment: int | None = None) -> tuple[np.ndarray, np.ndarray, str]:
    """Temperatur (°C), Signal und Art ('TGA'/'DSC'/''). Bei Mehrsegment-Programmen (Aufheizen, Halten, Abkühlen …)
    das gewählte Segment (``segment`` = Index in ``read(path)[2]``), Standard das erste Aufheizen."""
    a, kind, segs = read(path)
    t, y = cut(a, segs[default_segment(segs) if segment is None else min(segment, len(segs) - 1)])
    if len(t) < 10:
        raise ValueError(f"Segment zu kurz in {path}")
    return t, y, kind


def guess_kind(y: np.ndarray) -> str:
    """TGA, wenn das Signal positiv bleibt, nie deutlich über den Anfang steigt und am Ende tiefer liegt (Masse)."""
    y = np.asarray(y, dtype=float)
    return "TGA" if y.min() > 0 and y.max() <= 1.02 * y[0] and y[-1] < 0.98 * y[0] else "DSC"


def _smooth(y: np.ndarray, n: int) -> np.ndarray:
    n = max(1, n | 1)
    return np.convolve(np.pad(y, n // 2, mode="edge"), np.ones(n) / n, mode="valid")


def _grid(t: np.ndarray, y: np.ndarray, step: float = 0.1) -> tuple[np.ndarray, np.ndarray]:
    g = np.arange(t[0], t[-1], step)
    return g, np.interp(g, t, y)


# ------------------------------------------------------------------ TGA


@dataclass
class Step:
    start: float  # °C
    end: float
    onset: float  # extrapolierter Beginn
    dtg_peak: float  # Temperatur der größten Verlustrate
    loss: float  # Gew.-%


@dataclass
class Tga:
    steps: list[Step]
    td5: float | None  # 5 % Massenverlust
    residue: float  # % bei der Endtemperatur
    t_end: float


def tga(t: np.ndarray, m: np.ndarray, min_loss: float = 0.5) -> Tga:
    """Stufen aus den Maxima der DTG (−dm/dT); Grenzen in den DTG-Minima dazwischen. Masse in % der Anfangsmasse."""
    from scipy.signal import find_peaks
    t, m = np.asarray(t, dtype=float), np.asarray(m, dtype=float)
    g, y = _grid(t, m)
    if len(g) < 2:  # isothermes Segment: keine Temperaturrampe, also keine Stufen
        return Tga([], None, float(100 * m[-1] / m[0]), float(t[-1]))
    y = 100 * y / y[: max(1, len(y) // 200)].mean()  # Anfangsmasse = 100 %
    dtg = -np.gradient(_smooth(y, 51), g)
    dtg_s = _smooth(dtg, 51)
    idx, _ = find_peaks(dtg_s, prominence=max(dtg_s.max() * 0.05, 1e-4))
    bounds = [0] + [int(a + np.argmin(dtg_s[a:b])) for a, b in zip(idx[:-1], idx[1:])] + [len(g) - 1]
    steps = []
    for k, i in enumerate(idx):
        lo, hi = bounds[k], bounds[k + 1]
        loss = float(y[lo] - y[hi])
        if loss < min_loss:
            continue
        # Onset: Tangente im Wendepunkt (DTG-Maximum) schneidet die Masse vor der Stufe
        slope = -dtg_s[i]
        onset = float(g[i] + (y[lo] - y[i]) / slope) if slope < 0 else float(g[lo])
        steps.append(Step(float(g[lo]), float(g[hi]), max(onset, float(g[lo])), float(g[i]), loss))
    below = np.nonzero(y <= 95)[0]
    return Tga(steps, float(g[below[0]]) if len(below) else None, float(y[-1]), float(g[-1]))


# ------------------------------------------------------------------ DSC


@dataclass
class Event:
    kind: str  # 'endo' / 'exo'
    onset: float
    peak: float
    end: float
    enthalpy: float | None  # J/g, positiv; None ohne Heizrate/Einwaage


def dsc(t: np.ndarray, q: np.ndarray, rate: float = 10.0, mass_mg: float = 0.0, endo_up: bool = False,
        rel: float = 0.1, unit: str = "") -> list[Event]:
    """Peaks über ``rel`` × größte Abweichung von der Grundlinie. Grenzen, wo das Signal wieder auf
    Grundlinienniveau ist; lineare Basislinie dazwischen; Onset = Wendetangente ∩ Basislinie.
    Enthalpie = ∫ q dT / Heizrate: mit ``mass_mg`` ist q in mW, ohne in W/g (normiert).
    ``unit`` = „mW“ laut Datei: ohne Einwaage gibt es kein ΔH in J/g."""
    from scipy.signal import find_peaks
    t, q = np.asarray(t, dtype=float), np.asarray(q, dtype=float)
    g, y = _grid(t, q)
    if len(g) < 2:  # isothermes Segment
        return []
    y = _smooth(y, 15)
    sign = 1 if endo_up else -1  # endotherm nach oben bzw. unten: als positive Peaks suchen
    base = np.percentile(y, 50)
    events = []
    least = max(rel * np.abs(y - base).max(), 1.4826 * np.median(np.abs(np.diff(y))) * 10 + 1e-12)
    found = {s: find_peaks(s * (y - base), prominence=least)[0] for s in (sign, -sign)}
    for s, kind in ((sign, "endo"), (-sign, "exo")):
        z = s * (y - base)
        for i in found[s]:
            # Grenzen: vom Maximum nach außen, bis die Flanke flach wird (< 2 % ihrer steilsten Stelle; eine schräge
            # Grundlinie zählt so nicht zum Peak) oder wieder ansteigt (Nachbarpeak)
            lo, steep = i, 0.0
            while lo > 0 and z[lo - 1] <= z[lo] and (z[lo] - z[lo - 1] > 0.02 * steep or steep == 0.0):
                steep = max(steep, z[lo] - z[lo - 1])
                lo -= 1
            hi, steep = i, 0.0
            while hi < len(z) - 1 and z[hi + 1] <= z[hi] and (z[hi] - z[hi + 1] > 0.02 * steep or steep == 0.0):
                steep = max(steep, z[hi] - z[hi + 1])
                hi += 1
            bl = np.interp(g[lo:hi + 1], [g[lo], g[hi]], [z[lo], z[hi]])
            # Rückkehr zur Grundlinie zwischen zwei Gegenpeaks ist kein eigenes Ereignis
            between = all(np.any(np.abs(found[-s] - end) <= 5) for end in (lo, hi))
            if z[i] < least and (between or z[i] - bl[i - lo] < least):
                continue
            area = float(np.trapezoid(z[lo:hi + 1] - bl, g[lo:hi + 1]))  # Signal·K
            d = np.gradient(z[lo:i + 1], g[lo:i + 1])
            j = lo + int(np.argmax(d))
            bj = np.interp(g[j], [g[lo], g[hi]], [z[lo], z[hi]])
            bslope = (z[hi] - z[lo]) / (g[hi] - g[lo])
            onset = float(g[j] - (z[j] - bj) / (d[j - lo] - bslope)) if d[j - lo] > bslope else float(g[lo])
            dh = area * 60 / rate / (mass_mg if mass_mg > 0 else 1.0)  # mW·s/mg = J/g bzw. W/g·s = J/g
            events.append(Event(kind, max(onset, float(g[lo])), float(g[i]), float(g[hi]), abs(dh) if rate > 0 and not (unit == "mW" and mass_mg <= 0) else None))
    return sorted(events, key=lambda e: e.peak)


# ------------------------------------------------------------------ Experimentalteil


def tga_line(r: Tga, atmosphere: str = "N2", rate: float = 10.0) -> str:
    """'TGA (N2, 10 K/min): Td5% = 245 °C; mass loss 12.3% (onset 152 °C), 80.1% (onset 310 °C); residue 5.1% at 600 °C'."""
    parts = []
    if r.td5 is not None:
        parts.append(f"Td5% = {r.td5:.0f} °C")
    if r.steps:
        parts.append("mass loss " + ", ".join(f"{s.loss:.1f}% (onset {s.onset:.0f} °C)" for s in r.steps))
    parts.append(f"residue {r.residue:.1f}% at {r.t_end:.0f} °C")
    return f"TGA ({atmosphere}, {rate:g} K/min): " + "; ".join(parts)


def dsc_line(events: list[Event], rate: float = 10.0) -> str:
    """'DSC (10 K/min): endotherm onset 75.3 °C, peak 77.1 °C, ΔH = 120 J/g; exotherm …' – erstes Endotherm als mp."""
    if not events:
        return ""
    parts = []
    for e in events:
        dh = f", ΔH = {e.enthalpy:.0f} J/g" if e.enthalpy is not None else ""
        parts.append(f"{'endotherm' if e.kind == 'endo' else 'exotherm'} onset {e.onset:.1f} °C, peak {e.peak:.1f} °C{dh}")
    return f"DSC ({rate:g} K/min): " + "; ".join(parts)


# ------------------------------------------------------------------ Achsen (nur Darstellung)

KELVIN = 273.15


def mass_mg(percent, initial_mg: float):
    """TGA: Masse in % der Anfangsmasse → mg."""
    return percent * initial_mg / 100


def heat_flow(q, mass: float, unit: str):
    """DSC-Signal in ``unit`` („W/g“ oder „mW“). Mit Einwaage (mg) liegt das Signal in mW vor, ohne in W/g."""
    if unit == "mW":
        return q  # nur mit Einwaage wählbar
    return q / mass if mass > 0 else q  # mW/mg = W/g
