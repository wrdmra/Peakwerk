"""Thermoanalyse ohne GUI: TGA (Massenverluststufen, Onset, Td5 %, Rückstand) und DSC (Schmelz-/Kristallisations-
peaks mit Onset, Peaktemperatur und Enthalpie), Zeile für den Experimentalteil."""

from __future__ import annotations

import os
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks


def _cells(line: str) -> list[str]:
    sep = "\t" if "\t" in line else ";" if ";" in line else "," if "," in line else None
    cells = [c.strip().strip('"') for c in line.split(sep)]
    return cells if sep == "," else [c.replace(",", ".") for c in cells]


def load(path: Path) -> tuple[np.ndarray, np.ndarray, str]:
    """Temperatur (°C), Signal und Art ('TGA'/'DSC'/''). Spalten über die Kopfzeile (Temp…, Mass/Weight/TG…,
    DSC/Heat flow…), sonst die ersten beiden. Nur das erste Aufheizen bis zur Höchsttemperatur (Abkühlen fällt weg)."""
    t_col, y_col, kind, rows = 0, 1, "", []
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        cells = _cells(line)
        try:
            vals = [float(c) for c in cells if c]
        except ValueError:
            low = [c.lower() for c in cells]
            t = [i for i, c in enumerate(low) if re.search(r"temp|°c|\bt\b", c)]
            m = [i for i, c in enumerate(low) if re.search(r"mass|weight|gewicht|masse|\btg\b|%", c) and i not in t]
            d = [i for i, c in enumerate(low) if re.search(r"dsc|heat ?flow|wärmestrom|mw|w/g", c) and i not in t]
            if t and (m or d):
                t_col, y_col, kind = t[0], (m or d)[0], "TGA" if m else "DSC"
            continue
        if len(vals) > max(t_col, y_col):
            rows.append((vals[t_col], vals[y_col]))
    if len(rows) < 10:
        raise ValueError(f"Keine Temperatur- und Signalspalte in {path}")
    a = np.array(rows)
    a = a[: int(np.argmax(a[:, 0])) + 1]  # shortcut: nur erstes Aufheizen; Mehrsegment-Programme vorher aufteilen
    a = a[np.argsort(a[:, 0], kind="stable")]
    return a[:, 0], a[:, 1], kind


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
    t, m = np.asarray(t, dtype=float), np.asarray(m, dtype=float)
    g, y = _grid(t, m)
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
        rel: float = 0.1) -> list[Event]:
    """Peaks über ``rel`` × größte Abweichung von der Grundlinie. Grenzen, wo das Signal wieder auf
    Grundlinienniveau ist; lineare Basislinie dazwischen; Onset = Wendetangente ∩ Basislinie.
    Enthalpie = ∫ q dT / Heizrate: mit ``mass_mg`` ist q in mW, ohne in W/g (normiert)."""
    t, q = np.asarray(t, dtype=float), np.asarray(q, dtype=float)
    g, y = _grid(t, q)
    y = _smooth(y, 15)
    sign = 1 if endo_up else -1  # endotherm nach oben bzw. unten: als positive Peaks suchen
    base = np.percentile(y, 50)
    events = []
    for s, kind in ((sign, "endo"), (-sign, "exo")):
        z = s * (y - base)
        noise = 1.4826 * np.median(np.abs(np.diff(z))) * 10 + 1e-12
        idx, _ = find_peaks(z, prominence=max(rel * np.abs(y - base).max(), noise))
        for i in idx:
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
            area = float(np.trapezoid(z[lo:hi + 1] - bl, g[lo:hi + 1]))  # Signal·K
            d = np.gradient(z[lo:i + 1], g[lo:i + 1])
            j = lo + int(np.argmax(d))
            bj = np.interp(g[j], [g[lo], g[hi]], [z[lo], z[hi]])
            bslope = (z[hi] - z[lo]) / (g[hi] - g[lo])
            onset = float(g[j] - (z[j] - bj) / (d[j - lo] - bslope)) if d[j - lo] > bslope else float(g[lo])
            dh = area * 60 / rate / (mass_mg if mass_mg > 0 else 1.0)  # mW·s/mg = J/g bzw. W/g·s = J/g
            events.append(Event(kind, max(onset, float(g[lo])), float(g[i]), float(g[hi]), abs(dh) if rate > 0 else None))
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


# Rust-Port aus rust/thermal-rs (alle aufgezeichneten Fälle gleich, ADR-006); ohne Build gelten die Fassungen oben.
try:  # APROGRAM_PYTHON_ONLY=1: nur Python, z. B. zum Aufzeichnen des Originals für rust-anything
    import thermal_rs as _rs
except ImportError:
    _rs = None
if _rs is not None and not os.environ.get("APROGRAM_PYTHON_ONLY"):
    tga_line = _rs.tga_line  # noqa: F811
    dsc_line = _rs.dsc_line  # noqa: F811

    def guess_kind(y) -> str:  # noqa: F811
        return _rs.guess_kind(np.asarray(y, dtype=float).tolist())

    def tga(t, m, min_loss: float = 0.5) -> Tga:  # noqa: F811
        t, m = np.asarray(t, dtype=float).tolist(), np.asarray(m, dtype=float).tolist()
        r = _rs.tga(t, m, min_loss)["attrs"]
        return Tga(**{**r, "steps": [Step(**s["attrs"]) for s in r["steps"]]})

    def dsc(t, q, rate: float = 10.0, mass_mg: float = 0.0, endo_up: bool = False,  # noqa: F811
            rel: float = 0.1) -> list[Event]:
        t, q = np.asarray(t, dtype=float).tolist(), np.asarray(q, dtype=float).tolist()
        return [Event(**e["attrs"]) for e in _rs.dsc(t, q, rate, mass_mg, endo_up, rel)]
