"""Chromatographie (HPLC/GC) ohne GUI: Chromatogramm lesen, Peaks finden, integrieren (Fläche, Flächen-%),
Reinheit des Hauptpeaks, Zeile für den Experimentalteil."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..ms.core import read_spectrum


def _time_unit(path: Path) -> str | None:
    """„s“ oder „min“ aus der ersten Spalte der Kopfzeilen („Time (s)“, „[min]“, „Zeit/sec“, „Retention Time min“)."""
    for ln in reversed(Path(path).read_text(encoding="utf-8-sig", errors="replace").splitlines()):
        if re.match(r"^\s*[-+]?\.?\d", ln):
            continue  # Zahlenzeile
        cell = re.split(r"[\t;,]", ln)[0].strip().strip('"').lower()
        m = re.search(r"(?<![a-zäöüµ])(min(?:ute[ns]?)?|s|sec|secs|sek|seconds?|sekunden?)(?![a-zäöüµ])", cell)
        if m:
            return "min" if m.group(1).startswith("min") else "s"
    return None


def load(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Zeit (min, aufsteigend) und Signal. Einheit der Zeitspalte aus dem Kopf („Time (s)“, „[sec]“, „min“); s wird
    in min umgerechnet. Ohne Einheitsangabe: Ende > 200 gilt als Sekunden.
    shortcut: Rückfall rät nach der Länge (> 200 „min“ ist für HPLC/GC unüblich); Einheit im Kopf angeben, wenn die
    Datei keine hat. Kopfformate nur aus der Beschreibung bekannt, mit echter Gerätedatei prüfen."""
    t, y = read_spectrum(path)
    unit = _time_unit(path)
    if unit is None:
        unit = "s" if t.max() > 200 else "min"
    return (t / 60 if unit == "s" else t), y


def noise(y: np.ndarray) -> float:
    """Rauschen aus Punktdifferenzen (robust, Peaks stören kaum): 1,4826 · median|Δy| / √2."""
    y = np.asarray(y, dtype=float)
    return float(1.4826 * np.median(np.abs(np.diff(y))) / np.sqrt(2)) or 1e-12


@dataclass
class Peak:
    rt: float  # Retentionszeit (min) im Maximum
    start: float
    end: float
    height: float  # über der Basislinie
    area: float
    pct: float = 0.0  # Flächen-%


def find(t: np.ndarray, y: np.ndarray, t_from: float = 0.0, t_to: float | None = None, min_pct: float = 0.05,
         snr: float = 10.0) -> list[Peak]:
    """Peaks mit Höhe ≥ ``snr`` × Rauschen; Grenzen: vom Maximum abwärts bis auf Rauschniveau über der
    Grundlinie oder bis zum Tal zum Nachbarn (Lotfällung). Fläche über der Geraden zwischen den Grenzpunkten.
    Peaks unter ``min_pct`` Flächen-% werden verworfen (danach neu normiert). Zeitfenster ``t_from``–``t_to``
    (z. B. Totzeit/Lösungsmittelpeak auslassen)."""
    from scipy.signal import find_peaks, peak_widths
    t, y = np.asarray(t, dtype=float), np.asarray(y, dtype=float)
    m = (t >= t_from) & (t <= (t_to if t_to is not None else t.max()))
    t, y = t[m], y[m]
    if len(t) < 5:
        return []
    n = noise(y)
    base = float(np.percentile(y, 10))
    idx, _ = find_peaks(y, prominence=snr * n)
    peaks: list[Peak] = []
    # Grenzen: ab halber Höhe (dort ist die Flanke steil, Rauschen stört nicht) auf dem geglätteten Signal abwärts,
    # bis es nicht mehr fällt oder Rauschniveau erreicht; höchstens bis zum Tal zum Nachbarpeak (Lotfällung).
    # Von der Spitze aus blieb das Absteigen bei kleinen Peaks am ersten Rauschzacken hängen.
    ys = np.convolve(y, np.ones(5) / 5, mode="same")
    _, _, left, right = peak_widths(y, idx, rel_height=0.5)  # roh: idx sind Maxima von y, nicht von ys
    edges = [0, *idx, len(y) - 1]
    for k, i in enumerate(idx):
        v_lo = edges[k] + int(np.argmin(ys[edges[k]:i + 1]))
        v_hi = i + int(np.argmin(ys[i:edges[k + 2] + 1]))
        lo = max(v_lo, min(i, int(left[k])))
        while lo > v_lo and ys[lo - 1] < ys[lo] and ys[lo] > base + 3 * n:
            lo -= 1
        hi = min(v_hi, max(i, int(np.ceil(right[k]))))
        while hi < v_hi and ys[hi + 1] < ys[hi] and ys[hi] > base + 3 * n:
            hi += 1
        bl = np.interp(t[lo:hi + 1], [t[lo], t[hi]], [y[lo], y[hi]])
        area = float(np.trapezoid(y[lo:hi + 1] - bl, t[lo:hi + 1]) * 60)  # Signal·s, wie die meisten Geräte
        h = float(y[i] - np.interp(t[i], [t[lo], t[hi]], [y[lo], y[hi]]))
        if area > 0:
            peaks.append(Peak(float(t[i]), float(t[lo]), float(t[hi]), h, area))
    _normalise(peaks)
    peaks = [p for p in peaks if p.pct >= min_pct]
    _normalise(peaks)
    return peaks


def _normalise(peaks: list[Peak]) -> None:
    tot = sum(p.area for p in peaks) or 1.0
    for p in peaks:
        p.pct = 100 * p.area / tot


def main_peak(peaks: list[Peak]) -> Peak | None:
    return max(peaks, key=lambda p: p.area) if peaks else None


def enantiomers(peaks: list[Peak]) -> tuple[float, Peak, Peak, float] | None:
    """Chirale Trennung: die zwei flächengrößten Peaks als Enantiomere → (ee %, Haupt-, Nebenpeak, Auflösung Rs).
    Rs = 2 (t2 − t1) / (wb1 + wb2) mit der Basisbreite aus den Integrationsgrenzen (shortcut: Näherung, bei
    Lotfällung zu klein)."""
    if len(peaks) < 2:
        return None
    a, b = sorted(peaks, key=lambda p: -p.area)[:2]
    ee = 100 * (a.area - b.area) / (a.area + b.area)
    first, second = sorted((a, b), key=lambda p: p.rt)
    rs = 2 * (second.rt - first.rt) / ((first.end - first.start) + (second.end - second.start))
    return ee, a, b, rs


def exp_line(peaks: list[Peak], method: str = "HPLC", detector: str = "", conditions: str = "",
             chiral: bool = False) -> str:
    """'HPLC (C18, MeCN/H2O 60:40, 1 mL/min, 254 nm): tR = 5.32 min, purity 98.5% (area)'; chiral:
    '…: tR (major) = 12.31 min, tR (minor) = 14.07 min, 95% ee'. Englisch wie die NMR-Zeilen."""
    p = main_peak(peaks)
    if p is None:
        return ""
    cond = ", ".join(x for x in (conditions.strip(), detector.strip()) if x)
    head = f"{method}{f' ({cond})' if cond else ''}: "
    e = enantiomers(peaks) if chiral else None
    if e:
        ee, a, b, _ = e
        return head + f"tR (major) = {a.rt:.2f} min, tR (minor) = {b.rt:.2f} min, {ee:.0f}% ee"
    return head + f"tR = {p.rt:.2f} min, purity {p.pct:.1f}% (area)"
