"""Chromatographie (HPLC/GC) ohne GUI: Chromatogramm lesen, Peaks finden, integrieren (Fläche, Flächen-%),
Reinheit des Hauptpeaks, Zeile für den Experimentalteil."""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..ms.core import _netcdf, read_spectrum
from .. import tabelle


def _time_unit(path: Path) -> str | None:
    """„s“ oder „min“ aus der ersten Spalte der Kopfzeilen („Time (s)“, „[min]“, „Zeit/sec“, „Retention Time min“)."""
    text = tabelle.read_text(path)
    b = tabelle.block(text)  # Zahlenzeilen des Blocks nennen keine Einheit
    for ln in reversed(text.splitlines() if b is None else b.head):
        if re.match(r"^\s*[-+]?\.?\d", ln):
            continue  # Zahlenzeile
        cell = re.split(r"[\t;,]", ln)[0].strip().strip('"').lower()
        m = re.search(r"(?<![a-zäöüµ])(min(?:ute[ns]?)?|s|sec|secs|sek|seconds?|sekunden?)(?![a-zäöüµ])", cell)
        if m:
            return "min" if m.group(1).startswith("min") else "s"
    return None


def read_aia(path: Path, column: int = 1) -> tuple[np.ndarray, np.ndarray]:
    """AIA/ANDI-Chromatogramm (ASTM E1947, netCDF-3, ``.cdf``): Zeit (min) = ``actual_delay_time`` +
    i · ``actual_sampling_interval``, Signal = ``ordinate_values``. Zeiteinheit aus ``retention_unit``
    (ohne Angabe Sekunden, wie in der Norm).

    ``column``: Kanal (ab 1), falls ``ordinate_values`` zweidimensional ist (Punkte × Kanäle).
    shortcut: die Norm sieht einen Detektor je Datei vor, Peaktabelle der Datei wird ignoriert."""
    nc = _netcdf(path)
    try:
        v = nc.variables
        if "ordinate_values" not in v or "mass_values" in v:
            raise ValueError(f"{Path(path).name}: kein AIA-Chromatogramm (ordinate_values fehlt oder MS-Datei)")
        y = np.asarray(v["ordinate_values"][:], dtype=float) * float(getattr(v["ordinate_values"], "scale_factor", 1.0))
        if y.ndim == 2:
            y = y[:, column - 1 if 0 < column <= y.shape[1] else 0]
        scalar = lambda k: float(np.asarray(v[k].data).ravel()[0]) if k in v else 0.0  # noqa: E731  (.data: auch Skalare)
        delay, step = scalar("actual_delay_time"), scalar("actual_sampling_interval")
        unit = nc.__dict__.get("retention_unit", b"")
        unit = (unit.decode("latin-1") if isinstance(unit, bytes) else str(unit)).strip().lower()
    finally:
        nc.close()
    if len(y) < 2 or step <= 0:
        raise ValueError(f"{Path(path).name}: AIA-Chromatogramm ohne Daten oder Abtastintervall")
    t = delay + step * np.arange(len(y))
    return (t if unit.startswith("min") else t / 60), y


def sniff(path: Path) -> bool:
    """True, wenn ``path`` ein AIA/ANDI-Chromatogramm ist: ``.cdf`` mit netCDF-3-Magic und ``ordinate_values`` im
    Kopf, ohne ``mass_values`` (das ist AIA-MS, siehe ``ms.core.sniff``). Wirft nie; CSV/TXT liefert False."""
    try:
        path = Path(path)
        if path.suffix.lower() != ".cdf" or not path.is_file():
            return False
        with open(path, "rb") as fh:
            head = fh.read(65536)
        return head[:3] == b"CDF" and b"ordinate_values" in head and b"mass_values" not in head
    except Exception:
        return False


def _cells(lines) -> list[list[str]]:
    """Zeilen einer Tabelle, getrennt wie in ``ms.core.read_spectrum``."""
    out = []
    for line in lines:
        sep = "\t" if "\t" in line else ";" if ";" in line else "," if "," in line else None
        cells = line.split(sep)
        out.append(cells if sep == "," else [c.replace(",", ".") for c in cells])
    return out


def _table(path: Path) -> tuple[list[list[str]], np.ndarray | None]:
    """(Zellen, Zahlenblock): bei reinen Zahlentabellen nur die Kopfzeilen als Zellen, sonst alle Zeilen und None."""
    text = tabelle.read_text(path)
    b = tabelle.block(text)
    if b is not None:
        head = _cells(b.head)
        if all(_number(c, 0) is None for c in head):  # sonst Zahlen auch oberhalb: Zeile für Zeile
            return head, b.a
    return _cells(text.splitlines()), None


def _number(cells: list[str], j: int) -> float | None:
    try:
        v = float(cells[j])
    except (ValueError, IndexError):
        return None
    return v if math.isfinite(v) else None


_TIME_HEAD = re.compile(r"\b(time|zeit|retention\w*)\b|[\[(]\s*(min|s|sec)\s*[\])]", re.I)


def _time_columns(rows: list[list[str]]) -> list[int]:
    """Spalten mit eigener Zeitachse (Paare Zeit/Signal je Detektor), erkannt an der Kopfzeile; sonst [0]."""
    for c in reversed([r for r in rows if _number(r, 0) is None]):
        found = [j for j, cell in enumerate(c) if _TIME_HEAD.search(cell)]
        if len(found) > 1 and found[0] == 0 and all(b - a > 1 for a, b in zip(found, found[1:])):
            return found
    return [0]


def channels(path: Path) -> list[tuple[int, str]]:
    """(Spalte, Name) je Signalspalte, wenn eine Tabelle (oder ein 2D-``ordinate_values``) mehr als eine hat, sonst
    leer. Zeit kommt aus der ersten Spalte, bei Paaren Zeit/Signal aus der nächsten Zeitspalte links davon."""
    if Path(path).suffix.lower() == ".cdf":
        try:
            nc = _netcdf(path)
        except (OSError, ValueError):
            return []
        try:
            v = nc.variables.get("ordinate_values")
            n = v.shape[1] if v is not None and len(v.shape) == 2 else 1
        finally:
            nc.close()
        return [(j, f"Kanal {j}") for j in range(1, n + 1)] if n > 1 else []
    if Path(path).suffix.lower() in (".mzxml", ".mzml", ".gz", ".mgf", ".jdx", ".dx", ".jcamp"):
        return []
    rows, a = _table(path)
    data = [c for c in rows if _number(c, 0) is not None]
    width = max(map(len, data), default=0) if a is None else a.shape[1]
    times = _time_columns(rows)
    # bei Paaren sind die Kanäle verschieden lang: zwei Zahlen genügen
    need = 1 if len(times) > 1 else len(data) / 2
    cols = [j for j in range(1, width)
            if j not in times and (a is not None or sum(_number(c, j) is not None for c in data) > need)]
    if len(cols) < 2:
        return []
    head = next((c for c in reversed(rows) if _number(c, 0) is None and len(c) > cols[-1]), None)
    return [(j, (head[j].strip().strip('"') if head else "") or f"Spalte {j + 1}") for j in cols]


def _read_column(path: Path, column: int) -> tuple[np.ndarray, np.ndarray]:
    cells, block = _table(path)
    j = max(k for k in _time_columns(cells) if k < column) if column > 0 else 0
    if block is not None and 0 <= column < block.shape[1]:
        a = block[:, [j, column]]
    else:
        rows = [(t, y) for c in cells if (t := _number(c, j)) is not None and (y := _number(c, column)) is not None]
        a = np.array(rows, dtype=float).reshape(-1, 2)
    if len(a) < 2:
        raise ValueError(f"{Path(path).name}: Spalte {column + 1} nicht vorhanden")
    a = a[np.lexsort((a[:, 1], a[:, 0]))]
    return a[:, 0], a[:, 1]


def load(path: Path, column: int = 1) -> tuple[np.ndarray, np.ndarray]:
    """Zeit (min, aufsteigend) und Signal. Einheit der Zeitspalte aus dem Kopf („Time (s)“, „[sec]“, „min“); s wird
    in min umgerechnet. Ohne Einheitsangabe: Ende > 200 gilt als Sekunden.
    shortcut: Rückfall rät nach der Länge (> 200 „min“ ist für HPLC/GC unüblich); Einheit im Kopf angeben, wenn die
    Datei keine hat. Kopfformate nur aus der Beschreibung bekannt, mit echter Gerätedatei prüfen.
    ``column``: Signalspalte bei Tabellen mit mehreren Kanälen (siehe ``channels``), 1 = zweite Spalte."""
    if Path(path).suffix.lower() == ".cdf":
        return read_aia(path, column)
    t, y = read_spectrum(path) if column == 1 else _read_column(path, column)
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


# ------------------------------------------------------------------ Achsen (nur Darstellung)


def signal_unit(path: Path, column: int = 1) -> str:
    """Einheit der Signalspalte aus dem Kopf („Signal (mAU)“, „Intensity [µV]“), sonst leer.
    shortcut: AIA/CDF-``detector_unit`` wird nicht gelesen, bei Bedarf in ``read_aia`` nachrüsten."""
    if Path(path).suffix.lower() == ".cdf":
        return ""
    for cells in _table(path)[0]:
        if _number(cells, 0) is None and len(cells) > column:
            m = re.search(r"(?<![a-zµμ])(mAU|µAU|AU|µV|μV|uV|mV|V|pA|nA|counts)(?![a-z])", cells[column], re.I)
            if m:
                return m.group(1)
    return ""
