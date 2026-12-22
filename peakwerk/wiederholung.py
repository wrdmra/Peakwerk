"""Wiederholmessungen (Roadmap W2) ohne GUI: Gruppenvorschlag aus Dateinamen, Mittelwert ± Standardabweichung,
Ausreißerhinweis und Mittelkurve. Vergleich und Messreihe rechnen mit denselben Funktionen."""

from __future__ import annotations

import math
import re
from typing import NamedTuple

import numpy as np

REPEAT = {"": "keine Angabe", "solution": "Messung derselben Lösung", "prep": "neue Präparation"}

_KEYS = (
    ("paren", re.compile(r"^(.*?)[ _]*\((\d{1,2})\)$")),
    ("key", re.compile(r"^(.*?)[ _-]+(?:rep|repl|replicate|wdh|wiederholung|run|messung)[ _.-]?(\d{1,2})$", re.I)),
    ("bare", re.compile(r"^(.*?)[ _-](\d{1,2})$")),
)
# Wort vor der Zahl, nach dem sie eher Zeit, Konzentration, Temperatur o. Ä. bedeutet als eine Wiederholung
_AMBIGUOUS = {"t", "time", "zeit", "min", "h", "s", "sec", "d", "tag", "day", "temp", "temperatur", "c", "k", "conc",
              "konz", "ph", "eq", "äq", "equiv", "aeq", "ratio", "verh", "m", "mm", "µm", "um", "nm", "mg", "ml",
              "µl", "ul", "rpm", "w", "v", "bar", "zugabe", "add"}


def repeat_text(repeat: dict | None, group: str) -> str:
    """Beschriftung zu „Was wurde wiederholt?“ einer Gruppe; Unbekanntes aus alten oder fremden Dateien: keine Angabe."""
    value = repeat.get(group, "") if isinstance(repeat, dict) else ""
    return REPEAT.get(value if isinstance(value, str) else "", REPEAT[""])


def suggest(names: list[str]) -> dict[str, list[int]]:
    """Gruppenname → Indizes in ``names`` (mindestens zwei). Im Zweifel nichts: eine nackte Zahl („probe_2“) zählt nur,
    wenn die Zahlen lückenlos ab 1 laufen und davor kein Zeit-, Konzentrations- oder Temperaturwort steht."""
    found: dict[tuple[str, str], dict[int, int]] = {}  # (Art, Stamm klein) → Nummer → Index
    base_name: dict[tuple[str, str], str] = {}
    bad: set[tuple[str, str]] = set()
    for i, name in enumerate(names):
        for kind, rx in _KEYS:
            m = rx.match(name.strip())
            if not m:
                continue
            base, no = m[1].rstrip(" _-"), int(m[2])
            words = re.split(r"[ _.-]+", base.lower())
            # „0.5“ endet auf eine Ziffer nach dem Punkt, „2024-05“ ist ein Datum
            if not base or (kind == "bare" and (words[-1] in _AMBIGUOUS or re.search(r"\d{4}[-_.]\d\d$", base))):
                break
            key = (kind, base.lower())
            base_name.setdefault(key, base)
            if no in found.setdefault(key, {}):
                bad.add(key)
            found[key][no] = i
            break
    out: dict[str, list[int]] = {}
    for key, members in found.items():
        kind, low = key
        if kind != "bare":  # „probe“ neben „probe (2)“ ist die erste Messung
            plain = [i for i, n in enumerate(names) if n.strip().lower() == low]
            if len(plain) == 1 and 1 not in members:
                members[1] = plain[0]
        if key in bad or len(members) < 2 or (kind == "bare" and sorted(members) != list(range(1, len(members) + 1))):
            continue
        name = base_name[key]
        out[name if name not in out else f"{name} ({kind})"] = [members[n] for n in sorted(members)]
    return out


class Stat(NamedTuple):
    mean: float | None
    sd: float | None  # Stichproben-Standardabweichung (n − 1); None bei n < 2
    n: int


def stats(values) -> Stat:
    """Mittelwert, Standardabweichung und n; fehlende Werte (None, NaN) zählen nicht mit."""
    v = [float(x) for x in values if x is not None and math.isfinite(x)]
    if not v:
        return Stat(None, None, 0)
    return Stat(float(np.mean(v)), float(np.std(v, ddof=1)) if len(v) > 1 else None, len(v))


def difference(a: Stat, b: Stat) -> Stat:
    """a − b mit fortgepflanzter Streuung √(sa² + sb²); ohne sd, wenn eine Seite keine hat."""
    if a.mean is None or b.mean is None:
        return Stat(None, None, 0)
    sd = None if a.sd is None or b.sd is None else math.hypot(a.sd, b.sd)
    return Stat(a.mean - b.mean, sd, min(a.n, b.n))


def fmt(s: Stat, default: str = ".1f", sign: bool = False, count: bool = True) -> str:
    """„12.3 ± 0.4 (n = 3)“. Gerundet nach der Streuung: zwei Stellen der SD, wenn ihre erste Ziffer 1 oder 2 ist,
    sonst eine (DIN 1333). Ohne Streuung im Format ``default``."""
    if s.mean is None:
        return "–"
    plus = "+" if sign else ""
    if not s.sd:  # n = 1 oder identische Werte
        text = format(s.mean, plus + default) + (" ± 0" if s.sd == 0 else "")
    else:
        e = math.floor(math.log10(s.sd))
        if s.sd / 10 ** e < 3:
            e -= 1
        dec = max(0, -e)
        mean, sd = round(s.mean, -e), round(s.sd, -e)
        text = f"{mean:{plus}.{dec}f} ± {sd:.{dec}f}"
    return text + (f" (n = {s.n})" if count else "")


def outliers(values) -> set[int]:
    """Indizes, die der Grubbs-Test (zweiseitig, α = 5 %; Grubbs 1969, ISO 5725-2) als Ausreißer ausweist. Nur ein
    Hinweis, je Aufruf höchstens einer. Erst ab n = 4: bei n = 3 trägt der Test nichts (G kann kaum über die Grenze)."""
    idx = [i for i, x in enumerate(values) if x is not None and math.isfinite(x)]
    n = len(idx)
    if n < 4:
        return set()
    v = np.array([values[i] for i in idx], float)
    sd = v.std(ddof=1)
    if sd == 0:
        return set()
    from scipy.stats import t as student

    t = student.ppf(1 - 0.05 / (2 * n), n - 2)
    limit = (n - 1) / math.sqrt(n) * math.sqrt(t * t / (n - 2 + t * t))
    g = np.abs(v - v.mean()) / sd
    k = int(np.argmax(g))
    return {idx[k]} if g[k] > limit else set()


class Curve(NamedTuple):
    x: np.ndarray
    mean: np.ndarray
    sd: np.ndarray | None
    n: int
    lost: float = 0.0  # DLS: Anteil (%), der außerhalb des gemeinsamen Bereichs liegt


def _curve(x, rows, lost: float = 0.0) -> Curve:
    a = np.array(rows)
    return Curve(x, a.mean(axis=0), a.std(axis=0, ddof=1) if len(a) > 1 else None, len(a), lost)


def mean_curve(curves: list[tuple[np.ndarray, np.ndarray]]) -> Curve | None:
    """Punktweiser Mittelwert ± SD im gemeinsamen x-Bereich, auf den Stützstellen der gröbsten Messung (feiner als sie
    wird nicht interpoliert). None ohne gemeinsamen Bereich. x aufsteigend."""
    if not curves:
        return None
    lo, hi = max(x[0] for x, _ in curves), min(x[-1] for x, _ in curves)
    inside = [x[(x >= lo) & (x <= hi)] for x, _ in curves]
    if hi <= lo or any(len(x) < 2 for x in inside):
        return None
    grid = max(inside, key=lambda x: float(np.median(np.diff(x))))
    return _curve(grid, [np.interp(grid, x, y) for x, y in curves])


def mean_distribution(curves: list[tuple[np.ndarray, np.ndarray]]) -> Curve | None:
    """Wie ``mean_curve`` für Größenverteilungen (d aufsteigend, Anteile je Klasse). Anteile sind keine Dichte: Punkte
    zu interpolieren änderte die Summe. Deshalb wird die Summenkurve über den Klassengrenzen in log d interpoliert und
    auf die Klassen der gröbsten Messung verteilt; die Summe bleibt erhalten, was außerhalb des gemeinsamen Bereichs
    liegt, steht in ``lost`` (nicht stillschweigend hochnormiert)."""
    from .dls.core import bins

    if not curves:
        return None
    edges = [np.append(lo, hi[-1]) for lo, hi in (bins(d) for d, _ in curves)]
    lo, hi = max(e[0] for e in edges), min(e[-1] for e in edges)
    k = max(range(len(curves)), key=lambda i: float(np.median(np.diff(edges[i]))))
    e = edges[k]
    use = np.nonzero((e[:-1] >= lo - 1e-6) & (e[1:] <= hi + 1e-6))[0]
    if len(use) < 2:
        return None
    target = e[use[0]:use[-1] + 2]
    rows, lost = [], 0.0
    for (_, p), own in zip(curves, edges):
        cum = np.concatenate([[0.0], np.cumsum(p)])
        row = np.diff(np.interp(target, own, cum))
        rows.append(row)
        if cum[-1] > 0:
            lost = max(lost, 100 * (1 - row.sum() / cum[-1]))
    return _curve(np.asarray(curves[k][0])[use], rows, lost)
