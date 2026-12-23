"""Kennwert gegen eine Größe je Probe (Zeit, Temperatur, Konzentration, pH) ohne GUI: Vorschlag aus dem Dateinamen,
Punkte je Probe bzw. Gruppe und eine Ausgleichsgerade mit Unsicherheit."""

from __future__ import annotations

import math
import re
from typing import NamedTuple

import numpy as np

from . import reaction, vergleich
from .i18n import tr

# Art → (Beschriftung, Einheiten mit Faktor zur ersten); Einheiten einer Familie lassen sich umrechnen
KINDS = {"time": ("Zeit", ({"min": 1.0, "s": 1 / 60, "h": 60.0, "d": 1440.0},)),
         "temp": ("Temperatur", ({"°C": 1.0, "K": 1.0},)),
         "conc": ("Konzentration", ({"mM": 1.0, "M": 1000.0, "µM": 1e-3, "nM": 1e-6},
                                    {"mg/mL": 1.0, "µg/mL": 1e-3, "g/L": 1.0})),
         "ph": ("pH", ({"": 1.0},)),
         "free": ("Frei", ())}
MIN_FIT = 3
MIN_OWN_SD = 5  # ab so vielen Wiederholungen an jedem Punkt zählt „auto“ die SD je Punkt (docs/VALIDIERUNG.md, Y8)
_NUMBER = r"(\d+(?:[.,]\d+)?)"


def units(kind: str) -> list[str]:
    return [u for family in KINDS[kind][1] for u in family]


def axis_label(q: dict) -> str:
    kind = q.get("kind", "time")
    name = q.get("name") if kind == "free" else KINDS.get(kind, KINDS["time"])[0]
    unit = q.get("unit", "")
    return (name if kind == "free" and name else tr(name or "Größe")) + (f" / {unit}" if unit else "")


def suggest(name: str, kind: str, unit: str) -> float | None:
    """Zahl mit passender Einheit aus dem Namen, umgerechnet in ``unit``; None, wenn nichts Eindeutiges dasteht."""
    name = name.replace("uM", "µM").replace("ug/", "µg/").replace("μ", "µ")
    if kind == "ph":
        found = [float(m[1].replace(",", ".")) for m in re.finditer(rf"(?i)(?<![a-z])ph[ _-]?{_NUMBER}", name)]
    else:
        family = next((f for f in KINDS[kind][1] if unit in f), {unit: 1.0} if unit else {})
        if not family:
            return None
        alt = "|".join(re.escape(u) for u in sorted(family, key=len, reverse=True))
        found = []
        # Minus nur am Wortanfang („T -20 °C“); in „probe-20°C“ ist es ein Bindestrich
        for m in re.finditer(rf"((?<![\w)])[-−])?(?<![\d.,]){_NUMBER}[ _]?({alt})(?![A-Za-z0-9/])", name):
            v, u = float(m[2].replace(",", ".")), m[3]
            if kind == "temp":
                v = -v if m[1] else v
                v += {("K", "°C"): -273.15, ("°C", "K"): 273.15}.get((u, unit), 0.0)
                found.append(v)
            else:
                found.append(v * family[u] / family[unit])
    return found[0] if len(found) == 1 else None


def convert(value: float, kind: str, old: str, new: str) -> float | None:
    """Wert beim Einheitenwechsel umrechnen; None, wenn die Einheiten nicht zusammenpassen."""
    if kind == "temp" and {old, new} <= {"°C", "K"}:
        return value + (273.15 if (old, new) == ("°C", "K") else -273.15 if (old, new) == ("K", "°C") else 0.0)
    family = next((f for f in KINDS[kind][1] if old in f and new in f), None)
    return value * family[old] / family[new] if family else None if KINDS[kind][1] else value


class Point(NamedTuple):
    name: str
    x: float
    y: float
    sd: float | None
    n: int


def points(method: str, entries: list[dict], column: int, lo: float = 0.0,
           apart: set[int] = frozenset()) -> tuple[list[Point], list[str]]:
    """Je Gruppe (Mittelwert ± SD) bzw. einzelner Probe ein Punkt, nach der Größe geordnet. ``entries`` tragen ``q``.
    Zweiter Wert: Namen, die fehlen (keine Größe, Größe in der Gruppe uneinheitlich, Kennwert nicht bestimmbar)."""
    out, skipped = [], []
    for group, members in vergleich.grouped(entries):
        used = [e for e in members if e["on"]]
        if not used:
            continue
        label = group or used[0]["name"]
        qs = {e.get("q") for e in used}
        stat = vergleich.group_stats(method, members, lo, apart)[1][column]
        if len(qs) != 1 or None in qs or stat.mean is None:
            skipped.append(label)
            continue
        out.append(Point(label, float(qs.pop()), stat.mean, stat.sd, stat.n))
    return sorted(out, key=lambda p: p.x), skipped


class Line(NamedTuple):
    slope: float
    slope_sd: float
    intercept: float
    intercept_sd: float
    r2: float | None  # None, wenn alle y gleich sind
    n: int
    weighted: bool


def line(pts: list[Point], weighted: bool = False) -> Line | str:
    """Ausgleichsgerade y = a·x + b; ein Text, wenn keine angegeben werden kann. Gewichtet mit 1/s², s = SD/√n des
    Mittelwerts (nur wenn jeder Punkt eine SD > 0 hat). Unsicherheiten aus der Streuung um die Gerade (n − 2)."""
    n = len(pts)
    if n < MIN_FIT:
        return "Ausgleichsgerade erst ab 3 Punkten."
    x, y = np.array([p.x for p in pts]), np.array([p.y for p in pts])
    if len(set(x.tolist())) < 2:
        return "Ausgleichsgerade braucht verschiedene Werte der Größe."
    if weighted:
        if any(not p.sd for p in pts):
            return "Gewichtet nur, wenn jeder Punkt eine Standardabweichung hat (Gruppen mit n ≥ 2)."
        w = np.array([p.n / p.sd ** 2 for p in pts])
    else:
        w = np.ones(n)
    xm, ym = np.average(x, weights=w), np.average(y, weights=w)
    sxx = float(np.sum(w * (x - xm) ** 2))
    a = float(np.sum(w * (x - xm) * (y - ym))) / sxx
    b = float(ym - a * xm)
    res = float(np.sum(w * (y - a * x - b) ** 2))
    syy = float(np.sum(w * (y - ym) ** 2))
    s2 = res / (n - 2)
    return Line(a, math.sqrt(s2 / sxx), b, math.sqrt(s2 * (1 / float(w.sum()) + xm ** 2 / sxx)),
                1 - res / syy if syy > 0 else None, n, weighted)


class Model(NamedTuple):
    key: str  # line, o0, o1, o2, sat, lsw
    name: str
    params: str
    aicc: float
    curve: object  # t → y
    band: object  # t → halbe Breite des 95-%-Intervalls
    residuals: np.ndarray  # je Punkt, Messwert − Kurve
    k: float | None = None  # nur 1. Ordnung, je Zeiteinheit: Übergabe an Arrhenius/Eyring
    k_se: float = 0.0
    chi2: float | None = None  # reduziertes χ² zu den angegebenen Unsicherheiten; None: ungewichtet


def uncertainties(pts: list[Point], mode: str = "auto") -> tuple[np.ndarray | None, str | None]:
    """Unsicherheit je Punkt (SEM) für die Gewichte 1/s² und ihre Herkunft: "each" (SD je Punkt) oder "pooled"
    (gemeinsame SD aller Gruppen, s = s_p/√n). (None, None), wenn abgeschaltet oder nicht jeder Punkt eine SD > 0 hat.
    ``mode`` "auto": SD je Punkt nur, wenn jeder Punkt n ≥ 5 hat. Aus 2–4 Werten ist eine SD selbst so unsicher, dass
    das 95-%-Intervall der so gewichteten Gerade nur 66–92 % überdeckt (Monte-Carlo, docs/VALIDIERUNG.md, Y8)."""
    if mode == "none" or not pts or not all(p.sd and p.sd > 0 and math.isfinite(p.sd) for p in pts):
        return None, None
    n = np.array([p.n for p in pts], float)
    sd = np.array([p.sd for p in pts], float)
    if mode == "each" or n.min() >= MIN_OWN_SD:
        return sd / np.sqrt(n), "each"
    pooled = math.sqrt(float(np.sum((n - 1) * sd ** 2) / np.sum(n - 1)))
    return pooled / np.sqrt(n), "pooled"


def pm(value: float, u: float) -> str:
    from .wiederholung import Stat, fmt

    return fmt(Stat(value, u, 2), ".4g", count=False) if u and math.isfinite(u) else f"{value:.4g} ± 0"


def _line_model(pts: list[Point], t_unit: str, y_unit: str, sigma=None) -> Model:
    from scipy.stats import t as student

    if sigma is not None:  # dieselben Unsicherheiten wie die übrigen Modelle (auch gepoolt)
        pts = [p._replace(sd=float(u), n=1) for p, u in zip(pts, sigma)]
    fit = line(pts, sigma is not None)
    if isinstance(fit, str):
        raise ValueError(fit)
    x, y = np.array([p.x for p in pts]), np.array([p.y for p in pts])
    res = y - fit.slope * x - fit.intercept
    d = reaction.divisors(sigma, fit.n)  # ungewichtet: lauter Einsen
    w = d ** -2
    rss, n, xm = float((res / d) @ (res / d)), fit.n, float(np.average(x, weights=w))
    q, sxx = float(student.ppf(0.975, n - 2)), float(np.sum(w * (x - xm) ** 2))
    params = (f"a = {pm(fit.slope, q * fit.slope_sd)} {_per(y_unit, t_unit)}; "
              f"b = {pm(fit.intercept, q * fit.intercept_sd)} {y_unit}")
    return Model("line", "Gerade", params.strip(), reaction.aicc(n, rss, 3),
                 lambda t: fit.slope * np.asarray(t, float) + fit.intercept,
                 lambda t: q * np.sqrt(rss / (n - 2) * (1 / float(w.sum()) + (np.asarray(t, float) - xm) ** 2 / sxx)), res)


def _per(unit: str, t_unit: str) -> str:
    return f"{unit}·{t_unit}⁻¹" if unit else f"{t_unit}⁻¹"


def models(pts: list[Point], t_unit: str, y_unit: str, y0: float | None = None, yinf: float | None = None,
           lsw: bool = False, weighting: str = "auto") -> tuple[list[Model], dict[str, str]]:
    """Gerade, 0./1./2. Ordnung, Sättigung aus null und (für Größen) LSW auf dieselben Punkte (die Mittelwerte). Gewichte 1/s²
    nach ``uncertainties(pts, weighting)``, für alle Modelle dieselben (sonst sind die AICc nicht vergleichbar); sonst
    ungewichtet (``Model.chi2`` ist dann None). Die Kinetik rechnet ``reaction.fit_order`` –
    gleiche Ergebnisse wie die Reaktionsverfolgung. Zweiter Wert: Modelle ohne Fit mit Grund."""
    sigma = uncertainties(pts, weighting)[0]
    t, y = [p.x for p in pts], [p.y for p in pts]
    out, errors = [], {}
    names = {"line": "Gerade", "o0": "0. Ordnung", "o1": "1. Ordnung", "o2": "2. Ordnung",
             "sat": "Sättigung aus null", "lsw": "LSW (d³ gegen t)"}

    def order(key: str, n: int) -> Model:
        f = reaction.fit_order(t, y, n, y0, yinf, replicates=True, sigma=sigma)
        q = f.k_ci[1] - f.k
        hq = f.half_life_ci[1] - f.half_life
        tq = q / f.k_se if f.k_se else 0.0
        parts = [f"{reaction.label(n, None)} = {pm(f.k, q)} {reaction.unit(n, t_unit, None)}",
                 f"t½ = {pm(f.half_life, hq)} {t_unit}"]
        for name, v, se in (("y0", f.y0, f.y0_se), ("y∞", f.yinf, f.yinf_se)):
            parts.append(f"{name} = {pm(v, tq * se)} {y_unit}".strip() if se else f"{name} = {v:.4g} (fest)")
        return Model(key, names[key], "; ".join(parts), f.aicc, f.curve, f.band, f.residuals,
                     f.k if n == 1 else None, f.k_se)

    def saturation() -> Model:
        f = reaction.fit_order(t, y, 2, 0.0, yinf, replicates=True, sigma=sigma)  # y∞·t/(t½ + t) ist 2. Ordnung mit y0 = 0
        tq = (f.k_ci[1] - f.k) / f.k_se if f.k_se else 0.0
        plateau = f"{pm(f.yinf, tq * f.yinf_se)} {y_unit}".strip() if f.yinf_se else f"{f.yinf:.4g} (fest)"
        params = f"y∞ = {plateau}; t½ = {pm(f.half_life, f.half_life_ci[1] - f.half_life)} {t_unit}"
        return Model("sat", names["sat"], params, f.aicc, f.curve, f.band, f.residuals)

    def ripening() -> Model:
        f = reaction.fit_lsw(t, y, sigma)
        unit = _per(f"{y_unit}³", t_unit)
        params = f"k = {pm(f.k, f.k_half)} {unit}; d0 = {pm(f.d0, f.d0_half)} {y_unit}"
        return Model("lsw", names["lsw"], params, f.aicc, f.curve, f.band, f.residuals)

    todo = [("line", lambda: _line_model(pts, t_unit, y_unit, sigma)), ("o0", lambda: order("o0", 0)),
            ("o1", lambda: order("o1", 1)), ("o2", lambda: order("o2", 2)), ("sat", saturation)]
    fitted = {"line": 2, "sat": 2 - (yinf is not None), "lsw": 2,
              **{o: 3 - (y0 is not None) - (yinf is not None) for o in ("o0", "o1", "o2")}}
    for key, run in todo + ([("lsw", ripening)] if lsw else []):
        try:
            m = run()
            if sigma is not None:  # Freiheitsgrade: Punkte minus angepasste Parameter
                dof = len(pts) - fitted[key]
                m = m._replace(chi2=float(np.sum((m.residuals / sigma) ** 2)) / dof)
            out.append(m)
        except ValueError as e:
            errors[names[key]] = str(e)
    return out, errors


def ranking(found: list[Model]) -> dict[str, float] | None:
    """ΔAICc je Modell; None (keine Rangliste), wenn für ein Modell zu wenige Punkte da sind."""
    if len(found) < 2 or not all(math.isfinite(m.aicc) for m in found):
        return None
    best = min(m.aicc for m in found)
    return {m.key: m.aicc - best for m in found}


def line_values(fit: Line) -> tuple[str, str, str]:
    """(Steigung ± u, Achsenabschnitt ± u, R²) als Text."""
    from .wiederholung import Stat, fmt

    def one(v: float, u: float) -> str:
        return fmt(Stat(v, u, 2), ".4g", count=False) if u else f"{v:.4g} ± 0"

    return one(fit.slope, fit.slope_sd), one(fit.intercept, fit.intercept_sd), "–" if fit.r2 is None else f"{fit.r2:.4f}"
