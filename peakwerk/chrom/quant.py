"""Quantitative HPLC/GC ohne GUI: Kalibriergerade je Substanz (Fläche gegen Konzentration, mit internem Standard
Flächenverhältnis gegen Konzentrationsverhältnis) und Gehalt einer Probe aus der Umkehrfunktion.

Standardunsicherheit des abgelesenen Werts (J. N. Miller, J. C. Miller, Statistics and Chemometrics for Analytical
Chemistry, 6. Aufl. 2010, Gl. 5.9), ungewichtete lineare Regression y = a + b·x:

    s_x0 = (s_y/x / b) · √(1/m + 1/n + (y0 − ȳ)² / (b² Σ(xᵢ − x̄)²))

m Messungen der Probe, n Kalibrierpunkte; 95-%-Vertrauensbereich x0 ± t(0,975; n − 2) · s_x0. LOD = 3,3·s_y/x/b,
LOQ = 10·s_y/x/b (ICH Q2).

Gewichtet (``method["weighting"]`` = 1 oder 2, Gewichte w ∝ 1/x bzw. 1/x², auf Mittel 1 normiert; Miller & Miller,
Abschn. 5.10): gewichtete Mittel x̄w, ȳw, s_y/x,w = √(Σwᵢ·eᵢ²/(n−2)) und

    s_x0 = (s_y/x,w / b) · √(1/(m·w0) + 1/n + (y0 − ȳw)² / (b² Σwᵢ(xᵢ − x̄w)²)),   w0 = Gewicht bei x0

(x0 unter dem kleinsten Standard: w0 dort). LOD/LOQ dann mit der Streuung am kleinsten Standard s_y/x,w/√w_min. Nicht enthalten: Unsicherheit der Standardkonzentrationen, der Verdünnung und der
ISTD-Zugabe.

Methode (JSON-fähig): ``{"unit": "mg/mL", "istd": Name oder "", "substances": [{"name", "rt" (min), "window"
(± min), "points": [[c, Fläche] oder [c, Fläche, c_IS, Fläche_IS]]}]}``.
shortcut: linear; quadratisch nachrüsten, wenn die Residuen es verlangen.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from ..uv.calibration import Calibration, calibrate

UNITS = ("mg/mL", "µg/mL", "mmol/L")
WEIGHTS = ("1", "1/x", "1/x²")  # Index = Exponent p in w ∝ 1/x^p
WINDOW = 0.1  # ± min, Vorgabe für neue Substanzen


@dataclass
class Result:
    name: str
    peak: object = None  # chrom.core.Peak
    value: float | None = None  # Gehalt in der Einheit der Methode (mit Verdünnungsfaktor)
    half: float | None = None  # halbe Breite des 95-%-Vertrauensbereichs
    notes: list[str] = field(default_factory=list)  # Warnungen; leer = im gültigen Bereich


def empty() -> dict:
    return {"unit": UNITS[0], "istd": "", "substances": []}


def match(peaks: list, rt: float, window: float) -> list:
    """Peaks im Fenster rt ± window, der nächstgelegene zuerst."""
    return sorted((p for p in peaks if abs(p.rt - rt) <= window + 1e-9), key=lambda p: abs(p.rt - rt))


def assign(peaks: list, substances: list[dict]) -> dict[str, object]:
    """Name → Peak (oder None); jeder Peak gehört höchstens einer Substanz (kleinster Abstand zuerst)."""
    out = {s["name"]: None for s in substances}
    pairs = sorted(((abs(p.rt - s["rt"]), s["name"], i) for s in substances if s.get("rt") is not None
                    for i, p in enumerate(peaks) if abs(p.rt - s["rt"]) <= s.get("window", WINDOW) + 1e-9))
    used = set()
    for _, name, i in pairs:
        if out[name] is None and i not in used:
            out[name] = peaks[i]
            used.add(i)
    return out


def points(substance: dict, istd: bool) -> tuple[np.ndarray, np.ndarray]:
    """x (Konzentration bzw. c/c_IS) und y (Fläche bzw. A/A_IS), geprüft."""
    rows = substance.get("points") or []
    width = 4 if istd else 2
    if any(len(r) < width for r in rows):
        raise ValueError("Kalibrierpunkte ohne ISTD-Werte (Konzentration und Fläche des Standards)")
    a = np.array([r[:width] for r in rows], dtype=float).reshape(-1, width)
    if not np.isfinite(a).all() or (a < 0).any():
        raise ValueError("Kalibrierpunkte müssen endliche, nicht negative Zahlen sein")
    if not istd:
        return a[:, 0], a[:, 1]
    if (a[:, 2:] <= 0).any():
        raise ValueError("Konzentration und Fläche des internen Standards müssen größer als null sein")
    return a[:, 0] / a[:, 2], a[:, 1] / a[:, 3]


def _weights(x: np.ndarray, p: int) -> np.ndarray:
    if (x <= 0).any():
        raise ValueError("Gewichtung 1/x und 1/x² braucht Konzentrationen größer als null (Nullpunkt entfernen)")
    w = x ** -float(p)
    return w / w.mean()


def regress(x, y, p: int = 0) -> Calibration:
    """Gerade y = a + b·x mit w ∝ 1/x^p; p = 0 ist genau ``calibrate``."""
    cal = calibrate(x, y)  # dieselben Eingabeprüfungen
    if not p:
        return cal
    w = _weights(x, p)
    n = len(x)
    xw, yw = np.average(x, weights=w), np.average(y, weights=w)
    b = np.sum(w * (x - xw) * (y - yw)) / np.sum(w * (x - xw) ** 2)
    a = yw - b * xw
    rss = np.sum(w * (y - a - b * x) ** 2)
    s = np.sqrt(rss / (n - 2))
    low = s / np.sqrt(w[np.argmin(x)]) / abs(b)
    return Calibration(float(b), float(a), float(1 - rss / np.sum(w * (y - yw) ** 2)), float(s), float(3.3 * low),
                       float(10 * low), n)


def relative(cal: Calibration, x, y) -> np.ndarray:
    """Abweichung der zurückgerechneten von der eingesetzten Konzentration je Standard in % (x = 0: nan)."""
    back = (y - cal.intercept) / cal.slope
    return np.where(x > 0, (back - x) / np.where(x > 0, x, 1) * 100, np.nan)


def compare(substance: dict, istd: bool) -> dict[int, float]:
    """Exponent → Summe der Beträge der relativen Abweichungen in % (Almeida et al., J. Chromatogr. B 2002, 774, 215),
    nur für Gewichtungen, die sich rechnen lassen."""
    x, y = points(substance, istd)
    out = {}
    for p in range(len(WEIGHTS)):
        try:
            cal = regress(x, y, p)
            if cal.slope > 0:
                out[p] = float(np.nansum(np.abs(relative(cal, x, y))))
        except ValueError:
            pass
    return out


def fit(substance: dict, istd: bool, p: int = 0) -> tuple[Calibration, np.ndarray, np.ndarray]:
    x, y = points(substance, istd)
    cal = regress(x, y, p)
    if cal.slope <= 0:
        raise ValueError("Steigung der Kalibriergeraden ist nicht positiv")
    return cal, x, y


def read_off(cal: Calibration, x, y, y0: float, m: int = 1, p: int = 0) -> tuple[float, float, float]:
    """(x0, s_x0, halbe Breite 95 %) zum Signal ``y0`` aus ``m`` Messungen (Formel im Modultext)."""
    from scipy.stats import t

    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    x0 = (y0 - cal.intercept) / cal.slope
    w, w0 = np.ones_like(x), 1.0
    if p:
        w = _weights(x, p)
        w0 = max(x0, float(x.min())) ** -float(p) / np.mean(x ** -float(p))
    sxx = float(np.sum(w * (x - np.average(x, weights=w)) ** 2))
    s = cal.s_y / cal.slope * np.sqrt(1 / (m * w0) + 1 / cal.n
                                      + (y0 - np.average(y, weights=w)) ** 2 / (cal.slope ** 2 * sxx))
    return float(x0), float(s), float(t.ppf(0.975, cal.n - 2) * s)


def quantify(method: dict, peaks: list, dilution: float = 1.0, istd_conc: float = 0.0) -> list[Result]:
    """Gehalt je Substanz mit Kalibrierpunkten. Was nicht berechnet werden kann, steht als Grund in ``notes``.
    ``istd_conc``: Konzentration des internen Standards in der gemessenen Probe (nur mit ISTD)."""
    subs = method.get("substances") or []
    istd = method.get("istd") or ""
    found = assign(peaks, subs)
    names = [s["name"] for s in subs]
    out = []
    for s in subs:
        if s["name"] == istd or not s.get("points"):
            continue
        r = Result(s["name"], found[s["name"]])
        out.append(r)
        try:
            if names.count(s["name"]) > 1:
                raise ValueError("Name ist doppelt vergeben")
            if not (np.isfinite(dilution) and dilution > 0):
                raise ValueError("Verdünnungsfaktor muss größer als null sein")
            p = int(method.get("weighting") or 0)
            cal, x, y = fit(s, bool(istd), p)
            if r.peak is None:
                raise ValueError("kein Peak im Zeitfenster")
            y0, factor = r.peak.area, float(dilution)
            if istd:
                std = found.get(istd)
                if std is None or std.area <= 0:
                    raise ValueError("Peak des internen Standards nicht gefunden")
                if not (np.isfinite(istd_conc) and istd_conc > 0):
                    raise ValueError("ISTD-Konzentration der Probe fehlt")
                y0, factor = y0 / std.area, factor * istd_conc
            x0, _, half = read_off(cal, x, y, y0, p=p)
        except ValueError as exc:
            r.notes.append(str(exc))
            continue
        r.value, r.half = x0 * factor, half * factor
        if x0 < cal.lod:
            r.notes.append("unter Nachweisgrenze")
        elif x0 < cal.loq:
            r.notes.append("unter Bestimmungsgrenze")
        tol = 1e-9 * float(x.max())
        if x0 < x.min() - tol or x0 > x.max() + tol:
            r.notes.append("außerhalb des Kalibrierbereichs")
    return out


def number(value: float | None, half: float | None, unit: str) -> str:
    """'6.21 ± 0.62 µg/mL' oder '–'; der Wert hat so viele Nachkommastellen wie die Unsicherheit (zwei Ziffern)."""
    if value is None:
        return "–"
    if not (half and np.isfinite(half) and 1e-6 < half < 1e4):
        return f"{value:.4g} ± {half:.2g} {unit}"
    d = max(0, 1 - int(np.floor(np.log10(half))))
    return f"{value:.{d}f} ± {half:.{d}f} {unit}"


def text(r: Result, unit: str) -> str:
    return number(r.value, r.half, unit)


def exp_part(results: list[Result], method: dict) -> str:
    """Zusatz zur Experimentalzeile: nur Gehalte ohne Warnung (≥ LOQ, im Kalibrierbereich)."""
    ok = [f"{r.name} {text(r, method['unit'])}" for r in results if r.value is not None and not r.notes]
    if not ok:
        return ""
    kind = "internal" if method.get("istd") else "external"
    if w := int(method.get("weighting") or 0):
        kind = f"{WEIGHTS[w]} weighted {kind}"
    return f"; content: {', '.join(ok)} (95% CI, {kind} standard calibration)"
