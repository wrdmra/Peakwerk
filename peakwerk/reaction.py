"""Reaktionsverfolgung ohne GUI: Umsatz aus NMR-Integralen und Geschwindigkeitsgesetze 0., 1. und 2. Ordnung.

Gefittet wird immer das integrierte Gesetz auf die Originaldaten (nichtlinear, nicht linearisiert). Für y(t) mit
Anfangswert y0 und Endwert (Plateau) y∞ gilt y = y∞ + (y0 − y∞)·r(t), r = verbleibender Anteil des Edukts A:

* 0. Ordnung: −d[A]/dt = k,       r = max(1 − κt, 0), κ = k/[A]₀
* 1. Ordnung: −d[A]/dt = k·[A],   r = exp(−κt),       κ = k
* 2. Ordnung: −d[A]/dt = k·[A]²,  r = 1/(1 + κt),     κ = k·[A]₀

Die 2. Ordnung gilt für gleiche Anfangskonzentrationen ([A]₀ = [B]₀) bzw. 2A → P; k ist über −d[A]/dt definiert
(IUPAC für 2A → P: −½·d[A]/dt = k'·[A]², also k = 2k'). Gesetze: Atkins/de Paula, Physical Chemistry, Kap. „Chemical
kinetics“. Standardfehler aus der Kovarianz s²·(JᵀJ)⁻¹ am Minimum (s² = RSS/Freiheitsgrade), abgeleitete Größen
nach Gauß fortgepflanzt, 95-%-Intervall mit der t-Verteilung; AICc nach Burnham/Anderson (2002).

Die Modelle stehen nur hier; „Kennwert gegen Größe“ im Vergleich (``trend.models``) rechnet mit denselben Funktionen.
Dazu kommt ``fit_lsw`` für Teilchenwachstum, d³ = d0³ + k·t (Lifshitz/Slyozov 1961, Wagner 1961).
"""

from __future__ import annotations

import datetime as dt
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

UMSATZ, EDUKT_STD, PRODUKT_STD, DIREKT = range(4)  # Art der Werte
ORDERS = (0, 1, 2)
_HALF = {0: 0.5, 1: float(np.log(2)), 2: 1.0}  # κ·t½


@dataclass
class OrderFit:
    order: int
    y0: float
    yinf: float
    kappa: float  # 1/Zeit
    k: float
    k_se: float
    k_ci: tuple[float, float]
    half_life: float
    half_life_se: float
    half_life_ci: tuple[float, float]
    y0_se: float  # 0 = fest vorgegeben
    yinf_se: float
    r2: float
    rss: float
    aicc: float  # nan, wenn zu wenige Punkte
    dof: int
    residuals: np.ndarray
    cov: np.ndarray | None = None  # Kovarianz der angepassten Größen aus (y0, y∞, κ)
    free: tuple[int, ...] = (0, 1, 2)

    def curve(self, t) -> np.ndarray:
        return self.yinf + (self.y0 - self.yinf) * remaining(self.order, self.kappa, np.asarray(t, float))

    def band(self, t) -> np.ndarray:
        """Halbe Breite des 95-%-Intervalls der Kurve bei ``t`` (Gauß-Fortpflanzung)."""
        def at(q):
            p = [self.y0, self.yinf, self.kappa]
            for i, v in zip(self.free, q):
                p[i] = v
            return p[1] + (p[0] - p[1]) * remaining(self.order, p[2], np.asarray(t, float))

        return _band(at, np.array([(self.y0, self.yinf, self.kappa)[i] for i in self.free]), self.cov, self.dof)


@dataclass
class Result:
    fits: dict[int, OrderFit]
    errors: dict[int, str]  # Ordnungen ohne bestimmbaren Fit
    conc_known: bool  # k in Konzentrationseinheiten, sonst bezogen auf [A]₀
    converted: float  # Anteil, den der beste Fit bis zum letzten Messpunkt umgesetzt sieht
    low_conversion: bool  # Ordnungen kaum unterscheidbar

    def best(self) -> int:
        def score(o):
            f = self.fits[o]
            return (f.aicc, f.rss) if np.isfinite(f.aicc) else (np.inf, f.rss)

        return min(self.fits, key=score)


def remaining(order: int, kappa: float, t: np.ndarray) -> np.ndarray:
    if order == 0:
        return np.maximum(1 - kappa * t, 0.0)
    return np.exp(-kappa * t) if order == 1 else 1 / (1 + kappa * t)


def conversion(educt, product, n_educt: float, n_product: float) -> np.ndarray:
    """Umsatz X = (P/nP) / (P/nP + E/nE) aus den Integralen je eines Edukt- und Produktsignals mit nE bzw. nP H.
    Gilt bei 1:1-Umsetzung ohne Nebenprodukte."""
    if not (n_educt > 0 and n_product > 0):
        raise ValueError("Die H-Zahlen müssen größer als 0 sein")
    e = np.asarray(educt, float) / n_educt
    p = np.asarray(product, float) / n_product
    total = e + p
    if not np.all(np.isfinite(total)) or np.any(total <= 0):
        raise ValueError("Edukt- plus Produktintegral muss in jeder Zeile größer als 0 sein")
    return p / total


def against_standard(signal, standard, n_signal: float, n_standard: float) -> np.ndarray:
    """Stoffmengenverhältnis Signal/interner Standard: (I/n) / (I_S/n_S)."""
    if not (n_signal > 0 and n_standard > 0):
        raise ValueError("Die H-Zahlen müssen größer als 0 sein")
    s = np.asarray(standard, float)
    if not np.all(np.isfinite(s)) or np.any(s <= 0):
        raise ValueError("Das Integral des Standards muss in jeder Zeile größer als 0 sein")
    return (np.asarray(signal, float) / n_signal) / (s / n_standard)


def _band(at, q: np.ndarray, cov: np.ndarray, dof: int) -> np.ndarray:
    from scipy.stats import t as student

    grad = []
    for j in range(len(q)):
        h = 1e-6 * (abs(q[j]) or 1.0)
        step = np.zeros(len(q))
        step[j] = h
        grad.append((at(q + step) - at(q - step)) / (2 * h))
    g = np.array(grad)
    return student.ppf(0.975, dof) * np.sqrt(np.clip(np.einsum("i...,ij,j...->...", g, cov, g), 0, None))


def _covariance(jac: np.ndarray, rss: float, dof: int) -> np.ndarray | None:
    """s²·(JᵀJ)⁻¹; None, wenn die Daten die Größen nicht getrennt festlegen."""
    norm = np.linalg.norm(jac, axis=0)
    if np.any(norm == 0):
        return None
    _, sv, vt = np.linalg.svd(jac / norm, full_matrices=False)  # spaltenweise skaliert, sonst schlecht konditioniert
    if sv[-1] < 1e-7 * sv[0]:
        return None
    return (vt.T / sv**2) @ vt / np.outer(norm, norm) * rss / dof


def aicc(n: int, rss: float, n_par: int) -> float:
    """AICc für kleinste Quadrate; ``n_par`` zählt die Streuung mit. nan, wenn zu wenige Punkte."""
    if n <= n_par + 1:
        return float("nan")
    return n * float(np.log(max(rss, 1e-300) / n)) + 2 * n_par + 2 * n_par * (n_par + 1) / (n - n_par - 1)


def divisors(sigma, n: int) -> np.ndarray:
    """Teiler der Residuen für Gewichte 1/s², auf geometrisches Mittel 1 normiert: gleiche s ergeben genau den
    ungewichteten Fit (auch AICc), Fits mit denselben s sind im AICc vergleichbar. None: ungewichtet."""
    if sigma is None:
        return np.ones(n)
    s = np.asarray(sigma, float)
    if s.shape != (n,) or not np.all(np.isfinite(s) & (s > 0)):
        raise ValueError("Je Punkt eine Unsicherheit größer als 0 angeben")
    return s / np.exp(np.mean(np.log(s)))


def _check(t, y, replicates: bool = False) -> tuple[np.ndarray, np.ndarray]:
    t, y = np.asarray(t, float), np.asarray(y, float)
    if t.ndim != 1 or t.shape != y.shape:
        raise ValueError("Zeiten und Werte müssen gleich lange Felder sein")
    if not (np.all(np.isfinite(t)) and np.all(np.isfinite(y))):
        raise ValueError("Zeiten und Werte müssen Zahlen sein")
    if len(t) < 3:
        raise ValueError("Zu wenige Messpunkte")
    if np.any(t < 0):
        raise ValueError("Zeiten dürfen nicht negativ sein")
    if np.any(np.diff(t) < 0 if replicates else np.diff(t) <= 0):
        raise ValueError("Die Zeiten müssen streng ansteigen")
    if np.ptp(y) <= 1e-9 * max(float(np.max(np.abs(y))), 1e-300):
        raise ValueError("Die Werte sind konstant – daraus folgt keine Geschwindigkeitskonstante")
    return t, y


def fit_order(t, y, order: int, y0: float | None = None, yinf: float | None = None,
              conc_scale: float | None = None, replicates: bool = False, sigma=None) -> OrderFit:
    """Fit einer Ordnung. ``y0``/``yinf`` = None: mitangepasst, sonst fest. ``conc_scale``: Konzentration je
    Einheit von y (z. B. c0 bei Umsatz, 1 bei Konzentrationen); None: k bezogen auf [A]₀. ``replicates``: mehrere
    Werte zur selben Zeit erlaubt. ``sigma``: Unsicherheit je Punkt (Gewicht 1/s²)."""
    from scipy.optimize import least_squares
    from scipy.stats import t as student

    t, y = _check(t, y, replicates)
    n = len(t)
    d = divisors(sigma, n)
    free = [i for i, v in enumerate((y0, yinf)) if v is None] + [2]  # Plätze in (y0, y∞, κ)
    if n < len(free) + 2:
        raise ValueError(f"Zu wenige Messpunkte: mindestens {len(free) + 2} nötig")
    span = float(t[-1])
    rising = float(np.mean(y[-max(n // 4, 1):])) > float(np.mean(y[:max(n // 4, 1)]))
    end = float(y.max() if rising else y.min())
    start = [float(y[0]) if y0 is None else y0, end if yinf is None else yinf, 0.0]
    if yinf is None:  # etwas jenseits der Daten starten, sonst sitzt r am Ende bei 0
        start[1] = end + 0.1 * (end - start[0])
    if start[0] == start[1]:
        raise ValueError("Anfangswert und Plateau sind gleich")

    def full(q):
        p = list(start)
        for i, v in zip(free, q):
            p[i] = v
        return p

    def res(q):
        a, b, kappa = full(q)
        return (b + (a - b) * remaining(order, kappa, t) - y) / d

    lo = [-np.inf] * len(free)
    lo[-1] = 1e-9 / span
    hi = [np.inf] * len(free)
    hi[-1] = 1e6 / span
    best = None
    for guess in (0.1, 0.5, 1.0, 3.0, 10.0):  # mehrere Startwerte: 0. Ordnung hat Nebenminima am Knick
        q0 = [start[i] for i in free]
        q0[-1] = guess / span
        sol = least_squares(res, q0, bounds=(lo, hi), x_scale="jac")
        if best is None or sol.cost < best.cost:
            best = sol
    q = best.x
    a, b, kappa = full(q)
    if order == 0 and yinf is None and np.count_nonzero(kappa * t >= 1) < 3:
        # ohne Punkte hinter dem Knick legt nichts das Plateau fest (er wandert sonst ans Ende der Daten)
        raise ValueError("Plateau 0. Ordnung nicht bestimmbar: Plateau vorgeben")
    r = res(q)
    rss = float(r @ r)
    dof = n - len(free)
    cov = _covariance(best.jac, rss, dof)
    if cov is None or not (lo[-1] * 10 < kappa < hi[-1] / 10):
        raise ValueError("Geschwindigkeitskonstante aus diesen Daten nicht bestimmbar")

    def derived(q):
        a, b, kappa = full(q)
        if conc_scale is None or order == 1:
            k = kappa
        else:
            amp = abs(a - b) * conc_scale
            k = kappa * amp if order == 0 else kappa / amp
        return np.array([k, _HALF[order] / kappa])

    grad = np.zeros((2, len(free)))
    for j in range(len(free)):
        h = 1e-6 * max(abs(q[j]), 1e-3 * (np.ptp(y) if free[j] < 2 else 1 / span))
        step = np.zeros(len(free))
        step[j] = h
        grad[:, j] = (derived(q + step) - derived(q - step)) / (2 * h)
    value = derived(q)
    se = np.sqrt(np.clip(np.einsum("ij,jk,ik->i", grad, cov, grad), 0, None))
    tq = float(student.ppf(0.975, dof))
    par_se = [0.0, 0.0, 0.0]
    for j, i in enumerate(free):
        par_se[i] = float(np.sqrt(max(cov[j, j], 0)))
    mean = y.mean() if sigma is None else np.average(y, weights=d ** -2)
    ss_tot = float(np.sum(((y - mean) / d) ** 2))
    ci = lambda i: (float(value[i] - tq * se[i]), float(value[i] + tq * se[i]))
    return OrderFit(order, float(a), float(b), float(kappa), float(value[0]), float(se[0]), ci(0),
                    float(value[1]), float(se[1]), ci(1), par_se[0], par_se[1], 1 - rss / ss_tot, rss,
                    aicc(n, rss, len(free) + 1), dof, -r * d, cov, tuple(free))


@dataclass
class LswFit:
    d0: float
    k: float  # (Einheit von d)³ je Zeit
    d0_half: float  # halbe Breite des 95-%-Intervalls
    k_half: float
    rss: float
    aicc: float
    dof: int
    residuals: np.ndarray  # in d, Messwert − Kurve
    cov: np.ndarray

    def curve(self, t) -> np.ndarray:
        return np.cbrt(self.d0 ** 3 + self.k * np.asarray(t, float))

    def band(self, t) -> np.ndarray:
        t = np.asarray(t, float)
        return _band(lambda q: np.cbrt(q[0] ** 3 + q[1] * t), np.array([self.d0, self.k]), self.cov, self.dof)


def fit_lsw(t, d, sigma=None) -> LswFit:
    """d(t) = (d0³ + k·t)^(1/3), angepasst an d selbst (nicht an d³), damit AICc und Residuen mit den anderen Modellen
    vergleichbar sind. Wiederholungen zur selben Zeit sind erlaubt."""
    from scipy.optimize import least_squares
    from scipy.stats import t as student

    t, d = _check(t, d, replicates=True)
    n = len(t)
    if n < 4:
        raise ValueError("Zu wenige Messpunkte: mindestens 4 nötig")
    if np.any(d <= 0):
        raise ValueError("Teilchengrößen müssen größer als 0 sein")
    w = divisors(sigma, n)
    slope, intercept = np.polyfit(t, d ** 3, 1)
    if slope <= 0:
        raise ValueError("Keine Zunahme von d³ mit der Zeit: LSW beschreibt nur Wachstum")
    start = [float(np.cbrt(max(intercept, (0.1 * d.min()) ** 3))), float(slope)]
    sol = least_squares(lambda q: (np.cbrt(q[0] ** 3 + q[1] * t) - d) / w, start, x_scale=start,
                        bounds=([1e-6 * d.min(), 0.0], [np.inf, np.inf]))
    d0, k = (float(v) for v in sol.x)
    r = d - np.cbrt(d0 ** 3 + k * t)
    rss = float((r / w) @ (r / w))
    cov = _covariance(sol.jac, rss, n - 2)
    if cov is None or d0 <= 1e-3 * d.min():
        raise ValueError("d0 aus diesen Daten nicht bestimmbar")
    half = student.ppf(0.975, n - 2) * np.sqrt(np.clip(np.diag(cov), 0, None))
    return LswFit(d0, k, float(half[0]), float(half[1]), rss, aicc(n, rss, 3), n - 2, r, cov)


def default_plateau(mode: int, y) -> float | None:
    """Theoretischer Endwert: Umsatz → 1, Edukt und fallende Werte → 0; bei steigenden Signalen unbekannt."""
    if mode == UMSATZ:
        return 1.0
    if mode == EDUKT_STD:
        return 0.0
    y = np.asarray(y, float)
    return 0.0 if mode == DIREKT and len(y) and y[-1] < y[0] else None


def analyse(t, y, y0: float | None = None, yinf: float | None = None, conc_scale: float | None = None) -> Result:
    """Alle drei Ordnungen; Fehler in den Daten selbst: ``ValueError``."""
    t, y = _check(t, y)
    fits, errors = {}, {}
    for order in ORDERS:
        try:
            fits[order] = fit_order(t, y, order, y0, yinf, conc_scale)
        except ValueError as e:
            errors[order] = str(e)
    if not fits:
        raise ValueError(next(iter(errors.values())))
    res = Result(fits, errors, conc_scale is not None, 0.0, False)
    ref = fits[res.best()]
    res.converted = float(1 - remaining(ref.order, ref.kappa, t[-1]))
    res.low_conversion = res.converted < 0.75  # zwei Halbwertszeiten 1. Ordnung
    return res


def unit(order: int, time: str, conc: str | None) -> str:
    """Einheit von k; ``conc`` None: k ist auf [A]₀ bezogen (0. Ordnung k/[A]₀, 2. Ordnung k·[A]₀), also 1/Zeit."""
    if order == 1 or conc is None:
        return f"{time}⁻¹"
    return f"{conc}·{time}⁻¹" if order == 0 else f"L·{conc.split('/')[0]}⁻¹·{time}⁻¹"


def label(order: int, conc: str | None) -> str:
    if conc is None and order != 1:
        return "k/[A]₀" if order == 0 else "k·[A]₀"
    return "k"


def per_second(k: float, time: str) -> float:
    return k / {"s": 1.0, "min": 60.0, "h": 3600.0, "d": 86400.0}[time]


def acquisition_times(paths) -> tuple[list[float], bool]:
    """Messzeiten in Sekunden seit 1970 aus Bruker-Ordnern (nur lesend); zweiter Wert: aus Messungsmitte.

    ``DATE`` in acqus ist das **Ende** der Messung: In TopSpin-Datensätzen liegt „started at“ (audita.txt) um die
    Messdauer vor DATE, DATE stimmt auf die Sekunde mit dem Schreibzeitpunkt der acqus überein. Haben alle Ordner
    ein audita.txt, gilt die Mitte zwischen Start und Ende, sonst für alle das Ende (bei gleich langen Messungen
    kürzt sich das bei Zeitdifferenzen heraus)."""
    ends, mids = [], []
    for path in paths:
        try:
            text = (Path(path) / "acqus").read_text(errors="replace")
        except OSError:
            raise ValueError("Messzeit fehlt: keine Bruker-Datei acqus") from None
        m = re.search(r"^##\$DATE=\s*(\d+)", text, re.M)
        if not m or int(m[1]) <= 0:
            raise ValueError("Messzeit fehlt: kein DATE in acqus")
        end = float(m[1])
        ends.append(end)
        try:
            audit = (Path(path) / "audita.txt").read_text(errors="replace")
            s = re.findall(r"started at (\d{4}-\d\d-\d\d \d\d:\d\d:\d\d(?:\.\d+)? [+-]\d{4})", audit)
            start = dt.datetime.fromisoformat(s[-1][:-6] + s[-1][-5:]).timestamp()
        except (OSError, IndexError, ValueError):
            continue
        if 0 <= end - start < 7 * 86400:
            mids.append((start + end) / 2)
    midpoint = bool(ends) and len(mids) == len(ends)
    return (mids if midpoint else ends), midpoint
