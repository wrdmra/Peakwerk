"""Titration und Bindungskonstanten ohne GUI: 1:1-Komplex H + G ⇌ HG mit K = [HG]/([H][G]) in M⁻¹ und 1:2
(Wirt:Gast) mit zusätzlich HG + G ⇌ HG2, K2 = [HG2]/([HG][G]).

[HG] aus der exakten quadratischen Lösung, numerisch stabil als 2·H0·G0/(s + √((H0−G0)² + 2(H0+G0)/K + 1/K²)),
s = H0 + G0 + 1/K (P. Thordarson, Chem. Soc. Rev. 2011, 40, 1305). 1:2: freies [G] aus der Massenbilanz (kubische
Gleichung, Thordarson 2011), K1 und K2 unabhängig, ohne Annahme über Kooperativität. Signale:

* NMR, schneller Austausch:  δ = δ_H + Δδ·[HG]/[H]0
* UV/Vis, Fluoreszenz:       S = ε_H·[H] + ε_HG·[HG] (+ ε_G·[G])   (linear in c, also ohne Innenfiltereffekt)
* 1:2 entsprechend mit Δδ1·[HG]/[H]0 + Δδ2·[HG2]/[H]0 bzw. ε_HG2·[HG2].

Nur log K ist nichtlinear; die Koeffizienten werden je Signal linear gelöst (variable projection, Golub/Pereyra,
SIAM J. Numer. Anal. 1973, 10, 413). Das 95-%-Intervall ist das Profil in log K (F-Test:
RSS(K) ≤ RSS_min·(1 + t²/Freiheitsgrade), Bates/Watts, Nonlinear Regression Analysis, 1988, Kap. 6) und damit
unsymmetrisch in K; eine offene Seite heißt, dass die Daten K dort nicht begrenzen.

Bewusst nicht: Benesi-Hildebrand (setzt [G] ≈ [G]0 und 1:1 voraus und verzerrt durch die Kehrwerte die Fehler) und
Job-Plot (zeigt die Stöchiometrie oft falsch an; Thordarson 2011; Ulatowski et al., J. Org. Chem. 2016, 81, 1746).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from math import comb

import numpy as np

R = 8.314462618  # J/(mol·K)
_GRID = np.linspace(-3.0, 11.0, 561)  # log10(K / M⁻¹)


@dataclass
class Result:
    log_k: float
    log_k_se: float  # lineare Näherung; nan, wenn nicht bestimmbar
    log_k_lo: float  # Profilintervall 95 %; -inf/inf = offen
    log_k_hi: float
    mode: str  # "nmr" oder "optisch"
    names: list[str]  # Koeffizientennamen je Signal
    coef: np.ndarray  # Signale × Koeffizienten
    coef_se: np.ndarray
    fit: np.ndarray  # Signale × Punkte
    residuals: np.ndarray
    r2: list[float]
    dof: int
    temperature: float
    h0: np.ndarray
    g0: np.ndarray
    hg: np.ndarray
    warnings: list[tuple[str, dict]] = field(default_factory=list)  # (Vorlage, Werte)
    aicc: float = float("nan")  # wie reaction.py, Burnham/Anderson (2002); Streuung zählt als Parameter
    # nur 1:2 (sonst None); Intervalle wie bei K1
    log_k2: float | None = None
    log_k2_se: float = float("nan")
    log_k2_lo: float = float("nan")
    log_k2_hi: float = float("nan")
    hg2: np.ndarray | None = None

    @property
    def k(self) -> float:
        return 10.0 ** self.log_k

    @property
    def k_interval(self) -> tuple[float, float]:
        return 10.0 ** self.log_k_lo, 10.0 ** self.log_k_hi

    def dg(self, log_k: float | None = None) -> float:
        """ΔG° = −RT ln(K / 1 M⁻¹) in kJ/mol (Standardzustand 1 M)."""
        return -R * self.temperature * np.log(10) * (self.log_k if log_k is None else log_k) / 1000


def complex_conc(k: float, h0, g0) -> np.ndarray:
    """[HG] in denselben Einheiten wie h0, g0 (mol/L); k in M⁻¹."""
    h0, g0 = np.asarray(h0, float), np.asarray(g0, float)
    s = h0 + g0 + 1 / k
    return 2 * h0 * g0 / (s + np.sqrt((h0 - g0) ** 2 + 2 * (h0 + g0) / k + 1 / k**2))


def species_12(k1: float, k2: float, h0, g0) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """[H], [HG], [HG2], [G] für H + G ⇌ HG (k1), HG + G ⇌ HG2 (k2); k in M⁻¹, Konzentrationen in mol/L. [G] ist die
    einzige Wurzel in [0, G0] von k1k2·g³ + (k1 + k1k2(2H0 − G0))·g² + (1 + k1(H0 − G0))·g − G0 = 0."""
    h0, g0 = np.asarray(h0, float), np.asarray(g0, float)
    b2 = k1 * k2
    a, b = k1 + b2 * (2 * h0 - g0), 1 + k1 * (h0 - g0)
    lo, hi = np.zeros_like(g0), g0.copy()
    for _ in range(100):  # Bisektion: immer stabil, anders als die Cardano-Formel
        x = (lo + hi) / 2
        above = ((b2 * x + a) * x + b) * x > g0
        lo, hi = np.where(above, lo, x), np.where(above, x, hi)
    g = (lo + hi) / 2
    q = 1 + k1 * g + b2 * g * g
    h = h0 / q
    return h, h * k1 * g, h * b2 * g * g, g


def dilution(volume, v0: float, host: float, guest: float, constant_host: bool = False):
    """[H]0 und [G]0 je Punkt aus Startvolumen, Stammlösungen und insgesamt zugegebenem Volumen (gleiche
    Volumeneinheit). ``constant_host``: die Gastlösung enthält den Wirt in gleicher Konzentration."""
    v = np.asarray(volume, float)
    if not (np.isfinite(v0) and v0 > 0):
        raise ValueError("Das Startvolumen muss größer als 0 sein")
    if not (np.isfinite(host) and host > 0 and np.isfinite(guest) and guest > 0):
        raise ValueError("Die Konzentrationen der Lösungen müssen größer als 0 sein")
    if not np.all(np.isfinite(v)) or np.any(v < 0):
        raise ValueError("Zugegebene Volumina dürfen nicht negativ sein")
    h = np.full_like(v, host) if constant_host else host * v0 / (v0 + v)
    return h, guest * v / (v0 + v)


def runs_p(residuals) -> float:
    """Exakter Wald-Wolfowitz-Test (einseitig): Wahrscheinlichkeit für höchstens so wenige Vorzeichenläufe bei
    zufälliger Folge (Wald/Wolfowitz, Ann. Math. Statist. 1940, 11, 147)."""
    signs = [r > 0 for r in residuals if r != 0]
    n1 = sum(signs)
    n2 = len(signs) - n1
    if not n1 or not n2:
        return 1.0
    runs = 1 + sum(a != b for a, b in zip(signs, signs[1:]))
    total = 0
    for r in range(2, runs + 1):
        k = r // 2
        if r % 2:
            total += comb(n1 - 1, k) * comb(n2 - 1, k - 1) + comb(n1 - 1, k - 1) * comb(n2 - 1, k)
        else:
            total += 2 * comb(n1 - 1, k - 1) * comb(n2 - 1, k - 1)
    return total / comb(n1 + n2, n1)


def _design(log_k: float, h0, g0, mode: str, guest: bool) -> np.ndarray:
    hg = complex_conc(10.0**log_k, h0, g0)
    if mode == "nmr":
        return np.column_stack([np.ones_like(h0), hg / h0])
    return np.column_stack([h0 - hg, hg] + ([g0 - hg] if guest else []))


def _solve(x: np.ndarray, y: np.ndarray, w: np.ndarray | None = None) -> tuple[np.ndarray, float]:
    """Koeffizienten (Signale × Spalten) und RSS; spaltenweise skaliert, da Konzentrationen klein sind. ``w``:
    Wurzel der Gewichte je Signal und Punkt – dann je Signal gelöst, RSS gewichtet."""
    if w is not None:
        parts = [_solve(x * wj[:, None], (yj * wj)[None]) for yj, wj in zip(y, w)]
        return np.vstack([p[0] for p in parts]), sum(p[1] for p in parts)
    norm = np.linalg.norm(x, axis=0)
    norm[norm == 0] = 1.0
    beta = np.linalg.lstsq(x / norm, y.T, rcond=1e-12)[0].T / norm
    res = y - beta @ x.T
    return beta, float(np.sum(res**2))


def _weighted(fit, sigma, h0, g0, signals, mode, guest_signal, temperature) -> Result:
    """Gewichte 1/σ² je Signal: Daten durch σ teilen, anpassen, Koeffizienten, Kurven und Residuen zurückrechnen.
    σ wird auf geometrisches Mittel 1 normiert, gleiche σ ergeben also genau den ungewichteten Fit (auch AICc)."""
    y = np.atleast_2d(np.asarray(signals, float))
    s = np.asarray(sigma, float).ravel()
    if s.shape != (len(y),) or not np.all(np.isfinite(s) & (s > 0)):
        raise ValueError("Je Signal eine Unsicherheit größer als 0 angeben")
    s = s / np.exp(np.mean(np.log(s)))
    r = fit(h0, g0, y / s[:, None], mode, guest_signal, temperature)
    r.coef, r.coef_se, r.fit, r.residuals = (a * s[:, None] for a in (r.coef, r.coef_se, r.fit, r.residuals))
    return r


def _point_weights(sigma, signals) -> np.ndarray:
    """1/s je Signal und Punkt, auf geometrisches Mittel 1 normiert (gleiche s: genau der ungewichtete Fit)."""
    s = np.asarray(sigma, float)
    if s.shape != np.atleast_2d(np.asarray(signals, float)).shape or not np.all(np.isfinite(s) & (s > 0)):
        raise ValueError("Je Punkt eine Unsicherheit größer als 0 angeben")
    return np.exp(np.mean(np.log(s))) / s


def _centered(y: np.ndarray, w: np.ndarray | None) -> np.ndarray:
    """Abweichung vom (gewichteten) Mittel je Signal, mit den Gewichten skaliert."""
    if w is None:
        return y - y.mean(axis=1, keepdims=True)
    return (y - np.sum(y * w**2, axis=1, keepdims=True) / np.sum(w**2, axis=1, keepdims=True)) * w


def noise_sigma(fit, h0, g0, signals, mode: str = "nmr", guest_signal: bool = False,
                temperature: float = 298.15) -> np.ndarray:
    """Rauschen je Signal aus den Residuen, dreimal nachgewichtet (iterativ gewichtete Ausgleichung);
    ``fit`` ist ``analyse`` oder ``analyse_12``."""
    y = np.atleast_2d(np.asarray(signals, float))
    p = 2 + (guest_signal and mode != "nmr") + (fit is analyse_12)
    sigma = None
    for _ in range(3):
        r = fit(h0, g0, y, mode, guest_signal, temperature, sigma)
        sigma = np.sqrt(np.sum(r.residuals**2, axis=1) / max(y.shape[1] - p, 1))
        # Untergrenze: ein (fast) exakt getroffenes Signal darf die übrigen nicht ausschalten
        sigma = np.maximum(sigma, np.maximum(1e-6 * np.ptp(y, axis=1), 1e-12))
    return sigma


def analyse(h0, g0, signals, mode: str = "nmr", guest_signal: bool = False, temperature: float = 298.15,
            sigma=None) -> Result:
    """``h0``, ``g0`` in mol/L je Punkt; ``signals``: Signale × Punkte. Ungeeignete Daten: ``ValueError``.

    ``sigma``: Unsicherheit je Signal (1-D) oder je Signal und Punkt (2-D), Gewicht 1/σ²; ohne Angabe ungewichtet.
    """
    if sigma is not None and np.ndim(sigma) < 2:
        return _weighted(analyse, sigma, h0, g0, signals, mode, guest_signal, temperature)
    w = None if sigma is None else _point_weights(sigma, signals)
    from scipy.optimize import brentq, minimize_scalar
    from scipy.stats import t as student

    h0, g0 = np.asarray(h0, float), np.asarray(g0, float)
    y = np.atleast_2d(np.asarray(signals, float))
    n = len(h0)
    if h0.ndim != 1 or g0.shape != h0.shape or y.ndim != 2 or y.shape[1] != n or not len(y):
        raise ValueError("Konzentrationen und Signale müssen gleich viele Punkte haben")
    if not (np.all(np.isfinite(h0)) and np.all(np.isfinite(g0)) and np.all(np.isfinite(y))):
        raise ValueError("Alle Werte müssen Zahlen sein")
    if np.any(h0 <= 0):
        raise ValueError("Die Wirtkonzentration muss größer als 0 sein")
    if np.any(g0 < 0) or not np.any(g0 > 0):
        raise ValueError("Die Gastkonzentrationen dürfen nicht negativ und nicht alle 0 sein")
    if not (np.isfinite(temperature) and temperature > 0):
        raise ValueError("Die Temperatur muss größer als 0 K sein")
    guest_signal = guest_signal and mode != "nmr"
    p = 3 if guest_signal else 2
    dof = y.size - 1 - p * len(y)
    if n < p + 2 or dof < 1:
        raise ValueError(f"Zu wenige Messpunkte: mindestens {p + 2} nötig")
    if len(np.unique(np.round(g0 / h0, 9))) < p + 1:
        raise ValueError("Zu wenige verschiedene Verhältnisse von Gast zu Wirt")
    if np.all(np.ptp(y, axis=1) <= 1e-9 * np.maximum(np.abs(y).max(axis=1), 1e-300)):
        raise ValueError("Die Signale ändern sich nicht – daraus folgt keine Bindungskonstante")

    def rss(x):
        return _solve(_design(x, h0, g0, mode, guest_signal), y, w)[1]

    grid = np.array([rss(x) for x in _GRID])
    i = int(np.argmin(grid))
    step = _GRID[1] - _GRID[0]
    sol = minimize_scalar(rss, bounds=(_GRID[max(i - 1, 0)], _GRID[min(i + 1, len(_GRID) - 1)]), method="bounded",
                          options={"xatol": 1e-10})
    best, low = (float(sol.x), float(sol.fun)) if sol.fun <= grid[i] else (float(_GRID[i]), float(grid[i]))
    tq = float(student.ppf(0.975, dof))
    spread = float(np.sum(_centered(y, w) ** 2))
    limit = low * (1 + tq**2 / dof) + 1e-20 * spread  # Untergrenze für rauschfreie Daten

    def bound(side: int) -> float:
        inner = best
        outer = _GRID[_GRID > best + 1e-12] if side > 0 else _GRID[_GRID < best - 1e-12][::-1]
        for x in outer:
            if rss(x) > limit:
                return float(brentq(lambda v: rss(v) - limit, *sorted((inner, float(x))), xtol=1e-10))
            inner = float(x)
        return side * np.inf

    lo, hi = bound(-1), bound(1)
    if not np.isfinite(lo) and not np.isfinite(hi):
        raise ValueError("K ist aus diesen Daten nicht bestimmbar (jeder Wert passt gleich gut)")
    # ein Optimum am Rand des Suchbereichs ist kein Schätzwert, nur die andere Grenze zählt
    at_edge = best <= _GRID[0] + step or best >= _GRID[-1] - step

    x = _design(best, h0, g0, mode, guest_signal)
    beta, total = _solve(x, y, w)
    model = beta @ x.T
    res = y - model

    # Kovarianz s²·(JᵀJ)⁻¹ über SVD, J nach log K und allen Koeffizienten
    dx = (_design(best + 1e-5, h0, g0, mode, guest_signal) - _design(best - 1e-5, h0, g0, mode, guest_signal)) / 2e-5
    jac = np.zeros((y.size, 1 + p * len(y)))
    jac[:, 0] = (beta @ dx.T).ravel()
    for j in range(len(y)):
        jac[j * n:(j + 1) * n, 1 + j * p:1 + (j + 1) * p] = x
    if w is not None:
        jac *= w.ravel()[:, None]
    norm = np.linalg.norm(jac, axis=0)
    cov = np.full((jac.shape[1],) * 2, np.nan)
    if np.all(norm > 0) and not at_edge:
        _, sv, vt = np.linalg.svd(jac / norm, full_matrices=False)
        if sv[-1] > 1e-9 * sv[0]:
            cov = (vt.T / sv**2) @ vt / np.outer(norm, norm) * total / dof

    blocks = [cov[1 + j * p:1 + (j + 1) * p, 1 + j * p:1 + (j + 1) * p] for j in range(len(y))]
    coef = beta
    if mode == "nmr":  # δ(Komplex) = δ(frei) + Δδ als dritte Größe
        names = ["δ_frei", "Δδ_max", "δ_Komplex"]
        coef = np.column_stack([beta, beta.sum(axis=1)])
        se = [np.sqrt(np.clip([b[0, 0], b[1, 1], b.sum()], 0, None)) for b in blocks]
    else:
        names = ["ε_H·d", "ε_HG·d"] + (["ε_G·d"] if guest_signal else [])
        se = [np.sqrt(np.clip(np.diag(b), 0, None)) for b in blocks]
    ss = np.sum(_centered(y, w) ** 2, axis=1)
    scaled = res if w is None else res * w
    r2 = [float(1 - np.sum(r**2) / s) if s > 0 else float("nan") for r, s in zip(scaled, ss)]
    result = Result(best, float(np.sqrt(max(cov[0, 0], 0))) if np.isfinite(cov[0, 0]) else float("nan"), lo, hi,
                    mode, names, coef, np.array(se), model, res, r2, dof, float(temperature), h0, g0,
                    complex_conc(10.0**best, h0, g0))
    result.warnings = _warnings(result, y)
    result.aicc = _aicc(total, y.size, 1 + p * len(y))
    return result


def _aicc(rss: float, n: int, parameters: int) -> float:
    k = parameters + 1  # dazu die Streuung
    return n * float(np.log(max(rss, 1e-300) / n)) + 2 * k + 2 * k * (k + 1) / (n - k - 1) if n > k + 1 else float("nan")


_BOUNDS = ((-2.0, 11.0), (-3.0, 10.0))  # log10 K1, log10 K2


def _design_12(lk1: float, lk2: float, h0, g0, mode: str, guest: bool) -> np.ndarray:
    h, hg, hg2, g = species_12(10.0**lk1, 10.0**lk2, h0, g0)
    if mode == "nmr":
        return np.column_stack([np.ones_like(h0), hg / h0, hg2 / h0])
    return np.column_stack([h, hg, hg2] + ([g] if guest else []))


def analyse_12(h0, g0, signals, mode: str = "nmr", guest_signal: bool = False,
               temperature: float = 298.15, sigma=None) -> Result:
    """Wie ``analyse``, Modell 1:2. Globaler Fit von log K1 und log K2 aus mehreren Startwerten (Raster), Profilintervalle
    je Konstante (die andere jeweils neu angepasst). Warnt, wenn eine Konstante offen ist oder verschiedene Startwerte
    zu verschiedenen, statistisch gleichwertigen Lösungen führen."""
    if sigma is not None and np.ndim(sigma) < 2:
        return _weighted(analyse_12, sigma, h0, g0, signals, mode, guest_signal, temperature)
    w = None if sigma is None else _point_weights(sigma, signals)
    from scipy.optimize import brentq, least_squares, minimize_scalar
    from scipy.stats import t as student

    analyse(h0, g0, signals, mode, guest_signal, temperature)  # dieselben Eingabeprüfungen
    h0, g0 = np.asarray(h0, float), np.asarray(g0, float)
    y = np.atleast_2d(np.asarray(signals, float))
    n = len(h0)
    guest_signal = guest_signal and mode != "nmr"
    p = 4 if guest_signal else 3
    dof = y.size - 2 - p * len(y)
    if n < p + 3 or dof < 1:
        raise ValueError(f"Zu wenige Messpunkte: mindestens {p + 3} nötig")
    if len(np.unique(np.round(g0 / h0, 9))) < p + 2:
        raise ValueError("Zu wenige verschiedene Verhältnisse von Gast zu Wirt")

    def rss(a: float, b: float) -> float:
        return _solve(_design_12(a, b, h0, g0, mode, guest_signal), y, w)[1]

    scale = np.ptp(y, axis=1).max()

    def resid(q) -> np.ndarray:
        x = _design_12(q[0], q[1], h0, g0, mode, guest_signal)
        res = (y - _solve(x, y, w)[0] @ x.T) / scale
        return (res if w is None else res * w).ravel()

    axes = [np.arange(lo, hi + 0.1, 0.5) for lo, hi in _BOUNDS]
    grid = np.array([[rss(a, b) for b in axes[1]] for a in axes[0]])
    starts: list[tuple[float, float]] = []
    for flat in np.argsort(grid, axis=None):  # die besten, voneinander entfernten Rasterpunkte
        i, j = np.unravel_index(flat, grid.shape)
        q = (float(axes[0][i]), float(axes[1][j]))
        if all(max(abs(q[0] - s[0]), abs(q[1] - s[1])) > 1.5 for s in starts):
            starts.append(q)
        if len(starts) == 6:
            break
    bounds = tuple(zip(*_BOUNDS))
    found = []
    for q in starts:
        sol = least_squares(resid, np.clip(q, *bounds), bounds=bounds, xtol=1e-12, ftol=1e-12, gtol=1e-12)
        found.append((rss(*sol.x), float(sol.x[0]), float(sol.x[1])))
    low, lk1, lk2 = min(found)
    best = (lk1, lk2)
    tq = float(student.ppf(0.975, dof))
    spread = float(np.sum(_centered(y, w) ** 2))
    limit = low * (1 + tq**2 / dof) + 1e-20 * spread

    def profile(i: int, v: float) -> float:
        def other(w: float) -> float:
            return rss(v, w) if i == 0 else rss(w, v)

        lo, hi = _BOUNDS[1 - i]
        points = np.r_[np.arange(lo, hi + 0.1, 0.5), best[1 - i]]
        values = [other(w) for w in points]
        w = float(points[int(np.argmin(values))])
        sol = minimize_scalar(other, bounds=(max(w - 0.5, lo), min(w + 0.5, hi)), method="bounded",
                              options={"xatol": 1e-7})
        return min(float(sol.fun), min(values))

    def bound(i: int, side: int) -> float:
        inner, step = best[i], 0.02
        edge = _BOUNDS[i][1 if side > 0 else 0]
        while inner != edge:
            x = min(inner + step, edge) if side > 0 else max(inner - step, edge)
            if profile(i, x) > limit:
                return float(brentq(lambda v: profile(i, v) - limit, *sorted((inner, x)), xtol=1e-5))
            inner, step = x, min(2 * step, 0.5)
        return side * np.inf

    intervals = [(bound(i, -1), bound(i, 1)) for i in (0, 1)]
    x = _design_12(lk1, lk2, h0, g0, mode, guest_signal)
    beta, total = _solve(x, y, w)
    model = beta @ x.T
    res = y - model

    jac = np.zeros((y.size, 2 + p * len(y)))
    for i in (0, 1):
        d = np.zeros(2)
        d[i] = 1e-5
        dx = (_design_12(*(np.array(best) + d), h0, g0, mode, guest_signal)
              - _design_12(*(np.array(best) - d), h0, g0, mode, guest_signal)) / 2e-5
        jac[:, i] = (beta @ dx.T).ravel()
    for j in range(len(y)):
        jac[j * n:(j + 1) * n, 2 + j * p:2 + (j + 1) * p] = x
    if w is not None:
        jac *= w.ravel()[:, None]
    norm = np.linalg.norm(jac, axis=0)
    cov = np.full((jac.shape[1],) * 2, np.nan)
    if np.all(norm > 0):
        _, sv, vt = np.linalg.svd(jac / norm, full_matrices=False)
        if sv[-1] > 1e-9 * sv[0]:
            cov = (vt.T / sv**2) @ vt / np.outer(norm, norm) * total / dof

    blocks = [cov[2 + j * p:2 + (j + 1) * p, 2 + j * p:2 + (j + 1) * p] for j in range(len(y))]
    if mode == "nmr":
        names = ["δ_frei", "Δδ_HG", "Δδ_HG2"]
    else:
        names = ["ε_H·d", "ε_HG·d", "ε_HG2·d"] + (["ε_G·d"] if guest_signal else [])
    se = [np.sqrt(np.clip(np.diag(b), 0, None)) for b in blocks]
    ss = np.sum(_centered(y, w) ** 2, axis=1)
    scaled = res if w is None else res * w
    r2 = [float(1 - np.sum(r**2) / s) if s > 0 else float("nan") for r, s in zip(scaled, ss)]

    def error(i: int) -> float:
        return float(np.sqrt(max(cov[i, i], 0))) if np.isfinite(cov[i, i]) else float("nan")

    _, hg, hg2, _ = species_12(10.0**lk1, 10.0**lk2, h0, g0)
    result = Result(lk1, error(0), *intervals[0], mode, names, beta, np.array(se), model, res, r2, dof,
                    float(temperature), h0, g0, hg, aicc=_aicc(total, y.size, 2 + p * len(y)), log_k2=lk2,
                    log_k2_se=error(1), log_k2_lo=intervals[1][0], log_k2_hi=intervals[1][1], hg2=hg2)
    out = result.warnings
    for name, (lo, hi) in zip(("K1", "K2"), intervals):
        if not (np.isfinite(lo) and np.isfinite(hi)) or hi - lo > 1:
            out.append(("{k} ist mit diesen Daten nicht bestimmt (95-%-Intervall offen oder breiter als eine "
                        "Größenordnung). 1:1 prüfen oder über einen größeren Konzentrationsbereich messen.", {"k": name}))
    if any(r <= limit and max(abs(a - lk1), abs(b - lk2)) > 0.3 for r, a, b in found):
        out.append(("Verschiedene Startwerte führen zu verschiedenen Lösungen, die die Daten gleich gut beschreiben: "
                    "K1 und K2 nicht als eindeutig angeben.", {}))
    if len(h0) < 12:
        out.append(("Wenige Messpunkte für zwei Konstanten ({n}); üblich sind 15 bis 30.", {"n": len(h0)}))
    order = np.argsort(g0 / h0, kind="stable")
    bad = [j + 1 for j, r in enumerate(res)
           if np.std(r) > 1e-6 * np.ptp(y[j]) and runs_p(r[order]) < 0.05 / len(res)]
    if bad:
        out.append(("Residuen von Signal {s} verlaufen auch mit 1:2 systematisch (Runs-Test): Modell oder "
                    "Konzentrationen prüfen.", {"s": ", ".join(map(str, bad))}))
    return result


def _warnings(r: Result, y: np.ndarray) -> list[tuple[str, dict]]:
    out = []
    c = r.k * float(r.h0.max())  # Wiseman-c für 1:1 (Wiseman et al., Anal. Biochem. 1989, 179, 131)
    sat = r.hg / r.h0
    if not np.isfinite(r.log_k_hi):
        out.append(("K·[H]0 ist zu groß, die Titration praktisch stöchiometrisch: Die Daten liefern nur eine "
                    "Untergrenze für K. Verdünnter messen (K·[H]0 etwa 1 bis 100).", {}))
    elif c > 100:
        out.append(("K·[H]0 = {c} (Wiseman-c): Kurve nahe am stöchiometrischen Grenzfall, K nur schwach bestimmt. "
                    "Verdünnter messen.", {"c": f"{c:.3g}"}))
    if not np.isfinite(r.log_k_lo):
        out.append(("Sättigung nicht erreicht: Die Daten liefern nur eine Obergrenze für K. Mehr Gast zugeben oder "
                    "konzentrierter messen.", {}))
    if sat.max() < 0.5:
        out.append(("Höchste Sättigung nur {p} %: K und Grenzwert sind stark korreliert; 20–80 % Sättigung abdecken "
                    "(Thordarson 2011).", {"p": f"{100 * sat.max():.0f}"}))
    inside = int(np.count_nonzero((sat >= 0.2) & (sat <= 0.8)))
    if inside < 3:
        out.append(("Nur {n} Punkte zwischen 20 und 80 % Sättigung; dort steckt die Information über K.",
                    {"n": inside}))
    if len(r.h0) < 8:
        out.append(("Wenige Messpunkte ({n}); üblich sind 10 bis 20.", {"n": len(r.h0)}))
    order = np.argsort(r.g0 / r.h0, kind="stable")
    bad = [j + 1 for j, res in enumerate(r.residuals)
           if np.std(res) > 1e-6 * np.ptp(y[j]) and runs_p(res[order]) < 0.05 / len(r.residuals)]
    if bad:
        out.append(("Residuen von Signal {s} verlaufen systematisch (Runs-Test): 1:1 passt möglicherweise nicht "
                    "(z. B. 1:2, Aggregation) oder Konzentrationen bzw. Basislinie sind fehlerhaft.",
                    {"s": ", ".join(map(str, bad))}))
    return out
