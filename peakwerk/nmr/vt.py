"""NMR bei mehreren Temperaturen: Zwei-Lagen-Austausch (Linienform), Eyring mit Temperaturfehler, Koaleszenz, ppb/K.

Modell: ungekoppelter Austausch A ⇌ B nach den Bloch-McConnell-Gleichungen (H. M. McConnell, J. Chem. Phys. 1958, 28,
430, DOI 10.1063/1.1744152). A liegt bei der höheren Verschiebung; k = k(A→B) in s⁻¹, k(B→A) = k·pA/pB; Δν = νA − νB
in Hz; Basisbreite W = Halbwertsbreite ohne Austausch in Hz (R₂ = π·W).
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .. import kinetics
from ..kinetics import H, K_B, R

K_MIN = 1e-3  # s⁻¹, „kein Austausch“


# shortcut: zwei Lagen ohne Kopplung, Lorentzlinie, keine Phase; gekoppelte oder mehr Lagen erst bei Bedarf (Dichtematrix)
def lineshape(nu, nu_a: float, nu_b: float, k: float, pa: float, width: float) -> np.ndarray:
    """Absorptionssignal bei den Frequenzen ``nu`` (Hz), auf Fläche 1 normiert.

    dM/dt = (i·2π·ν_j − R₂) M + K·M mit K = [[−kAB, kBA], [kAB, −kBA]]; S(ν) = 2·Re 1ᵀ(i·2πν − L)⁻¹(pA, pB)ᵀ."""
    pb = 1.0 - pa
    kab, kba = k, k * pa / pb
    nu = np.asarray(nu, dtype=float)
    a = 2j * np.pi * (nu - nu_a) + np.pi * width + kab
    b = 2j * np.pi * (nu - nu_b) + np.pi * width + kba
    return 2 * ((pa * b + pb * a + kab * pa + kba * pb) / (a * b - kab * kba)).real


def coalescence_k(dnu: float, j: float = 0.0) -> float:
    """k bei der Koaleszenz, nur gleiche Populationen: π·Δν/√2, mit Kopplung J (AB-System) π·√((Δν² + 6J²)/2)."""
    return float(np.pi * np.sqrt((dnu ** 2 + 6 * j ** 2) / 2))


def dg_from_k(temperature: float, k: float, u_lnk: float = 0.0, u_t: float = 0.0) -> tuple[float, float]:
    """ΔG‡ (kJ/mol) aus der Eyring-Gleichung (Transmissionsfaktor 1) und seine Unsicherheit aus u(ln k) und u(T)."""
    ln = np.log(K_B * temperature / (H * k))
    dg = R * temperature * ln / 1000
    return float(dg), float(np.hypot(R * temperature * u_lnk, R * (ln + 1) * u_t) / 1000)


@dataclass
class Signal:
    """Ein Spektrumausschnitt: Frequenzen in Hz (beliebige Reihenfolge) und Intensitäten."""

    nu: np.ndarray
    y: np.ndarray
    temperature: float
    reference: bool = False
    label: str = ""


@dataclass
class Fit:
    k: float  # k(A→B) in s⁻¹; bei limit != "" die Grenze
    u_lnk: float  # Standardfehler von ln k (nan bei Grenze)
    limit: str  # "" Zahl, "<" obere Grenze, ">" untere Grenze (95 %), "?" keine Aussage
    center: float  # populationsgewichtete Mitte, Hz
    dnu: float
    u_dnu: float
    pa: float
    u_pa: float
    width: float
    u_width: float
    nu: np.ndarray
    model: np.ndarray
    rms: float  # Rest / Signalhöhe
    extrapolated: bool = False


def _start(sig: Signal, dnu: float | None):
    """Startwerte aus den beiden höchsten Maxima (geglättet)."""
    order = np.argsort(sig.nu)
    x, y = sig.nu[order], sig.y[order] - np.percentile(sig.y, 5)
    n = max(3, len(y) // 100)
    s = np.convolve(y, np.ones(n) / n, mode="same")
    top = [i for i in range(1, len(s) - 1) if s[i] >= s[i - 1] and s[i] > s[i + 1]]
    top.sort(key=lambda i: -s[i])
    first = top[0] if top else int(np.argmax(s))
    second = next((i for i in top[1:] if abs(x[i] - x[first]) > 0.05 * np.ptp(x) and s[i] > 0.08 * s[first]), None)
    above = x[s > s[first] / 2]
    width = max(float(np.ptp(above)) / (1 if second is None else 4), 3 * np.ptp(x) / len(x))
    if second is None:
        return float(x[first]), dnu if dnu is not None else width, 0.5, width
    hi, lo = (first, second) if x[first] > x[second] else (second, first)
    pa = float(s[hi] / (s[hi] + s[lo]))
    return float(pa * x[hi] + (1 - pa) * x[lo]), float(x[hi] - x[lo]), pa, width


class _Problem:
    """Parameter p = (ln k, Mitte, Δν, pA, W, Fläche, Untergrund, Steigung); Vorwissen als zusätzliche Residuen."""

    def __init__(self, sig: Signal, priors: dict):
        self.scale = float(np.max(np.abs(sig.y))) or 1.0
        self.nu, self.y = sig.nu, sig.y / self.scale
        self.span = float(np.ptp(self.nu))
        self.x0 = float(np.mean(self.nu))
        self.priors = priors  # Index → (Wert, Standardfehler)
        self.sigma = float(np.median(np.abs(np.diff(self.y)))) / 0.954 or 1e-4
        lo_nu, hi_nu = float(self.nu.min()), float(self.nu.max())
        self.lnk_max = np.log(1e4 * max(self.span, 10.0))
        self.lb = np.array([np.log(K_MIN), lo_nu, 0.0, 0.02, 0.02, 0.0, -1.0, -1.0 / self.span])
        self.ub = np.array([self.lnk_max, hi_nu, self.span, 0.98, self.span / 2, np.inf, 1.0, 1.0 / self.span])

    def model(self, p) -> np.ndarray:
        lnk, c, dnu, pa, w, area, off, slope = p
        return area * lineshape(self.nu, c + (1 - pa) * dnu, c - pa * dnu, np.exp(lnk), pa, w) + off \
            + slope * (self.nu - self.x0)

    def residuals(self, p) -> np.ndarray:
        prior = [(p[i] - v) / u for i, (v, u) in self.priors.items()]
        return np.concatenate([(self.model(p) - self.y) / self.sigma, prior])

    def solve(self, p0, fixed: dict | None = None):
        """Kleinste Quadrate mit festgehaltenen Parametern ``fixed``. Gibt (p, χ², Jacobi-Matrix der freien)."""
        from scipy.optimize import least_squares

        fixed = fixed or {}
        p0 = np.clip(np.asarray(p0, dtype=float), self.lb, self.ub)
        for i, v in fixed.items():
            p0[i] = v
        free = [i for i in range(len(p0)) if i not in fixed]

        def fun(q):
            p = p0.copy()
            p[free] = q
            return self.residuals(p)

        scale = np.array([1.0, self.span / 20, self.span / 20, 0.1, self.span / 50, self.span / 10, 0.05,
                          0.05 / self.span])
        sol = least_squares(fun, p0[free], bounds=(self.lb[free], self.ub[free]), x_scale=scale[free], max_nfev=200)
        p = p0.copy()
        p[free] = sol.x
        return p, float(np.sum(sol.fun ** 2)), sol.jac


def _inflation(r: np.ndarray) -> float:
    """Benachbarte Spektrenpunkte sind korreliert (Zero-Filling, Linienverbreiterung): 1 + 2·Σρ bis zum ersten ρ < 0,05."""
    r = r - r.mean()
    var = float(r @ r)
    total = 1.0
    for lag in range(1, min(50, len(r) // 4)):
        rho = float(r[lag:] @ r[:-lag]) / var if var else 0.0
        if rho < 0.05:
            break
        total += 2 * rho
    return total


def fit_signal(sig: Signal, priors: dict | None = None, lnk: float | None = None) -> Fit:
    """Linienform anpassen. ``priors``: {"dnu"|"pa"|"width": (Wert, u)}; ``lnk``: ln k festhalten (Referenz)."""
    index = {"dnu": 2, "pa": 3, "width": 4}
    priors = {index[name]: v for name, v in (priors or {}).items()}
    if len(sig.y) < 20:
        raise ValueError("Zu wenige Punkte im Bereich")
    pr = _Problem(sig, priors)
    c, dnu, pa, width = _start(sig, priors.get(2, (None,))[0])
    dnu, pa, width = (priors[i][0] if i in priors else v for i, v in ((2, dnu), (3, pa), (4, width)))
    off = float(np.percentile(pr.y, 5))
    area = float(np.sum(np.clip(pr.y - off, 0, None)) * pr.span / len(pr.y))
    fixed = {} if lnk is None else {0: lnk}
    starts = [lnk] if lnk is not None else np.log(np.array([0.1, 1.0, 3.0, 30.0]) * max(dnu, width, 1.0))
    best = min((pr.solve([s, c, dnu, pa, width, area, off, 0.0], fixed) for s in starts), key=lambda t: t[1])
    # zweiter Durchlauf mit dem Rauschen aus dem Rest, damit Daten und Vorwissen richtig gewichtet sind
    rest = pr.model(best[0]) - pr.y
    pr.sigma = float(np.sqrt(np.mean(rest ** 2)) * np.sqrt(_inflation(rest))) or pr.sigma
    p, chi, jac = pr.solve(best[0], fixed)

    free = [i for i in range(8) if i not in fixed]
    norm = np.linalg.norm(jac, axis=0)
    norm[norm == 0] = 1.0
    _, s, vt = np.linalg.svd(jac / norm, full_matrices=False)
    cov = (vt.T / np.maximum(s, 1e-10) ** 2) @ vt / np.outer(norm, norm)
    u = np.zeros(8)
    u[free] = np.sqrt(np.abs(np.diag(cov)))

    k, u_lnk, limit = float(np.exp(p[0])), float(u[0]), ""
    if lnk is None:
        bounds = _limits(pr, p, chi)
        if bounds is not None:
            limit, k = bounds
            u_lnk = float("nan")
    model = pr.model(p) * pr.scale
    return Fit(k, u_lnk, limit, float(p[1]), float(p[2]), float(u[2]), float(p[3]), float(u[3]), float(p[4]),
               float(u[4]), sig.nu, model, float(np.sqrt(np.mean((pr.model(p) - pr.y) ** 2))))


def _limits(pr: _Problem, p, chi: float):
    """Sind k → 0 oder k → ∞ mit den Daten verträglich (Δχ² < 3,84)? Dann nur eine Grenze statt einer Zahl."""
    low, high = pr.lb[0], pr.lnk_max
    chi_low, chi_high = pr.solve(p, {0: low})[1], pr.solve(p, {0: high})[1]
    slow, fast = chi_low - chi < 3.84, chi_high - chi < 3.84
    if not slow and not fast:
        return None
    if slow and fast:
        return "?", float("nan")
    inside, outside = p[0], high if slow else low  # Grenze zwischen Bestwert und dem unverträglichen Ende suchen
    for _ in range(14):
        mid = (inside + outside) / 2
        value = pr.solve(p, {0: mid})[1]  # immer vom Bestwert aus, sonst Nebenminima
        if value - chi < 3.84:
            inside = mid
        else:
            outside = mid
    return ("<" if slow else ">"), float(np.exp(inside))


# ------------------------------------------------------------------ Reihe
@dataclass
class Result:
    temperature: np.ndarray
    labels: list[str]
    fits: list[Fit]
    u_t: float
    notes: list[str] = field(default_factory=list)
    forward: "Barrier | None" = None  # k(A→B)
    backward: "Barrier | None" = None  # k(B→A), nur bei ungleichen Populationen
    coalescence: tuple | None = None  # (Tc, u(Tc), k, ΔG‡, u(ΔG‡))


@dataclass
class Barrier:
    eyring: kinetics.Eyring  # Halbwerte = 95 % einschließlich Temperaturfehler
    used: int


def _line(t: np.ndarray, v: np.ndarray, u: np.ndarray):
    """Gewichtete Gerade v(T); Kovarianz mindestens aus den Standardfehlern, bei größerer Streuung daraus."""
    x = np.column_stack([np.ones_like(t), t - t.mean()])
    w = 1 / u ** 2
    cov = np.linalg.inv(x.T @ (w[:, None] * x))
    coef = cov @ x.T @ (w * v)
    if len(t) > 2:
        cov = cov * max(1.0, float(np.sum(w * (v - x @ coef) ** 2)) / (len(t) - 2))

    def at(temp: float):
        row = np.array([1.0, temp - t.mean()])
        return float(row @ coef), float(np.sqrt(row @ cov @ row))

    return at


def barrier(temperature, k, u_lnk, u_t: float = 1.0) -> Barrier:
    """``kinetics.eyring`` (gewichtet) mit Temperaturfehler ``u_t`` (K). 95-%-Halbwerte: der größere aus Streuung um
    die Gerade und fortgepflanztem Fehler je Punkt (u(ln k) und u(T)·Steigung), quadratisch dazu eine gemeinsame
    Verschiebung aller Temperaturen um ±u(T) (unkalibriertes Gerät)."""
    t, k, u_lnk = (np.asarray(a, dtype=float) for a in (temperature, k, u_lnk))
    u = np.maximum(u_lnk, 1e-3)
    e = kinetics.eyring(t, k, k * u)
    for _ in range(3):  # effektive Varianz: u(T) wirkt über die Steigung auf ln k
        u_eff = np.hypot(u, e.dh_kj * 1000 / R / t ** 2 * u_t)
        e = kinetics.eyring(t, k, k * u_eff)
    x = np.column_stack([1 / t, np.ones_like(t)])
    cov = np.linalg.inv(x.T @ (x / u_eff[:, None] ** 2))
    g = {"dh_half": np.array([-R / 1000, 0.0]), "ds_half": np.array([0.0, R]),
         "dg_half": np.array([-R, -298.15 * R]) / 1000}
    shifted = [kinetics.eyring(t + s, k, k * u_eff) for s in (-u_t, u_t)]
    for name, value in (("dh_half", "dh_kj"), ("ds_half", "ds_j"), ("dg_half", "dg_kj")):
        prop = 1.96 * np.sqrt(g[name] @ cov @ g[name])
        systematic = 1.96 * abs(getattr(shifted[1], value) - getattr(shifted[0], value)) / 2
        setattr(e, name, float(np.hypot(max(getattr(e, name), prop), systematic)))
    return Barrier(e, len(t))


def _maxima(fit: Fit) -> int:
    y = fit.model[np.argsort(fit.nu)]
    peaks = (y[1:-1] > y[:-2]) & (y[1:-1] >= y[2:]) & (y[1:-1] > np.min(y) + 0.1 * np.ptp(y))
    return int(peaks.sum())


def analyse(signals: list[Signal], mode: str = "fest", width: tuple[float, float] | None = None, u_t: float = 1.0,
            j: float = 0.0, stop=lambda: False, progress=lambda i, n: None) -> Result:
    """Ganze Reihe. ``mode``: "fest" (Δν, pA aus den Referenzspektren) oder "linear" (mit T fortgeschrieben).
    ``width``: (Basisbreite, u) in Hz, sonst aus den Referenzen. Abbruch: ``stop()`` wahr → ``InterruptedError``."""
    signals = sorted(signals, key=lambda s: s.temperature)
    refs = [s for s in signals if s.reference]
    if not refs:
        raise ValueError("Kein Referenzspektrum (tiefe Temperatur, getrennte Signale) markiert")
    if mode == "linear" and len({s.temperature for s in refs}) < 2:
        raise ValueError("Zum Fortschreiben braucht es zwei Referenzspektren bei verschiedenen Temperaturen")

    def check():
        if stop():
            raise InterruptedError("Abgebrochen")

    notes, ref_fits = [], []
    for s in refs:
        check()
        ref_fits.append(fit_signal(s, {"width": width} if width else None, lnk=None if width else np.log(K_MIN)))
    if any(f.dnu < f.width for f in ref_fits):
        notes.append("Referenzspektrum: die beiden Signale sind nicht getrennt – Δν und Population sind unsicher.")
    if width is None:
        w0 = float(np.mean([f.width for f in ref_fits]))
        width = (w0, max(0.3, 0.25 * w0))
        notes.append("Basisbreite aus den Referenzspektren (enthält etwaigen Restaustausch), ±25 % angesetzt; besser "
                     "an einem Signal ohne Austausch messen und eintragen.")
    t_ref = np.array([s.temperature for s in refs])
    values = {name: (np.array([getattr(f, name) for f in ref_fits]),
                     np.maximum([getattr(f, "u_" + name) for f in ref_fits], floor))
              for name, floor in (("dnu", 0.2), ("pa", 0.01))}
    lines = {name: _line(t_ref, v, u) for name, (v, u) in values.items()} if mode == "linear" else {}

    def prior(name: str, temp: float):
        v, u = values[name]
        if mode == "linear":
            value, err = lines[name](temp)
            return (float(np.clip(value, 0.02, 0.98)) if name == "pa" else max(value, 0.0)), max(err, float(u.min()))
        w = 1 / u ** 2
        spread = float(np.std(v)) if len(v) > 1 else 0.0
        return float(np.sum(w * v) / w.sum()), float(max(np.sqrt(1 / w.sum()), spread))

    fits = []
    for i, s in enumerate(signals):
        check()
        progress(i, len(signals))
        fit = fit_signal(s, {"dnu": prior("dnu", s.temperature), "pa": prior("pa", s.temperature), "width": width})
        fit.extrapolated = mode == "linear" and not t_ref.min() <= s.temperature <= t_ref.max()
        fits.append(fit)
    res = Result(np.array([s.temperature for s in signals]), [s.label for s in signals], fits, u_t, notes)
    if any(f.extrapolated for f in fits):
        notes.append("Δν und Population oberhalb der Referenzen linear mit T fortgeschrieben (extrapoliert).")
    _barriers(res)
    _coalescence(res, j)
    return res


def _barriers(res: Result) -> None:
    good = [i for i, f in enumerate(res.fits) if f.limit == ""]
    t = res.temperature[good]
    if len(good) < 4:
        res.notes.append("Weniger als 4 Temperaturen mit auswertbarer Rate: ΔH‡ und ΔS‡ kaum belastbar.")
    elif np.ptp(t) < 20:
        res.notes.append("Enger Temperaturbereich (< 20 K): ΔH‡ und ΔS‡ sind stark korreliert und unsicher.")
    if len(good) < 3 or np.unique(t).size < 2:
        return
    fits = [res.fits[i] for i in good]
    k = np.array([f.k for f in fits])
    u = [f.u_lnk for f in fits]
    res.forward = barrier(t, k, u, res.u_t)
    pa = np.array([f.pa for f in fits])
    if np.any(np.abs(pa - 0.5) > 0.03):
        u_back = [np.hypot(f.u_lnk, f.u_pa / (f.pa * (1 - f.pa))) for f in fits]
        res.backward = barrier(t, k * pa / (1 - pa), u_back, res.u_t)


def _coalescence(res: Result, j: float) -> None:
    """Tc zwischen dem letzten Spektrum mit zwei und dem ersten mit einem Maximum (der angepassten Kurve)."""
    if any(abs(f.pa - 0.5) > 0.05 for f in res.fits):
        res.notes.append("Koaleszenzschätzung entfällt: nur für gleiche Populationen.")
        return
    count = [_maxima(f) for f in res.fits]
    pairs = [i for i in range(len(count) - 1) if count[i] >= 2 and count[i + 1] == 1]
    if not pairs:
        res.notes.append("Koaleszenzschätzung entfällt: die Reihe überschreitet die Koaleszenz nicht.")
        return
    i = pairs[0]
    lo, hi = res.temperature[i], res.temperature[i + 1]
    tc, u_tc = float((lo + hi) / 2), float((hi - lo) / 2 + res.u_t)
    k = coalescence_k((res.fits[i].dnu + res.fits[i + 1].dnu) / 2, j)
    res.coalescence = (tc, u_tc, k, *dg_from_k(tc, k, 0.0, u_tc))


# ------------------------------------------------------------------ Verschiebung gegen Temperatur
@dataclass
class Coefficient:
    ppb_per_k: float
    half: float  # 95 %
    ppm: np.ndarray  # Lage je Temperatur
    temperature: np.ndarray
    intercept: float  # δ bei T = 0 der Geraden, ppm


def position(ppm: np.ndarray, y: np.ndarray, lo: float, hi: float) -> float:
    """Lage des höchsten Punkts im Bereich, mit Parabel durch drei Punkte verfeinert."""
    idx = np.flatnonzero((ppm >= lo) & (ppm <= hi))
    if len(idx) < 3:
        raise ValueError("Zu wenige Punkte im Bereich")
    i = int(idx[np.argmax(y[idx])])
    if i in (idx[0], idx[-1]):
        raise ValueError("Das Signal liegt am Rand des Bereichs")
    a, b, c = y[i - 1], y[i], y[i + 1]
    d = a - 2 * b + c
    return float(ppm[i] + (0.0 if d == 0 else 0.5 * (a - c) / d) * (ppm[i + 1] - ppm[i]))


def temperature_coefficient(spectra: list[tuple[float, np.ndarray, np.ndarray]], lo: float, hi: float,
                            u_t: float = 1.0) -> Coefficient:
    """``spectra``: (T, ppm, y). Das Signal wird von der tiefsten Temperatur an verfolgt (Fenster wandert mit)."""
    from scipy.stats import t as student

    spectra = sorted(spectra, key=lambda s: s[0])
    if len(spectra) < 3 or np.unique([s[0] for s in spectra]).size < 3:
        raise ValueError("Für ppb/K braucht es mindestens drei Temperaturen")
    half, center = (hi - lo) / 2, (hi + lo) / 2
    pos, step = [], []
    for _, ppm, y in spectra:
        center = position(ppm, y, center - half, center + half)
        pos.append(center)
        step.append(abs(ppm[1] - ppm[0]))
    t, pos = np.array([s[0] for s in spectra]), np.array(pos)
    u_pos = np.array(step) / 2
    slope = np.polyfit(t, pos, 1)[0]
    x = np.column_stack([np.ones_like(t), t - t.mean()])
    w = 1 / (u_pos ** 2 + (slope * u_t) ** 2)
    cov = np.linalg.inv(x.T @ (w[:, None] * x))
    coef = cov @ x.T @ (w * pos)
    scatter = np.sum((pos - x @ coef) ** 2) / (len(t) - 2) / np.sum((t - t.mean()) ** 2)
    ci = max(float(student.ppf(0.975, len(t) - 2) * np.sqrt(scatter)), 1.96 * float(np.sqrt(cov[1, 1])))
    return Coefficient(float(coef[1] * 1000), ci * 1000, pos, t, float(coef[0] - coef[1] * t.mean()))
