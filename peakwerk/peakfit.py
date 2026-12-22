"""Gemeinsame Peakanpassung (Gauß, Lorentz, Voigt, Pseudo-Voigt) mit Grundlinie und Fehlerangaben.

Rechnet ohne GUI. Parameter je Peak: x0, height (Höhe über der Grundlinie), fwhm (Halbwertsbreite),
eta (Lorentz-Anteil 0..1) und area (Fläche unter dem Peak ohne Grundlinie).

Linienformen:
- gauss: eta = 0, lorentz: eta = 1 (beide fest, kein freier Parameter).
- pseudovoigt: (1-eta)·Gauß + eta·Lorentz gleicher Breite und Höhe.
- voigt: echtes Voigt-Profil (scipy.special.wofz). fwhm ist die Gesamtbreite, eta = fwhm_L / fwhm;
  Gauß-/Lorentz-Breite folgen aus der Näherung von Olivero und Longbothum
  (fV = 0,5346·fL + sqrt(0,2166·fL² + fG²), Fehler < 0,03 %).

Fehler: Kovarianz = s²·(JᵀJ)⁻¹ mit s² = chi2/(n-p); bei singulärer Matrix NaN. Flächenfehler per
Fehlerfortpflanzung (numerische Gradienten) aus derselben Kovarianz.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

SHAPES = ("gauss", "lorentz", "voigt", "pseudovoigt")
BASELINES = ("none", "const", "linear", "quadratic")
_LN2 = math.log(2.0)
_KEYS = ("x0", "height", "fwhm", "eta", "area")


@dataclass
class FitResult:
    params: list[dict] = field(default_factory=list)   # je Peak x0/height/fwhm/eta/area
    errors: list[dict] = field(default_factory=list)   # Standardabweichungen, gleiche Schlüssel
    curve: np.ndarray = field(default_factory=lambda: np.zeros(0))          # Summe inkl. Grundlinie
    components: list[np.ndarray] = field(default_factory=list)              # je Peak ohne Grundlinie
    baseline_curve: np.ndarray = field(default_factory=lambda: np.zeros(0))
    chi2: float = float("nan")                          # Summe der Fehlerquadrate
    r2: float = float("nan")
    ok: bool = False
    message: str = ""
    area_covariance: np.ndarray | None = None
    active_bounds: list[bool] = field(default_factory=list)


def _voigt_split(fwhm, eta):
    """Gauß- und Lorentz-Halbwertsbreite aus Gesamtbreite und Lorentz-Anteil."""
    fl = eta * fwhm
    fg2 = (fwhm - 0.5346 * fl) ** 2 - 0.2166 * fl ** 2
    return math.sqrt(max(fg2, 0.0)), fl


def _profile(x, x0, fwhm, eta, shape):
    """Peakform mit Höhe 1 am Maximum."""
    d = x - x0
    if shape == "gauss":
        return np.exp(-4 * _LN2 * (d / fwhm) ** 2)
    if shape == "lorentz":
        return 1.0 / (1.0 + 4 * (d / fwhm) ** 2)
    if shape == "pseudovoigt":
        return (1 - eta) * np.exp(-4 * _LN2 * (d / fwhm) ** 2) + eta / (1.0 + 4 * (d / fwhm) ** 2)
    from scipy.special import wofz  # lazy, siehe test_start_ohne_scipy
    fg, fl = _voigt_split(fwhm, eta)
    sigma = fg / (2 * math.sqrt(2 * _LN2))
    gamma = fl / 2
    if sigma < 1e-12 * fwhm:  # praktisch reines Lorentz
        return 1.0 / (1.0 + 4 * (d / fwhm) ** 2)
    z = (d + 1j * gamma) / (sigma * math.sqrt(2))
    z0 = 1j * gamma / (sigma * math.sqrt(2))
    return wofz(z).real / wofz(z0).real


def _area(height, fwhm, eta, shape):
    """Fläche: Höhe · Integral der Form mit Höhe 1."""
    g = fwhm * math.sqrt(math.pi / (4 * _LN2))   # Gauß
    l = fwhm * math.pi / 2                         # Lorentz
    if shape == "gauss":
        return height * g
    if shape == "lorentz":
        return height * l
    if shape == "pseudovoigt":
        return height * ((1 - eta) * g + eta * l)
    from scipy.special import wofz
    fg, fl = _voigt_split(fwhm, eta)
    sigma = fg / (2 * math.sqrt(2 * _LN2))
    if sigma < 1e-12 * fwhm:
        return height * l
    z0 = 1j * (fl / 2) / (sigma * math.sqrt(2))
    # Voigt mit Fläche 1 hat Höhe Re w(z0)/(sigma·sqrt(2π)); Form mit Höhe 1 hat also diese Fläche:
    return height * sigma * math.sqrt(2 * math.pi) / wofz(z0).real


def _fail(msg, n=0):
    return FitResult(message=msg, curve=np.full(n, np.nan), baseline_curve=np.zeros(n))


# shortcut: eine Linienform für alle Peaks, keine gemeinsamen Parameter (z. B. Breite); bei Bedarf nachrüsten.
def fit_peaks(x, y, peaks, shape="voigt", baseline="linear", bounds=None, sigma=None) -> FitResult:
    """Passt die Peaks an (x, y) an.

    peaks: Liste von Dicts {"x0", "height", "width"} (Startwerte, width = Halbwertsbreite).
    bounds (optional) überschreibt die Standardgrenzen: {"x0": (dlo, dhi)} relativ zum Startwert
    (Standard ± halbe Startbreite), {"height": (lo, hi)} (Standard 0..inf), {"fwhm": (lo, hi)}
    (Standard 1e-6·Spanne..inf), {"eta": (lo, hi)} (Standard 0..1; nur voigt/pseudovoigt).
    sigma (optional): Unsicherheit je Punkt; dann wird mit 1/σ² gewichtet (χ² und R² bleiben ungewichtet).
    """
    try:
        return _fit(x, y, peaks, shape, baseline, bounds, sigma)
    except Exception as exc:  # Rückfall statt Abbruch der Oberfläche
        return _fail(f"Anpassung fehlgeschlagen: {exc}")


def _fit(x, y, peaks, shape, baseline, bounds, sigma):
    if shape not in SHAPES:
        return _fail(f"Unbekannte Linienform: {shape}")
    if baseline not in BASELINES:
        return _fail(f"Unbekannte Grundlinie: {baseline}")
    x = np.asarray(x, float).ravel()
    y = np.asarray(y, float).ravel()
    if x.size != y.size:
        return _fail("x und y haben unterschiedliche Länge.")
    good = np.isfinite(x) & np.isfinite(y)
    if not good.all():
        return _fail("x/y enthalten NaN oder Unendlich.", x.size)
    weight = np.ones_like(y)
    if sigma is not None:
        s = np.asarray(sigma, float).ravel()
        if s.shape != y.shape or not np.all(np.isfinite(s) & (s > 0)):
            return _fail("Unsicherheiten je Punkt müssen größer als 0 sein.", x.size)
        weight = 1.0 / s
    if not peaks:
        return _fail("Keine Peaks vorgegeben.", x.size)
    nb = {"none": 0, "const": 1, "linear": 2, "quadratic": 3}[baseline]
    free_eta = shape in ("voigt", "pseudovoigt")
    npk = 4 if free_eta else 3
    npar = npk * len(peaks) + nb
    if x.size < npar + 1:
        return _fail(f"Zu wenige Datenpunkte ({x.size}) für {npar} Parameter.", x.size)
    span = float(np.ptp(x))
    if not span > 0:
        return _fail("x-Werte ohne Spanne.", x.size)

    bounds = bounds or {}
    xm = float(x.mean())
    xs = x - xm  # zentriert, damit die lineare Grundlinie gut konditioniert ist
    p0, lo, hi = [], [], []
    for pk in peaks:
        x0, h, w = float(pk["x0"]), float(pk["height"]), float(pk["width"])
        if not (w > 0):
            return _fail("Startbreite muss > 0 sein.", x.size)
        dlo, dhi = bounds.get("x0", (-w / 2, w / 2))
        hlo, hhi = bounds.get("height", (0.0, np.inf))
        wlo, whi = bounds.get("fwhm", (1e-6 * span, np.inf))
        p0 += [x0 - xm, h, w]
        lo += [x0 - xm + dlo, hlo, wlo]
        hi += [x0 - xm + dhi, hhi, whi]
        if free_eta:
            elo, ehi = bounds.get("eta", (0.0, 1.0))
            p0.append(min(max(0.5, elo), ehi))
            lo.append(elo)
            hi.append(ehi)
    if nb:
        p0 += [float(np.min(y))] + [0.0] * (nb - 1)
        lo += [-np.inf] * nb
        hi += [np.inf] * nb
    p0 = np.clip(p0, lo, hi)  # Startwerte in die Grenzen

    fixed_eta = {"gauss": 0.0, "lorentz": 1.0}.get(shape)

    def unpack(p):
        pk = []
        for i in range(len(peaks)):
            q = p[i * npk:(i + 1) * npk]
            pk.append((q[0], q[1], q[2], q[3] if free_eta else fixed_eta))
        return pk, p[npk * len(peaks):]

    def base(b):
        if nb == 0:
            return np.zeros_like(xs)
        return sum(c * xs ** k for k, c in enumerate(b))

    def model(p):
        pk, b = unpack(p)
        return base(b) + sum(h * _profile(xs, c, w, e, shape) for c, h, w, e in pk)

    from scipy.optimize import least_squares  # lazy
    res = least_squares(lambda p: (model(p) - y) * weight, p0, bounds=(lo, hi), x_scale="jac")
    p = res.x
    pk, b = unpack(p)
    comps = [h * _profile(xs, c, w, e, shape) for c, h, w, e in pk]
    bl = base(b)
    curve = bl + sum(comps)
    chi2 = float(np.sum((curve - y) ** 2))
    sst = float(np.sum((y - y.mean()) ** 2))
    r2 = 1.0 - chi2 / sst if sst > 0 else float("nan")

    # Fehler aus der Jacobi-Matrix
    dof = x.size - npar
    cov = None
    if dof > 0:
        try:
            jtj = res.jac.T @ res.jac
            if np.linalg.cond(jtj) < 1e14:
                cov = float(np.sum(((curve - y) * weight) ** 2)) / dof * np.linalg.inv(jtj)
        except np.linalg.LinAlgError:
            cov = None
    nan = float("nan")
    params, errors = [], []
    area_gradients = []
    for i, (c, h, w, e) in enumerate(pk):
        a = _area(h, w, e, shape)
        params.append({"x0": float(c + xm), "height": float(h), "fwhm": float(w), "eta": float(e), "area": float(a)})
        err = dict.fromkeys(_KEYS, nan)
        if cov is not None:
            s = i * npk
            for k, j in (("x0", 0), ("height", 1), ("fwhm", 2)):
                err[k] = float(math.sqrt(max(cov[s + j, s + j], 0.0)))
            err["eta"] = float(math.sqrt(max(cov[s + 3, s + 3], 0.0))) if free_eta else 0.0
            # Flächenfehler: numerischer Gradient nach (height, fwhm[, eta])
            idx = [1, 2] + ([3] if free_eta else [])
            vals = [h, w] + ([e] if free_eta else [])
            grad = np.zeros(len(idx))
            for m, v in enumerate(vals):
                d = 1e-6 * (abs(v) or 1.0)
                vp = list(vals)
                vp[m] = v + d
                grad[m] = (_area(vp[0], vp[1], vp[2] if free_eta else e, shape) - a) / d
            sub = cov[np.ix_([s + j for j in idx], [s + j for j in idx])]
            err["area"] = float(math.sqrt(max(grad @ sub @ grad, 0.0)))
            full_grad = np.zeros(npar)
            full_grad[[s + j for j in idx]] = grad
            area_gradients.append(full_grad)
        errors.append(err)
    msg = "" if res.success else str(res.message)
    if cov is None:
        msg = (msg + " " if msg else "") + "Fehler nicht bestimmbar (singuläre Matrix oder zu wenige Punkte)."
    area_cov = np.asarray(area_gradients) @ cov @ np.asarray(area_gradients).T if cov is not None else None
    active = [bool(np.any(res.active_mask[i*npk:(i+1)*npk])) for i in range(len(peaks))]
    return FitResult(params, errors, curve, comps, bl, chi2, r2, bool(res.success), msg.strip(), area_cov, active)
