"""Liganden im NMR ohne Oberfläche: breite (gebundene) und schmale (freie) Signale trennen, Diffusion je Anteil,
Liganden je Partikel und je nm² aus qNMR mit internem Standard.

„Breit = gebunden“ ist eine Deutung: ohne DOSY nur ein Hinweis. Die Flächendichte gilt nur für kugelförmige Kerne
(Oberfläche π·d², wie auf der TGA-Seite des Nanopartikel-Blatts).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from . import peakfit
from .i18n import tr

N_A = 6.02214076e23  # mol⁻¹
# shortcut: feste Schwellen, an künstlichen Spektren geprüft (docs/VALIDIERUNG.md); bei echten Reihen nachstellen
MIN_WIDTH_RATIO = 2.0  # breit gegen die breiteste schmale Linie
MAX_SPREAD = 0.2  # Spannweite des Anteils über Grundlinie, Fenster und Linienform
MIN_DBIC = 10.0
# echtes Voigt liefert bei reinen Lorentzlinien oft keine Kovarianz (η an der Grenze): nur als Gegenprobe
PRIMARY = "pseudovoigt"


@dataclass
class Split:
    ok: bool
    reason: str = ""
    f: float = float("nan")  # Anteil der breiten Linie an der Gesamtfläche
    u: float = float("nan")  # Standardunsicherheit (Rauschen und Basislinie)
    u_stat: float = float("nan")
    lo: float = float("nan")  # kleinster und größter Anteil über die Varianten
    hi: float = float("nan")
    variants: list[tuple[str, float]] = field(default_factory=list)
    broad: dict = field(default_factory=dict)  # x0, fwhm (ppm), area
    narrow: list[dict] = field(default_factory=list)
    x: np.ndarray | None = None
    curve: np.ndarray | None = None
    broad_curve: np.ndarray | None = None
    baseline_curve: np.ndarray | None = None
    shape: str = "pseudovoigt"


def _cut(x, y, lo, hi):
    m = (x >= lo) & (x <= hi)
    return x[m], y[m]


def _tau(residual: np.ndarray) -> float:
    """Korrelationslänge des Rauschens in Punkten (nullgefüllte Spektren): (1+r₁)/(1−r₁)."""
    r = residual - residual.mean()
    s = float(r @ r)
    r1 = float(np.clip(r[1:] @ r[:-1] / s, 0, 0.95)) if s > 0 else 0.0
    return (1 + r1) / (1 - r1)


def _bic(fit, x, y, npar, tau) -> float:
    n = x.size / tau
    return n * math.log(max(fit.chi2 / x.size, 1e-300)) + npar * math.log(n)


def _npar(npeaks: int, shape: str, baseline: str) -> int:
    return npeaks * (4 if shape in ("voigt", "pseudovoigt") else 3) + {"const": 1, "linear": 2, "quadratic": 3}[baseline]


def _narrow_seeds(x, y, n: int) -> list[dict]:
    """Startwerte aus den n höchsten lokalen Maxima; Breite aus den Halbwertsstellen."""
    z = y - np.percentile(y, 5)
    picked: list[dict] = []
    free = np.ones(x.size, bool)
    for _ in range(n):
        if not free.any():
            break
        i = int(np.flatnonzero(free)[np.argmax(z[free])])
        half = z[i] / 2
        a = b = i
        while a > 0 and z[a] > half:
            a -= 1
        while b < x.size - 1 and z[b] > half:
            b += 1
        w = max(float(x[b] - x[a]), 3 * float(x[1] - x[0]))
        picked.append({"x0": float(x[i]), "height": float(max(z[i], 0.0)), "width": w})
        free &= np.abs(x - x[i]) > w
    return picked


def _best(x, y, starts, shape, baseline, span):
    bounds = {"x0": (-span / 2, span / 2), "fwhm": (2 * abs(x[1] - x[0]), 1.5 * span)}
    best = None
    for s in starts:
        fit = peakfit.fit_peaks(x, y, s, shape, baseline, bounds)
        if fit.ok and (best is None or fit.chi2 < best.chi2):
            best = fit
    return best


def _fraction(fit, broad_index: int) -> tuple[float, float]:
    """(f, u) aus den Flächen und ihrer Kovarianz."""
    a = np.array([p["area"] for p in fit.params])
    total = a.sum()
    f = float(a[broad_index] / total)
    if fit.area_covariance is None:
        return f, float("nan")
    g = -np.full(a.size, a[broad_index]) / total**2
    g[broad_index] += 1 / total
    return f, float(math.sqrt(max(g @ fit.area_covariance @ g, 0.0)))


def split(x, y, lo: float, hi: float, narrow: int = 1) -> Split:
    """Zerlegt den Bereich lo..hi (ppm) in ``narrow`` schmale und eine breite Linie."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    order = np.argsort(x)
    x, y = x[order], y[order]
    lo, hi = sorted((lo, hi))
    lo, hi = max(lo, float(x[0])), min(hi, float(x[-1]))
    xs, ys = _cut(x, y, lo, hi)
    if xs.size < 10 * (narrow + 1) or not np.ptp(ys) > 0:
        return Split(False, tr("Bereich zu schmal oder leer"))
    span = hi - lo
    top = float(ys.max() - np.percentile(ys, 5))
    seeds = _narrow_seeds(xs, ys, narrow)
    if len(seeds) < narrow:
        return Split(False, tr("Weniger Maxima als schmale Linien"))
    w, x0 = max(s["width"] for s in seeds), seeds[0]["x0"]
    starts = []
    for factor, shift, height in ((4, 0.0, 0.2), (10, 0.0, 0.1), (4, 1.5, 0.2), (4, -1.5, 0.2), (1.5, 0.0, 0.5)):
        broad = {"x0": float(np.clip(x0 + shift * w, lo, hi)), "height": height * top,
                 "width": min(factor * w, 0.8 * span)}
        starts.append(seeds + [broad])
    fit = _best(xs, ys, starts, PRIMARY, "linear", span)
    if fit is None:
        return Split(False, tr("Anpassung fehlgeschlagen"))
    tau = _tau(ys - fit.curve)
    b = int(np.argmax([p["fwhm"] for p in fit.params]))
    broad, others = fit.params[b], [p for i, p in enumerate(fit.params) if i != b]
    res = Split(False, broad=broad, narrow=others, x=xs, curve=fit.curve,
                broad_curve=fit.components[b], baseline_curve=fit.baseline_curve)
    res.f, res.u_stat = _fraction(fit, b)

    # trennbar? Nur dann wird ein Anteil genannt.
    without = _best(xs, ys, [seeds], PRIMARY, "linear", span)
    ratio = broad["fwhm"] / max(p["fwhm"] for p in others)
    noise = float(np.std(ys - fit.curve))
    if without is not None and (_bic(without, xs, ys, _npar(narrow, PRIMARY, "linear"), tau)
                                - _bic(fit, xs, ys, _npar(narrow + 1, PRIMARY, "linear"), tau) < MIN_DBIC):
        res.reason = tr("Signale nicht trennbar: eine zusätzliche breite Linie erklärt die Daten nicht besser")
    elif ratio < MIN_WIDTH_RATIO:
        res.reason = tr("Signale nicht trennbar: die breite Linie ist nur {r}-mal so breit wie die schmale").format(
            r=f"{ratio:.1f}")
    elif ratio < 1.5 * MIN_WIDTH_RATIO and min(abs(broad["x0"] - p["x0"]) for p in others) < broad["fwhm"]:
        res.reason = tr("Signale nicht trennbar: beide Linien liegen übereinander und sind ähnlich breit")
    elif broad["fwhm"] > span / 1.5:
        res.reason = tr("Die breite Linie ist von der Basislinie nicht zu unterscheiden: Bereich breiter wählen")
    elif not (lo < broad["x0"] < hi) or broad["height"] < 2 * noise:
        res.reason = tr("Die breite Linie liegt im Rauschen oder außerhalb des Bereichs")
    elif not math.isfinite(res.u_stat):
        res.reason = tr("Unsicherheit nicht bestimmbar")
    if res.reason:
        return res

    # Wie stark hängt der Anteil von Grundlinie, Fenster und Linienform ab?
    seed = [{"x0": p["x0"], "height": p["height"], "width": p["fwhm"]} for p in others + [broad]]
    mid = (lo + hi) / 2
    variants = [("linear", res.f)]
    for name, base, factor, shape in (("konstant", "const", 1.0, PRIMARY), ("Bereich 80 %", "linear", 0.8, PRIMARY),
                                      ("Bereich 125 %", "linear", 1.25, PRIMARY),
                                      ("Bereich 125 % konstant", "const", 1.25, PRIMARY),
                                      ("Voigt", "linear", 1.0, "voigt"), ("quadratisch", "quadratic", 1.0, PRIMARY),
                                      ("Bereich 125 % quadratisch", "quadratic", 1.25, PRIMARY)):
        xv, yv = _cut(x, y, mid - factor * span / 2, mid + factor * span / 2)
        v = _best(xv, yv, [seed], shape, base, float(xv[-1] - xv[0]))
        if v is not None:
            j = int(np.argmax([p["fwhm"] for p in v.params]))
            variants.append((name, _fraction(v, j)[0]))
    values = [f for _, f in variants]
    res.variants, res.lo, res.hi = variants, min(values), max(values)
    res.u_stat *= math.sqrt(tau)
    res.u = math.hypot(res.u_stat, (res.hi - res.lo) / 2)
    if res.hi - res.lo > MAX_SPREAD:
        res.reason = tr("Anteil hängt zu stark von der Basislinie ab: {a} bis {b} %, keine Zahl").format(
            a=f"{100 * res.lo:.0f}", b=f"{100 * res.hi:.0f}")
        return res
    res.ok = True
    return res


def split_text(r: Split) -> str:
    warn = tr("Breite Signale gebundener Liganden werden leicht unterschätzt (kurzes T2, Basislinie, "
              "Empfangsverzögerung): der gebundene Anteil ist eher eine Untergrenze.")
    if not r.ok:
        return tr("Kein Ergebnis: {r}").format(r=r.reason) + "\n" + warn
    widths = ", ".join(f"{p['fwhm']:.4f}" for p in r.narrow)
    return "\n".join([
        tr("Anteil der breiten Linie: {f} ± {u} % (Rauschen ± {s} %)").format(
            f=f"{100 * r.f:.1f}", u=f"{100 * r.u:.1f}", s=f"{100 * r.u_stat:.1f}"),
        tr("Je nach Grundlinie, Bereich und Linienform {a} bis {b} %").format(a=f"{100 * r.lo:.1f}",
                                                                            b=f"{100 * r.hi:.1f}"),
        tr("Breit: {x} ppm, FWHM {w} ppm; schmal: FWHM {n} ppm").format(
            x=f"{r.broad['x0']:.3f}", w=f"{r.broad['fwhm']:.4f}", n=widths),
        warn])


# ------------------------------------------------------------------ Diffusion

def diffusion(r: Split, ppm, rows, g, delta: float, big: float) -> tuple[tuple[float, float], tuple[float, float]]:
    """((D, u) breit, (D, u) schmal) in m²/s: je Gradientenstufe nur die Höhen der festen Linien neu bestimmt
    (lineare Ausgleichsrechnung), dann Stejskal–Tanner wie in der DOSY-Auswertung."""
    from .nmr import dosy

    ppm, rows = np.asarray(ppm, float), np.asarray(rows, float)
    order = np.argsort(ppm)
    ppm, rows = ppm[order], rows[:, order]
    m = (ppm >= r.x[0]) & (ppm <= r.x[-1])
    x = ppm[m]

    def unit(p):
        return peakfit._profile(x, p["x0"], p["fwhm"], p["eta"], r.shape)

    a = np.column_stack([unit(r.broad), sum(p["height"] * unit(p) for p in r.narrow),
                         np.ones_like(x), x - x.mean()])
    amp = np.linalg.lstsq(a, rows[:, m].T, rcond=None)[0]
    out = []
    for series in amp[:2]:
        # unter 5 % der ersten Stufe trägt nur Rauschen bei
        fit = dosy.fit_diffusion(g, np.where(series > 0.05 * series[0], series, 0.0), delta, big)
        out.append((fit.d, fit.sd))
    return out[0], out[1]


def dosy_note(broad, free) -> str:
    """broad/free: (D, u) in m²/s oder None."""
    if not broad or not free or not broad[0] > 0 or not free[0] > 0:
        return tr("Ohne DOSY: „breit = gebunden“ ist nur ein Hinweis aus der Linienbreite.")
    text = tr("DOSY: D breit {a} ± {ua}, D frei {b} ± {ub} (10⁻¹⁰ m²/s).").format(
        a=f"{broad[0] * 1e10:.3g}", ua=f"{broad[1] * 1e10:.2g}", b=f"{free[0] * 1e10:.3g}", ub=f"{free[1] * 1e10:.2g}")
    if broad[0] < free[0] / 2 and free[0] - broad[0] > 2 * math.hypot(broad[1], free[1]):
        return text + " " + tr("Der breite Anteil diffundiert deutlich langsamer: stützt „gebunden“.")
    return text + " " + tr("Kein deutlich langsamerer breiter Anteil: „gebunden“ ist damit nicht belegt "
                           "(schneller Austausch oder freier Ligand).")


# ------------------------------------------------------------------ Belegung

@dataclass
class Coverage:
    n: float  # Liganden je Partikel
    u_n: float
    sigma: float  # nm⁻²
    u_sigma: float
    c_ligand: float  # mmol/L, gesamter Ligand
    c_particle: float  # µmol/L
    rel: float  # relative Unsicherheit ohne d und ρ
    m: int | float  # σ ∝ d^m
    q: int  # σ ∝ ρ^q


def coverage(i_l: float, h_l: float, i_s: float, h_s: float, c_s: float, f: float, d: float, *,
             c_particle: float = 0.0, p: float = 0.0, mass_conc: float = 0.0, rho: float = 0.0,
             ud: float = 0.0, urho: float = 0.0, u_i: float = 0.0, u_cs: float = 0.0, u_f: float = 0.0,
             u_c: float = 0.0) -> Coverage:
    """c_Ligand = c_S·(I_L/H_L)/(I_S/H_S) (mmol/L); N = f·c_Ligand/c_Partikel; σ = N/(π·d²).

    Teilchenkonzentration: entweder ``c_particle`` (µmol/L) mit c ∝ d^p (p = −b bei Yu et al., ε = a·d^b; 0, wenn
    unabhängig von diesem d) oder ``mass_conc`` (g Kernmaterial je L) mit ρ in g/cm³, dann c ∝ d⁻³·ρ⁻¹.
    ``u_i`` (beide Integrale, je), ``u_cs``, ``u_c`` relativ; ``u_f`` absolut; d und ρ mit ``ud`` (nm), ``urho``.
    d steht in c und in der Oberfläche: die Exponenten werden zusammengefasst, nicht quadratisch addiert."""
    if min(i_l, h_l, i_s, h_s, c_s, d) <= 0 or not 0 < f <= 1:
        raise ValueError(tr("Integrale, H-Zahlen, Konzentration und Durchmesser müssen größer als 0 sein"))
    q = 0
    if mass_conc > 0:
        if rho <= 0:
            raise ValueError(tr("Kerndichte eintragen oder Material wählen"))
        c_particle = mass_conc / (rho * 1e-21 * math.pi / 6 * d**3 * N_A) * 1e6
        p, q = -3.0, 1
    if c_particle <= 0:
        raise ValueError(tr("Teilchenkonzentration eintragen"))
    c_l = c_s * (i_l / h_l) / (i_s / h_s)
    n = f * c_l * 1000 / c_particle
    sigma = n / (math.pi * d**2)
    rel = math.sqrt(2 * u_i**2 + u_cs**2 + u_c**2 + (u_f / f) ** 2)
    urel_rho = urho / rho if rho > 0 else 0.0
    u_n = n * math.sqrt(rel**2 + (p * ud / d) ** 2 + (q * urel_rho) ** 2)
    m = -p - 2
    u_sigma = sigma * math.sqrt(rel**2 + (m * ud / d) ** 2 + (q * urel_rho) ** 2)
    return Coverage(n, u_n, sigma, u_sigma, c_l, c_particle, rel, m, q)


def compare_tga(c: Coverage, sigma_tga: float, rel_tga: float, d: float, ud: float, rho: float,
                urho: float) -> tuple[float, float]:
    """(ln(σ_NMR/σ_TGA), Standardunsicherheit). σ_TGA ∝ ρ·d: gemeinsame Anteile von d und ρ heben sich teilweise."""
    z = math.log(c.sigma / sigma_tga)
    urel_rho = urho / rho if rho > 0 else 0.0
    u = math.sqrt(c.rel**2 + rel_tga**2 + ((c.m - 1) * ud / d) ** 2 + ((c.q - 1) * urel_rho) ** 2)
    return z, u
