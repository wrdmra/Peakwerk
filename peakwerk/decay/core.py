"""Lumineszenz-Lebensdauer ohne GUI: Abklingkurve (TCSPC, Zeit/Counts) mit 1–3 Exponentialtermen oder einer
gestreckten Exponentialfunktion (Kohlrausch–Williams–Watts) anpassen –
Tail-Fit ab dem Maximum oder Reconvolution mit der Gerätefunktion (IRF) –, mittlere Lebensdauern, χ², Raten
kr/knr aus der Quantenausbeute, Experimentalzeile."""

from __future__ import annotations

import math
import os
from dataclasses import dataclass, field

import numpy as np

from ..ms.core import read_spectrum
from .. import tabelle

try:  # Fit-Löser aus rust/fit-rs; ohne Build oder mit PEAKWERK_PYTHON_ONLY rechnet scipy
    import fit_rs as _fit_rs
except ImportError:
    _fit_rs = None

UNITS = {"ps": 1e-12, "ns": 1e-9, "µs": 1e-6, "ms": 1e-3}


def load(path) -> tuple[np.ndarray, np.ndarray]:
    """Zeit und Counts (zwei Spalten). Zeiten in s (alle < 1 ms) werden in ns umgerechnet, sonst bleibt die Einheit."""
    t, y = read_spectrum(path)
    unit = _head_unit(path)
    if unit == "s" or not unit and _is_seconds(t):
        t = t * 1e9
    return t, y


def _head_unit(path) -> str:
    """Zeiteinheit aus dem Spaltenkopf („s“, „ms“, „us“, „ns“, „ps“) oder ""."""
    hx = tabelle.column(tabelle.kopf(path), 0)
    return hx.unit if hx.q == "time" and hx.unit != "min" else ""


def file_unit(path) -> str | None:
    """Einheit (Schlüssel aus ``UNITS``) der von ``load`` gelieferten Zeiten, wenn die Datei sie nennt."""
    unit = _head_unit(path)
    if not unit:
        return "ns" if in_seconds(path) else None
    return {"s": "ns", "us": "µs"}.get(unit, unit)


def _is_seconds(t: np.ndarray) -> bool:
    return 0 < np.abs(t).max() < 1e-3


def in_seconds(path) -> bool:
    """True, wenn ``load`` die Zeiten dieser Datei von s in ns umrechnet."""
    unit = _head_unit(path)
    return unit == "s" or not unit and _is_seconds(read_spectrum(path)[0])


@dataclass
class Fit:
    taus: list[float]  # in der Zeiteinheit der Daten
    amps: list[float]
    bg: float
    shift: float  # IRF-Verschiebung (nur Reconvolution)
    chi2: float  # reduziertes χ² mit Poisson-Gewichten
    t: np.ndarray
    model: np.ndarray
    resid: np.ndarray  # gewichtete Residuen
    tail: bool
    warnings: list[str] = field(default_factory=list)
    beta: float | None = None  # Streckungsexponent; None = Summe von Exponentialtermen
    mean_err: float = float("nan")  # Standardfehler von ⟨τ⟩ (nur gestreckt)
    aicc: float = float("nan")  # χ² + 2k + 2k(k+1)/(N−k−1), bekannte Poisson-Varianzen
    bic: float = float("nan")  # χ² + k·ln N

    @property
    def fractions(self) -> list[float]:
        """Intensitätsanteile f_i = a_i·τ_i / Σ a·τ."""
        s = sum(a * t for a, t in zip(self.amps, self.taus))
        return [a * t / s if s else 0.0 for a, t in zip(self.amps, self.taus)]

    @property
    def tau_amp(self) -> float:
        """Amplitudengewichtetes Mittel Σ a·τ / Σ a (für Raten und Quenching); gestreckt ⟨τ⟩ = (τ/β)·Γ(1/β)."""
        if self.beta is not None:
            return mean_tau(self.taus[0], self.beta)
        return sum(a * t for a, t in zip(self.amps, self.taus)) / max(sum(self.amps), 1e-300)

    @property
    def tau_int(self) -> float:
        """Intensitätsgewichtetes Mittel Σ a·τ² / Σ a·τ; gestreckt τ·Γ(2/β)/Γ(1/β)."""
        if self.beta is not None:
            return self.taus[0] * math.exp(math.lgamma(2 / self.beta) - math.lgamma(1 / self.beta))
        return sum(a * t * t for a, t in zip(self.amps, self.taus)) / max(sum(a * t for a, t in zip(self.amps, self.taus)), 1e-300)


BETA_MIN = 0.1  # darunter divergiert ⟨τ⟩ praktisch (Γ(1/β) = 9! bei 0,1)


def mean_tau(tau: float, beta: float) -> float:
    """⟨τ⟩ = ∫ exp(−(t/τ)^β) dt = (τ/β)·Γ(1/β) (Lindsey, Patterson, J. Chem. Phys. 73, 3348 (1980))."""
    return tau / beta * math.gamma(1 / beta)


def _shifted(t: np.ndarray, irf: np.ndarray, s: float) -> np.ndarray:
    return np.interp(t - s, t, irf, left=0.0, right=0.0)


def fit(t: np.ndarray, y: np.ndarray, n: int = 1, irf: np.ndarray | None = None, lo: float | None = None,
        hi: float | None = None, stretched: bool = False) -> Fit | None:
    """``irf`` auf dasselbe Zeitraster wie ``t`` (sonst Tail-Fit ab dem Maximum). ``lo``/``hi`` begrenzen den Bereich.
    Gewichte 1/√max(y, 1) (Poisson). Startwerte: ein τ aus der Steigung von ln(y) hinter dem Maximum, gespreizt.
    ``stretched``: I0·exp(−(t/τ)^β) mit 0 < β ≤ 1 statt ``n`` Termen. t = 0 ist beim Tail-Fit das Maximum (β und τ
    hängen davon ab), bei Reconvolution der Anfang des Zeitrasters vor der Faltung."""
    from scipy.optimize import least_squares
    t, y = np.asarray(t, float), np.asarray(y, float)
    n = 1 if stretched else n
    tail = irf is None
    k0 = int(np.argmax(y))
    m = np.ones(len(t), bool)
    if tail:
        m[:k0] = False
    if lo is not None:
        m &= t >= lo
    if hi is not None:
        m &= t <= hi
    if m.sum() < 2 * n + 4:
        return None
    dt = float(np.median(np.diff(t)))
    bg0 = float(np.median(y[: max(3, k0 // 2)])) if k0 > 6 else float(np.percentile(y, 5))
    yy = y[k0:] - bg0
    good = yy > 0.1 * yy.max()
    tg = t[k0:][good]
    tau0 = float(-1 / np.polyfit(tg - tg[0], np.log(yy[good]), 1)[0]) if good.sum() > 3 else 10 * dt
    if not np.isfinite(tau0) or tau0 <= 0:
        tau0 = 10 * dt
    taus0 = [tau0] if n == 1 else list(tau0 * np.geomspace(0.3, 2.0, n))
    peak = float(y[k0] - bg0)
    a0 = [peak / n] * n
    if not tail:
        irf = np.asarray(irf, float) - np.median(irf[: max(3, int(np.argmax(irf)) // 2)])  # IRF-Untergrund weg
        irf = np.clip(irf, 0, None)
        irf = irf / max(irf.sum(), 1e-300)  # Summe 1: Faltung behält die Höhe der Abklingkurve
    t_ref = t[k0]

    ib = 2 * n  # Index von β (nur gestreckt), dahinter Untergrund und Verschiebung
    nb = 2 * n + int(stretched)

    def model(p: np.ndarray) -> np.ndarray:
        amps, taus, bg = p[:n], p[n:2 * n], p[nb]

        def decay(x):
            if stretched:
                return amps[0] * np.exp(-(np.maximum(x, 0.0) / taus[0]) ** p[ib])
            return sum(a * np.exp(-x / tau) for a, tau in zip(amps, taus))

        if tail:
            return bg + decay(t - t_ref)
        return bg + np.convolve(_shifted(t, irf, p[nb + 1]), decay(t - t[0]))[: len(t)]

    w = 1 / np.sqrt(np.maximum(y, 1.0))
    p0 = np.r_[a0, taus0, [0.8] * stretched, max(bg0, 0.0), [0.0] * (not tail)]
    lo_b = np.r_[[0.0] * n, [dt / 20] * n, [BETA_MIN] * stretched, -np.inf, [-20 * dt] * (not tail)]
    hi_b = np.r_[[np.inf] * n, [np.inf] * n, [1.0] * stretched, np.inf, [20 * dt] * (not tail)]
    p0 = np.clip(p0, lo_b + 1e-12, hi_b - 1e-12)
    if _fit_rs is not None and not stretched and not os.environ.get("PEAKWERK_PYTHON_ONLY"):
        # eigener Levenberg-Marquardt mit Grenzen, läuft bis zum Optimum; geprüft in tests/test_fit.py
        p = _fit_rs.decay(t, y, w, m, n, float(t_ref), p0, lo_b, hi_b, None if tail else np.asarray(irf, float))
        jac = None
    else:
        sol = least_squares(lambda p: ((model(p) - y) * w)[m], p0, bounds=(lo_b, hi_b), x_scale="jac")
        p, jac = sol.x, sol.jac
    res = ((model(p) - y) * w)[m]
    total = float(np.sum(res ** 2))
    npt, k = int(m.sum()), len(p)
    chi2 = total / max(npt - k, 1)
    aicc = total + 2 * k + 2 * k * (k + 1) / (npt - k - 1) if npt - k - 1 > 0 else float("nan")
    bic = total + k * math.log(npt)
    beta, mean_err = None, float("nan")
    if stretched:
        beta = float(p[ib])
        tau = float(p[1])
        # Fehlerfortpflanzung mit der Kovarianz (τ und β sind stark korreliert); Skalierung mit χ² ≥ 1
        cov = np.linalg.pinv(jac.T @ jac) * max(chi2, 1.0)
        h = 1e-6
        b0 = min(beta, 1 - h)
        g = np.array([mean_tau(1.0, beta), (mean_tau(tau, b0 + h) - mean_tau(tau, b0 - h)) / (2 * h)])
        mean_err = float(np.sqrt(max(g @ cov[np.ix_([1, ib], [1, ib])] @ g, 0.0)))
    order = np.argsort(p[n:2 * n])
    taus, amps = [float(p[n + i]) for i in order], [float(p[i]) for i in order]
    warn = []
    if beta is not None:
        if beta > 0.995:
            warn.append("β an der oberen Grenze 1: die Kurve ist monoexponentiell")
        if beta < BETA_MIN * 1.01:
            warn.append("β an der unteren Grenze: gestreckte Exponentialfunktion beschreibt die Kurve nicht")
        if tail:
            warn.append("gestreckt ohne IRF: Zeitnullpunkt ist das Maximum, β und τ hängen davon ab")
    if chi2 > 1.3:
        warn.append(f"χ² = {chi2:.2f} > 1,3: weitere Komponente oder anderen Bereich prüfen")
    if any(a < 1e-3 * max(amps) for a in amps) and n > 1:
        warn.append("eine Komponente hat fast keine Amplitude: weniger Terme genügen")
    if max(taus) > 3 * (t[m].max() - t[m].min()):
        warn.append("längste Lebensdauer übersteigt das Messfenster deutlich")
    if tail and t[m][0] < t_ref + 2 * dt:
        warn.append("Tail-Fit direkt ab dem Maximum: kurze Komponenten unter der IRF-Breite sind unsicher")
    return Fit(taus, amps, float(p[nb]), 0.0 if tail else float(p[nb + 1]), chi2, t[m], model(p)[m], res, tail,
               warn, beta, mean_err, aicc, bic)


def compare(t, y, irf=None, lo=None, hi=None) -> list[tuple[str, Fit]]:
    """1–3 Exponentialterme und gestreckt auf denselben Punkten; kleinere AICc/BIC ist sparsamer, nicht „richtig“."""
    out = [(f"{n} exp", fit(t, y, n, irf, lo, hi)) for n in (1, 2, 3)]
    out.append(("stretched", fit(t, y, 1, irf, lo, hi, stretched=True)))
    return [(k, f) for k, f in out if f is not None]


def rates(tau: float, phi: float, unit: str = "ns") -> tuple[float, float]:
    """kr = Φ/τ, knr = (1−Φ)/τ in s⁻¹."""
    s = tau * UNITS[unit]
    return phi / s, (1 - phi) / s


def _sci(x: float) -> str:
    e = int(np.floor(np.log10(abs(x)))) if x else 0
    return f"{x / 10 ** e:.1f} × 10^{e}"


def exp_line(f: Fit | None, unit: str = "ns", lam_ex: float = 0.0, lam_em: float = 0.0, solvent: str = "",
             phi: float | None = None) -> str:
    """'τ = 3.2 ns (λex = 375 nm, λem = 450 nm, CH2Cl2)'; mehrere Terme mit Intensitätsanteilen und τav;
    mit Φ zusätzlich kr und knr."""
    if f is None:
        return ""
    cond = ", ".join(x for x in (f"λex = {lam_ex:.0f} nm" if lam_ex else "", f"λem = {lam_em:.0f} nm" if lam_em else "",
                                 solvent.strip()) if x)
    if f.beta is not None:
        s = (f"τ = {f.taus[0]:.3g} {unit}, β = {f.beta:.2f}, ⟨τ⟩ = {f.tau_amp:.3g} ± {f.mean_err:.2g} {unit} "
             "(stretched exponential)")
    elif len(f.taus) == 1:
        s = f"τ = {f.taus[0]:.3g} {unit}"
    else:
        s = ", ".join(f"τ{i + 1} = {t:.3g} {unit} ({100 * fr:.0f}%)" for i, (t, fr) in enumerate(zip(f.taus, f.fractions)))
        s += f", τav = {f.tau_amp:.3g} {unit}"
    if cond:
        s += f" ({cond})"
    if phi:
        kr, knr = rates(f.tau_amp, phi, unit)
        s += f"; kr = {_sci(kr)} s−1, knr = {_sci(knr)} s−1"
        if f.beta is not None:
            s += " (from ⟨τ⟩, approximate)"
    return s


@dataclass
class SternVolmer:
    ksv: float  # M⁻¹
    icpt: float  # sollte ≈ 1 sein
    r2: float
    q: np.ndarray  # mol/L
    ratio: np.ndarray  # I0/I bzw. τ0/τ


def stern_volmer(q_mm: list[float], values: list[float]) -> SternVolmer | None:
    """Gerade I0/I (oder τ0/τ) = 1 + KSV·[Q]. Die Messung mit [Q] = 0 (sonst die kleinste) ist die Referenz.
    ``q_mm`` in mmol/L, KSV in M⁻¹."""
    q, v = np.asarray(q_mm, float) / 1000, np.asarray(values, float)
    ok = np.isfinite(q) & np.isfinite(v) & (v > 0)
    q, v = q[ok], v[ok]
    if len(q) < 3 or np.ptp(q) == 0:  # ohne verschiedene [Q] keine Gerade
        return None
    ratio = v[int(np.argmin(q))] / v
    slope, icpt = np.polyfit(q, ratio, 1)
    r2 = 1 - np.sum((ratio - (slope * q + icpt)) ** 2) / max(np.sum((ratio - ratio.mean()) ** 2), 1e-30)
    return SternVolmer(float(slope), float(icpt), float(r2), q, ratio)


def sv_line(sv: SternVolmer | None, tau0: float | None = None, unit: str = "ns", dynamic: bool = False) -> str:
    """'KSV = 1.2 × 10^3 M−1, kq = 3.0 × 10^11 M−1 s−1 (Stern–Volmer, τ0/τ)'."""
    if sv is None:
        return ""
    s = f"KSV = {_sci(sv.ksv)} M−1"
    if tau0:
        s += f", kq = {_sci(sv.ksv / (tau0 * UNITS[unit]))} M−1 s−1"
    return s + f" (Stern–Volmer, {'τ0/τ' if dynamic else 'I0/I'})"


# ------------------------------------------------------------------ Achsen (nur Darstellung)


def time_scale(unit: str, shown: str, t_max: float) -> tuple[float, str]:
    """(Faktor, Einheit) für die Zeitachse: Datei in ``unit``, Anzeige in ``shown`` („automatisch“: die Einheit,
    in der der Messbereich unter 10 000 liegt)."""
    if shown == "automatisch":
        span = abs(t_max) * UNITS[unit]
        shown = "ns" if span < 1e-5 else "µs" if span < 1e-2 else "ms"
    return UNITS[unit] / UNITS[shown], shown
