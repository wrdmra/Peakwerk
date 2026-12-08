"""UV/Vis ohne GUI: Spektrum lesen (nm, Extinktion oder %T), Banden (λmax), Extinktionskoeffizient nach
Lambert-Beer, Zeile für den Experimentalteil."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks

from ..ms.core import read_spectrum


def load(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Wellenlänge in nm (aufsteigend) und Extinktion. Liegen die x-Werte über 2000, ist es eine Wellenzahl in cm⁻¹
    (wird umgerechnet); Werte bis 100 mit Maximum über 5 gelten als %T."""
    x, y = read_spectrum(path)
    if x.max() > 2000:  # cm⁻¹ → nm
        x, y = 1e7 / x[::-1], y[::-1]
    return x, to_absorbance(y)


def to_absorbance(y: np.ndarray) -> np.ndarray:
    # shortcut: %T an der Größe erkannt (Maximum 5–100); bei Grenzfällen schaltet die Oberfläche um
    if 5 < y.max() <= 100.5 and y.min() >= 0:
        return 2 - np.log10(np.clip(y, 1e-3, None))
    return y


@dataclass
class Band:
    nm: float
    a: float  # Extinktion im Maximum
    eps: float | None = None  # L·mol⁻¹·cm⁻¹

    @property
    def lg_eps(self) -> float | None:
        return float(np.log10(self.eps)) if self.eps and self.eps > 0 else None


def bands(x: np.ndarray, y: np.ndarray, lo: float = 200.0, rel: float = 0.05) -> list[Band]:
    """Maxima oberhalb ``lo`` nm mit Prominenz ≥ ``rel`` × größte Extinktion, aufsteigend nach Wellenlänge.
    Unter 200 nm absorbieren Lösungsmittel und Küvette; die Kante dort ist kein Maximum."""
    m = x >= lo
    xs, ys = x[m], y[m]
    if len(ys) < 3:
        return []
    step = float(np.median(np.diff(xs))) or 1.0
    idx, _ = find_peaks(ys, prominence=rel * float(ys.max()), distance=max(1, int(5 / step)))
    return sorted((Band(float(xs[i]), float(ys[i])) for i in idx), key=lambda b: b.nm)


def epsilon(a: float, conc_mol_l: float, d_cm: float = 1.0) -> float:
    """Lambert-Beer: ε = A / (c · d)."""
    return a / (conc_mol_l * d_cm)


def molar(conc_mg_ml: float | None, molar_mass: float | None, conc_mol_l: float | None) -> float | None:
    """Konzentration in mol/L, entweder direkt oder aus mg/mL und Molmasse."""
    if conc_mol_l:
        return conc_mol_l
    if conc_mg_ml and molar_mass:
        return conc_mg_ml / molar_mass  # mg/mL = g/L
    return None


def exp_line(bands_: list[Band], solvent: str = "") -> str:
    """'UV/Vis (MeCN): λmax (lg ε) = 254 (4.21), 310 nm (3.50).' – ohne ε nur die Wellenlängen."""
    if not bands_:
        return ""
    head = f"UV/Vis{f' ({solvent})' if solvent else ''}: λmax"
    if all(b.lg_eps is not None for b in bands_):
        vals = [f"{b.nm:.0f} ({b.lg_eps:.2f})" for b in bands_]
        vals[-1] = vals[-1].replace(" (", " nm (", 1)
        return f"{head} (lg ε) = {', '.join(vals)}."
    return f"{head} = {', '.join(f'{b.nm:.0f}' for b in bands_)} nm."


def band_gap(x: np.ndarray, y: np.ndarray, peak_nm: float | None = None) -> float | None:
    """Optische Bandlücke (eV) aus der Absorptionskante: Wendetangente an der langwelligen Flanke der Bande bei
    ``peak_nm`` (sonst der stärksten), Schnitt mit der Grundlinie; E = 1239,84 / λ. ``None`` ohne Flanke."""
    i = int(np.argmin(np.abs(x - peak_nm))) if peak_nm else int(np.argmax(y))
    xs, ys = x[i:], y[i:]
    if len(xs) < 5:
        return None
    g = np.gradient(ys, xs)
    j = int(np.argmin(g))  # steilster Abfall
    if g[j] >= 0:
        return None
    base = float(np.percentile(ys, 5))
    edge = xs[j] + (base - ys[j]) / g[j]
    return float(1239.84 / edge) if edge > 0 else None


@dataclass
class Tauc:
    eg: float  # eV
    e: np.ndarray  # Photonenenergie, aufsteigend
    t: np.ndarray  # (F·hν)^n
    lo: float  # Fitbereich (eV)
    hi: float
    slope: float
    icpt: float


def kubelka_munk(a: np.ndarray) -> np.ndarray:
    """F(R) = (1−R)²/2R aus der beim Laden berechneten „Extinktion“ −lg R (diffuse Reflexion in %)."""
    r = np.clip(10.0 ** -np.asarray(a, float), 1e-6, 1.0)
    return (1 - r) ** 2 / (2 * r)


def tauc(x: np.ndarray, y: np.ndarray, direct: bool = True, km: bool = False, lo: float | None = None,
         hi: float | None = None) -> Tauc | None:
    """Tauc-Auftragung (F·hν)^n gegen hν, n = 2 (direkt erlaubt) oder 1/2 (indirekt); F = Extinktion oder
    Kubelka-Munk. Gerade im Bereich lo..hi (eV); ohne Bereich der Anstieg der niederenergetischsten Kante zwischen
    20 % und 70 % der Höhe – shortcut: automatische Kante nur für eine klare Kante, sonst Bereich ziehen.
    Eg = Schnitt der Geraden mit der Energieachse."""
    e = 1239.84 / np.asarray(x, float)
    f = kubelka_munk(y) if km else np.clip(np.asarray(y, float), 0, None)
    o = np.argsort(e)
    e, t = e[o], (f[o] * e[o]) ** (2.0 if direct else 0.5)
    if len(e) < 10:
        return None
    if lo is None or hi is None:
        k = max(1, len(t) // 100)
        ts = np.convolve(t, np.ones(k) / k, mode="same")
        top = float(np.percentile(ts, 98))
        above = np.nonzero(ts >= 0.7 * top)[0]
        if not len(above):
            return None
        j = int(above[0])
        i = j
        while i > 0 and ts[i - 1] >= 0.2 * top:
            i -= 1
        lo, hi = float(e[i]), float(e[j])
    m = (e >= lo) & (e <= hi)
    if m.sum() < 3:
        return None
    slope, icpt = np.polyfit(e[m], t[m], 1)
    if slope <= 0:
        return None
    return Tauc(float(-icpt / slope), e, t, float(lo), float(hi), float(slope), float(icpt))


@dataclass
class Binding:
    ka: float  # M⁻¹
    dmax: float  # Signaländerung bei vollständiger Bindung
    y0: float  # Signal ohne Gast
    r2: float
    g: np.ndarray  # Gast gesamt, mol/L
    y: np.ndarray  # gemessenes Signal


def bound_fraction(h0: float, g: np.ndarray, ka: float) -> np.ndarray:
    """Anteil gebundener Wirt [HG]/[H]0 bei 1:1 (exakte Lösung der quadratischen Gleichung)."""
    b = h0 + g + 1 / ka
    return (b - np.sqrt(np.maximum(b * b - 4 * h0 * g, 0))) / (2 * h0)


def binding_1to1(h0_mm: float, g_mm: list[float], signal: list[float]) -> Binding | None:
    """Bindungskonstante Ka aus einer Titration (Wirt fest, Gast zugegeben): Y = Y0 + ΔYmax·[HG]/[H]0.

    Für jedes Ka sind Y0 und ΔYmax linear; Ka wird über lg Ka (0–10) gesucht und dann verfeinert.
    shortcut: nur 1:1 und ohne Verdünnungskorrektur, nachrüsten bei 1:2-Modellen oder großen Zugabevolumina.
    """
    from scipy.optimize import minimize_scalar

    g, y = np.asarray(g_mm, float) / 1000, np.asarray(signal, float)
    ok = np.isfinite(g) & np.isfinite(y) & (g >= 0)
    g, y = g[ok], y[ok]
    h0 = h0_mm / 1000
    if h0 <= 0 or len(g) < 4 or np.ptp(g) == 0:
        return None

    def solve(lg: float) -> tuple[float, np.ndarray]:
        a = np.column_stack([np.ones_like(g), bound_fraction(h0, g, 10.0 ** lg)])
        coef = np.linalg.lstsq(a, y, rcond=None)[0]
        return float(np.sum((a @ coef - y) ** 2)), coef

    grid = np.linspace(0, 10, 201)
    lg0 = grid[int(np.argmin([solve(v)[0] for v in grid]))]
    lg = float(minimize_scalar(lambda v: solve(v)[0], bounds=(max(lg0 - 0.1, 0), min(lg0 + 0.1, 10)),
                               method="bounded").x)
    sse, (y0, dmax) = solve(lg)
    r2 = 1 - sse / max(float(np.sum((y - y.mean()) ** 2)), 1e-30)
    return Binding(10.0 ** lg, float(dmax), float(y0), float(r2), g, y)


def binding_line(b: Binding | None) -> str:
    if b is None:
        return ""
    e = int(np.floor(np.log10(b.ka)))
    return f"1:1 binding constant Ka = {b.ka / 10 ** e:.1f} × 10^{e} M⁻¹ (lg Ka = {np.log10(b.ka):.2f})"
