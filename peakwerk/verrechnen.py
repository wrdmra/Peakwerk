"""Spektren verrechnen ohne GUI (UV/Vis, Fluoreszenz, Raman): Referenz abziehen, Streuuntergrund, innerer Filter,
Raman-Lage des Lösungsmittels. Reihenfolge fest: Referenz → Streuuntergrund → innerer Filter → Basislinie (in der
Ansicht). Das Rezept (``calc``) ist ein JSON-Dict mit den Schlüsseln ``sub``, ``scatter`` und ``ife``."""

from __future__ import annotations

import numpy as np

from .ir.difference import difference, scale_factor
from .uv.core import SATURATION

N_MIN, N_MAX = 0.0, 4.0  # n = 4: Rayleigh-Grenze kleiner Teilchen (Bohren & Huffman 1983, Kap. 5); 0: große Teilchen
# Grenze des klassischen Ansatzes F·10^((A_ex+A_em)/2): ab A ≈ 0,7 überkorrigiert er (Panigrahi & Mishra,
# J. Photochem. Photobiol. C 2019, 41, 100318; bestätigt in Friganović & Weitner, Anal. Chem. 2023, PMC10483458).
# Hier vorsichtig auf die Summe A_ex + A_em angewendet.
IFE_LIMIT = 0.7


def suggest_factor(x, y, xr, yr, window: tuple[float, float]) -> tuple[float, float]:
    """(k, Standardabweichung von k) für y − k·yr im gewählten Bereich (kleinste Quadrate). Die Unsicherheit ist
    statistisch (unabhängiges Rauschen angenommen)."""
    k = scale_factor(x, y, xr, yr, window)
    lo, hi = sorted(window)
    cx, rest, _ = difference(x, y, xr, yr, k=k)
    m = (cx >= lo) & (cx <= hi)
    order = np.argsort(xr)
    r = np.interp(cx[m], np.asarray(xr)[order], np.asarray(yr)[order])
    n = int(m.sum())
    se = float(np.sqrt(np.sum(rest[m] ** 2) / max(n - 1, 1) / np.sum(r ** 2)))
    return k, se


def intervals(x: np.ndarray, mask: np.ndarray) -> list[tuple[float, float]]:
    """Zusammenhängende Bereiche von x, in denen ``mask`` gilt."""
    idx = np.flatnonzero(mask)
    if not idx.size:
        return []
    groups = np.split(idx, np.flatnonzero(np.diff(idx) > 1) + 1)
    return [(float(x[g[0]]), float(x[g[-1]])) for g in groups]


def scatter_curve(x, fit: dict) -> np.ndarray:
    return fit["a"] * (np.asarray(x, float) / fit["lam0"]) ** -fit["n"] + fit["b"]


def fit_scatter(x, y, lo: float, hi: float, offset: bool = False, check: bool = True) -> dict:
    """A(λ) = a·(λ/λ0)^(−n) [+ b] im bandenfreien Bereich ``lo``–``hi`` nm. n wird auf 0…4 begrenzt. ``sn``/``sa``/
    ``sb``: statistische Standardabweichungen (None an der Grenze). ``warnings``: Schlüssel short, fit, unsure,
    bound, model (n hängt am konstanten Versatz: Modellfehler, den ``sn`` nicht enthält; ``n_other`` = Wert mit der
    anderen Annahme)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    lo, hi = sorted((float(lo), float(hi)))
    m = (x >= lo) & (x <= hi)
    if m.sum() < 10:
        raise ValueError("Im gewählten Bereich liegen weniger als 10 Punkte")
    xs, ys = x[m], y[m]
    lam0 = float(np.sqrt(xs.min() * xs.max()))

    def solve(n):
        design = [(xs / lam0) ** -n] + ([np.ones_like(xs)] if offset else [])
        a = np.column_stack(design)
        coef = np.linalg.lstsq(a, ys, rcond=None)[0]
        return float(np.sum((ys - a @ coef) ** 2)), coef

    grid = np.linspace(-1.0, 8.0, 181)
    best = float(grid[int(np.argmin([solve(n)[0] for n in grid]))])
    left, right = best - 0.05, best + 0.05
    for _ in range(40):  # Verfeinern durch Dreiteilen
        a, b = left + (right - left) / 3, right - (right - left) / 3
        if solve(a)[0] < solve(b)[0]:
            right = b
        else:
            left = a
    free = (left + right) / 2
    n = float(np.clip(free, N_MIN, N_MAX))
    rss, coef = solve(n)
    a = float(coef[0])
    b = float(coef[1]) if offset else 0.0
    if a <= 0:
        raise ValueError("Keine Streuung erkennbar: die Absorption nimmt zu längeren Wellenlängen nicht ab")
    bound = not N_MIN < free < N_MAX
    basis = (xs / lam0) ** -n
    jac = [basis] + ([np.ones_like(xs)] if offset else [])
    if not bound:
        jac.append(-a * basis * np.log(xs / lam0))
    jac = np.column_stack(jac)
    rms = float(np.sqrt(rss / len(xs)))
    cov = rss / max(len(xs) - jac.shape[1], 1) * np.linalg.pinv(jac.T @ jac)
    sd = np.sqrt(np.clip(np.diag(cov), 0, None))
    noise = float(np.median(np.abs(np.diff(ys, 2))) / 0.6745 / np.sqrt(6)) if len(ys) > 3 else 0.0
    warnings = []
    if bound:
        warnings.append("bound")
    if xs.max() / xs.min() < 1.2:  # λ⁻⁴ ändert sich dann höchstens um den Faktor 2: n und a kaum trennbar
        warnings.append("short")
    if rms > 3 * noise + 0.002:
        warnings.append("fit")
    if not bound and sd[-1] > 0.3:
        warnings.append("unsure")
    n_other = None
    if check:
        try:
            other = fit_scatter(x, y, lo, hi, not offset, check=False)
            n_other = other["n"]
        except ValueError:
            pass
        # nur wenn die andere Annahme etwa so gut passt: sonst entscheiden die Daten
        if n_other is not None and abs(n_other - n) > 0.3 and other["rms"] < 1.2 * rms:
            warnings.append("model")
    return {"n": n, "n_free": float(free), "sn": None if bound else float(sd[-1]), "a": a, "sa": float(sd[0]),
            "b": b, "sb": float(sd[1]) if offset else 0.0, "lam0": lam0, "rms": rms, "lo": float(xs.min()),
            "hi": float(xs.max()), "offset": offset, "n_other": n_other, "warnings": warnings}


def inner_filter(x, f, ax, ay, lam_ex: float, d: float = 1.0) -> tuple[np.ndarray, dict]:
    """F·10^((A_ex + A_em)/2) (Lakowicz, Principles of Fluorescence Spectroscopy, 3. Aufl. 2006, Kap. 2.8) für eine
    1-cm-Küvette in 90°-Geometrie. ``ax``/``ay``: Absorptionsspektrum derselben Lösung, Schichtdicke ``d`` cm (auf
    1 cm umgerechnet). Ohne Abdeckung von λex und allen Emissionswellenlängen wird nicht gerechnet."""
    x, f = np.asarray(x, float), np.asarray(f, float)
    ax, ay = np.asarray(ax, float), np.asarray(ay, float)
    if lam_ex <= 0:
        raise ValueError("Anregungswellenlänge λex fehlt")
    if not (ax.size and ax.min() <= min(lam_ex, x.min()) and ax.max() >= max(lam_ex, x.max())):
        raise ValueError("Das UV/Vis-Spektrum deckt λex und den Emissionsbereich nicht vollständig ab")
    absorb = np.interp(x, ax, ay) / d
    a_ex = float(np.interp(lam_ex, ax, ay) / d)
    negative = int((absorb < 0).sum() + (a_ex < 0))  # Rauschen der Grundlinie: nicht als Verstärkung werten
    a_ex, absorb = max(a_ex, 0.0), np.clip(absorb, 0, None)
    total = a_ex + absorb
    return f * 10 ** (total / 2), {"a_ex": a_ex, "a_em": float(absorb.max()), "max": float(total.max()),
                                   "negative": negative, "over": intervals(x, total > IFE_LIMIT)}


def apply(x, y, calc: dict | None, ref=None) -> tuple[np.ndarray, np.ndarray, dict]:
    """Rezept auf (x aufsteigend, y) anwenden; ``ref`` = (x, y) der Referenz, nötig bei ``calc['sub']``. Die Eingaben
    bleiben unverändert. info: ``range``/``cut`` (gemeinsamer Bereich), ``saturated``, ``negative``, ``scatter``,
    ``ife``."""
    x0 = np.asarray(x, float)
    x, y = x0, np.asarray(y, float).copy()
    calc = calc or {}
    info: dict = {}
    if sub := calc.get("sub"):
        if ref is None:
            raise ValueError("Referenz fehlt")
        rx, ry = np.asarray(ref[0], float), np.asarray(ref[1], float)
        order = np.argsort(rx)
        rx, ry = rx[order], ry[order]
        cx, d, _ = difference(x, y, rx, ry, k=float(sub["k"]))
        if len(cx) < 2:
            raise ValueError("Keine Überlappung")
        if sub.get("flag_saturation"):
            high = (np.interp(cx, rx, ry) > SATURATION) | (y[np.isin(x, cx)] > SATURATION)
            info["saturated"] = intervals(cx, high)
        info.update(range=(float(cx[0]), float(cx[-1])), cut=len(cx) < len(x))
        x, y = cx, d
    if sc := calc.get("scatter"):
        info["scatter"] = fit = fit_scatter(x, y, sc["lo"], sc["hi"], bool(sc.get("offset")))
        y = y - scatter_curve(x, fit)
    if ife := calc.get("ife"):
        y, info["ife"] = inner_filter(x, y, ife["x"], ife["y"], float(ife["lam_ex"]), float(ife.get("d", 1.0)))
    if sub or sc:
        low = y < -1e-4 * np.abs(y).max()  # Rundungsreste nicht melden
        if low.any():
            i = int(np.argmin(y))
            info["negative"] = (int(low.sum()), float(y[i]), float(x[i]))
    return x, y, info


# Stärkste Raman-Banden der Lösungsmittel als (von, bis, Zuordnung) in cm⁻¹; von == bis: Einzellinie.
# Einzellinien: McCreery, Raman shift standards (ASTM E1840; Toluol/Acetonitril, Cyclohexan). Bereiche:
# Gruppenfrequenzen C–H 2850–3100, O–H 3200–3600 (Socrates, IR and Raman Characteristic Group Frequencies, 3. Aufl.).
# Wasser um 3400 cm⁻¹ (O–H-Streckschwingung, vgl. Lawaetz & Stedmon, Appl. Spectrosc. 2009, 63, 936).
_CH = (2850.0, 3050.0, "C–H")
_OH = (3200.0, 3600.0, "O–H")
RAMAN = {
    "H2O": [_OH[:2] + ("O–H (Wasser, um 3400)",)],
    "MeCN": [(2253.7, 2253.7, "C≡N"), (2940.8, 2940.8, "C–H")],
    "Cyclohexan": [(801.3, 801.3, "Ring"), (2852.9, 2852.9, "C–H"), (2938.3, 2938.3, "C–H")],
    "Toluol": [(1003.6, 1003.6, "Ring"), (3057.1, 3057.1, "C–H")],
    "Benzol": [(3000.0, 3100.0, "C–H")],
    "MeOH": [_CH, _OH], "EtOH": [_CH, _OH],
    **{s: [_CH] for s in ("CH2Cl2", "CHCl3", "THF", "Hexan", "DMSO", "DMF", "Aceton", "Dioxan", "EtOAc")},
}


def raman_position(lam_ex: float, shift: float) -> float:
    """Wellenlänge (nm) der um ``shift`` cm⁻¹ verschobenen Stokes-Linie: 1/(1/λex − ν̃)."""
    return 1e7 / (1e7 / lam_ex - shift)


def solvent_raman(lam_ex: float, solvent: str) -> list[tuple[float, float, str]]:
    """(von nm, bis nm, Text) der Lösungsmittel-Raman-Banden bei λex; [] ohne λex oder unbekanntes Lösungsmittel."""
    if lam_ex <= 0:
        return []
    out = []
    for lo, hi, label in RAMAN.get(solvent, []):
        if hi >= 1e7 / lam_ex:
            continue
        text = f"{label} {lo:.0f} cm⁻¹" if lo == hi else f"{label} {lo:.0f}–{hi:.0f} cm⁻¹"
        out.append((raman_position(lam_ex, lo), raman_position(lam_ex, hi), text))
    return out
