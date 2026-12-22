"""Ganzprofilanpassung ohne Strukturmodell (Pawley, ohne GUI).

Verfahren: Pawley (J. Appl. Cryst. 14 (1981) 357) mit variabler Projektion – die Reflexintensitäten und der
Chebyshev-Untergrund sind linear und werden in jedem Schritt exakt gelöst; nichtlinear angepasst werden nur Zelle,
Verschiebung und Profil. Das ist deterministisch (anders als die Le-Bail-Iteration, deren Ergebnis von der Vorgeschichte
abhängt) und liefert Standardabweichungen, die die Korrelation mit den Intensitäten enthalten.
Profil: Pseudo-Voigt (η konstant), FWHM² = U·tan²θ + V·tanθ + W (Caglioti et al., Nucl. Instrum. 3 (1958) 223);
Kα2 mit halber Intensität. Gütewerte: R_wp = √(Σw(y−y_c)²/Σw·y²), R_exp = √((N−P)/Σw·y²), GoF = R_wp/R_exp
(Toby, Powder Diffr. 21 (2006) 67). Standardabweichungen mit dem Faktor nach Bérar & Lelann
(J. Appl. Cryst. 24 (1991) 1) für seriell korrelierte Residuen."""

from __future__ import annotations

import time
from dataclasses import dataclass, field

import numpy as np

from .lattice import cell_volume

NAMES = ("a", "b", "c", "α", "β", "γ")
MAX_REFLECTIONS = 2500
CUT = 10  # Reichweite eines Reflexes in Halbwertsbreiten


class Cancelled(Exception):
    pass


@dataclass
class Result:
    system: str
    spacegroup: str
    wavelength: float
    cell: list[float]
    cell_esd: list[float]  # 0 = durch das Kristallsystem festgelegt
    volume: float
    volume_esd: float
    shift_mode: str  # "zero", "height", "none"
    shift: float  # Δ2θ in °: Nullpunkt, bzw. Probenhöhe Δ2θ = shift·cos θ
    shift_esd: float
    u: float
    v: float
    w: float
    eta: float
    rwp: float  # %
    rexp: float | None  # %, nur bei Zählraten
    gof: float | None
    bl_factor: float
    n_reflections: int
    seconds: float
    tt: np.ndarray = field(repr=False, default=None)
    y: np.ndarray = field(repr=False, default=None)
    calc: np.ndarray = field(repr=False, default=None)
    background: np.ndarray = field(repr=False, default=None)
    reflections: list = field(repr=False, default_factory=list)  # (h, k, l, 2θ Kα1)
    warnings: list[str] = field(default_factory=list)


def _group(spacegroup: str):
    import gemmi

    sg = gemmi.find_spacegroup_by_name(str(spacegroup).strip()) if str(spacegroup).strip() else None
    if sg is None and str(spacegroup).strip().isdecimal() and 1 <= int(spacegroup) <= 230:
        sg = gemmi.find_spacegroup_by_number(int(spacegroup))
    if sg is None:
        raise ValueError(f"Unbekannte Raumgruppe: {spacegroup}")
    return sg


def constraints(sg):
    """(System, freie Indizes in (a, b, c, α, β, γ), Funktion freie Werte → volle Zelle)."""
    system = sg.crystal_system_str()
    if system == "cubic":
        return system, [0], lambda p: [p[0]] * 3 + [90.0] * 3
    if system == "tetragonal":
        return system, [0, 2], lambda p: [p[0], p[0], p[1], 90.0, 90.0, 90.0]
    if system == "trigonal" and sg.ext == "R":  # rhomboedrische Aufstellung
        return "rhombohedral", [0, 3], lambda p: [p[0]] * 3 + [p[1]] * 3
    if system in ("trigonal", "hexagonal"):
        return system, [0, 2], lambda p: [p[0], p[0], p[1], 90.0, 90.0, 120.0]
    if system == "orthorhombic":
        return system, [0, 1, 2], lambda p: [*p, 90.0, 90.0, 90.0]
    if system == "monoclinic":
        axis = (sg.qualifier.lstrip("-") or "b")[0]
        k = 3 + "abc".index(axis)

        def full(p):
            c = [p[0], p[1], p[2], 90.0, 90.0, 90.0]
            c[k] = p[3]
            return c

        return system, [0, 1, 2, k], full
    return "triclinic", [0, 1, 2, 3, 4, 5], lambda p: list(p)


def _inv_d2(hkl: np.ndarray, cell) -> np.ndarray:
    a, b, c = cell[:3]
    ca, cb, cg = np.cos(np.radians(cell[3:]))
    g = np.array([[a * a, a * b * cg, a * c * cb], [a * b * cg, b * b, b * c * ca], [a * c * cb, b * c * ca, c * c]])
    return np.einsum("ij,jk,ik->i", hkl, np.linalg.inv(g), hkl)


def reflections(cell, sg, wavelength: float, tt_lo: float, tt_hi: float) -> np.ndarray:
    """Symmetrieunabhängige, nicht systematisch ausgelöschte hkl mit 2θ in [tt_lo, tt_hi]."""
    cell_volume(*cell)
    dmin = wavelength / (2 * np.sin(np.radians(min(tt_hi, 178.0) / 2)))
    hmax = [int(x / dmin) + 1 for x in cell[:3]]
    if np.prod([2 * h + 1 for h in hmax]) > 2_000_000:
        raise ValueError("Zu viele Reflexe: 2θ-Bereich verkleinern")
    hkl = np.array(np.meshgrid(*[np.arange(-n, n + 1) for n in hmax], indexing="ij")).reshape(3, -1).T
    hkl = hkl[np.any(hkl != 0, axis=1)]
    q = _inv_d2(hkl, cell)
    tt = 2 * np.degrees(np.arcsin(np.clip(wavelength / 2 * np.sqrt(q), 0, 1)))
    hkl = hkl[(q <= 1 / dmin ** 2) & (tt >= tt_lo)]
    ops = sg.operations()
    rots = [np.array(op.rot) // op.DEN for op in ops.sym_ops]
    images = np.stack([sign * (hkl @ r) for r in rots for sign in (1, -1)])  # (Ops, n, 3)
    key = (images[..., 0] * 100000000 + images[..., 1] * 10000 + images[..., 2]).max(axis=0)
    _, first = np.unique(key, return_index=True)
    reps = []
    for i in first:
        k = int(np.argmax(images[:, i, 0] * 100000000 + images[:, i, 1] * 10000 + images[:, i, 2]))
        h = [int(x) for x in images[k, i]]
        if not ops.is_systematically_absent(h):
            reps.append(h)
    return np.array(reps, int).reshape(-1, 3)


def _profile(x: np.ndarray, x0: float, fwhm: float, eta: float) -> np.ndarray:
    """Pseudo-Voigt-Profil, das bei ±CUT Halbwertsbreiten stetig auf 0 ausläuft. Ein harter Schnitt ließe das Modell
    springen, sobald ein Messpunkt das Fenster verlässt; die numerische Ableitung und damit die Unsicherheiten wären falsch."""
    t = ((x - x0) / fwhm) ** 2
    gauss = np.sqrt(4 * np.log(2) / np.pi) / fwhm * np.exp(-4 * np.log(2) * t)
    lorentz = 2 / (np.pi * fwhm) * (1 / (1 + 4 * t) - 1 / (1 + 4 * CUT ** 2))
    return eta * lorentz + (1 - eta) * gauss


class _Model:
    def __init__(self, tt, y, w, hkl, full, wavelength, lam2, shift_mode, bg_terms):
        self.tt, self.y, self.hkl, self.full = tt, y, hkl, full
        self.lam, self.lam2, self.mode = wavelength, lam2, shift_mode
        self.sw = np.sqrt(w)
        x = 2 * (tt - tt[0]) / (tt[-1] - tt[0]) - 1
        self.cheb = np.polynomial.chebyshev.chebvander(x, bg_terms - 1)
        self.step = float(np.median(np.diff(tt)))

    def positions(self, cell, shift: float, lam: float) -> np.ndarray:
        s = np.clip(lam / 2 * np.sqrt(_inv_d2(self.hkl, cell)), 0, 0.9999)
        t = 2 * np.degrees(np.arcsin(s))
        if self.mode == "height":
            return t + shift * np.cos(np.radians(t / 2))
        return t + shift

    def solve(self, cell, shift, u, v, w, eta):
        """(Modellmatrix, Koeffizienten, Zahl der genutzten Spalten); dünn besetzt, jeder Reflex reicht nur ±CUT·FWHM."""
        from scipy.sparse import csc_matrix

        n, m, terms = len(self.tt), len(self.hkl), self.cheb.shape[1]
        rows, cols = [np.tile(np.arange(n), terms)], [np.repeat(np.arange(m, m + terms), n)]
        vals = [self.cheb.T.ravel()]
        for lam, rel in ((self.lam, 1.0), (self.lam2, 0.5)):
            if not lam:
                continue
            pos = self.positions(cell, shift, lam)
            th = np.tan(np.radians(np.clip(pos, 0.1, 179) / 2))
            fwhm = np.sqrt(np.maximum(u * th * th + v * th + w, (0.5 * self.step) ** 2))
            lo = np.searchsorted(self.tt, pos - CUT * fwhm)
            count = np.searchsorted(self.tt, pos + CUT * fwhm) - lo
            j = np.repeat(np.arange(m), count)
            i = np.arange(len(j)) + np.repeat(lo - np.cumsum(count) + count, count)
            rows.append(i)
            cols.append(j)
            vals.append(rel * _profile(self.tt[i], pos[j], fwhm[j], eta))
        a = csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, m + terms))
        an = a.copy()
        an.data *= self.sw[an.indices]
        norm = np.sqrt(np.asarray(an.power(2).sum(axis=0)).ravel())
        used = norm > 0
        norm[~used] = 1.0
        an.data /= np.repeat(norm, np.diff(an.indptr))
        g = (an.T @ an).toarray()
        # winzige Dämpfung: exakt zusammenfallende Reflexe (z. B. 333/511) teilen sich die Intensität
        g[np.diag_indices_from(g)] += 1e-8
        coef = np.linalg.solve(g, an.T @ (self.y * self.sw)) / norm
        return a, coef, int(used.sum())


def refine(tt, y, cell, spacegroup: str, wavelength: float, *, lam2: float | None = None, shift: str = "zero",
           bg_terms: int = 6, tt_range: tuple[float, float] | None = None, progress=None, cancel=None) -> Result:
    """Verfeinert die Startzelle ``cell`` (a, b, c in Å, α, β, γ in °). ``spacegroup`` bestimmt Kristallsystem und
    Auslöschungen (z. B. „P 6“, „F d -3 m“). ``lam2``: Kα2 in Å oder ``None``. ``progress(Text)``; ``cancel()`` wahr →
    ``Cancelled``. Ungeeignete Eingaben: ``ValueError``."""
    from scipy.optimize import least_squares

    started = time.perf_counter()
    tt, y = np.asarray(tt, float), np.asarray(y, float)
    if tt.shape != y.shape or tt.ndim != 1 or not (np.isfinite(tt).all() and np.isfinite(y).all()):
        raise ValueError("Messdaten enthalten ungültige Werte")
    o = np.argsort(tt)
    tt, y = tt[o], y[o]
    if tt_range:
        m = (tt >= tt_range[0]) & (tt <= tt_range[1])
        tt, y = tt[m], y[m]
    if len(tt) < 100 or np.ptp(y) <= 0 or (np.diff(tt) <= 0).any():
        raise ValueError("Mindestens 100 verschiedene Messpunkte mit Signal nötig")
    cell = [float(x) for x in cell]
    if len(cell) != 6 or not all(np.isfinite(cell)) or min(cell[:3]) <= 0 or not all(0 < x < 180 for x in cell[3:]):
        raise ValueError("Ungültige Startzelle")
    if not (np.isfinite(wavelength) and wavelength > 0):
        raise ValueError("Wellenlänge muss positiv sein")
    if shift not in ("zero", "height", "none") or not 1 <= bg_terms <= 20:
        raise ValueError("Ungültige Einstellung für Verschiebung oder Untergrund")
    sg = _group(spacegroup)
    system, free, full = constraints(sg)
    start_free = [cell[i] for i in free]
    start = full(start_free)
    warnings = []
    if any(abs(s - c) > (0.005 * c if i < 3 else 0.5) for i, (s, c) in enumerate(zip(start, cell))):
        warnings.append("Startzelle wurde an das Kristallsystem der Raumgruppe angepasst")
    hkl = reflections(start, sg, wavelength, max(1.0, tt[0] - 1), tt[-1] + 1)
    if not len(hkl):
        raise ValueError("Keine Reflexe im Messbereich: Zelle und Wellenlänge prüfen")
    if len(hkl) > MAX_REFLECTIONS or len(hkl) > len(tt) / 4:
        raise ValueError("Zu viele Reflexe für diese Messung: 2θ-Bereich verkleinern")

    counts = bool(y.min() >= 0 and y.max() > 20 and np.allclose(y, np.round(y)))
    if counts:
        weights = 1 / np.maximum(y, 1.0)  # Poisson: σ² = y
    elif y.min() >= 0:
        weights = 1 / np.maximum(y, 0.01 * y.max())  # Impulse/s: σ² ∝ y
    else:
        weights = np.ones_like(y)
    model = _Model(tt, y, weights, hkl, full, wavelength, lam2, shift, bg_terms)

    # Startbreite aus den gemessenen Reflexen
    from . import core

    found = [r.fwhm for r in core.reflexes(tt, y, wavelength, 5.0) if r.fwhm > 2 * model.step]
    width = float(np.clip(np.median(found) if found else 0.15, 2 * model.step, 1.5))

    nf = len(free)
    # Parametervektor: freie Zellgrößen, Verschiebung, U, V, W, η
    p = np.array(start_free + [0.0, 0.0, 0.0, width ** 2, 0.5])
    lower = np.array([v * 0.95 if i < 3 else v - 5 for i, v in zip(free, start_free)] + [-0.5, -1.0, -2.0, 1e-5, 0.0])
    upper = np.array([v * 1.05 if i < 3 else v + 5 for i, v in zip(free, start_free)] + [0.5, 4.0, 2.0, 4.0, 1.0])
    yw_norm = float(np.sum(weights * y * y))
    calls = [0]

    def residual(q, mask, base, broaden=1.0):
        if cancel and cancel():
            raise Cancelled
        z = base.copy()
        z[mask] = q
        a, coef, _ = model.solve(full(z[:nf]), z[nf], z[nf + 1], z[nf + 2], z[nf + 3] * broaden ** 2, z[nf + 4])
        r = model.sw * (y - a @ coef)
        calls[0] += 1
        if progress and calls[0] % 5 == 0:
            progress(f"Schritt {calls[0]}: R_wp = {100 * np.sqrt(np.sum(r * r) / yw_norm):.2f} %")
        return r

    def fit(mask, base, broaden=1.0, tol=1e-8):
        res = least_squares(residual, base[mask], bounds=(lower[mask], upper[mask]), args=(mask, base, broaden),
                            x_scale=np.maximum(0.01, np.abs(base[mask]) * 0.001), ftol=tol, xtol=tol, max_nfev=60)
        out = base.copy()
        out[mask] = res.x
        return out, res

    first = np.zeros(len(p), bool)
    first[:nf] = True
    if shift != "none":
        first[nf] = True
    for broaden in (3.0, 1.5):  # breite Profile fangen eine ungenaue Startzelle ein
        p, _ = fit(first, p, broaden, 1e-5)
    everything = first.copy()
    everything[nf + 1:] = True
    p, res = fit(everything, p)

    a, coef, n_linear = model.solve(full(p[:nf]), *p[nf:])
    calc = a @ coef
    bg = model.cheb @ coef[len(hkl):]
    r = model.sw * (y - calc)
    chi2 = float(r @ r)
    n_par = int(everything.sum()) + n_linear
    dof = len(y) - n_par
    if dof <= 0:
        raise ValueError("Mehr Parameter als Messpunkte")
    rwp = 100 * float(np.sqrt(chi2 / yw_norm))
    rexp = 100 * float(np.sqrt(dof / yw_norm)) if counts else None

    # Bérar-Lelann: Folgen gleichen Vorzeichens zusammenfassen
    starts = np.r_[0, np.flatnonzero(np.diff(np.signbit(r))) + 1]
    runs = np.add.reduceat(r, starts)
    bl = float(max(1.0, np.sqrt(runs @ runs / chi2))) if chi2 > 0 else 1.0

    j = res.jac
    scale = np.linalg.norm(j, axis=0)
    scale[scale == 0] = 1
    cov = np.linalg.pinv((j / scale).T @ (j / scale)) / np.outer(scale, scale) * chi2 / dof * bl * bl
    esd = np.zeros(len(p))
    esd[everything] = np.sqrt(np.clip(np.diag(cov), 0, None))

    final = full(p[:nf])
    esd_free = dict(zip(free, esd[:nf]))
    source = {i: i for i in free}  # gleichgesetzte Größen übernehmen die Unsicherheit ihrer freien
    if system in ("cubic", "rhombohedral"):
        source.update({1: 0, 2: 0})
    if system in ("tetragonal", "trigonal", "hexagonal"):
        source[1] = 0
    if system == "rhombohedral":
        source.update({4: 3, 5: 3})
    cell_esd = [float(esd_free[source[i]]) if i in source else 0.0 for i in range(6)]
    volume = cell_volume(*final)
    grad = []
    for k in range(nf):
        q = p[:nf].copy()
        h = 1e-6 * max(1.0, abs(q[k]))
        q[k] += h
        grad.append((cell_volume(*full(q)) - volume) / h)
    grad = np.array(grad)
    volume_esd = float(np.sqrt(max(0.0, grad @ cov[:nf, :nf] @ grad)))  # freie Zellgrößen stehen vorn

    if np.any((np.abs(p - lower) < 1e-6 * (upper - lower))[:nf + 1]) or np.any((np.abs(p - upper) < 1e-6 * (upper - lower))[:nf + 1]):
        warnings.append("Zelle oder Verschiebung an der Grenze: Startwerte prüfen")
    if (rexp and rwp / rexp > 3) or rwp > 30:
        warnings.append("Schlechte Anpassung: Zelle, Raumgruppe oder Fremdphasen prüfen")
    pos = model.positions(final, p[nf], wavelength)
    order = np.argsort(pos)
    refl = [(*(int(x) for x in hkl[i]), float(pos[i])) for i in order if tt[0] <= pos[i] <= tt[-1]]
    return Result(system, sg.xhm(), wavelength, [float(x) for x in final], cell_esd, float(volume), volume_esd, shift,
                  float(p[nf]), float(esd[nf]), float(p[nf + 1]), float(p[nf + 2]), float(p[nf + 3]), float(p[nf + 4]),
                  rwp, rexp, rwp / rexp if rexp else None, bl, len(refl), time.perf_counter() - started,
                  tt, y, calc, bg, refl, warnings)


def with_esd(value: float, esd: float, fallback: int = 4) -> str:
    """Wert ± Standardabweichung mit zwei gültigen Stellen der Unsicherheit."""
    if not esd > 0:
        return f"{value:.{fallback}f}"
    digits = max(0, 1 - int(np.floor(np.log10(esd))))
    return f"{value:.{digits}f} ± {esd:.{digits}f}"


def report(r: Result) -> str:
    """Kurztext der Ergebnisse (für Zwischenablage und Bericht)."""
    rows = [f"Pawley-Anpassung, {r.spacegroup} ({r.system}), λ = {r.wavelength:.6f} Å"]
    for i, name in enumerate(NAMES):
        rows.append(f"{name} = {with_esd(r.cell[i], r.cell_esd[i])} {'Å' if i < 3 else '°'}")
    rows.append(f"V = {with_esd(r.volume, r.volume_esd, 2)} Å³")
    if r.shift_mode != "none":
        kind = "Nullpunkt" if r.shift_mode == "zero" else "Probenhöhe (Δ2θ = s·cos θ)"
        rows.append(f"{kind} = {with_esd(r.shift, r.shift_esd)} °")
    rows.append(f"U = {r.u:.4f}, V = {r.v:.4f}, W = {r.w:.4f} °², η = {r.eta:.2f}")
    quality = f"R_wp = {r.rwp:.2f} %"
    if r.rexp:
        quality += f", R_exp = {r.rexp:.2f} %, GoF = {r.gof:.2f}"
    rows.append(quality)
    rows.append(f"{r.n_reflections} Reflexe; Standardabweichungen mit Bérar-Lelann-Faktor {r.bl_factor:.2f} "
                "(systematische Fehler nicht enthalten)")
    return "\n".join(rows)
