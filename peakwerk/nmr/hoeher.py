"""¹H-Aufspaltung bei Spektren höherer Ordnung (Δν/J < 10): statt der Regel erster Ordnung wird das Spinsystem
(``spinsys``, höchstens 8 Spins) bei der Messfrequenz gerechnet und an das gemessene Fenster angepasst.

Frei sind δ je Klasse (innerhalb des Fensters), ein Faktor je Kopplungsart (Startwerte aus den Strukturregeln von
``simulate``), die Linienbreite, Höhe und Nulllinie. Beurteilt wird das Bestimmtheitsmaß der Anpassung:
≥ ``PASST`` passt, ≤ ``WEICHT`` weicht ab, dazwischen nicht beurteilt. Eine passende Anpassung zeigt, dass die
Struktur das Signal erklären kann, nicht dass sie richtig ist.

shortcut: Klassen magnetisch äquivalent wie in ``simulate``, keine geminale Kopplung von CH2 – Systeme mit sp³-CH2
werden deshalb nie als abweichend gemeldet; Schwellen an wenigen bekannten Fällen geprüft (docs/VALIDIERUNG.md, Y8).
"""
from __future__ import annotations

import time
from itertools import permutations
from typing import NamedTuple

import numpy as np

from .. import chem
from ..i18n import tr
from . import core, simulate

PASST, WEICHT = 0.90, 0.60
BUDGET, BUDGET_HINTEN = 2.0, 15.0  # s je Spinsystem (sofort bzw. im Hintergrund), danach „nicht beurteilt“
PAD_HZ = 8.0
J_ART = {simulate.J_ALIPH: "vicinal", simulate.J_ORTHO: "ortho", simulate.J_META: "meta", simulate.J_CIS: "cis",
         simulate.J_TRANS: "trans", simulate.J_ALDEHYD: "Aldehyd", simulate.J_TRANS_VINYL: "trans", simulate.J_GEM: "geminal"}
_CACHE: dict = {}  # Eingaben → Fit, oder das Zeitbudget, das nicht gereicht hat
_PENDING: set = set()


class Verdict(NamedTuple):
    kind: str  # "passt", "weicht", "offen"
    text: str


class _Zeit(Exception):
    pass


class Fit(NamedTuple):
    r2: float
    inside: float  # Anteil der simulierten Fläche im Fenster
    edge: bool  # eine Kopplung steht am Rand der erlaubten Spanne
    delta: dict
    scale: dict  # J-Startwert → angepasster Wert
    lw: float


def judge(mol: chem.Mol, assigned: list, spec, later=None) -> dict[tuple[int, ...], Verdict]:
    """``assigned``: (Atome der Umgebung, zugeordnetes Multiplett oder None). Ergebnis nur für Umgebungen in einem
    Spinsystem höherer Ordnung; für alle anderen gilt weiter die Regel erster Ordnung.

    ``later``: None = sofort rechnen; Funktion(Arbeit) = im Hintergrund rechnen lassen (Ergebnis „wird berechnet“,
    die Funktion ruft nach der Arbeit selbst neu auf); False = nur schon Gerechnetes verwenden."""
    delta, units, nh_of, cls, upairs, raw, *_ = simulate.prepare(mol)
    n_atoms = len(mol.atoms)
    by_atom = {a: m for atoms, m in assigned if m is not None for a in atoms}
    mults = {k: by_atom.get(us[0] % n_atoms) for k, us in units.items()}
    for k, m in mults.items():  # gemessene Lage statt Vorhersage; bei =CH2 bleibt der vorhergesagte Abstand
        if m is not None:
            twin = [delta[q] for q in units if units[q][0] % n_atoms == units[k][0] % n_atoms]
            delta[k] += m.center - sum(twin) / len(twin)
    out: dict[tuple[int, ...], Verdict] = {}
    for ks in simulate._strong_groups(raw, delta, spec.mhz):
        atoms = {units[k][0] % n_atoms for k in ks}
        hit = [env for env, _ in assigned if atoms & set(env)]
        if not any(mults[k] for k in ks):
            continue
        verdict = _system(mol, ks, delta, units, nh_of, cls, upairs, raw, mults, assigned, spec, later)
        out.update({env: verdict for env in hit})
    return out


def _system(mol, ks, delta, units, nh_of, cls, upairs, raw, mults, assigned, spec, later) -> Verdict:
    mhz = spec.mhz
    spins = sum(nh_of[u] for k in ks for u in units[k])
    if spins > simulate.MAX_SPINS:
        return Verdict("offen", tr("Aufspaltung nicht beurteilt: höhere Ordnung, {n} gekoppelte H (simuliert bis {m})")
                       .format(n=spins, m=simulate.MAX_SPINS))
    own = list({id(m): m for k in ks if (m := mults[k])}.values())
    pad = PAD_HZ / mhz
    windows = [(m.lo - pad, m.hi + pad) for m in own]
    others = [m for _, m in assigned if m is not None and all(m is not o for o in own)]
    if any(o.lo < hi and o.hi > lo for o in others for lo, hi in windows):
        return Verdict("offen", tr("Aufspaltung nicht beurteilt: höhere Ordnung, Signale überlagert"))
    mask = np.zeros(len(spec.ppm), bool)
    for lo, hi in windows:
        mask |= (spec.ppm >= lo) & (spec.ppm <= hi)
    key = core.solvent_key(spec.solvent)
    for solvent in (core.SOLVENTS[key].get("1H", []) if key else []):  # Restsignal des Lösungsmittels ausblenden
        mask &= np.abs(spec.ppm - solvent) > 4.0 / mhz
    at = np.flatnonzero(mask)
    step = max(1, int(0.5 / mhz / abs(spec.ppm[1] - spec.ppm[0])))
    at = at[::step]
    x, y = np.asarray(spec.ppm[at], float), np.asarray(spec.real[at], float)
    if len(at) < 20 or np.ptp(y) <= 0:
        return Verdict("offen", tr("Aufspaltung nicht beurteilt: höhere Ordnung, zu wenig Datenpunkte"))
    js = sorted({J for k in ks for u in units[k] for _, _, J in upairs[u]})
    cache = (tuple(sorted((k, round(delta[k], 4), tuple(upairs[units[k][0]]), tuple(raw[k])) for k in ks)), mhz,
             x.tobytes(), y.tobytes())
    budget = BUDGET_HINTEN if later else BUDGET
    fit = _CACHE.get(cache)

    def work() -> None:
        try:
            result = fit_system(ks, delta, units, nh_of, cls, upairs, raw, x, y, mhz, windows, budget)
        except Exception:  # noqa: BLE001 – auch dann merken, sonst beginnt die Rechnung bei jedem Aufruf neu
            result = budget
        if len(_CACHE) >= 64:
            _CACHE.clear()
        _CACHE[cache] = result
        _PENDING.discard(cache)

    if fit is None or isinstance(fit, float) and later is not False and fit < budget:
        if later is False:
            return Verdict("offen", tr("Aufspaltung nicht beurteilt: höhere Ordnung, hier nicht simuliert "
                                       "(Strukturabgleich im NMR-Reiter)"))
        if later:
            if cache not in _PENDING:
                _PENDING.add(cache)
                later(work)
            return Verdict("offen", tr("Aufspaltung höherer Ordnung: Simulation läuft …"))
        work()
        fit = _CACHE[cache]
    if isinstance(fit, float):
        return Verdict("offen", tr("Aufspaltung nicht beurteilt: höhere Ordnung, Rechenzeit über {s} s")
                       .format(s=f"{fit:g}"))
    jtext = ", ".join(f"{tr(J_ART.get(J, 'J'))} {J:g} → {fit.scale[J]:.1f} Hz" for J in js)
    what = tr("Simulation bei {f} MHz, {n} Spins, Übereinstimmung {r} %; J aus Strukturregeln → angepasst: {j}").format(
        f=f"{mhz:.0f}", n=spins, r=f"{100 * max(fit.r2, 0):.0f}", j=jtext)
    ch2 = any(mol.atoms[units[k][0] % len(mol.atoms)].h == 2 and not mol.atoms[units[k][0] % len(mol.atoms)].arom
              and all(o < 2 for _, o in mol.atoms[units[k][0] % len(mol.atoms)].nbrs) for k in ks)
    if fit.r2 >= PASST and fit.inside >= 0.9 and not fit.edge:
        return Verdict("passt", tr("Aufspaltung passt (höhere Ordnung): ") + what)
    if fit.r2 <= WEICHT and not ch2:
        return Verdict("weicht", tr("Aufspaltung weicht ab (höhere Ordnung): ") + what)
    why = tr("Modell ohne geminale CH2-Kopplung") if ch2 and fit.r2 <= WEICHT else tr("Ergebnis unklar")
    return Verdict("offen", tr("Aufspaltung nicht beurteilt: {why}; ").format(why=why) + what)


def fit_system(ks, delta, units, nh_of, cls, upairs, raw, x, y, mhz, windows, budget=BUDGET) -> Fit:
    """Spinsystem an das Spektrum (x in ppm, y) anpassen."""
    from scipy.optimize import least_squares

    keys = sorted(ks)
    js = sorted({J for k in keys for u in units[k] for _, _, J in upairs[u]})
    lo, hi = min(w[0] for w in windows), max(w[1] for w in windows)
    start = time.monotonic()
    memo: dict = {}

    def lines(p):
        d = dict(zip(keys, p[:len(keys)]))
        f = dict(zip(js, p[len(keys):len(keys) + len(js)]))
        key = tuple(np.round(p[:len(keys) + len(js)], 6))
        if key not in memo:
            if time.monotonic() - start > budget:
                raise _Zeit
            scaled = {u: [(j, n, J * f.get(J, 1.0)) for j, n, J in pairs] for u, pairs in upairs.items()}
            got = simulate._group_lines(ks, units, nh_of, cls, scaled, d, mhz)
            if got is None:
                raise _Zeit
            acc: dict[float, float] = {}
            for k in keys:
                partners = [(q, n, J * f.get(J, 1.0)) for q, n, J in raw[k]]
                area = sum(nh_of[u] for u in units[k])
                for ppm, w in simulate.outer_split(d[k], got[k], partners, ks, mhz):
                    nu = ppm * mhz  # nicht runden: die Ableitungen der Anpassung brauchen stetige Lagen
                    acc[nu] = acc.get(nu, 0.0) + w * area
            memo[key] = np.array(list(acc)), np.array(list(acc.values()))
        return memo[key]

    def shape(p, extra=0.0):
        nu, w = lines(p)
        hw = (p[-1] + extra) / 2
        return (hw / np.pi / ((x[:, None] * mhz - nu[None, :]) ** 2 + hw ** 2)) @ w

    def solve(s, data):
        a = np.column_stack([s, np.ones_like(s)])
        c = np.linalg.lstsq(a, data, rcond=None)[0]
        if c[0] < 0:
            c = np.array([0.0, data.mean()])
        return data - a @ c

    step = abs(float(np.median(np.diff(x)))) * mhz

    def smooth(data, width):  # Faltung mit einer Lorentzkurve: Breiten addieren sich
        r = int(5 * width / step) + 1
        g = 1 / ((np.arange(-r, r + 1) * step) ** 2 + (width / 2) ** 2)
        return np.convolve(data, g / g.sum(), mode="same")

    wide = smooth(y, 4.0)
    scale = float(np.linalg.norm(y - y.mean()))
    lower = np.r_[[lo] * len(keys), [0.5 if J < 3 else 0.75 for J in js], 0.4]
    upper = np.r_[[hi] * len(keys), [1.6 if J < 3 else 1.3 for J in js], 6.0]
    measured = np.array([delta[k] for k in keys])
    centre = (lo + hi) / 2
    spread = np.linspace(lo + PAD_HZ / mhz, hi - PAD_HZ / mhz, len(keys) + 2)[1:-1]
    order = np.argsort(np.argsort(measured))
    guesses = [measured, centre + measured - measured.mean(), spread[order], spread[::-1][order]]
    if len(keys) <= 4:  # die Zuordnung ähnlicher Signale zu den Klassen kann vertauscht sein
        guesses += [np.array(q) for base in (measured, spread) for q in list(permutations(base))[1:]]
    starts = [np.r_[np.clip(d, lo, hi), np.ones(len(js)), 1.2] for d in guesses]
    cost = [float(np.linalg.norm(solve(shape(p, 4.0), wide))) for p in starts]
    best = None
    for i in np.argsort(cost)[:2]:
        first = least_squares(lambda p: solve(shape(p, 4.0), wide) / scale, starts[i], bounds=(lower, upper),
                              max_nfev=12, diff_step=1e-4)
        sol = least_squares(lambda p: solve(shape(p), y) / scale, first.x, bounds=(lower, upper), max_nfev=25,
                            diff_step=1e-4)
        if best is None or sol.cost < best.cost:
            best = sol
        if 1 - 2 * best.cost >= PASST:
            break
    p = best.x
    nu, w = lines(p)
    inside = sum(float(w[(nu >= a * mhz) & (nu <= b * mhz)].sum()) for a, b in _merged(windows)) / float(w.sum())
    r2 = 1 - float(np.sum(solve(shape(p), y) ** 2)) / scale ** 2
    f, at = p[len(keys):-1], slice(len(keys), len(p) - 1)
    edge = bool(np.any((f < lower[at] * 1.01) | (f > upper[at] * 0.99)))
    return Fit(r2, inside, edge, dict(zip(keys, p[:len(keys)])),
               {J: J * f for J, f in zip(js, p[len(keys):-1])}, float(p[-1]))


def _merged(windows):
    out: list[list[float]] = []
    for a, b in sorted(windows):
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out
