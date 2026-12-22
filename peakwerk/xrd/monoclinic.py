"""Monokline Pulverindizierung (TREOR-artig): vier beobachtete Linien mit kleinen hkl lösen ein lineares Gleichungssystem.

Q = A·h² + B·k² + C·l² + E·h·l mit A = 1/(a² sin²β), B = 1/b², C = 1/(c² sin²β), E = −2 cos β/(a c sin²β).
Gesucht werden P- und C-zentrierte Zellen (b als monokline Achse).
"""
from functools import lru_cache
from itertools import combinations, permutations
from time import perf_counter

import numpy as np

from .autoindex import _nearest_rows, _result

# shortcut: Grundreflexe mit |h|,k,|l| ≤ 2 unter den ersten sieben Linien nötig; keine I-Aufstellung und keine
# triklinen Zellen, bei sehr langen Achsen oder vielen Fremdlinien Suche durch sukzessive Dichotomie ersetzen.
LINES = 7

def coeffs(limit, centering="P"):
    r = np.arange(-limit, limit + 1)
    h, k, l = (a.ravel() for a in np.meshgrid(r, np.arange(limit + 1), np.arange(limit + 1), indexing="ij"))
    m = ((l > 0) | (h >= 0)) & ((h != 0) | (k != 0) | (l != 0))
    if centering == "C":
        m &= (h + k) % 2 == 0
    return np.unique(np.column_stack((h * h, k * k, l * l, h * l))[m], axis=0).astype(float)


def reduce_ac(p, centering="P"):
    """2D-Gauß-Reduktion der Form A h² + E hl + C l² auf |E| <= A, C; E >= 0 (beta >= 90), A >= C (a <= c)."""
    A, B, C, E = p
    for _ in range(50):
        if centering == "C":  # nur c' = c + n·a erhält die C-Zentrierung
            n = round(E / (2 * C))
            if n:
                A, E = A - n * E + n * n * C, E - 2 * n * C
            break
        if A > C:
            A, C = C, A
        n = round(E / (2 * A))
        if n == 0:
            break
        C, E = C - n * E + n * n * A, E - 2 * n * A
    E = abs(E)
    if centering == "P" and A < C:
        A, C = C, A
    return np.array([A, B, C, E])


def cell(p):
    A, B, C, E = p
    cosb = E / (2 * np.sqrt(A * C))
    sinb = np.sqrt(1 - cosb * cosb)
    return (1 / (np.sqrt(A) * sinb), 1 / np.sqrt(B), 1 / (np.sqrt(C) * sinb), 90.0, 180 - np.degrees(np.arccos(cosb)), 90.0)


@lru_cache(maxsize=2)
def _setup(centering):
    basis = coeffs(2, centering)
    basis = basis[basis[:, :3].sum(axis=1) <= (8 if centering == "C" else 5)]
    m = basis[np.array(list(permutations(range(len(basis)), 4)))]
    det = np.linalg.det(m)
    return np.linalg.inv(m[abs(det) > .5])


def proposals(q, lo, hi, centering, deadline):
    inv = _setup(centering)
    out = []
    for pick in combinations(range(min(LINES, len(q))), 4):
        if perf_counter() > deadline:
            break
        p = inv @ q[list(pick)]
        A, B, C, E = p.T
        m = (A >= lo) & (A <= 2.5 * hi) & (B >= lo) & (B <= hi) & (C >= lo) & (C <= 2.5 * hi) & (E >= -1e-7)
        if centering == "P":
            m &= (E <= np.minimum(A, C) * 1.02) & (A >= C * .98)
        else:
            m &= (E <= C * 1.02) & (E * E <= 3.2 * A * C)
        out.append(np.unique(np.round(p[m], 5), axis=0))
    return np.unique(np.vstack(out), axis=0) if out else np.empty((0, 4))


def _score(p, coeff, q, dq):
    calc = np.sort(p @ coeff.T, axis=1)
    err = _nearest_rows(calc, q) / dq
    cov = np.sum(err <= 3, axis=1)
    uniq = np.c_[np.ones(len(calc), bool), np.diff(calc, axis=1) > 1e-7]
    dens = np.sum((calc <= q[-1] + dq[-1]) & uniq, axis=1).clip(1)
    trimmed = np.sort(np.minimum(err, 8), axis=1)[:, :len(q) - 2].mean(axis=1)  # zwei Fremdlinien zählen nicht
    return cov, 1 / (dens * (.1 + trimmed))


def _polish(p, coeff, q, dq, tol):
    """Ein gemeinsamer Ausgleichsschritt für viele Kandidaten (Normalgleichungen 4x4)."""
    calc = p @ coeff.T
    i = np.argmin(abs(calc[:, None, :] - q[None, :, None]), axis=2)
    rows = coeff[i]
    r = (np.take_along_axis(calc, i, 1) - q) / dq
    w = (abs(r) <= tol) / (dq * np.sqrt(1 + r * r))
    a = rows * w[:, :, None]
    n = np.einsum("kli,klj->kij", a, a)
    v = np.einsum("kli,kl->ki", a, q * w)
    good = abs(np.linalg.det(n / n.diagonal(axis1=1, axis2=2).max(axis=1)[:, None, None].clip(1e-30))) > 1e-12
    out = p.copy()
    out[good] = np.linalg.solve(n[good], v[good][:, :, None])[:, :, 0]
    return out


def screen(p, coeff, q, dq, deadline, keep=150):
    n = min(10, len(q))
    best_s, best_p, complete = np.empty(0), np.empty((0, 4)), True
    for start in range(0, len(p), 1024):
        if perf_counter() > deadline:
            complete = False
            break
        c = p[start:start + 1024]
        cov, score = _score(c, coeff, q[:n], dq[:n])
        sel = cov >= n - 3
        best_s, best_p = np.r_[best_s, score[sel]], np.vstack((best_p, c[sel]))
        if len(best_s) > 12000:
            i = np.argsort(best_s)[-6000:]
            best_s, best_p = best_s[i], best_p[i]
    if not len(best_s):
        return [], complete
    cand = best_p[np.argsort(best_s)[::-1][:6000]]
    for n_lines, tol in ((14, 5), (20, 4), (20, 3)):
        m = min(n_lines, len(q))
        cand = np.vstack([_polish(cand[k:k + 500], coeff, q[:m], dq[:m], tol) for k in range(0, len(cand), 500)])
        cand = cand[np.all(cand[:, :3] > 0, axis=1) & (cand[:, 3] ** 2 < 4 * cand[:, 0] * cand[:, 2])]
        if not len(cand):
            return [], complete
        cov, score = _score(cand, coeff, q[:m], dq[:m])
        cand = cand[np.argsort(score)[::-1][:(1500 if n_lines == 14 else 600)]]
    chosen = []
    for x in cand:
        if all(np.max(abs(x[:3] - y[:3]) / y[:3]) > .004 or abs(x[3] - y[3]) > .004 * y[1] for y in chosen):
            chosen.append(x)
        if len(chosen) >= keep:
            break
    return chosen, complete


def refine(p, q, dq, centering):
    """Zuordnung und gewichteter linearer Ausgleich im Wechsel; liefert (Parameter, hkl-Basis) oder ``None``."""
    limit = min(14, int(np.ceil(max(cell(p)[:3]) * np.sqrt(q[-1] + dq[-1]))) + 1)
    coeff = coeffs(limit, centering)
    for step in range(10):
        calc = coeff @ p
        order = np.argsort(calc)
        sc = calc[order]
        i = np.searchsorted(sc, q).clip(1, len(sc) - 1)
        i -= (q - sc[i - 1]) < (sc[i] - q)
        r = (sc[i] - q) / dq
        valid = abs(r) <= (6 if step < 2 else 4)
        if valid.sum() < 6:
            return None
        w = 1 / (dq[valid] * np.sqrt(1 + r[valid] ** 2))
        new, _, rank, _ = np.linalg.lstsq(coeff[order[i]][valid] * w[:, None], q[valid] * w, rcond=None)
        if rank < 4 or min(new[:3]) <= 0 or new[3] ** 2 >= 4 * new[0] * new[2]:
            return None
        done = np.max(abs(new - p)) < 1e-9
        p = new
        if done:
            break
    return p, coeff


def search(q, dq, tt, wavelength, a_range, tol, deadline):
    """Alle monoklinen Kandidaten (je Zelle der beste) und ob die Suche vollständig durchlief."""
    lo, hi = 1 / a_range[1] ** 2, 1 / a_range[0] ** 2
    found, complete = [], True
    for centering in ("P", "C"):
        starts, screened = screen(proposals(q, lo, hi, centering, deadline),
                                  coeffs(3 if centering == "P" else 4, centering), q, dq, deadline)
        complete &= screened and perf_counter() < deadline
        for start in starts:
            if perf_counter() >= deadline:
                complete = False
                break
            fit = refine(start, q, dq, centering)
            if fit is None:
                continue
            p, coeff = fit
            reduced = reduce_ac(p, centering)
            axes = cell(reduced)
            if not all(a_range[0] <= x <= a_range[1] for x in axes[:3]):
                continue
            result = _result("monoclinic", centering, p, coeff, q, dq, tt, wavelength, tol, axes)
            if result is None:
                continue
            same = next((i for i, r in enumerate(found) if abs(r.volume / result.volume - 1) < .01
                         and abs(r.cell[1] / result.cell[1] - 1) < .005), None)
            if same is None:
                found.append(result)
            elif result.m20 > found[same].m20:
                found[same] = result
    return found, complete
