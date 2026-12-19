"""Mehrsignal-DOSY mit Stejskal–Tanner und einfacher Diffusionskarte."""
from dataclasses import dataclass
import numpy as np
from . import dosy

D_MIN, D_MAX = 1e-12, 1e-8
SCALE = 1e-9


@dataclass
class DosyPeak:
    ppm: float
    d: tuple[float, ...]
    sd: tuple[float, ...]
    fractions: tuple[float, ...]
    i0: float
    r2: float
    model: str
    ok: bool
    reason: str
    b: np.ndarray
    intensity: np.ndarray

    def predict(self, b):
        return self.i0 * sum(f * np.exp(-d * np.asarray(b)) for d, f in zip(self.d, self.fractions))


@dataclass
class DosyGroup:
    d: float
    sd: float
    peaks: list[DosyPeak]


def _data(spec, delta, big_delta):
    g = np.asarray(spec.delays, float)
    ppm = np.asarray(spec.ppm, float)
    rows = np.asarray(spec.series)
    if g.ndim != 1 or len(g) < 4 or rows.shape != (len(g), len(ppm)):
        raise ValueError("Mindestens vier Gradientenstufen mit passenden Spektren erforderlich.")
    if not np.isfinite(g).all() or not np.isfinite(ppm).all() or not np.isfinite(rows).all() or not np.isfinite([delta, big_delta]).all():
        raise ValueError("DOSY-Daten enthalten NaN oder unendliche Werte.")
    b = dosy.b_value(g, delta, big_delta)
    if len(np.unique(b)) < 4:
        raise ValueError("Mindestens vier verschiedene b-Werte erforderlich.")
    order = np.argsort(b)
    rows = np.stack([spec.phased(row) for row in rows[order]]).real.astype(float)
    if not np.isfinite(rows).all():
        raise ValueError("DOSY-Daten enthalten NaN oder unendliche Werte.")
    rows -= np.median(rows, axis=1, keepdims=True)
    # Robuste Rauschschätzung in der am stärksten gedämpften Zeile.
    noise = 1.4826 * np.median(abs(rows[-1] - np.median(rows[-1])))
    return ppm, b[order], rows, max(float(noise), np.finfo(float).tiny)


def _fit(b, y, count, initial):
    from scipy.optimize import least_squares
    x = b * SCALE
    scale = max(float(np.max(abs(y))), np.finfo(float).tiny)
    target = y / scale

    def predict(p):
        return np.exp(-x[:, None] * p[count:]) @ p[:count]

    starts = [np.array([1., initial])] if count == 1 else [
        np.array([a, 1-a, max(initial*k, 1e-5), min(initial*j, 100.)])
        for a in (.25, .5, .75) for k, j in ((.25, 2.), (.5, 4.), (.1, 8.))]
    fits = [least_squares(lambda p: predict(p) - target, start,
                         bounds=([0.]*count + ([-100.] if count == 1 else [0.]*count),
                                 [np.inf]*count + [100.]*count),
                         max_nfev=500) for start in starts]
    fit = min((f for f in fits if f.success), key=lambda f: np.dot(f.fun, f.fun), default=None)
    if fit is None:
        raise ValueError("DOSY-Anpassung fehlgeschlagen.")
    rss = float(np.dot(fit.fun, fit.fun))
    n = len(y)
    if np.linalg.matrix_rank(fit.jac) < 2*count:
        sd = np.full(count, np.inf)
    else:
        inverse = np.linalg.pinv(fit.jac)
        cov = (inverse @ inverse.T) * rss / (n - 2*count)
        sd = np.sqrt(np.maximum(np.diag(cov)[count:], 0))*SCALE
    order = np.argsort(fit.x[count:])
    amplitudes = fit.x[:count][order]
    d = fit.x[count:][order]*SCALE
    total = amplitudes.sum()
    r2 = 1 - rss/max(float(np.sum((target-target.mean())**2)), np.finfo(float).tiny)
    bic = n*np.log(max(rss/n, 1e-30)) + 2*count*np.log(n)
    return tuple(d), tuple(sd[order]), tuple(amplitudes/total), float(total*scale), float(r2), bic


def fit_peaks(spec, peaks, *, delta, big_delta, window_ppm=.05, model="auto", method="maximum"):
    """Signalhöhe (oder Integral) in einem ppm-Fenster; BIC auf der Intensitätsskala."""
    ppm, b, rows, noise = _data(spec, delta, big_delta)
    if not np.isfinite(window_ppm) or window_ppm <= 0 or model not in ("auto", "mono") or method not in ("maximum", "integral"):
        raise ValueError("Ungültige DOSY-Auswerteparameter.")
    if peaks is None or len(peaks) == 0:
        from scipy.signal import find_peaks
        # Prominenz unterdrückt Rauschspitzen, auch bei unsortierter Gradientenliste.
        first_noise = max(noise, 1.4826*np.median(abs(rows[0])))
        indices, _ = find_peaks(rows[0], height=5*first_noise, prominence=5*first_noise)
        peaks = ppm[indices]
    results = []
    for peak in peaks:
        pos = float(getattr(peak, "ppm", peak))
        if not np.isfinite(pos):
            raise ValueError("DOSY-Daten enthalten NaN oder unendliche Werte.")
        mask = abs(ppm-pos) <= window_ppm/2
        if not mask.any():
            mask[np.argmin(abs(ppm-pos))] = True
        y = rows[:, mask].max(axis=1) if method == "maximum" else rows[:, mask].sum(axis=1)
        threshold = 5*noise*(np.sqrt(mask.sum()) if method == "integral" else 1)
        reason = "Signal im letzten Gradientenschritt zu klein." if y[-1] < threshold else ""
        if reason:
            results.append(DosyPeak(pos, (), (), (), float(y[0]), np.nan, "mono", False, reason, b, y))
            continue
        try:
            positive = y > 0
            initial = -np.polyfit(b[positive]*SCALE, np.log(y[positive]), 1)[0] if positive.sum() >= 2 else 1.
        except ValueError:
            initial = 1.
        initial = float(np.clip(initial, 1e-5, 90.))
        try:
            mono = _fit(b, y, 1, initial)
            result, chosen = mono, "mono"
            if model == "auto" and len(b) >= 6:
                try:
                    bi = _fit(b, y, 2, initial)
                except (ValueError, FloatingPointError, np.linalg.LinAlgError):
                    bi = None
                if bi and mono[-1]-bi[-1] > 6 and all(np.isfinite(bi[1])) and min(bi[2]) > 0:
                    result, chosen = bi, "bi"
            d, sd, fractions, i0, r2, _ = result
            reason = "Diffusionskoeffizient außerhalb des Bereichs." if any(not D_MIN <= v <= D_MAX for v in d) else ""
            if not reason and not all(np.isfinite(sd)):
                reason = "Standardfehler nicht bestimmbar."
            results.append(DosyPeak(pos,d,sd,fractions,i0,r2,chosen,not reason,reason,b,y))
        except (ValueError, FloatingPointError, np.linalg.LinAlgError):
            results.append(DosyPeak(pos,(),(),(),float(y[0]),np.nan,"mono",False,"DOSY-Anpassung fehlgeschlagen.",b,y))
    return results


def group(peaks, rel_tol=.1):
    if not np.isfinite(rel_tol) or rel_tol < 0:
        raise ValueError("Ungültige DOSY-Auswerteparameter.")
    entries = sorted(((d, sd, i, p) for i,p in enumerate(peaks) if p.ok for d,sd in zip(p.d,p.sd)),
                     key=lambda item: item[:3])
    clusters = []
    for d, sd, i, p in entries:
        # Alle Mitglieder müssen sowohl relativ als auch innerhalb dreier kombinierter Standardfehler übereinstimmen.
        match = next((c for c in clusters if all(abs(d-v) <= rel_tol*min(d,v) and
                     abs(d-v) <= max(3*np.hypot(sd,s), 1e-15*max(d,v)) for v,s,_,_ in c)), None)
        if match is None:
            clusters.append([(d,sd,i,p)])
        else:
            match.append((d,sd,i,p))
    result = []
    for cluster in clusters:
        d = np.array([v for v,_,_,_ in cluster]); sd = np.array([s for _,s,_,_ in cluster])
        zero = sd == 0
        weights = zero.astype(float) if zero.any() else (sd.min()/sd)**2
        error = 0. if zero.any() else float(sd.min()/np.sqrt(weights.sum()))
        members = {i:p for _,_,i,p in cluster}
        result.append(DosyGroup(float(np.average(d,weights=weights)),error,list(members.values())))
    return result


def radius(group, T, eta):
    return dosy.stokes_einstein_radius(group.d, T, eta)


def map_image(spec, delta, big_delta, d_grid=None, ppm_range=None):
    """Z[log-D, ppm]: gewichtete log-lineare Regression aller Intensitäten pro Spalte."""
    ppm, b, rows, noise = _data(spec, delta, big_delta)
    grid = np.linspace(-12,-8,161) if d_grid is None else np.asarray(d_grid,float)
    if grid.ndim == 1 and np.all(grid > 0):
        grid = np.log10(grid)
    if grid.ndim != 1 or len(grid)<2 or not np.isfinite(grid).all() or np.any(np.diff(grid)<=0):
        raise ValueError("Ungültiges Diffusionsgitter.")
    if ppm_range is not None:
        lo,hi = sorted(ppm_range)
        mask = (ppm>=lo)&(ppm<=hi)
        ppm,rows = ppm[mask],rows[:,mask]
    order = np.argsort(ppm)[::-1]
    ppm, rows = ppm[order],rows[:,order]
    z = np.zeros((len(grid), len(ppm)))
    indices = np.flatnonzero(rows[0] >= 5*noise)
    # shortcut: mono-exponentielle Spaltenregression statt ILT; überlappende D werden erst mit regularisierter Inversion aufgelöst.
    for batch in np.array_split(indices, max(1, (len(indices)+2047)//2048)):
        if not len(batch):
            continue
        y = rows[:,batch]; valid = y > noise
        x = b[:,None]*SCALE
        scale = np.maximum(y.max(axis=0),noise)
        w = np.where(valid,(y/scale)**2,0.)
        ly = np.log(np.maximum(y,noise))
        sw = w.sum(axis=0); xm = (w*x).sum(axis=0)/sw; ym = (w*ly).sum(axis=0)/sw
        dx = x-xm; ss = (w*dx**2).sum(axis=0)
        slope = (w*dx*(ly-ym)).sum(axis=0)/np.maximum(ss,1e-30)
        d = -slope*SCALE; intercept = ym-slope*xm
        good = (valid.sum(axis=0)>=4)&(ss>0)&(d>=D_MIN)&(d<=D_MAX)
        res = ly - intercept - slope*x
        error = np.sqrt((w*res**2).sum(axis=0)/np.maximum(valid.sum(axis=0)-2,1)/np.maximum(ss,1e-30))*SCALE
        center = np.log10(d[good]); sigma = np.maximum(error[good]/(d[good]*np.log(10)),np.min(np.diff(grid))/2)
        z[:,batch[good]] = np.exp(intercept[good])*np.exp(-.5*((grid[:,None]-center)/sigma)**2)
    return ppm,grid,z
