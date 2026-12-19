"""Gemeinsame Basislinienkorrektur für positive Spektralbanden."""
from __future__ import annotations

import numpy as np


def _data(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    if x.ndim != 1 or y.shape != x.shape or len(x) < 10:
        raise ValueError("Mindestens zehn gleich lange Messpunkte erforderlich.")
    if not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError("Messdaten enthalten NaN oder Unendlich.")
    ix = np.argsort(x)
    if np.any(np.diff(x[ix]) <= 0):
        raise ValueError("x-Werte müssen eindeutig sein.")
    return x[ix], y[ix], ix


def estimate(x, y, method="arpls", *, lam=1e5, order=3, ratio=1e-3, max_iter=50, anchors=None, exclude=None):
    """Basislinie in ursprünglicher Reihenfolge. Ausschlüsse haben Gewicht null."""
    xs, ys, ix = _data(x,y)
    keep = np.ones(len(xs), dtype=bool)
    for a,b in exclude or []:
        keep &= ~((xs >= min(a,b)) & (xs <= max(a,b)))
    if method == "anchors":
        points = np.asarray(anchors if anchors is not None else [],float)
        if points.ndim != 2 or points.shape[1] != 2 or len(points)<2 or not np.isfinite(points).all():
            raise ValueError("Mindestens zwei gültige Ankerpunkte erforderlich.")
        points = points[np.argsort(points[:,0])]
        points = points[[not any(min(a,b)<=v<=max(a,b) for a,b in exclude or []) for v in points[:,0]]]
        if len(points)<2 or np.any(np.diff(points[:,0])<=0):
            raise ValueError("Mindestens zwei eindeutige Ankerpunkte außerhalb der Ausschlüsse erforderlich.")
        base = np.interp(xs,points[:,0],points[:,1])
    else:
        if keep.sum()<max(3, order+1 if method=="poly" else 3):
            raise ValueError("Zu wenige Punkte außerhalb der Ausschlussbereiche.")
        if not 0 < ratio < 1 or max_iter < 1:
            raise ValueError("Ungültige Iterationsparameter.")
        if method=="poly":
            if order < 0:
                raise ValueError("Ungültiger Polynomgrad.")
            t = (xs-xs.mean())/np.ptp(xs)
            mask = keep.copy()
            for _ in range(max_iter):
                base = np.polynomial.polynomial.polyval(t,np.polynomial.polynomial.polyfit(t[mask],ys[mask],order))
                residual = ys-base
                neg = residual[mask & (residual<0)]
                if len(neg)<2:
                    break
                sigma = np.std(neg)
                updated = keep & (residual <= max(2.5*sigma, np.finfo(float).eps*np.max(abs(ys))))
                if updated.sum()<order+1 or np.array_equal(updated,mask):
                    break
                mask=updated
        elif method=="arpls":
            if not np.isfinite(lam) or lam<=0:
                raise ValueError("Glättungsparameter muss positiv sein.")
            from scipy import sparse
            from scipy.sparse.linalg import spsolve
            from scipy.special import expit
            # Ungleichmäßige Achse: zweite Ableitung in Einheiten des mittleren Abstands.
            h = np.diff(xs)/np.median(np.diff(xs))
            left = 2/(h[:-1]*(h[:-1]+h[1:]))
            right = 2/(h[1:]*(h[:-1]+h[1:]))
            d = sparse.diags([left,-left-right,right],[0,1,2],shape=(len(xs)-2,len(xs)),format="csc")
            penalty = lam*(d.T@d)
            weights = keep.astype(float)
            for _ in range(max_iter):
                base = spsolve(sparse.diags(weights,format="csc")+penalty,weights*ys)
                residual = ys-base
                negative = residual[keep & (residual<0)]
                if len(negative)<2:
                    break
                mean, sd = negative.mean(), negative.std()
                if sd <= np.finfo(float).eps*max(1,np.max(abs(ys))):
                    break
                updated = keep*expit(-2*(residual-(2*sd-mean))/sd)
                if np.linalg.norm(updated-weights) <= ratio*np.linalg.norm(weights):
                    break
                weights=updated
        else:
            raise ValueError("Unbekanntes Basislinienverfahren.")
    if not np.isfinite(base).all():
        raise ValueError("Basislinie konnte nicht bestimmt werden.")
    result=np.empty_like(base)
    result[ix]=base
    return result


def subtract(x,y,**kw):
    base=estimate(x,y,**kw)
    return np.asarray(y,float)-base,base
