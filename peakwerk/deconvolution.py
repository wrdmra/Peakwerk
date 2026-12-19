"""Automatische Bandenzahl mit Gauß-Rauschmodell und Peakfit."""
from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np
from . import peakfit


@dataclass
class Candidate:
    n: int
    score: float
    fit: peakfit.FitResult
    unstable: list[bool] = field(default_factory=list)
    fractions: list[float] = field(default_factory=list)
    fraction_errors: list[float] = field(default_factory=list)


@dataclass
class DeconvResult:
    x: np.ndarray
    y: np.ndarray
    ranking: list[Candidate]
    warnings: list[str]
    criterion: str

    @property
    def best(self):
        return self.ranking[0].fit

    @property
    def n(self):
        return self.ranking[0].n

    @property
    def residual(self):
        return self.y-self.best.curve

    @property
    def r2(self):
        return self.best.r2

    @property
    def bands(self):
        c = self.ranking[0]
        return [dict(p, errors=dict(e, fraction=fe), fraction=f, unstable=u)
                for p,e,f,fe,u in zip(c.fit.params,c.fit.errors,c.fractions,c.fraction_errors,c.unstable)]


def _validate(x,y):
    from .baseline import _data
    xs,ys,_=_data(x,y)
    return xs,ys


def _mad(y):
    return float(1.4826*np.median(abs(y-np.median(y))))


def seeds(x,y,smooth=None):
    """Minima der zweiten Savitzky–Golay-Ableitung, robuste Rauschschwelle."""
    from scipy.signal import savgol_filter,find_peaks
    x,y=_validate(x,y)
    grid=np.linspace(x[0],x[-1],len(x))
    sampled=np.interp(grid,x,y)
    step=grid[1]-grid[0]
    window=int(smooth if smooth is not None else max(7,min(31,len(x)//30)))
    window=min(len(x) if len(x)%2 else len(x)-1, max(5,window|1))
    sm=savgol_filter(sampled,window,3)
    trend=np.linspace(np.median(sm[:window]),np.median(sm[-window:]),len(sm))
    signal=sm-trend
    second=savgol_filter(sampled,window,3,deriv=2,delta=step)
    noise=max(_mad(sampled-sm), np.finfo(float).eps*max(1,np.max(abs(y))))
    threshold=max(4*_mad(second),np.finfo(float).eps)
    idx,props=find_peaks(-second,prominence=threshold, height=threshold)
    out=[]
    for i, prominence in zip(idx,props["prominences"]):
        height=float(signal[i])
        if height < 5*noise:
            continue
        width=float(np.clip(np.sqrt(8*np.log(2)*height/max(-second[i],1e-30)),2*step,np.ptp(grid)/2))
        out.append((prominence,{"x0":float(grid[i]),"height":height,"width":width}))
    return [p for _,p in sorted(out,key=lambda item:item[0],reverse=True)]


def _baseline_fit(x,y,baseline):
    if baseline=="none":
        b=np.zeros_like(y)
    elif baseline=="const":
        b=np.full_like(y,y.mean())
    else:
        t=(x-x.mean())/np.ptp(x)
        b=np.polynomial.polynomial.polyval(t,np.polynomial.polynomial.polyfit(t,y,1))
    rss=float(np.sum((y-b)**2))
    sst=float(np.sum((y-y.mean())**2))
    return peakfit.FitResult(curve=b,baseline_curve=b,chi2=rss,r2=1-rss/sst if sst else float("nan"),ok=True)


def _candidate(n,fit,score):
    total=sum(p["area"] for p in fit.params)
    fractions=[100*p["area"]/total if total else 0 for p in fit.params]
    fraction_errors=[]
    cov=getattr(fit,"area_covariance",None)
    for i,p in enumerate(fit.params):
        if cov is None or total<=0:
            fraction_errors.append(float("nan"))
        else:
            grad=np.full(n,-100*p["area"]/(total*total))
            grad[i]+=100/total
            fraction_errors.append(float(np.sqrt(max(0,grad@cov@grad))))
    unstable=[]
    for i,p in enumerate(fit.params):
        overlap=any(i!=j and abs(p["x0"]-q["x0"])<.3*max(p["fwhm"],q["fwhm"]) for j,q in enumerate(fit.params))
        at_bound=bool(getattr(fit,"active_bounds",[])[i]) if getattr(fit,"active_bounds",None) else False
        # Frei angepasster Lorentzanteil an 0/1 kann auch ein Grenzprofil bedeuten.
        unstable.append(overlap or at_bound or not np.isfinite(fit.errors[i]["x0"]))
    return Candidate(n,score,fit,unstable,fractions,fraction_errors)


def deconvolve(x,y,*,shape="voigt",baseline="linear",n_min=1,n_max=8,criterion="bic",region=None,bounds=None):
    x,y=_validate(x,y)
    if region is not None:
        m=(x>=min(region))&(x<=max(region))
        x,y=_validate(x[m],y[m])
    if shape not in peakfit.SHAPES or baseline not in peakfit.BASELINES or criterion.lower() not in ("aic","bic"):
        raise ValueError("Unbekanntes Profil, Basislinienverfahren oder Kriterium.")
    criterion=criterion.lower()
    if not 1<=n_min<=n_max:
        raise ValueError("Ungültiger Bereich für Bandenzahl.")
    nb={"none":0,"const":1,"linear":2}[baseline]
    per=4 if shape in ("voigt","pseudovoigt") else 3
    if len(x)<=nb+n_max*per:
        raise ValueError("Zu wenige Messpunkte für die Bandenzahl.")
    penalty=np.log(len(x)) if criterion=="bic" else 2
    def score(f,n):
        return float(len(x)*np.log(max(f.chi2/len(x), np.finfo(float).tiny))+(nb+per*n)*penalty)
    initial=seeds(x,y)
    zero=_baseline_fit(x,y,baseline)
    noise=max(_mad(np.diff(y))/np.sqrt(2),np.finfo(float).eps)
    if np.max(y-zero.curve)<5*noise:
        return DeconvResult(x,y,[Candidate(0,score(zero,0),zero)],["Keine Banden oberhalb des Rauschens erkannt."],criterion)
    options={"fwhm":(2*np.median(np.diff(x)),np.ptp(x))}
    options.update(bounds or {})
    # shortcut: lokale Startbanden und Residuumfortsetzung; bei komplexen Profilen globale Mehrfachstarts nachrüsten.
    previous=None
    ranking=[]
    for n in range(1,n_max+1):
        if n<=len(initial):
            starts=[dict(p) for p in initial[:n]]
        elif previous is not None:
            starts=[{"x0":p["x0"],"height":p["height"],"width":p["fwhm"]} for p in previous.params]
        else:
            starts=[dict(p) for p in initial]
        while len(starts)<n:
            residual=y-(previous.curve if previous is not None else zero.curve)
            # Ausschluss bereits gewählter Zentren, neue Startbande aus dem Residuum.
            residual=residual.copy()
            for s in starts:
                residual[abs(x-s["x0"])<max(s["width"]*.25,np.median(np.diff(x)))]=-np.inf
            i=int(np.argmax(residual))
            starts.append({"x0":float(x[i]),"height":max(float(residual[i]),noise) if np.isfinite(residual[i]) else noise,
                           "width":float(max(np.ptp(x)/20,2*np.median(np.diff(x))))})
        starts.sort(key=lambda p: p["x0"])
        fit=peakfit.fit_peaks(x,y,starts,shape,baseline,options)
        if fit.ok and np.isfinite(fit.chi2):
            previous=fit
            if n>=n_min:
                ranking.append(_candidate(n,fit,score(fit,n)))
        elif n>=n_min:
            ranking.append(Candidate(n,float("inf"),fit))
    if not any(c.fit.ok and np.isfinite(c.score) for c in ranking):
        raise ValueError("Keine Bandenanpassung erfolgreich.")
    ranking.sort(key=lambda c:c.score)
    warnings=[]
    if len(ranking)>1 and ranking[1].score-ranking[0].score<2:
        warnings.append("Bandenzahl nicht eindeutig.")
    if any(ranking[0].unstable):
        warnings.append("Mindestens eine Bande ist instabil.")
    if any(not c.fit.ok for c in ranking):
        warnings.append("Nicht alle Bandenzahlen konnten angepasst werden.")
    return DeconvResult(x,y,ranking,warnings,criterion)
