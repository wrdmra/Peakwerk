"""Pulverindizierung aus 2θ-Lagen mit reziproken Gitterkoeffizienten.

Kubisch (P/I/F), tetragonal, hexagonal, orthorhombisch und monoklin (P/C, siehe ``monoclinic``); keine triklinen Zellen.
M20 nach de Wolff, bei weniger als 20 Linien entsprechend Mn. Fremdlinien werden getrennt gezählt.
"""
from dataclasses import dataclass
from itertools import combinations
from time import perf_counter
import numpy as np

# shortcut: keine triklinen Zellen; bei Bedarf Dichotomie-Suche mit sechs reziproken Termen nachrüsten.
SYSTEMS = ("cubic", "tetragonal", "hexagonal", "orthorhombic", "monoclinic")
SPACEGROUPS = {"P": "P m -3 m", "I": "I m -3 m", "F": "F m -3 m"}


@dataclass
class IndexResult:
    system: str
    cell: tuple[float, float, float, float, float, float]
    volume: float
    m20: float
    n_indexed: int
    n_unindexed: int
    zero_shift: float = 0.0  # keine Nullpunktskorrektur angepasst
    warning: str = ""
    related_to: int | None = None  # Index der besten Zelle (0)
    centering: str = "P"
    spacegroup: str | None = None  # repräsentative Gruppe der kubischen Zentrierung, keine Raumgruppenbestimmung


class IndexResults(list):
    """Ergebnisliste mit Suchhinweis, auch wenn keine Zelle gefunden wurde."""
    warning = ""


def _coefficients(system, limit, centering="P"):
    h, k, l = np.indices((limit+1,)*3).reshape(3,-1)
    mask = (h+k+l)>0
    if centering == "I":
        mask &= (h+k+l)%2==0
    elif centering == "F":
        mask &= (h%2==k%2)&(k%2==l%2)
    if system == "cubic":
        coeff = (h*h+k*k+l*l)[:,None]
    elif system == "tetragonal":
        coeff = np.column_stack((h*h+k*k,l*l))
    elif system == "hexagonal":
        coeff = np.column_stack((h*h+h*k+k*k,l*l))
    else:
        coeff = np.column_stack((h*h,k*k,l*l))
    return np.unique(coeff[mask],axis=0).astype(float)


def _bounds(system, a_range):
    low, high = (1/a_range[1]**2, 1/a_range[0]**2)
    scale = np.array([4/3,1]) if system == "hexagonal" else np.ones(1 if system=="cubic" else 3 if system=="orthorhombic" else 2)
    return low*scale, high*scale


def _starts(system, q, lo, hi, centering):
    if system == "cubic":
        coeff = _coefficients(system,6,centering)[:,0]
        proposals = (q[:min(3,len(q)),None]/coeff).reshape(-1,1)
    elif system in ("tetragonal","hexagonal"):
        # Ito-artige Startgitter: zwei beobachtete Q-Werte mit kleinen hkl-Gruppen lösen.
        basis = _coefficients(system,2)
        matrices = np.array(list(combinations(basis,2)))
        matrices = matrices[abs(np.linalg.det(matrices))>0]
        inverses = np.linalg.inv(matrices)
        values = np.array(list(combinations(q[:min(8,len(q))],2)))
        values = np.vstack((values,values[:,::-1]))
        proposals = np.einsum('mij,nj->mni',inverses,values).reshape(-1,2)
    else:
        # Grundlinien und Q-Differenzen sind Kandidaten für die drei reziproken Achsen.
        early = q[:min(10,len(q))]
        diffs = np.array([b-a for a,b in combinations(early[:7],2)])
        values = np.r_[early,early/4,early/9,diffs]
        values = np.unique(np.round(values[(values>=lo[0])&(values<=hi[0])],6))
        # Achsen können gleich sein; Wiederholungen zulassen.
        from itertools import combinations_with_replacement
        proposals = np.array(list(combinations_with_replacement(values,3)),float).reshape(-1,3)
    # Startwerte an den Bereichsgrenzen können durch Messrauschen knapp außerhalb liegen.
    # Die Verfeinerung selbst bleibt auf den angegebenen Zellbereich beschränkt.
    proposals = proposals[np.all((proposals>=.98*lo)&(proposals<=1.02*hi),axis=1)]
    return np.unique(np.clip(np.round(proposals,7),lo,hi),axis=0)


def _nearest_rows(sorted_q, observed):
    """Vektorisierte binäre Suche für viele Zellkandidaten gleichzeitig."""
    n = sorted_q.shape[1]
    rows = np.arange(len(sorted_q))[:,None]
    lo = np.zeros((len(sorted_q),len(observed)),dtype=int)
    hi = np.full_like(lo,n)
    while np.any(lo<hi):
        mid = (lo+hi)//2
        right = sorted_q[rows,np.minimum(mid,n-1)] < observed
        active = lo<hi
        lo = np.where(active & right,mid+1,lo)
        hi = np.where(active & ~right,mid,hi)
    a = sorted_q[rows,np.maximum(lo-1,0)]
    b = sorted_q[rows,np.minimum(lo,n-1)]
    return np.minimum(abs(a-observed),abs(b-observed))


def _screen(proposals, coeff, q, dq, deadline):
    ranked = []
    complete = True
    # shortcut: kleine hkl-Gruppen für die Vorauswahl; bei sehr schwachen Grundreflexen oder extremen Achsenverhältnissen erweitern.
    for start in range(0,len(proposals),256):
        if perf_counter()>=deadline:
            complete = False
            break
        p = proposals[start:start+256]
        calc = np.sort(p @ coeff.T,axis=1)
        errors = _nearest_rows(calc,q)/dq
        coverage = np.sum(errors<=4,axis=1)
        unique = np.c_[np.ones(len(calc),bool),np.diff(calc,axis=1)>1e-8]
        density = np.sum((calc<=q[-1]+dq[-1])&unique,axis=1).clip(1)
        loss = np.mean(np.minimum(errors,8),axis=1)
        score = coverage/np.maximum(density*(.01+loss),1e-9)
        for i in np.argsort(score)[-20:]:
            ranked.append((int(coverage[i]),float(score[i]),p[i]))
    ranked.sort(key=lambda r:(min(r[0],len(q)-2),r[1]),reverse=True)
    selected = []
    for _,_,p in ranked:
        if all(np.max(abs(p-other)/np.maximum(p,other))>.002 for other in selected):
            selected.append(p)
        if len(selected)>=40:
            break
    return selected, complete


def _nearest(params, coeff, q):
    calc = coeff@params
    order = np.argsort(calc)
    sorted_q = calc[order]
    i = np.searchsorted(sorted_q,q).clip(0,len(order)-1)
    j = np.maximum(i-1,0)
    i = np.where(abs(sorted_q[j]-q)<abs(sorted_q[i]-q),j,i)
    return sorted_q[i],coeff[order[i]],sorted_q


def _cell_from_params(system,p):
    if system == "cubic":
        a = 1/np.sqrt(p[0]); axes = (a,a,a)
    elif system in ("tetragonal","hexagonal"):
        a = np.sqrt((4/3 if system=="hexagonal" else 1)/p[0]); c = 1/np.sqrt(p[1]); axes = (a,a,c)
    else:
        axes = tuple(sorted(1/np.sqrt(p)))
    return tuple(map(float,axes))+(90.,90.,120. if system=="hexagonal" else 90.)


def _refine(system, centering, p, q, dq, tt, wavelength, lo, hi, tol, deadline):
    from scipy.optimize import least_squares
    # Vollständige hkl-Basis bis zur letzten beobachteten Q-Lage, mit etwas Reserve für die Verfeinerung.
    limit = max(3, int(np.ceil(max(_cell_from_params(system,p)[:3])*np.sqrt(q[-1]+dq[-1])))+2)
    coeff = _coefficients(system,limit,centering)
    for _ in range(4):
        if perf_counter()>=deadline:
            break
        calc, rows, _ = _nearest(p,coeff,q)
        valid = abs(calc-q)<=4*dq
        if valid.sum()<max(6,len(p)+1) or np.linalg.matrix_rank(rows[valid])<len(p):
            return None
        fit = least_squares(lambda x:(rows[valid]@x-q[valid])/dq[valid],p,bounds=(lo,hi),loss="soft_l1",max_nfev=20)
        new = fit.x
        if np.max(abs(new-p)/p)<1e-8:
            p=new; break
        p=new
    return _result(system, centering, p, coeff, q, dq, tt, wavelength, tol, _cell_from_params(system,p))


def _result(system, centering, p, coeff, q, dq, tt, wavelength, tol, cell):
    """Bewertung einer verfeinerten Zelle nach M20; ``None``, wenn mehr als zwei Linien unerklärt bleiben."""
    calc,_,all_q = _nearest(p,coeff,q)
    angles = np.degrees(2*np.arcsin(np.clip(wavelength*np.sqrt(calc)/2,0,1)))
    indexed = abs(angles-tt)<=tol
    n = int(indexed.sum())
    if n < max(6,len(q)-2):
        return None
    shell_q = np.unique(np.round(all_q[all_q<=q[-1]+dq[-1]],9))
    count = max(1,len(shell_q))
    # Fremdlinien begrenzt in die mittlere Abweichung aufnehmen: eine Fremdlinie zerstört den Fit nicht,
    # eine Zelle mit ausgelassenen Reflexen wird aber nicht gegenüber einer vollständig indizierten bevorzugt.
    mean_error = max(float(np.mean(np.minimum(abs(calc-q),2*dq))),1e-12)
    m20 = float(q[-1]/(2*mean_error*count)*(n/len(q)))
    from .lattice import cell_volume
    volume = cell_volume(*cell)
    warning = "Nicht belastbar (M20 < 10)." if m20<10 else ""
    return IndexResult(system,cell,volume,m20,n,len(q)-n,warning=warning,centering=centering,
                       spacegroup=SPACEGROUPS[centering] if system=="cubic" else None)


def _add_monoclinic(results, q, dq, tt, wavelength, a_range, tol, deadline, systems):
    if any(r.m20 >= 20 for r in results):
        results.warning = " · ".join(filter(None,(results.warning,
                                                  "Monoklin nicht gesucht: höhersymmetrische Zelle mit M20 ≥ 20.")))
        return
    from . import monoclinic

    found, complete = monoclinic.search(q, dq, tt, wavelength, a_range, tol, deadline)
    if "orthorhombic" in systems:  # β = 90° ist die orthorhombische Zelle
        found = [r for r in found if abs(r.cell[4]-90) > .15]
    if not complete:
        warning = "Monokline Suche abgebrochen (Zeitlimit)."
        results.warning = " · ".join(filter(None,(results.warning,warning)))
        for r in found:
            r.warning = " · ".join(filter(None,(r.warning,warning)))
    results.extend(found)


def autoindex(two_thetas, wavelength, *, systems=SYSTEMS, tol_deg=.05, max_cells=10,
              a_range=(2.,30.), n_peaks=None, time_limit=5.):
    """Indiziert höchstens die ersten 20 Reflexe; Alternativen nach M20, keine triklinen Zellen.

    Die orthorhombische und die monokline Suche sind zeitbegrenzt; bei Abbruch bleiben abgeschlossene Kandidaten
    erhalten. Monoklin (Grenze ``3·time_limit``) läuft nur, wenn keine höhersymmetrische Zelle mit M20 ≥ 20 passt.
    Zentrierungen P/I/F nur für kubische Zellen. Keine Anpassung des 2θ-Nullpunkts.
    """
    tt = np.asarray(two_thetas,float)
    if tt.ndim!=1 or not np.isfinite(tt).all() or np.any((tt<=0)|(tt>=180)):
        raise ValueError("2θ-Werte müssen endlich und zwischen 0 und 180 Grad liegen.")
    if not np.isfinite(wavelength) or wavelength<=0 or not np.isfinite(tol_deg) or tol_deg<=0:
        raise ValueError("Wellenlänge und Toleranz müssen positiv sein.")
    if len(a_range)!=2 or not np.isfinite(a_range).all() or not 0<a_range[0]<a_range[1]:
        raise ValueError("Ungültiger Zelllängenbereich.")
    if not isinstance(max_cells,int) or max_cells<1 or not np.isfinite(time_limit) or time_limit<0:
        raise ValueError("Ungültige Suchparameter.")
    if n_peaks is not None and (not isinstance(n_peaks,int) or n_peaks<6):
        raise ValueError("Mindestens sechs Reflexe erforderlich.")
    if any(s not in SYSTEMS for s in systems):
        raise ValueError("Nicht unterstütztes Kristallsystem.")
    tt = np.unique(tt)[:min(20,n_peaks or 20)]
    if len(tt)<6:
        raise ValueError("Mindestens sechs Reflexe erforderlich.")
    q = (2*np.sin(np.radians(tt/2))/wavelength)**2
    dq = 2*np.sin(np.radians(tt))/wavelength**2*np.radians(tol_deg)
    dq = np.maximum(dq,1e-10)
    results = IndexResults()
    for system in sorted(dict.fromkeys(systems), key=SYSTEMS.index):
        if system == "monoclinic":
            _add_monoclinic(results, q, dq, tt, wavelength, a_range, tol_deg, perf_counter()+3*time_limit, systems)
            continue
        deadline = perf_counter()+time_limit if system=="orthorhombic" else float("inf")
        # Für die orthorhombische Suche Zeit für die abschließende Anpassung reservieren.
        screening_deadline = perf_counter()+time_limit*.65 if system=="orthorhombic" else deadline
        lo,hi = _bounds(system,a_range)
        complete = True
        for centering in ("P","I","F") if system=="cubic" else ("P",):
            proposals = _starts(system,q,lo,hi,centering)
            if not len(proposals):
                continue
            coeff = _coefficients(system,6,centering)
            starts, screened = _screen(proposals,coeff,q,dq,screening_deadline)
            complete &= screened
            for p in starts:
                if perf_counter()>=deadline:
                    complete = False
                    break
                result = _refine(system,centering,p,q,dq,tt,wavelength,lo,hi,tol_deg,deadline)
                if result:
                    duplicate = next((i for i,r in enumerate(results) if r.system==system and r.centering==centering and
                                      np.allclose(r.cell[:3],result.cell[:3],rtol=.002)),None)
                    if duplicate is None:
                        results.append(result)
                    elif result.m20>results[duplicate].m20:
                        results[duplicate]=result
        if system=="orthorhombic" and (not complete or perf_counter()>=deadline):
            results.warning = "Orthorhombische Suche abgebrochen (Zeitlimit)."
            for r in results:
                if r.system==system:
                    r.warning = " · ".join(filter(None,(r.warning,results.warning)))
    results.sort(key=lambda r:(-r.m20,SYSTEMS.index(r.system),r.volume))
    del results[max_cells:]
    if results:
        for r in results[1:]:
            ratio = max(r.volume/results[0].volume,results[0].volume/r.volume)
            if round(ratio)>=2 and abs(ratio-round(ratio))/round(ratio)<.015:
                r.related_to=0
    return results
