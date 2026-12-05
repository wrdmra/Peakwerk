"""Automatische Phasenkorrektur nach ACME (Chen Li et al., J. Magn. Reson. 158 (2002) 164–168).

Nachbau von nmrglue ``autops(data, "acme")`` mit dem Nelder-Mead-Simplex von scipy ``fmin`` (Vorgaben: xtol = ftol
= 1e-4, höchstens 400 Funktionsaufrufe, Start bei 0/0). Ohne GUI und ohne scipy, damit es nach Rust übertragen werden
kann (``rust/phase-rs``).
"""

from __future__ import annotations

import numpy as np


def _score(re: np.ndarray, im: np.ndarray, p0: float, p1: float) -> float:
    """ACME-Gütemaß: Entropie der ersten Ableitung plus Strafe für negative Anteile (kleiner = besser)."""
    n = re.shape[-1]
    a = p0 * np.pi / 180 + (p1 * np.pi / 180) * np.arange(n) / n
    data = re * np.cos(a) - im * np.sin(a)
    ds1 = np.abs((data[1:] - data[:-1]) / 2)
    p = ds1 / np.sum(ds1)
    p[p == 0] = 1
    h1s = np.sum(-p * np.log(p))
    neg = data - np.abs(data)
    pfun = np.sum((neg / 2) ** 2) if np.sum(neg) < 0 else 0.0
    return float((h1s + 1000 * pfun) / n / np.max(data))


def acme(re: list[float], im: list[float]) -> tuple[float, float]:
    """Phasen (p0, p1) in Grad, p0 am ersten Punkt, für das komplexe Spektrum ``re + i·im``."""
    re, im = np.asarray(re, dtype=np.float64), np.asarray(im, dtype=np.float64)
    if re.shape != im.shape or re.ndim != 1:
        raise ValueError("Real- und Imaginärteil müssen gleich lange Listen sein")
    if len(re) < 2:
        raise ValueError("zu wenige Punkte zum Phasen")
    calls = 0

    class Limit(Exception):
        pass

    def f(x: np.ndarray) -> float:
        nonlocal calls
        if calls >= 400:  # wie scipy: der laufende Schritt bricht ab, ohne etwas zu übernehmen
            raise Limit
        calls += 1
        return _score(re, im, float(x[0]), float(x[1]))

    # Simplex wie scipy fmin: Startpunkt 0/0, Nachbarecken 0.00025 je Achse
    sim = np.array([[0.0, 0.0], [0.00025, 0.0], [0.0, 0.00025]])
    fsim = np.array([f(x) for x in sim])
    order = np.argsort(fsim, kind="stable")
    sim, fsim = sim[order], fsim[order]
    iterations = 1
    while calls < 400 and iterations < 400:
        try:
            if np.max(np.abs(sim[1:] - sim[0])) <= 1e-4 and np.max(np.abs(fsim[0] - fsim[1:])) <= 1e-4:
                break
            xbar = (sim[0] + sim[1]) / 2
            xr = 2 * xbar - sim[-1]
            fxr = f(xr)
            shrink = False
            if fxr < fsim[0]:
                xe = 3 * xbar - 2 * sim[-1]
                fxe = f(xe)
                sim[-1], fsim[-1] = (xe, fxe) if fxe < fxr else (xr, fxr)
            elif fxr < fsim[-2]:
                sim[-1], fsim[-1] = xr, fxr
            elif fxr < fsim[-1]:
                xc = 1.5 * xbar - 0.5 * sim[-1]
                fxc = f(xc)
                if fxc <= fxr:
                    sim[-1], fsim[-1] = xc, fxc
                else:
                    shrink = True
            else:
                xcc = 0.5 * xbar + 0.5 * sim[-1]
                fxcc = f(xcc)
                if fxcc < fsim[-1]:
                    sim[-1], fsim[-1] = xcc, fxcc
                else:
                    shrink = True
            if shrink:
                for j in (1, 2):
                    sim[j] = sim[0] + 0.5 * (sim[j] - sim[0])
                    fsim[j] = f(sim[j])
            iterations += 1
        except Limit:
            pass
        order = np.argsort(fsim, kind="stable")
        sim, fsim = sim[order], fsim[order]
    return float(sim[0][0]), float(sim[0][1])
