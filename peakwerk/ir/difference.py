"""Differenzspektrum Probe − k·Referenz (z. B. Lösungsmittel- oder Hintergrundabzug) für IR."""

from __future__ import annotations

import numpy as np


def scale_factor(x: np.ndarray, y: np.ndarray, xr: np.ndarray, yr: np.ndarray,
                 window: tuple[float, float] | None = None) -> float:
    """Faktor k, der ``y - k * yr`` im Fenster ``window`` (Wellenzahlen, beliebige Reihenfolge) im Sinne kleinster
    Quadrate minimiert: k = Σ(y·yr) / Σ(yr²). Die Referenz wird zuerst auf die x-Werte der Probe interpoliert.
    Ohne ``window`` gilt der gemeinsame Bereich beider Spektren. Ohne Überlappung oder bei Nullreferenz: ``ValueError``."""
    x = np.asarray(x)
    y = np.asarray(y)
    xr = np.asarray(xr)
    yr = np.asarray(yr)

    order = np.argsort(xr)
    xr_sorted = xr[order]
    yr_sorted = yr[order]
    in_reference = (x >= xr_sorted[0]) & (x <= xr_sorted[-1])
    if not np.any(in_reference):
        raise ValueError("Keine Überlappung")

    if window is not None:
        lower, upper = sorted(window)
        in_reference &= (x >= lower) & (x <= upper)
        if not np.any(in_reference):
            raise ValueError("Fenster enthält keine Punkte")

    y_values = y[in_reference]
    yr_values = np.interp(x[in_reference], xr_sorted, yr_sorted)
    denominator = np.sum(yr_values * yr_values)
    if denominator == 0:
        raise ValueError("Referenz ist null")
    return float(np.sum(y_values * yr_values) / denominator)


def difference(x: np.ndarray, y: np.ndarray, xr: np.ndarray, yr: np.ndarray, k: float | None = None,
               window: tuple[float, float] | None = None) -> tuple[np.ndarray, np.ndarray, float]:
    """(x, y − k·yr, k). Die Referenz wird auf die x-Werte der Probe interpoliert (np.interp; x und xr dürfen auf- oder
    absteigend sein). Punkte der Probe außerhalb des Bereichs der Referenz entfallen. ``k=None``: Faktor mit
    ``scale_factor`` bestimmen. Die Eingabefelder werden nicht verändert."""
    x = np.asarray(x)
    y = np.asarray(y)
    xr = np.asarray(xr)
    yr = np.asarray(yr)

    if k is None:
        k = scale_factor(x, y, xr, yr, window)

    order = np.argsort(xr)
    xr_sorted = xr[order]
    yr_sorted = yr[order]
    in_reference = (x >= xr_sorted[0]) & (x <= xr_sorted[-1])
    if not np.any(in_reference):
        raise ValueError("Keine Überlappung")
    x_values = x[in_reference]
    y_values = y[in_reference]
    yr_values = np.interp(x_values, xr_sorted, yr_sorted)
    return x_values, y_values - k * yr_values, float(k)
