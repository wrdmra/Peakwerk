"""Differenzspektrum Probe − k·Referenz (z. B. Lösungsmittel- oder Hintergrundabzug) für IR."""

from __future__ import annotations

import numpy as np


def scale_factor(x: np.ndarray, y: np.ndarray, xr: np.ndarray, yr: np.ndarray,
                 window: tuple[float, float] | None = None) -> float:
    """Faktor k, der ``y - k * yr`` im Fenster ``window`` (Wellenzahlen, beliebige Reihenfolge) im Sinne kleinster
    Quadrate minimiert: k = Σ(y·yr) / Σ(yr²). Die Referenz wird zuerst auf die x-Werte der Probe interpoliert.
    Ohne ``window`` gilt der gemeinsame Bereich beider Spektren. Ohne Überlappung oder bei Nullreferenz: ``ValueError``."""
    raise NotImplementedError


def difference(x: np.ndarray, y: np.ndarray, xr: np.ndarray, yr: np.ndarray, k: float | None = None,
               window: tuple[float, float] | None = None) -> tuple[np.ndarray, np.ndarray, float]:
    """(x, y − k·yr, k). Die Referenz wird auf die x-Werte der Probe interpoliert (np.interp; x und xr dürfen auf- oder
    absteigend sein). Punkte der Probe außerhalb des Bereichs der Referenz entfallen. ``k=None``: Faktor mit
    ``scale_factor`` bestimmen. Die Eingabefelder werden nicht verändert."""
    raise NotImplementedError
