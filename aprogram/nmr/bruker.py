"""ppm-Achse von Bruker-Daten (ADR-007); gelesen wird direkt mit nmrglue. Ein eigener Rust-Leser
(rust/bruker-rs im Branch rust-port-archiv) war nicht schneller als nmrglue.
"""

from __future__ import annotations

import numpy as np


def ppm_scale(dic: dict, n: int, indirect: bool = False) -> np.ndarray:
    """ppm-Achse mit ``n`` Punkten wie ``guess_udic`` + ``ppm_scale`` von nmrglue: direkte Dimension (acqus/procs)
    oder mit ``indirect`` die indirekte eines 2D (acqu2s/proc2s)."""
    acq = dic["acqu2s" if indirect else "acqus"]
    sw = acq["SW"] * acq["SFO1"] if indirect else acq["SW_h"]
    try:
        obs = dic["proc2s" if indirect else "procs"]["SF"]
        car = (acq["SFO1"] - obs) * 1e6
    except KeyError:
        obs, car = acq["SFO1"], acq["O1"]
    size, sw, obs, car = int(n), float(sw), float(obs), float(car)
    delta = -sw / (size * obs)
    first = car / obs - delta * size / 2.0
    return np.linspace(first, (size - 1) * delta + first, size)
