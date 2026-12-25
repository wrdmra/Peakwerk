"""¹H-Verschiebung der H am Kohlenstoff: kleiner Kopf (numpy) auf den Atommerkmalen von ``c13net``.

Gewichte ``data/h1net.npz`` (``tools/build_h1net.py``; Herkunft in ``data/QUELLEN.md``, Prüfung in ``docs/VALIDIERUNG.md``).
Ausgangswert bleibt ``hose.predict_h``; ohne Gewichtsdatei, ohne RDKit-Molekül und am Metall gilt er unverändert.
"""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import numpy as np

from .. import chem
from ..chem import Mol
from . import c13net, hose

DATA = Path(__file__).parent / "data" / "h1net.npz"
SPHERES = (-1, 1, 2, 3, 4)

# shortcut: nur C-H, ein Wert je C, Lösungsmittel gemischt (meist CDCl₃); nachrüsten, wenn Daten mit Lösungsmittel da sind


def trunk(mol: Mol) -> np.ndarray:
    """Atomzustände des ¹³C-Netzes, Lösungsmittel unbekannt."""
    return c13net.hidden(*c13net._features(mol), np.zeros(len(c13net.SOLVENTS) + 1, np.float32))


def table_features(rows: list[dict]) -> np.ndarray:
    """Zusatzeingaben aus der Tabellenvorhersage: Wert und größte Schale (Kopf der Art „B“)."""
    return np.array([[(r["shift"] - 3) / 2] + [float(r["sphere"] == s) for s in SPHERES] for r in rows],
                    np.float32).reshape(len(rows), 1 + len(SPHERES))


def forward(x: np.ndarray, seed: list[np.ndarray]) -> np.ndarray:
    w0, b0, w1, b1, w2, b2 = seed
    x = np.maximum(x @ w0 + b0, 0)
    return (np.maximum(x @ w1 + b1, 0) @ w2 + b2)[:, 0]


@lru_cache(maxsize=1)
def model() -> dict | None:
    try:
        with np.load(DATA) as f:
            z = {k: f[k] for k in f.files}
    except OSError:
        return None
    seeds = [[z[f"s{i}.{k}"].astype(np.float32) for k in range(6)] for i in range(int(z["seeds"]))]
    return {"seeds": seeds, "residual": bool(z["residual"]), "mix": float(z["mix"]), "sigma": z["sigma"],
            "mu": z["mu"].astype(np.float32), "std": z["std"].astype(np.float32)}


def combine(m: dict, h: np.ndarray, rows: list[dict]) -> tuple[np.ndarray, np.ndarray]:
    """δ und sd aus Kopf und Tabellenzeilen ``rows``; ``h``: Atomzustände derselben Atome."""
    table = np.array([r["shift"] for r in rows], np.float32)
    x = (h - m["mu"]) / m["std"]
    if m["residual"]:
        x = np.hstack([x, table_features(rows)])
    y = np.stack([forward(x, s) for s in m["seeds"]])
    if m["residual"]:
        y = y + table
    head = y.mean(0)
    floor = np.array([hose.H_FLOOR[r["sphere"]] for r in rows])
    sd = np.stack([np.ones_like(floor), np.abs(head - table), y.std(0), floor], 1) @ m["sigma"]
    return m["mix"] * head + (1 - m["mix"]) * table, sd


def predict(mol: Mol) -> list[dict]:
    """Wie ``hose.predict_h``, mit dem Kopf verbessert (``source`` dann ``c13net.SOURCE``)."""
    rows = hose.predict_h(mol)
    m = model()
    use = [r for r in rows if r["shift"] is not None and not chem.am_metall(mol, r["atom"])]
    if m is None or not use:
        return rows
    try:
        h = trunk(mol)
    except (OSError, ValueError, RuntimeError, KeyError):  # RDKit-Fehler sind ValueError/RuntimeError
        return rows
    shift, sd = combine(m, h[[r["atom"] for r in use]], use)
    for r, d, s in zip(use, shift.tolist(), sd.tolist()):
        r.update(shift=d, sd=s, source=c13net.SOURCE)
    return rows
