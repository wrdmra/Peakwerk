"""¹³C-Verschiebungsvorhersage mit dem Netz aus shiftpred 1.2.0 (genaue Stufe), gerechnet mit numpy statt PyTorch.

Merkmale und Netzaufbau nach ``shiftpred/featurize.py`` und ``shiftpred/model.py`` (https://github.com/steinbeck/shiftpred,
MIT-Lizenz, Copyright (c) 2026 Christoph Steinbeck, Text in ``vendor/LICENSE``). Gewichte ``data/c13net.npz``
(``tools/build_c13net.py``), Herkunft und Prüfung in ``data/QUELLEN.md``. Jeder Kohlenstoff sieht nur Atome bis
6 Bindungen Abstand. Was RDKit nicht als Molekül annimmt, geht weiter an die Schalentabelle ``hose``.
"""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import numpy as np

from .. import chem
from ..chem import Mol
from . import hose

DATA = Path(__file__).parent / "data" / "c13net.npz"
SOURCE = "Neuronales Netz"
LAYERS = 6
ELEMENTS = ("C", "N", "O", "S", "P", "F", "Cl", "Br", "I", "Si", "B", "Se")
# Reihenfolge wie im Training; danach „anderes“. Schlüssel: ``core.solvent_key``
SOLVENTS = {"cdcl3": "CDCl₃", "cd3od": "CD₃OD", "dmso": "DMSO-d₆", "c6d6": "C₆D₆", "acetone": "Aceton-d₆",
            "cd3cn": "CD₃CN", "cd2cl2": "CD₂Cl₂", "pyridine": "Pyridin-d₅", "d2o": "D₂O"}
SD_SCALE = 1.5  # damit liegen 68 % der Fehler an unabhängigen BMRB-Stoffen innerhalb von ± sd (docs/VALIDIERUNG.md)

# shortcut: ohne Stereochemie (Diastereomere, E/Z gleich), nachrüsten, wenn ``chem.Mol`` Stereo auswertet


def _onehot(v, choices) -> list[float]:
    return [float(v == c) for c in choices] + [float(v not in choices)]


def _features(mol: Mol) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Atommerkmale, Kanten (von, nach) und Bindungsmerkmale; Aromatizität nach RDKit wie im Training."""
    from rdkit import Chem

    rw = Chem.RWMol()
    for a in mol.atoms:
        atom = Chem.Atom(a.el)
        atom.SetNumExplicitHs(a.h + a.d)
        atom.SetNoImplicit(True)
        atom.SetFormalCharge(a.charge)
        atom.SetIsAromatic(any(o == 1.5 for _, o in a.nbrs))
        rw.AddAtom(atom)
    kinds = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE, 1.5: Chem.BondType.AROMATIC,
             0: Chem.BondType.DATIVE}
    for i, a in enumerate(mol.atoms):
        for j, order in a.nbrs:
            if i < j:
                rw.AddBond(*((j, i) if order == 0 and a.el in chem._METALS else (i, j)), kinds[order])  # Donor zuerst
                rw.GetBondBetweenAtoms(i, j).SetIsAromatic(order == 1.5)
    Chem.SanitizeMol(rw)
    Chem.AssignStereochemistry(rw, cleanIt=True, force=True)
    rings, hyb = rw.GetRingInfo(), Chem.HybridizationType
    x = []
    for a in rw.GetAtoms():
        i = a.GetIdx()
        n = rings.NumAtomRings(i)
        sizes = [float(rings.IsAtomInRingOfSize(i, k)) for k in range(3, 8)]
        x.append(_onehot(a.GetSymbol(), ELEMENTS) + _onehot(min(a.GetTotalNumHs(), 4), range(5))
                 + _onehot(min(a.GetDegree(), 5), range(6)) + _onehot(a.GetFormalCharge(), (-1, 0, 1))
                 + [float(a.GetIsAromatic())] + _onehot(a.GetHybridization(), (hyb.SP, hyb.SP2, hyb.SP3))
                 + _onehot(min(n, 3), range(4)) + sizes + [float(n > 0 and not any(sizes))]
                 + [0.0, 0.0, float(a.HasProp("_ChiralityPossible"))])  # R, S, Zentrum ohne Angabe
    edges, e = [], []
    for b in rw.GetBonds():
        i, j, k = b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetIdx()
        f = (_onehot(b.GetBondType(), (kinds[1], kinds[2], kinds[3], kinds[1.5]))
             + [float(b.GetIsConjugated()), float(b.IsInRing())]
             + [float(rings.IsBondInRingOfSize(k, s)) for s in range(3, 8)] + [0.0, 0.0])  # Z, E: im Training immer 0
        edges += [(i, j), (j, i)]
        e += [f, f]
    return (np.array(x, np.float32), np.array(edges, np.int64).reshape(-1, 2).T,
            np.array(e, np.float32).reshape(len(e), 14))


@lru_cache(maxsize=1)
def _weights() -> dict[str, np.ndarray]:
    with np.load(DATA) as f:
        return {k: f[k].astype(np.float32) for k in f.files}


def _layers():
    """(w, linear, mlp) auf den geladenen Gewichten."""
    w = _weights()

    def linear(name, v):
        return v @ w[name + ".weight"].T + w[name + ".bias"]

    def mlp(name, v, last=2):
        v = linear(name + ".0", v)
        return linear(f"{name}.{last}", v / (1 + np.exp(-np.clip(v, -80, 80))))  # SiLU

    return w, linear, mlp


def hidden(x, edges, e, solvent) -> np.ndarray:
    """Letzter Atomzustand des Netzes (auch Eingabe des ¹H-Kopfs ``h1net``)."""
    w, linear, mlp = _layers()
    h = linear("inp", np.hstack([x, np.repeat(solvent[None], len(x), 0)]))
    e, (src, dst) = linear("einp", e), edges
    for k in range(LAYERS):
        agg = np.zeros_like(h)
        np.add.at(agg, dst, mlp(f"layers.{k}.msg", np.hstack([h[src], h[dst], e])))
        h = h + mlp(f"layers.{k}.upd", np.hstack([h, agg]))
        h = (h - h.mean(1, keepdims=True)) / np.sqrt(h.var(1, keepdims=True) + 1e-5)
        h = h * w[f"layers.{k}.norm.weight"] + w[f"layers.{k}.norm.bias"]
    return h


def _forward(x, edges, e, solvent) -> tuple[np.ndarray, np.ndarray]:
    w, _, mlp = _layers()
    h = hidden(x, edges, e, solvent)
    out = mlp("head", h, 3)
    return out[:, 0] * w["y_std"] + w["y_mean"], np.exp(np.clip(out[:, 1], -6, 4))


def predict(mol: Mol, solvent: str | None = None) -> list[dict]:
    """Je Kohlenstoff ``{"atom", "shift", "sd", "source"}``; ``solvent``: Schlüssel aus ``SOLVENTS``, sonst unbekannt.
    Fehlt die Gewichtsdatei oder lehnt RDKit die Struktur ab: Werte aus ``hose.predict`` (dort zusätzlich n und Schale).
    C direkt an einem Metall: Mitte des Bereichs aus ``chem``, denn das Netz kennt Metalle nicht (Carben-C am Ag: 149 ± 3
    statt um 180 ppm)."""
    rows = _predict(mol, solvent)
    for k, p in enumerate(rows):
        if chem.am_metall(mol, p["atom"]):
            lo, hi = chem._range_c(mol, p["atom"])
            rows[k] = {"atom": p["atom"], "shift": (lo + hi) / 2, "sd": (hi - lo) / 2, "source": "Bereichsmitte"}
    return rows


def _predict(mol: Mol, solvent: str | None) -> list[dict]:
    try:
        x, edges, e = _features(mol)
        shift, sd = _forward(x, edges, e, np.array([solvent == s for s in SOLVENTS] + [False], np.float32))
    except (OSError, ValueError, RuntimeError, KeyError):  # RDKit-Fehler sind ValueError/RuntimeError
        return [p | {"source": "Schalentabelle"} for p in hose.predict(mol)]
    return [{"atom": i, "shift": float(shift[i]), "sd": float(sd[i]) * SD_SCALE, "source": SOURCE}
            for i, a in enumerate(mol.atoms) if a.el == "C"]
