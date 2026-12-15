"""Ringgeometrie in kartesischen Å. Kontaktvorschläge sind rein geometrisch."""
from dataclasses import dataclass
from itertools import product

import numpy as np

from . import core


@dataclass
class Plane:
    center: np.ndarray
    normal: np.ndarray
    deviations: np.ndarray

    @property
    def rms(self):
        return float(np.sqrt(np.mean(self.deviations ** 2)))


def plane(xyz):
    if len(xyz) < 3 or not np.isfinite(xyz).all():
        raise ValueError("Mindestens drei Atome mit gültigen Koordinaten auswählen.")
    center = xyz.mean(axis=0)
    x = xyz - center
    _, values, axes = np.linalg.svd(x, full_matrices=False)
    if values[1] < 1e-8:
        raise ValueError("Die Atome liegen auf einer Geraden.")
    return Plane(center, axes[-1], x @ axes[-1])


def angle(a, b):
    return float(np.degrees(np.arccos(np.clip(abs(a.normal @ b.normal), 0, 1))))


def find(s):
    """Sehnenlose Ringe mit 3–8 Atomen. Kleinster Index zuerst, nur eine Umlaufrichtung."""
    adj = [set() for _ in s.labels]
    for i, j in s.bonds:
        if all(s.elements[k] in {"B", "C", "N", "O", "Si", "P", "S", "Se"} for k in (i, j)):
            adj[i].add(j)
            adj[j].add(i)

    def visit(path):
        start, end = path[0], path[-1]
        if len(path) >= 3 and start in adj[end]:
            if path[1] < end and len({s.part[i] for i in path if s.part[i]}) <= 1:
                yield path
            return
        if len(path) < 8:
            for j in sorted(adj[end]):
                if j > start and j not in path and not adj[j].intersection(path[1:-1]):
                    yield from visit(path + [j])

    for i, neighbors in enumerate(adj):
        if len(neighbors) < 2:
            continue
        for path in visit([i]):
            try:
                fit = plane(s.xyz[path])
            except ValueError:
                continue
            yield path, fit


@dataclass
class Contact:
    first: int
    second: int
    partner: np.ndarray
    symmetry: str
    distance: float
    height: float
    offset: float
    tilt: float


def contacts(s, rings, lps):
    """Bild von Ring B relativ zu A, einschließlich benachbarter Zellen."""
    cell = s.cell_m
    inv = np.linalg.inv(cell)
    # Die Suche umfasst höchstens die zwei Nachbarzellen je Richtung um das nächste Bild.
    reach = np.minimum(2.5, 5 * np.linalg.norm(inv, axis=1))
    ops = core.symops(lps)
    candidates = [(i, ids, p) for i, (ids, p) in enumerate(rings)
                  if len(ids) >= 5 and p.rms <= 0.1
                  and any(s.elements[k] == "C" for k in ids)]
    for i, ids, a in candidates:
        for j, other, b in candidates:
            if j < i or len({s.part[k] for k in ids + other if s.part[k]}) > 1:
                continue
            seen = set()
            for m, t in ops:
                rotation = cell @ m @ inv
                tilt = np.degrees(np.arccos(np.clip(abs(a.normal @ rotation @ b.normal), 0, 1)))
                if tilt > 30:
                    continue
                delta = m @ (inv @ b.center) + t - inv @ a.center
                limits = [range(int(np.ceil(-v - r)), int(np.floor(-v + r)) + 1) for v, r in zip(delta, reach)]
                for shift in product(*limits):
                    vector = cell @ (delta + shift)
                    distance = np.linalg.norm(vector)
                    height = abs(vector @ a.normal)
                    offset = np.linalg.norm(vector - (vector @ a.normal) * a.normal)
                    if not (2.8 <= height <= 4.2 and offset <= 2.5 and distance <= 5):
                        continue
                    key = tuple(vector.round(5))
                    if key in seen:
                        continue
                    partner = s.xyz[other] @ rotation.T + cell @ (t + shift)
                    if np.min(np.linalg.norm(s.xyz[ids, None] - partner, axis=2)) < 2:
                        continue
                    seen.add(key)
                    yield Contact(i, j, partner, core._xyz_op(m, t + shift), distance, height, offset, tilt)
