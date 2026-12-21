"""Geometrische Kontaktvorschläge im dargestellten, endlichen Kristallausschnitt."""
from dataclasses import dataclass

import numpy as np

from . import core, rings


def repeat(s, counts):
    """Ganze Zellen verschieben. Die erste Kopie behält alle bisherigen Atomindizes."""
    if len(counts) != 3 or any(type(n) is not int or not 1 <= n <= 3 for n in counts):
        raise ValueError("Je Achse sind 1 bis 3 Zellen möglich.")
    shifts = list(np.ndindex(*counts))
    if len(shifts) == 1:
        return s
    n = len(s.labels)
    if n * len(shifts) > 4000:
        raise ValueError("Mehr als 4000 Atome. Bitte weniger Zellen auswählen.")
    xyz = np.vstack([s.xyz + s.cell_m @ sh for sh in shifts])
    els = s.elements * len(shifts)
    part = np.tile(s.part, len(shifts))
    bonds = (core._bond_list(els, xyz, part) if s.periodic else
             [(a + k*n, b + k*n) for k in range(len(shifts)) for a, b in s.bonds])
    source = s.operations or [(np.eye(3), np.zeros(3))] * n
    operations = [(m, t + sh) for sh in shifts for m, t in source]
    asym = np.zeros(len(xyz), bool)
    asym[:n] = s.asym
    return core.Structure(s.labels * len(shifts), els, xyz, asym, bonds, s.cell_m,
                          np.tile(s.u, (len(shifts), 1, 1)), np.tile(s.aniso, len(shifts)), part,
                          np.tile(s.occ, len(shifts)) if s.occ is not None else None, s.periodic, operations,
                          [s.name(i) for i in range(n)] * len(shifts))


@dataclass
class Contact:
    kind: str
    i: int
    j: int
    distance: float
    angle: float | None = None
    donor: int | None = None
    ring: list[int] | None = None
    network: int = 0


def _angle(a, b, c):
    u, v = a - b, c - b
    denom = np.linalg.norm(u) * np.linalg.norm(v)
    return float(np.degrees(np.arccos(np.clip(u @ v / denom, -1, 1)))) if denom else 0.


def analyze(s):
    """Intermolekulare Kontakte und über H-Brücken verbundene Molekülgruppen."""
    from scipy.spatial import cKDTree

    xyz, el = s.xyz, s.elements
    parts = core._components(len(el), s.bonds)
    mol = np.empty(len(el), int)
    for k, ids in enumerate(parts):
        mol[ids] = k
    if len(parts) < 2:
        return [], []
    adj = [[] for _ in el]
    for i, j in s.bonds:
        adj[i].append(j)
        adj[j].append(i)
    tree = cKDTree(xyz)
    hits = []
    bridges = []
    radii = np.array([core.VDW.get(e, 0.) for e in el])
    pairs = tree.query_pairs(2 * max(core.VDW.values()), output_type="ndarray")
    i, j = pairs.T
    pairs = pairs[(mol[i] != mol[j]) & ((s.part[i] == 0) | (s.part[j] == 0) | (s.part[i] == s.part[j]))]
    for i, j in pairs:
        d = float(np.linalg.norm(xyz[i] - xyz[j]))
        short = radii[i] and radii[j] and d <= radii[i] + radii[j]
        for x, a in ((i, j), (j, i)):
            if len(adj[x]) != 1 or el[a] not in core.HB_ELEMENTS:
                continue
            donor = adj[x][0]
            if el[x] == "H" and el[donor] in core.HB_ELEMENTS:
                if np.linalg.norm(xyz[donor] - xyz[a]) > 3.2:
                    continue
                angle = _angle(xyz[donor], xyz[x], xyz[a])
                if angle >= 120:
                    hit = Contact("H-Brücke", x, a, d, angle, donor)
                    hits.append(hit)
                    bridges.append(hit)
                    break
            if short and el[x] in ("Cl", "Br", "I") and el[donor] == "C" and el[a] in ("N", "O", "S"):
                angle = _angle(xyz[donor], xyz[x], xyz[a])
                if angle >= 150:
                    hits.append(Contact("Halogenbrücke", x, a, d, angle, donor))
                    break
        else:
            if short:
                hits.append(Contact("Kurzkontakt", i, j, d))

    for ids, plane in rings.find(s):
        if len(ids) < 5 or plane.rms > 0.1 or not any(el[i] == "C" for i in ids):
            continue
        for h in tree.query_ball_point(plane.center, 3.2):
            if el[h] != "H" or len(adj[h]) != 1 or mol[h] == mol[ids[0]]:
                continue
            c = adj[h][0]
            if el[c] != "C" or len({s.part[i] for i in [c, h, *ids] if s.part[i]}) > 1:
                continue
            v = xyz[h] - plane.center
            offset = np.linalg.norm(v - (v @ plane.normal) * plane.normal)
            angle = _angle(xyz[c], xyz[h], plane.center)
            if angle >= 120 and offset <= 1.5:
                hits.append(Contact("C–H···π", h, ids[0], float(np.linalg.norm(v)), angle, c, ids))

    groups = core._components(len(parts), [(mol[h.i], mol[h.j]) for h in bridges])
    networks = [g for g in groups if len(g) > 1]
    by_mol = {m: k for k, g in enumerate(networks, 1) for m in g}
    for h in bridges:
        h.network = by_mol[mol[h.i]]
    return sorted(hits, key=lambda x: (x.kind, x.distance, x.i, x.j)), networks
