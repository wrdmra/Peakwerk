"""Zwei Kristallstrukturen überlagern: Kabsch-Verfahren, Atomzuordnung und RMSD (Å)."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class Superposition:
    """Ergebnis von ``kabsch``: ``P @ rotation.T + translation`` liegt bestmöglich auf ``Q``."""
    rmsd: float  # gewichtet: sqrt(Σ w·d² / Σ w)
    rotation: np.ndarray  # (3, 3); eigentliche Drehung (det = +1), bei ``inverted`` det = −1
    translation: np.ndarray  # (3,)
    inverted: bool = False  # True: Spiegelung (Inversion) war nötig


@dataclass
class Comparison:
    """Ergebnis von ``compare``."""
    rmsd: float
    pairs: list[tuple[int, int]]  # (Index in a, Index in b)
    deviations: np.ndarray  # Abstand je Paar nach der Überlagerung, Å
    inverted: bool
    rotation: np.ndarray
    translation: np.ndarray
    unmatched_a: int = 0
    unmatched_b: int = 0
    ambiguous: bool = False


def kabsch(P: np.ndarray, Q: np.ndarray, weights: np.ndarray | None = None,
           allow_inversion: bool = False) -> Superposition:
    """Beste Überlagerung von P auf Q (beide (n, 3), n ≥ 3) nach Kabsch (SVD), optional mit Gewichten je Punkt.
    ``allow_inversion``: zusätzlich die Spiegelung von P prüfen und die bessere nehmen (Enantiomer/Inversionszentrum);
    dann ist ``inverted`` True und ``rotation`` hat det = −1. Falsche Formen, n < 3 oder negative Gewichte: ``ValueError``."""
    P = np.asarray(P, dtype=float)
    Q = np.asarray(Q, dtype=float)
    if P.shape != Q.shape or P.ndim != 2 or P.shape[1] != 3:
        raise ValueError("Formen müssen gleich und (n, 3) sein")
    if len(P) < 3:
        raise ValueError("Mindestens drei Punkte nötig")

    if weights is None:
        w = np.ones(len(P), dtype=float)
    else:
        w = np.asarray(weights, dtype=float)
        if w.shape != (len(P),):
            raise ValueError("Gewichte passen nicht zu den Punkten")
        if np.any(w < 0):
            raise ValueError("Gewichte dürfen nicht negativ sein")
    weight_sum = np.sum(w)
    if weight_sum == 0:
        raise ValueError("Gewichtssumme ist null")

    def fit(points: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
        cP = np.sum(points * w[:, None], axis=0) / weight_sum
        cQ = np.sum(Q * w[:, None], axis=0) / weight_sum
        centered_P = points - cP
        centered_Q = Q - cQ
        H = centered_P.T @ (w[:, None] * centered_Q)
        U, _, Vt = np.linalg.svd(H)
        V = Vt.T
        d = np.sign(np.linalg.det(V @ U.T))
        R = V @ np.diag([1.0, 1.0, d]) @ U.T
        t = cQ - R @ cP
        residuals = points @ R.T + t - Q
        rmsd = float(np.sqrt(np.sum(w * np.sum(residuals * residuals, axis=1)) / weight_sum))
        return rmsd, R, t

    rmsd, rotation, translation = fit(P)
    inverted = False
    if allow_inversion:
        inverse_rmsd, inverse_rotation, inverse_translation = fit(-P)
        if inverse_rmsd < rmsd:
            rmsd = inverse_rmsd
            rotation = inverse_rotation @ -np.eye(3)
            translation = inverse_translation
            inverted = True
    return Superposition(rmsd, rotation, translation, inverted)


def match_atoms(labels_a: list[str], elements_a: list[str], labels_b: list[str], elements_b: list[str],
                by: str = "label", skip_h: bool = True, *, xyz_a=None, xyz_b=None) -> list[tuple[int, int]]:
    """Atompaare (i in a, j in b). ``by="label"``: gleiche Bezeichnung (Groß-/Kleinschreibung egal) und gleiches Element;
    ``by="element"``: je Element der Reihe nach (das k-te C in a mit dem k-ten C in b, überzählige entfallen).
    ``by="graph"``: Nachbarschaft und Elementfolge (xyz_a, xyz_b erforderlich).
    ``skip_h``: H und D auslassen. Ergebnis nach Index in a sortiert. Unbekanntes ``by``: ``ValueError``."""
    if by not in ("label", "element", "graph"):
        raise ValueError("Unbekannte Zuordnung")
    if len(labels_a) != len(elements_a) or len(labels_b) != len(elements_b):
        raise ValueError("Bezeichnungen und Elemente passen nicht")

    if by == "graph":
        return _graph_match(elements_a, elements_b, xyz_a, xyz_b, skip_h)[0]
    excluded = {"H", "D"} if skip_h else set()
    pairs: list[tuple[int, int]] = []
    if by == "label":
        indices_b: dict[tuple[str, str], list[int]] = {}
        for j, (label, element) in enumerate(zip(labels_b, elements_b)):
            normalized_element = element.casefold()
            if normalized_element.upper() in excluded:
                continue
            key = (label.casefold(), normalized_element)
            indices_b.setdefault(key, []).append(j)
        used_b: set[int] = set()
        for i, (label, element) in enumerate(zip(labels_a, elements_a)):
            normalized_element = element.casefold()
            if normalized_element.upper() in excluded:
                continue
            key = (label.casefold(), normalized_element)
            for j in indices_b.get(key, []):
                if j not in used_b:
                    pairs.append((i, j))
                    used_b.add(j)
                    break
    else:
        indices_a: dict[str, list[int]] = {}
        indices_b = {}
        for i, element in enumerate(elements_a):
            normalized = element.casefold()
            if normalized.upper() not in excluded:
                indices_a.setdefault(normalized, []).append(i)
        for j, element in enumerate(elements_b):
            normalized = element.casefold()
            if normalized.upper() not in excluded:
                indices_b.setdefault(normalized, []).append(j)
        for element, atoms_a in indices_a.items():
            pairs.extend(zip(atoms_a, indices_b.get(element, [])))
    return sorted(pairs)


def _neighbors(elements, xyz):
    from . import core
    if xyz is None:
        raise ValueError("Atomkoordinaten für Gerüstzuordnung erforderlich.")
    xyz = np.asarray(xyz, float)
    if xyz.shape != (len(elements), 3):
        raise ValueError("Atomkoordinaten passen nicht zu den Elementen.")
    graph = [set() for _ in elements]
    for i, j in core._bond_list(elements, xyz, np.zeros(len(elements), dtype=int)):
        graph[i].add(j)
        graph[j].add(i)
    return graph


def _graph_match(ea, eb, xa, xb, skip_h):
    # shortcut: lokale Nachbarschaften und greedy Zuordnung, keine kanonische Isomorphie für symmetrische Ringe.
    ga, gb = _neighbors(ea, xa), _neighbors(eb, xb)
    def signature(elements, graph, i):
        return tuple(sorted(elements[j].casefold() for j in graph[i]))
    sa = [signature(ea, ga, i) for i in range(len(ea))]
    sb = [signature(eb, gb, j) for j in range(len(eb))]
    excluded = {"H", "D"} if skip_h else set()
    eligible = [i for i, e in enumerate(ea) if e.upper() not in excluded]
    available = {j for j, e in enumerate(eb) if e.upper() not in excluded}
    order = sorted(eligible, key=lambda i: (sum(ea[i].casefold() == eb[j].casefold() and sa[i] == sb[j] for j in available), -len(ga[i]), i))
    mapping = {}
    ambiguous = False
    for i in order:
        candidates = [j for j in available if ea[i].casefold() == eb[j].casefold()]
        if not candidates:
            continue
        def score(j):
            consistency = sum((k in ga[i]) != (m in gb[j]) for k, m in mapping.items())
            return consistency, sa[i] != sb[j], abs(len(ga[i])-len(gb[j]))
        best = min(score(j) for j in candidates)
        tied = [j for j in candidates if score(j) == best]
        ambiguous |= len(tied) > 1
        j = min(tied)
        mapping[i] = j
        available.remove(j)
    return sorted(mapping.items()), ambiguous


def compare(a, b, by: str = "label", skip_h: bool = True, allow_inversion: bool = True, pairs=None) -> Comparison:
    """Atompaare zuordnen oder explizit vorgeben, RMSD und Transformation bestimmen."""
    ambiguous = False
    if pairs is None:
        if by == "graph":
            pairs, ambiguous = _graph_match(a.elements, b.elements, a.xyz, b.xyz, skip_h)
        else:
            pairs = match_atoms(a.labels, a.elements, b.labels, b.elements, by=by, skip_h=skip_h)
            def keys(structure):
                return [(label.casefold() if by == "label" else "", element.casefold())
                        for label, element in zip(structure.labels, structure.elements)
                        if not skip_h or element.upper() not in {"H", "D"}]
            ka, kb = keys(a), keys(b)
            ambiguous = len(ka) != len(set(ka)) or len(kb) != len(set(kb))
    else:
        pairs = list(pairs)
        if len(set(i for i, _ in pairs)) != len(pairs) or len(set(j for _, j in pairs)) != len(pairs):
            raise ValueError("Jedes Atom darf nur einmal zugeordnet werden.")
        for i, j in pairs:
            if (not (0 <= i < len(a.labels) and 0 <= j < len(b.labels))
                    or a.elements[i].casefold() != b.elements[j].casefold()
                    or (skip_h and a.elements[i].upper() in {"H", "D"})):
                raise ValueError("Atompaare müssen gültig sein und dasselbe Element enthalten.")
    if len(pairs) < 3:
        raise ValueError("Weniger als drei Atompaare")
    indices_a, indices_b = zip(*pairs)
    xyz_a = np.asarray(a.xyz, dtype=float)[list(indices_a)]
    xyz_b = np.asarray(b.xyz, dtype=float)[list(indices_b)]
    result = kabsch(xyz_a, xyz_b, allow_inversion=allow_inversion)
    aligned_a = xyz_a @ result.rotation.T + result.translation
    deviations = np.linalg.norm(aligned_a - xyz_b, axis=1)
    excluded = {"H", "D"} if skip_h else set()
    return Comparison(result.rmsd, pairs, deviations, result.inverted, result.rotation, result.translation,
                      sum(e.upper() not in excluded for e in a.elements)-len(pairs),
                      sum(e.upper() not in excluded for e in b.elements)-len(pairs), ambiguous)


def refinement_differences(a, b, esd_a, esd_b, pairs, limit=10):
    """Gemeinsame Bindungen/Winkel, separat nach absoluter Abweichung sortiert."""
    from . import core
    from itertools import combinations
    import math
    import re
    ga, gb = _neighbors(a.elements, a.xyz), _neighbors(b.elements, b.xyz)
    mapping = dict(pairs)
    rows = {2: [], 3: []}

    def value(xyz, ids):
        x = xyz[list(ids)]
        if len(ids) == 2:
            return float(np.linalg.norm(x[0]-x[1]))
        u, v = x[0]-x[1], x[2]-x[1]
        return float(np.degrees(np.arccos(np.clip(u @ v / (np.linalg.norm(u)*np.linalg.norm(v)), -1, 1))))

    def sigma(raw):
        m = re.fullmatch(r"([-+]?\d+(?:\.\d+)?)(?:\((\d+)\))", raw or "")
        return int(m[2])*10**(-len(m[1].partition(".")[2])) if m else None

    def add(ids):
        js = tuple(mapping[i] for i in ids)
        va, vb = value(a.xyz, ids), value(b.xyz, js)
        la, lb = tuple(a.labels[i] for i in ids), tuple(b.labels[j] for j in js)
        unit_tol = 0.01 if len(ids) == 2 else 0.2
        ea = core.with_esd(esd_a, list(la), va, unit_tol)
        eb = core.with_esd(esd_b, list(lb), vb, unit_tol)
        delta = (core.number(eb) if eb else vb) - (core.number(ea) if ea else va)
        sa, sb = sigma(ea), sigma(eb)
        combined = math.hypot(sa, sb) if sa is not None and sb is not None else 0
        rows[len(ids)].append(("–".join(la), va, vb, delta, delta/combined if combined else None))

    for i in mapping:
        neighbors = sorted(j for j in ga[i] if j in mapping and mapping[j] in gb[mapping[i]])
        for j in neighbors:
            if i < j:
                add((i, j))
        for j, k in combinations(neighbors, 2):
            add((j, i, k))
    return {n: sorted(values, key=lambda r: abs(r[3]), reverse=True)[:limit] for n, values in rows.items()}
