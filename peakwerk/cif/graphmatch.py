"""Elementgefärbte Graphzuordnung für den Strukturvergleich, ohne GUI."""
from collections import Counter
from dataclasses import dataclass
from time import perf_counter
import numpy as np


@dataclass
class MatchResult:
    pairs: list[tuple[int, int]]
    exact: bool
    n_unmatched_a: int
    n_unmatched_b: int
    ambiguous: bool
    timed_out: bool
    n_automorphic_choices: int  # Zahl der gefundenen gleich großen Zuordnungen


def _prepare(elements, graph, xyz, skip_h):
    if not len(elements) or len(elements) != len(graph):
        raise ValueError("Elemente und Nachbarlisten müssen gleich lang und nicht leer sein.")
    n = len(elements)
    neighbors = [set(row) for row in graph]
    for i, row in enumerate(neighbors):
        if any(not isinstance(j, (int, np.integer)) or not 0 <= j < n or j == i for j in row):
            raise ValueError("Ungültiger Nachbarindex im Bindungsgraphen.")
        if any(i not in neighbors[j] for j in row):
            raise ValueError("Bindungsgraph muss ungerichtet sein.")
    colors = [str(element).casefold() for element in elements]
    ids = [i for i, e in enumerate(colors) if not skip_h or e not in ("h", "d")]
    allowed = set(ids)
    neighbors = {i: neighbors[i] & allowed for i in ids}
    if xyz is not None:
        xyz = np.asarray(xyz, dtype=float)
        if xyz.shape != (n, 3) or not np.isfinite(xyz).all():
            raise ValueError("Atomkoordinaten müssen endlich sein und zu den Elementen passen.")
    return ids, colors, neighbors, xyz


def _refine(ids_a, colors_a, ga, ids_b, colors_b, gb, expired):
    """Gemeinsame WL-Farbverfeinerung, damit Farbnummern beider Graphen vergleichbar bleiben."""
    ca = {i: colors_a[i] for i in ids_a}
    cb = {j: colors_b[j] for j in ids_b}
    while not expired():
        classes = {}
        def refine(old, graph):
            result = {}
            for i, c in old.items():
                signature = (c, tuple(sorted(old[j] for j in graph[i])))
                result[i] = classes.setdefault(signature, len(classes))
            return result
        new_a, new_b = refine(ca, ga), refine(cb, gb)
        n_old = len(set(ca.values()) | set(cb.values()))
        ca, cb = new_a, new_b
        if len(classes) == n_old:
            break
    return ca, cb


def match(elements_a, graph_a, elements_b, graph_b, xyz_a=None, xyz_b=None, *,
          skip_h=True, time_limit=2.0, allow_inversion=False):
    """Vollständiger Isomorphismus oder größtes gefundenes verbundenes induziertes Teilgerüst.

    Indizes beziehen sich auch bei ausgeblendeten H/D auf die ursprünglichen Arrays.
    Die Zeitgrenze gilt gemeinsam für Farbverfeinerung, Voll- und Teilsuche.
    """
    start = perf_counter()
    if not np.isfinite(time_limit) or time_limit < 0:
        raise ValueError("Zeitlimit muss endlich und nicht negativ sein.")
    ia, ea, ga, xa = _prepare(elements_a, graph_a, xyz_a, skip_h)
    ib, eb, gb, xb = _prepare(elements_b, graph_b, xyz_b, skip_h)
    if (xa is None) != (xb is None):
        raise ValueError("Koordinaten beider Strukturen oder keine Koordinaten angeben.")
    deadline = start + time_limit
    timed_out = False
    best = []
    best_score = float("inf")
    choices = 0
    seen = set()
    mapping = {}
    used = set()
    has_xyz = xa is not None
    da = db = None
    invariants_a = invariants_b = None
    if has_xyz and not (perf_counter() >= deadline):
        da = np.linalg.norm(xa[:, None] - xa[None, :], axis=2)
        db = np.linalg.norm(xb[:, None] - xb[None, :], axis=2)
        if len(ia) == len(ib):
            invariants_a = {i: np.sort(da[i,ia]) for i in ia}
            invariants_b = {j: np.sort(db[j,ib]) for j in ib}

    def expired():
        nonlocal timed_out
        if perf_counter() >= deadline:
            timed_out = True
        return timed_out

    def rmsd(pairs):
        if not has_xyz or len(pairs) <= 1:
            return 0.
        i, j = zip(*pairs)
        if len(pairs) == 2:
            return abs(da[i] - db[j]) / 2
        from .superpose import kabsch
        return kabsch(xa[list(i)], xb[list(j)], allow_inversion=allow_inversion).rmsd

    def consider():
        nonlocal best, best_score, choices
        size = len(mapping)
        if not size or size < len(best):
            return
        pairs = sorted(mapping.items())
        key = tuple(pairs)
        if size > len(best):
            seen.clear()
            best, best_score, choices = pairs, rmsd(pairs), 1
            seen.add(key)
        elif key not in seen:
            seen.add(key)
            choices += 1
            score = rmsd(pairs)
            if score < best_score - 1e-12 or (abs(score-best_score) <= 1e-12 and pairs < best):
                best, best_score = pairs, score

    def compatible(i, j):
        return all((k in ga[i]) == (v in gb[j]) for k, v in mapping.items())

    def ordered(i, candidates):
        if not has_xyz:
            return sorted(candidates)
        # Distanzinvariante Reihenfolge: geometrisch aussichtsreiche Symmetrieabbildungen zuerst prüfen.
        def score(j):
            local = sum((da[i,k]-db[j,v])**2 for k,v in mapping.items())
            global_error = np.sum((invariants_a[i]-invariants_b[j])**2) if invariants_a is not None else 0.
            return local, global_error, j
        return sorted(candidates, key=score)

    def add(i,j):
        mapping[i] = j
        used.add(j)

    def remove(i,j):
        del mapping[i]
        used.remove(j)

    # Vollständige Isomorphie: WL-Farbklassen und VF2-artige Konsistenz gegen bereits zugeordnete Knoten.
    ca, cb = _refine(ia, ea, ga, ib, eb, gb, expired)
    if not timed_out and len(ia) == len(ib) and Counter(ca.values()) == Counter(cb.values()):
        candidates = {i: [j for j in ib if cb[j] == ca[i]] for i in ia}
        def exact_search(remaining, connected=True):
            if expired():
                return
            if connected or not remaining:
                consider()
            if not remaining:
                return
            # Ohne Koordinaten ist die erste vollständige Zuordnung lexikographisch minimal.
            if has_xyz:
                frontier = [i for i in remaining if ga[i] & mapping.keys()] or remaining
                i = min(frontier, key=lambda k: (sum(j not in used for j in candidates[k]), -len(ga[k]), k))
            else:
                i = min(remaining)
            rest = [k for k in remaining if k != i]
            linked = connected and (not mapping or bool(ga[i] & mapping.keys()))
            for j in ordered(i, [j for j in candidates[i] if j not in used and compatible(i,j)]):
                if expired():
                    break
                add(i,j)
                exact_search(rest, linked)
                remove(i,j)
        exact_search(ia)

    # Teilisomorphie: jedes verbundene Teilgerüst wächst von seinem kleinsten A-Index aus.
    # shortcut: exponentielle Suche hat ein Zeitlimit; für sehr große Unterschiede bei Bedarf spezialisierte MCS-Grenzen nachrüsten.
    if not timed_out and not (len(best) == len(ia) == len(ib)):
        by_element = {e: [j for j in ib if eb[j] == e] for e in set(eb[j] for j in ib)}
        def partial_search(remaining):
            if expired():
                return
            consider()
            if len(mapping) + min(len(remaining), len(ib)-len(used)) < len(best):
                return
            frontier = [i for i in remaining if ga[i] & mapping.keys()]
            if not frontier:
                return
            options = {i: [j for j in by_element.get(ea[i], []) if j not in used and compatible(i,j)] for i in frontier}
            i = min(frontier, key=lambda k: (len(options[k]), -len(ga[k]), k))
            rest = remaining - {i}
            for j in ordered(i, options[i]):
                if expired():
                    return
                add(i,j)
                partial_search(rest)
                remove(i,j)
            # Ein fehlender Substituent darf ausgelassen werden, ohne das gefundene Gerüst zu verwerfen.
            partial_search(rest)
        for i in ia:
            if expired():
                break
            remaining = {k for k in ia if k > i}
            if 1 + min(len(remaining),len(ib)-1) < len(best):
                break
            for j in sorted(by_element.get(ea[i], []), key=lambda k: (abs(len(ga[i])-len(gb[k])), k)):
                if expired():
                    break
                add(i,j)
                partial_search(remaining)
                remove(i,j)
    exact = len(best) == len(ia) == len(ib)
    return MatchResult(best, exact, len(ia)-len(best), len(ib)-len(best), choices > 1, timed_out, choices)
