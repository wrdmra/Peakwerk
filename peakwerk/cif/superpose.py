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
                by: str = "label", skip_h: bool = True) -> list[tuple[int, int]]:
    """Atompaare (i in a, j in b). ``by="label"``: gleiche Bezeichnung (Groß-/Kleinschreibung egal) und gleiches Element;
    ``by="element"``: je Element der Reihe nach (das k-te C in a mit dem k-ten C in b, überzählige entfallen).
    ``skip_h``: H und D auslassen. Ergebnis nach Index in a sortiert. Unbekanntes ``by``: ``ValueError``."""
    if by not in ("label", "element"):
        raise ValueError("Unbekannte Zuordnung")
    if len(labels_a) != len(elements_a) or len(labels_b) != len(elements_b):
        raise ValueError("Bezeichnungen und Elemente passen nicht")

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


def compare(a, b, by: str = "label", skip_h: bool = True, allow_inversion: bool = True) -> Comparison:
    """Strukturen a und b (Objekte mit ``labels``, ``elements`` und ``xyz`` wie ``cif.core.Structure``) zuordnen
    (``match_atoms``), mit ``kabsch`` überlagern und RMSD sowie Abstand je Paar liefern. Weniger als 3 Paare: ``ValueError``."""
    pairs = match_atoms(a.labels, a.elements, b.labels, b.elements, by=by, skip_h=skip_h)
    if len(pairs) < 3:
        raise ValueError("Weniger als drei Atompaare")
    indices_a, indices_b = zip(*pairs)
    xyz_a = np.asarray(a.xyz, dtype=float)[list(indices_a)]
    xyz_b = np.asarray(b.xyz, dtype=float)[list(indices_b)]
    result = kabsch(xyz_a, xyz_b, allow_inversion=allow_inversion)
    aligned_a = xyz_a @ result.rotation.T + result.translation
    deviations = np.linalg.norm(aligned_a - xyz_b, axis=1)
    return Comparison(result.rmsd, pairs, deviations, result.inverted)
