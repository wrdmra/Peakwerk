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
    raise NotImplementedError


def match_atoms(labels_a: list[str], elements_a: list[str], labels_b: list[str], elements_b: list[str],
                by: str = "label", skip_h: bool = True) -> list[tuple[int, int]]:
    """Atompaare (i in a, j in b). ``by="label"``: gleiche Bezeichnung (Groß-/Kleinschreibung egal) und gleiches Element;
    ``by="element"``: je Element der Reihe nach (das k-te C in a mit dem k-ten C in b, überzählige entfallen).
    ``skip_h``: H und D auslassen. Ergebnis nach Index in a sortiert. Unbekanntes ``by``: ``ValueError``."""
    raise NotImplementedError


def compare(a, b, by: str = "label", skip_h: bool = True, allow_inversion: bool = True) -> Comparison:
    """Strukturen a und b (Objekte mit ``labels``, ``elements`` und ``xyz`` wie ``cif.core.Structure``) zuordnen
    (``match_atoms``), mit ``kabsch`` überlagern und RMSD sowie Abstand je Paar liefern. Weniger als 3 Paare: ``ValueError``."""
    raise NotImplementedError
