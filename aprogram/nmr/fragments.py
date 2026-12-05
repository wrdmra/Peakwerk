"""Fragmente aus 1H-Multipletts: Kopplungspartner (n+1-Regel) und typische Verschiebungen/H-Zahlen.

Hinweise, keine Beweise. Eingabe: Liste von ``core.Multiplet`` (z. B. aus ``core.auto_analyse``),
Ausgabe: ``Fragment`` mit den Indizes der beteiligten Multipletts.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .core import _SPINS, Multiplet, Spectrum, fwhm

J_TOL = 0.4  # Hz: Kopplungspartner haben die gleiche Kopplung


@dataclass
class Fragment:
    name: str
    mult_indices: tuple[int, ...]
    evidence: str


def _n(m: Multiplet) -> int | None:
    """H-Zahl auf ganze Zahl gerundet; None bei krummen Werten."""
    return round(m.nh) if m.nh is not None and abs(m.nh - round(m.nh)) < 0.35 else None


def _j(m: Multiplet) -> float | None:
    return m.js[0] if len(m.js) == 1 else None  # nur einfache Muster (d, t, q, sept …)


def _neighbours(m: Multiplet) -> int | None:
    """Zahl der Nachbar-H aus dem Muster (n+1-Regel); nur d, t, q, p, sext, sept …"""
    return _SPINS.get(m.kind) if _j(m) is not None else None


def _coupled(a: Multiplet, b: Multiplet, tol: float = J_TOL) -> bool:
    ja, jb = _j(a), _j(b)
    return ja is not None and jb is not None and abs(ja - jb) <= tol and \
        _neighbours(a) == _n(b) and _neighbours(b) == _n(a)


_PAIRS = {(2, 3): "Ethyl", (1, 6): "Isopropyl", (1, 3): "CH3–CH"}  # (H des einen, H des anderen), sortiert


BROAD_HZ = 10.0  # Halbwertsbreite, ab der ein Signal als breit (austauschbar) gilt


def _broad(m: Multiplet, spec: Spectrum | None) -> bool:
    """Breites Signal (OH/NH/COOH): mit Spektrum über die Halbwertsbreite der höchsten Linie, sonst nur ein
    Singulett über ≥ 0,12 ppm. Die Bereichsbreite eines „m“ spiegelt Kopplungen, nicht die Linienbreite."""
    if m.kind not in ("s", "m"):
        return False
    if spec is not None:
        sl = spec.window(m.lo, m.hi)
        top = float(spec.ppm[sl][int(np.argmax(spec.real[sl]))])
        w = fwhm(spec, top)
        return bool(np.isfinite(w) and w >= BROAD_HZ)
    return m.kind == "s" and m.hi - m.lo >= 0.12


def find_fragments(mults: list[Multiplet], spec: Spectrum | None = None) -> list[Fragment]:
    """Fragmente aus den Multipletts; mit ``spec`` wird „breit“ über die echte Linienbreite bestimmt."""
    out: list[Fragment] = []
    idx = range(len(mults))

    # Paare nach der n+1-Regel
    for i in idx:
        for k in idx:
            if i >= k or not _coupled(mults[i], mults[k]):
                continue
            name = _PAIRS.get(tuple(sorted((_n(mults[i]), _n(mults[k])))))  # type: ignore[arg-type]
            if name:
                a, b = mults[i], mults[k]
                out.append(Fragment(name, (i, k), f"{a.kind} {_n(a)}H {a.center:.2f} ↔ {b.kind} {_n(b)}H {b.center:.2f}, "
                                                  f"J = {_j(a):.1f}/{_j(b):.1f} Hz"))

    # Isobutyl: d 6H – m 1H – d 2H. Das m hat keine J, deshalb sind die zwei d etwas großzügiger verglichen.
    for i in idx:
        for k in idx:
            a, b = mults[i], mults[k]
            if a.kind == b.kind == "d" and _n(a) == 6 and _n(b) == 2 and abs(_j(a) - _j(b)) <= 1.0:
                for h, m in enumerate(mults):
                    if m.kind == "m" and _n(m) == 1 and 1.4 <= m.center <= 2.4:
                        out.append(Fragment("Isobutyl", (i, h, k), f"d 6H {a.center:.2f} – m 1H {m.center:.2f} – "
                                                                     f"d 2H {b.center:.2f}, J = {_j(a):.1f}/{_j(b):.1f} Hz"))
                        break

    # para-disubstituierter Aromat: zwei d 2H mit gleichem J 7.5–9
    for i in idx:
        for k in idx:
            a, b = mults[i], mults[k]
            if i < k and a.kind == b.kind == "d" and _n(a) == _n(b) == 2 and _coupled_j(a, b) \
                    and 7.5 <= _j(a) <= 9.0 and 6.0 <= a.center <= 8.5 and 6.0 <= b.center <= 8.5:
                out.append(Fragment("para-disubstituierter Aromat", (i, k),
                                    f"2 × d 2H {a.center:.2f}/{b.center:.2f}, J = {_j(a):.1f} Hz"))

    # Einzelsignale
    for i, m in enumerate(mults):
        n, c, j = _n(m), m.center, m.js
        breit = _broad(m, spec)
        rules = [
            ("tert-Butyl", m.kind == "s" and n == 9 and 0.9 <= c <= 1.5),
            ("OCH3", m.kind == "s" and n == 3 and 3.3 <= c <= 4.0),
            ("Acetyl/Ar-CH3", m.kind == "s" and n == 3 and 2.0 <= c <= 2.7),
            ("Phenyl", n == 5 and 7.1 <= c <= 7.5),
            ("Vinyl", m.kind == "dd" and len(j) == 2 and 9 <= j[1] <= 12 and 15 <= j[0] <= 18 and 4.5 <= c <= 7),
            ("Aldehyd", n == 1 and 9.4 <= c <= 10.2 and m.kind != "m"),
            # shortcut: COOH nur nach Lage (> 10 ppm), sonst OH/NH; Phenol-OH oder Amid-NH über 10 ppm gilt als COOH
            ("COOH", breit and n == 1 and c > 10),
            ("OH/NH (breit)", breit and n is not None and 1 <= n <= 2 and 0.5 <= c <= 10),
        ]
        out += [Fragment(name, (i,), f"{m.kind} {n}H bei {c:.2f} ppm") for name, ok in rules if ok]
    return out


def _coupled_j(a: Multiplet, b: Multiplet) -> bool:
    return abs(_j(a) - _j(b)) <= J_TOL
