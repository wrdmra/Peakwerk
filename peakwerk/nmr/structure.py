"""Strukturabgleich: gemessene 1H-Multipletts bzw. 13C-Peaks werden den Umgebungen einer SMILES-Struktur
zugeordnet (``scipy.optimize.linear_sum_assignment``). Hinweise, keine Beweise.

shortcut: Verschiebungsbereiche sind grobe Regeln (``chem.py``), ein Multiplett über mehrere Umgebungen
(überlagerte Signale) wird nur einer Umgebung zugeordnet; mit Inkrementen/Datenbank verfeinern, wenn nötig.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from ..i18n import tr
from .. import chem
from .core import _SPINS, Multiplet

BIG = 1e6


@dataclass
class Row:
    env: chem.Env
    ppm: float | None = None  # gemessen
    nh: float | None = None
    ok: bool | None = None  # None: nicht gefunden, aber austauschbar (nicht erwartet sichtbar)
    note: str = ""  # Widerspruch oder Vorbehalt
    info: str = ""  # Befund zur Aufspaltung höherer Ordnung (``hoeher``), kein Widerspruch
    unjudged: bool = False  # Aufspaltung nicht beurteilt


@dataclass
class Result:
    nucleus: str
    rows: list[Row]
    extra: list[float]  # nicht zugeordnete Signale (ppm)
    h_expected: int = 0  # alle H der Struktur
    h_visible: int = 0  # ohne austauschbare
    h_measured: float = 0.0

    def summary(self) -> str:
        found = sum(r.ppm is not None for r in self.rows)
        if self.nucleus == "13C":
            return tr("{f} von {n} Umgebungen gefunden, {x} Signal(e) übrig").format(f=found, n=len(self.rows), x=len(self.extra))
        return tr("{f} von {n} Umgebungen gefunden, {x} Signal(e) übrig; H gemessen {m}, erwartet {v} sichtbar + {a} "
                  "austauschbar = {e}").format(f=found, n=len(self.rows), x=len(self.extra), m=f"{self.h_measured:.1f}",
                                               v=self.h_visible, a=self.h_expected - self.h_visible, e=self.h_expected)


def _assign(envs: list[chem.Env], pos: list[float], cost) -> list[tuple[int, int]]:
    """(Umgebung, Signal)-Paare mit minimalen Kosten; Paare mit Kosten ≥ BIG verfallen."""
    from scipy.optimize import linear_sum_assignment
    if not envs or not pos:
        return []
    c = np.array([[cost(e, k) for k in range(len(pos))] for e in envs])
    return [(i, k) for i, k in zip(*linear_sum_assignment(c)) if c[i, k] < BIG]


def _dist(e: chem.Env, x: float) -> float:
    return max(e.lo - x, x - e.hi, 0.0)


def match_h(mol: chem.Mol, mults: list[Multiplet], spec=None, later=None) -> Result:
    """``spec``: gemessenes Spektrum; damit werden Aufspaltungen höherer Ordnung per Simulation beurteilt
    (``later`` wie in ``hoeher.judge``)."""
    envs = chem.environments(mol, "1H")
    # Ohne Kalibrierung nur Verhältnisse zur Zuordnung nutzen, keine H-Zahlen als Messung ausgeben.
    visible = [e for e in envs if not e.exchangeable]
    scale = None
    if (len(mults) == len(visible) and mults and
            all(m.nh is None and np.isfinite(m.integral) and m.integral > 0 for m in mults)):
        scale = sum(e.n for e in visible) / sum(m.integral for m in mults)

    def cost(e: chem.Env, k: int) -> float:
        m = mults[k]
        d = _dist(e, m.center)
        if d > 1.0 or e.exchangeable and m.kind != "s" and m.kind != "m":
            return BIG
        c = d + 0.1 * abs(m.center - (e.lo + e.hi) / 2)
        if m.nh is not None:
            c += 0.6 * abs(m.nh - e.n)
        elif scale is not None and not e.exchangeable:
            c += 0.6 * abs(m.integral * scale - e.n)
        return c + (0.3 if _split_note(e, m) else 0)

    rows = [Row(e) for e in envs]
    used = set()
    assigned: dict[int, Multiplet] = {}
    for i, k in _assign(envs, [m.center for m in mults], cost):
        m, e = mults[k], envs[i]
        used.add(k)
        assigned[i] = m
        h_ok = m.nh is None or abs(m.nh - e.n) <= 0.6
        rows[i] = Row(e, m.center, m.nh, h_ok, _split_note(e, m) + ("" if h_ok else f" H {m.nh:.1f} statt {e.n}"))
    if spec is not None and assigned:
        from . import hoeher

        found = hoeher.judge(mol, [(e.atoms, assigned.get(i)) for i, e in enumerate(envs)], spec, later)
        for i, r in enumerate(rows):
            v = found.get(r.env.atoms)
            if v is None or i not in assigned:
                continue
            old = _split_note(r.env, assigned[i])  # die Regel 1. Ordnung gilt hier nicht
            r.note = r.note.removeprefix(old)
            if v.kind == "weicht":
                r.note = v.text + r.note
            else:
                r.info, r.unjudged = v.text, v.kind == "offen"
    for r in rows:
        if r.ppm is None and r.env.exchangeable:
            r.note = tr("austauschbar, evtl. nicht sichtbar")
    a = mol.atoms
    return Result("1H", rows, [m.center for k, m in enumerate(mults) if k not in used], sum(x.h for x in a),
                  sum(x.h for x in a if x.el == "C"), sum(m.nh or 0 for m in mults))


def _split_note(e: chem.Env, m: Multiplet) -> str:
    """Hinweis, wenn die gemessene Aufspaltung nicht zur Zahl der Nachbar-H passt (nur einfache Muster)."""
    if e.nb is None or m.kind == "m" or e.nb > 6:
        return ""
    got = _SPINS.get(m.kind, 0 if m.kind == "s" else None)
    return "" if got is None or got == e.nb else f"{m.kind} statt {e.nb} Nachbar-H"


def match_c(mol: chem.Mol, ppms: list[float]) -> Result:
    envs = chem.environments(mol, "13C")
    rows = [Row(e) for e in envs]
    used = set()
    for i, k in _assign(envs, ppms, lambda e, k: BIG if _dist(e, ppms[k]) > 15 else _dist(e, ppms[k]) / 15 +
                        0.01 * abs(ppms[k] - (e.lo + e.hi) / 2) / 15):
        rows[i] = Row(envs[i], ppms[k], None, True)
        used.add(k)
    return Result("13C", rows, [x for k, x in enumerate(ppms) if k not in used])
