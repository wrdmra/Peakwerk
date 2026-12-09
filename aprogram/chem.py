"""Kleine Chemie-Bausteine ohne Fremdbibliothek: SMILES lesen, Summenformel, DBE, Äquivalenzklassen und
erwartete 1H-/13C-Verschiebungsbereiche je Umgebung. Gemeinsam für NMR (``nmr/structure.py``) und IR.

shortcut: eigener Parser nur für den organischen Teil (B C N O P S F Cl Br I, Ringe, Verzweigungen, aromatische
Kleinbuchstaben), Stereo und Ladungen werden gelesen, aber nicht ausgewertet; RDKit nur, wenn man mehr braucht
(Stereozentren, Tautomere, Hückel-Prüfung) und es im PyInstaller-Build läuft.
"""
from __future__ import annotations

import os
import re
from dataclasses import dataclass, field

_VALENCE = {"B": (3,), "C": (4,), "N": (3, 5), "O": (2,), "P": (3, 5), "S": (2, 4, 6), "F": (1,), "Cl": (1,),
            "Br": (1,), "I": (1,)}
_ATOM = re.compile(r"\[(\d*)([A-Z][a-z]?|[cnops])(@*)(?:H(\d*))?([+-]+\d*)?(?::\d+)?\]|Cl|Br|[BCNOPSFI]|[cnops]|%\d\d|\d|[-=#:/\\().]")
_HALOGEN = {"F": 3.3, "Cl": 2.2, "Br": 1.9, "I": 1.5}


@dataclass
class Atom:
    el: str
    arom: bool = False
    h: int = 0
    explicit_h: int | None = None
    nbrs: list[tuple[int, float]] = field(default_factory=list)  # (Index, Bindungsordnung; aromatisch 1.5)


@dataclass
class Mol:
    atoms: list[Atom]
    classes: list[int] = field(default_factory=list)  # Äquivalenzklasse je Atom


def parse_smiles(smiles: str) -> Mol:
    """SMILES -> Mol (nur Schweratome, H als Zahl je Atom, Klassen gesetzt). ``ValueError`` bei Fehlern."""
    s = smiles.strip()
    if not s or "".join(m.group(0) for m in _ATOM.finditer(s)) != s:
        raise ValueError(f"SMILES nicht lesbar: {smiles!r}")
    atoms: list[Atom] = []
    stack: list[int] = []
    rings: dict[str, tuple[int, float | None]] = {}
    prev, bond = -1, None

    def link(a: int, b: int, order: float | None) -> None:
        o = order or (1.5 if atoms[a].arom and atoms[b].arom else 1.0)
        atoms[a].nbrs.append((b, o))
        atoms[b].nbrs.append((a, o))

    for m in _ATOM.finditer(s):
        t = m.group(0)
        if t in "-=#:":
            bond = {"-": 1.0, "=": 2.0, "#": 3.0, ":": 1.5}[t]
        elif t in "/\\.":
            if t == ".":
                prev = -1
        elif t == "(":
            stack.append(prev)
        elif t == ")":
            prev = stack.pop()
        elif t[0] in "%0123456789":
            if t in rings:
                j, ob = rings.pop(t)
                link(prev, j, bond or ob)
            else:
                rings[t] = (prev, bond)
            bond = None
        else:
            if t[0] == "[":
                sym = m.group(2)
                a = Atom(sym.capitalize(), sym.islower(), explicit_h=int(m.group(4) or 1) if m.group(4) is not None else 0)
            else:
                a = Atom(t.capitalize(), t.islower())
            if a.el not in _VALENCE:
                raise ValueError(f"Element nicht unterstützt: {a.el}")
            atoms.append(a)
            if prev >= 0:
                link(prev, len(atoms) - 1, bond)
            prev, bond = len(atoms) - 1, None
    if rings or stack or not atoms:
        raise ValueError(f"SMILES nicht lesbar (Ring/Klammer offen): {smiles!r}")
    for a in atoms:
        if a.explicit_h is not None:
            a.h = a.explicit_h
        else:
            used = int(sum(o for _, o in a.nbrs))
            a.h = max(0, next((v for v in _VALENCE[a.el] if v >= used), _VALENCE[a.el][-1]) - used)
    return Mol(atoms, _classes(atoms))


def _classes(atoms: list[Atom]) -> list[int]:
    """Morgan-artige Verfeinerung: gleiche Klasse = gleiche Umgebung (topologisch)."""
    key = [(a.el, a.arom, a.h, len(a.nbrs)) for a in atoms]
    cls = _relabel(key)
    while True:
        new = _relabel([(cls[i], tuple(sorted((o, cls[j]) for j, o in a.nbrs))) for i, a in enumerate(atoms)])
        if len(set(new)) == len(set(cls)):
            return cls
        cls = new


def _relabel(keys: list) -> list[int]:
    ids = {k: n for n, k in enumerate(sorted(set(keys), key=repr))}
    return [ids[k] for k in keys]


def formula(mol: Mol) -> str:
    """Summenformel nach Hill (C, H, dann alphabetisch)."""
    n: dict[str, int] = {}
    for a in mol.atoms:
        n[a.el] = n.get(a.el, 0) + 1
        n["H"] = n.get("H", 0) + a.h
    order = ["C", "H"] + sorted(k for k in n if k not in ("C", "H")) if "C" in n else sorted(n)
    return "".join(f"{k}{n[k] if n[k] > 1 else ''}" for k in order if n.get(k))


def count(mol: Mol, el: str) -> int:
    return sum(a.h if el == "H" else a.el == el for a in mol.atoms)


def visible_h(mol: Mol, exchange: bool) -> int:
    """H, die im 1H-Spektrum erscheinen: alle, oder bei ``exchange`` (D2O, CD3OD) nur die nicht an O, N, S
    gebundenen – OH, NH, SH tauschen dort gegen D aus."""
    return sum(a.h for a in mol.atoms if not (exchange and a.el in ("O", "N", "S")))


def dbe(mol: Mol) -> float:
    """Doppelbindungsäquivalente (C + 1 + (N+P)/2 − (H+Halogen)/2)."""
    x = sum(count(mol, e) for e in _HALOGEN)
    return count(mol, "C") + 1 + (count(mol, "N") + count(mol, "P")) / 2 - (count(mol, "H") + x) / 2


# ----------------------------------------------------------------------------- Umgebungen und Bereiche

@dataclass
class Env:
    nucleus: str  # "1H" oder "13C"
    label: str  # z. B. "CH3 an CH"
    n: int  # H-Zahl der Klasse (1H) bzw. Zahl der Atome (13C)
    lo: float
    hi: float
    nb: int | None  # Zahl der Nachbar-H (nur 1H, None = austauschbar)
    exchangeable: bool
    atoms: tuple[int, ...]


def _label(mol: Mol, i: int, nbrs: bool = True) -> str:
    a = mol.atoms[i]
    if a.arom and a.el == "C":
        g = "ArCH" if a.h else "ArC"
    elif a.el == "C" and any(mol.atoms[j].el == "O" and o == 2 for j, o in a.nbrs):
        g = "C=O"
    else:
        g = a.el + (f"H{a.h if a.h > 1 else ''}" if a.h else "")
    if not nbrs:
        return g
    others = sorted({_label(mol, j, False) for j, _ in a.nbrs})
    return f"{g} an {', '.join(others)}" if others else g


def _effects(mol: Mol, i: int) -> list[str]:
    """Einflüsse der Nachbarn auf Atom i: Heteroatom-Symbol, 'Ar', 'C=O', 'C=C', 'C#'."""
    out = []
    for j, _ in mol.atoms[i].nbrs:
        b = mol.atoms[j]
        if b.el != "C":
            out.append(b.el)
        elif b.arom:
            out.append("Ar")
        elif any(mol.atoms[k].el == "O" and o == 2 for k, o in b.nbrs):
            out.append("C=O")
        elif any(o >= 2 for _, o in b.nbrs):
            out.append("C=C")
    return out


def _is_carbonyl(mol: Mol, i: int) -> bool:
    return any(mol.atoms[j].el == "O" and o == 2 for j, o in mol.atoms[i].nbrs)


def _range_h(mol: Mol, i: int) -> tuple[float, float]:
    a = mol.atoms[i]
    hetero_ring = a.arom and any(mol.atoms[j].arom and mol.atoms[j].el != "C" for j, _ in a.nbrs)
    if a.arom:
        return (7.0, 9.2) if hetero_ring else (6.3, 8.4)
    if _is_carbonyl(mol, i):
        return 9.4, 10.2
    if any(o == 3 for _, o in a.nbrs):
        return 1.7, 3.1
    if any(o == 2 for _, o in a.nbrs):
        return 4.5, 7.2
    eff = _effects(mol, i)
    inc = {"O": 2.5, "N": 1.5, "S": 1.2, "Ar": 1.3, "C=O": 1.0, "C=C": 0.8} | _HALOGEN
    mid = {1: 1.0, 2: 1.3}.get(a.h, 1.6) + sum(inc.get(e, 0.5) for e in eff)
    tol = 0.7 + 0.2 * max(len(eff) - 1, 0)
    return mid - tol, mid + tol


def _range_c(mol: Mol, i: int) -> tuple[float, float]:
    a = mol.atoms[i]
    if a.arom:
        return (105, 160) if a.h else (118, 165)
    if _is_carbonyl(mol, i):
        if any(mol.atoms[j].el in "ON" and o == 1 for j, o in a.nbrs):
            return 155, 185  # Säure, Ester, Amid
        return (190, 205) if a.h else (195, 220)
    orders = [o for _, o in a.nbrs]
    if 3 in orders:
        return (112, 125) if any(mol.atoms[j].el == "N" for j, _ in a.nbrs) else (65, 95)
    if 2 in orders:
        return 100, 150
    eff = _effects(mol, i)
    inc = {"O": 40, "N": 28, "S": 18, "F": 65, "Cl": 25, "Br": 12, "I": -10, "Ar": 10, "C=O": 5, "C=C": 5}
    mid = 5 + 9 * sum(mol.atoms[j].el == "C" for j, _ in a.nbrs) + sum(inc.get(e, 0) for e in eff)
    tol = 12 + 3 * len(eff)
    return mid - tol, mid + tol


def _range_xh(mol: Mol, i: int) -> tuple[float, float]:
    """O-H / N-H / S-H (austauschbar, breit)."""
    a = mol.atoms[i]
    carbonyl = any(_is_carbonyl(mol, j) for j, _ in a.nbrs)
    arom = any(mol.atoms[j].arom for j, _ in a.nbrs)
    if a.el == "O":
        return (9.0, 13.5) if carbonyl else (4.0, 8.0) if arom else (0.5, 5.5)
    if a.el == "N":
        return (5.0, 9.5) if carbonyl or a.arom else (0.5, 5.0)
    return 1.0, 4.0


def environments(mol: Mol, nucleus: str) -> list[Env]:
    """Je Äquivalenzklasse eine Umgebung. 1H: C-H-Klassen und austauschbare X-H; 13C: alle C-Klassen."""
    groups: dict[int, list[int]] = {}
    for i, a in enumerate(mol.atoms):
        if (a.el == "C") if nucleus == "13C" else a.h > 0:
            groups.setdefault(mol.classes[i], []).append(i)
    out = []
    for idx in groups.values():
        i, a = idx[0], mol.atoms[idx[0]]
        if nucleus == "13C":
            lo, hi = _range_c(mol, i)
            out.append(Env("13C", _label(mol, i), len(idx), lo, hi, None, False, tuple(idx)))
        elif a.el == "C":
            lo, hi = _range_h(mol, i)
            nb = sum(mol.atoms[j].h for j, _ in a.nbrs if mol.atoms[j].el == "C" and mol.classes[j] != mol.classes[i])
            out.append(Env("1H", _label(mol, i), a.h * len(idx), lo, hi, nb, False, tuple(idx)))
        else:
            lo, hi = _range_xh(mol, i)
            out.append(Env("1H", _label(mol, i), a.h * len(idx), lo, hi, None, True, tuple(idx)))
    return sorted(out, key=lambda e: -(e.lo + e.hi))


# Rust-Port aus rust/chem-rs (alle aufgezeichneten Fälle gleich, ADR-006); ohne Build gelten die Fassungen oben.
try:  # APROGRAM_PYTHON_ONLY=1: nur Python, z. B. zum Aufzeichnen des Originals für rust-anything
    import chem_rs as _rs
except ImportError:
    _rs = None
if _rs is not None and not os.environ.get("APROGRAM_PYTHON_ONLY"):
    formula, count, visible_h, dbe = _rs.formula, _rs.count, _rs.visible_h, _rs.dbe  # noqa: F811

    def parse_smiles(smiles: str) -> Mol:  # noqa: F811
        d = _rs.parse_smiles(smiles)["attrs"]
        return Mol([Atom(**a["attrs"]) for a in d["atoms"]], d["classes"])

    def environments(mol: Mol, nucleus: str) -> list[Env]:  # noqa: F811
        return [Env(**e["attrs"]) for e in _rs.environments(mol, nucleus)]
