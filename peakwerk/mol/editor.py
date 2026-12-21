"""Struktureditor: Moleküle zeichnen (Atome, Bindungen, Ringvorlagen, Ladung), Austausch über Zwischenablage und Dateien.
`Structure` ist das Datenmodell ohne Qt, `StructureEditor` die Oberfläche auf QGraphicsScene. RDKit wird nur lazy geladen."""

from __future__ import annotations

import copy
import itertools
import math
import re
import weakref
from dataclasses import dataclass
from pathlib import Path

from PySide6 import QtCore, QtGui, QtWidgets

from ..i18n import tr
from . import core

BOND = 40.0  # Bindungslänge in Bildpunkten (RDKit: 1,5 Å)
HIT_ATOM = 11.0
HIT_BOND = 5.0
DELAY_MS = 400
# erlaubte Wertigkeiten je Element (Ladung verschiebt sie, siehe `_allowed`)
VALENCE = {"C": (4,), "N": (3,), "O": (2,), "S": (2, 4, 6), "P": (3, 5), "F": (1,), "Cl": (1,), "Br": (1,), "I": (1,), "H": (1,)}
KEYS = {"C": "C", "N": "N", "O": "O", "S": "S", "P": "P", "F": "F", "L": "Cl", "B": "Br", "I": "I", "H": "H"}
GROUP_KEYS = {"m": "C", "e": "CC", "a": "c1ccccc1", "P": "c1ccccc1", "A": "C(=O)C",
              "O": "OC", "N": "[N+](=O)[O-]", "F": "C(F)(F)F", "E": "C(=O)OC",
              "z": "C#C", "y": "C(=O)OC(C)(C)C", "H": "C(=O)OCc1ccccc1", "Q": "C(=O)OCC1c2ccccc2-c2ccccc21"}
COLORS = {"N": "#1f3fbf", "O": "#d05a00", "S": "#a08000", "P": "#a05000", "F": "#2a8a2a", "Cl": "#2a8a2a", "Br": "#2a8a2a",
          "I": "#2a8a2a"}


@dataclass
class Atom:
    element: str = "C"
    charge: int = 0
    x: float = 0.0
    y: float = 0.0
    h: int | None = None  # explizite H-Zahl; None = automatisch auffüllen
    isotope: int = 0  # Massenzahl (Deuterium: 2); 0 = natürliches Element


def _allowed(a: Atom) -> list[int]:
    """Wertigkeiten, die das Atom mit seiner Ladung haben darf (C und H: Ladung senkt, B/Al: Anion hat eine mehr,
    Metallkationen haben keine, sonst verschiebt sie)."""
    base = VALENCE.get(a.element)
    if base is None:
        values = tuple(core._rdkit().GetPeriodicTable().GetValenceList(a.element))
        if -1 in values:
            return list(range(9))
        base = values
    if a.element in ("C", "H"):
        return [max(v - abs(a.charge), 0) for v in base]
    if a.element in ("B", "Al", "Ga", "In"):
        return [max(v - a.charge, 0) for v in base]
    if a.charge > 0 and a.element in ("Li", "Na", "K", "Rb", "Cs", "Be", "Mg", "Ca", "Sr", "Ba"):
        return [max(v - a.charge, 0) for v in base]
    return [max(v + a.charge, 0) for v in base]


class Structure:
    """Zeichnung als Atom- und Bindungsliste mit Undo/Redo. y wächst nach unten (Bildschirm)."""

    def __init__(self) -> None:
        self.atoms: dict[int, Atom] = {}
        self.bonds: dict[tuple[int, int], int] = {}  # (kleinere Id, größere Id) -> Ordnung 1..3
        self.bond_dirs: dict[tuple[int, int], str] = {}  # wedge | dash (+ „_reverse“); either = E/Z unbestimmt
        self._next = 0
        self._undo: list = []
        self._redo: list = []

    # ---- Undo ----
    def _snap(self):
        return copy.deepcopy((self.atoms, self.bonds, self.bond_dirs, self._next))

    def _save(self) -> None:
        self._undo.append(self._snap())
        del self._undo[:-200]
        self._redo.clear()

    def _restore(self, s) -> None:
        self.atoms, self.bonds, self.bond_dirs, self._next = copy.deepcopy(s)

    def undo(self) -> bool:
        if not self._undo:
            return False
        self._redo.append(self._snap())
        self._restore(self._undo.pop())
        return True

    def redo(self) -> bool:
        if not self._redo:
            return False
        self._undo.append(self._snap())
        self._restore(self._redo.pop())
        return True

    # ---- interne Bausteine (ohne Undo-Schritt) ----
    def _atom(self, element: str, x: float, y: float) -> int:
        i = self._next
        self._next += 1
        self.atoms[i] = Atom(element, 0, x, y)
        return i

    @staticmethod
    def _key(a: int, b: int) -> tuple[int, int]:
        return (a, b) if a < b else (b, a)

    def neighbors(self, i: int) -> list[int]:
        return [b if a == i else a for a, b in self.bonds if i in (a, b)]

    def free_angle(self, i: int) -> float:
        """Richtung (Bogenmaß) am Atom, in der am meisten Platz zu den anderen Atomen ist."""
        a = self.atoms[i]
        best, best_d = 0.0, -1.0
        neighbors = self.neighbors(i)
        angles = [k * math.pi / 6 for k in range(12)]
        if len(neighbors) == 1:
            b = self.atoms[neighbors[0]]
            back = math.atan2(b.y-a.y, b.x-a.x)
            angles = [back + math.pi] if self.bonds[self._key(i,neighbors[0])] == 3 else [back + 2*math.pi/3, back - 2*math.pi/3]
        for ang in angles:
            px, py = a.x + BOND * math.cos(ang), a.y + BOND * math.sin(ang)
            d = min([math.hypot(o.x - px, o.y - py) for j, o in self.atoms.items() if j != i] or [1e9])
            if round(d, 1) > round(best_d, 1):
                best, best_d = ang, d
        return best

    def draw_bond(self, start, end, pos, target, element="C", order=1, direction=None):
        """Eine vollständige Geste entspricht einem Undo-Schritt."""
        if start is not None and start == end:
            return start
        self._save()
        if start is None:
            start = self._atom("C", *pos)
        if end is None:
            end = self._atom(element, *target)
        k = self._key(start, end)
        self.bonds[k] = order if k not in self.bonds or order != 1 or direction else self.bonds[k] % 3 + 1
        self.bond_dirs.pop(k, None)
        if direction:
            self.bond_dirs[k] = direction if start == k[0] else direction + "_reverse"
        return end

    def extend_chain(self, start, pos, angle, count):
        self._save()
        if start is None:
            start = self._atom("C", *pos)
        for step in range(count):
            a = self.atoms[start]
            theta = angle + (math.pi / 3 if step % 2 else 0)
            end = self._atom("C", a.x + BOND*math.cos(theta), a.y + BOND*math.sin(theta))
            self.bonds[self._key(start, end)] = 1
            start = end
        return start

    def apply_group(self, i, smiles):
        """Echte Teilstruktur am Anschlussatom mit einer Undo-Aktion."""
        fragment = Structure()
        if not fragment.from_smiles(smiles):
            return None
        a = self.atoms[i]
        angle = self.free_angle(i)
        attach = len(self.neighbors(i)) > 1
        self._save()
        origin = (a.x + BOND*math.cos(angle), a.y + BOND*math.sin(angle)) if attach else (a.x, a.y)
        root = fragment.atoms[0]
        others = fragment.neighbors(0)
        if others:
            b = fragment.atoms[others[0]]
            angle -= math.atan2(b.y-root.y, b.x-root.x)
        ids = {}
        for j, atom in fragment.atoms.items():
            dx, dy = atom.x-root.x, atom.y-root.y
            x = origin[0] + dx*math.cos(angle)-dy*math.sin(angle)
            y = origin[1] + dx*math.sin(angle)+dy*math.cos(angle)
            k = i if j == 0 and not attach else self._atom(atom.element, x, y)
            self.atoms[k] = Atom(atom.element, atom.charge, x, y, atom.h, atom.isotope)
            ids[j] = k
        if attach:
            self.bonds[self._key(i, ids[0])] = 1
        for (u, v), order in fragment.bonds.items():
            self.bonds[self._key(ids[u], ids[v])] = order
        return ids[0]

    # ---- Zeichnen ----
    def add_atom(self, element: str = "C", x: float = 0.0, y: float = 0.0) -> int:
        self._save()
        return self._atom(element, x, y)

    def add_bonded_atom(self, a: int, element: str = "C", x: float | None = None, y: float | None = None) -> int:
        """Neues Atom mit Einfachbindung an `a`; ohne Position in der freiesten Richtung."""
        self._save()
        if x is None or y is None:
            ang = self.free_angle(a)
            x, y = self.atoms[a].x + BOND * math.cos(ang), self.atoms[a].y + BOND * math.sin(ang)
        j = self._atom(element, x, y)
        self.bonds[self._key(a, j)] = 1
        return j

    def add_bond(self, a: int, b: int, order: int = 1) -> bool:
        if a == b or a not in self.atoms or b not in self.atoms or self._key(a, b) in self.bonds:
            return False
        self._save()
        self.bonds[self._key(a, b)] = order
        return True

    def cycle_bond(self, a: int, b: int) -> None:
        k = self._key(a, b)
        if k in self.bonds:
            self._save()
            self.bonds[k] = self.bonds[k] % 3 + 1
            self.bond_dirs.pop(k, None)

    def set_bond_order(self, a: int, b: int, order: int) -> bool:
        k = self._key(a, b)
        if k not in self.bonds or order not in (1, 2, 3):
            return False
        self._save()
        self.bonds[k] = order
        self.bond_dirs.pop(k, None)
        return True

    def set_bond_dir(self, a: int, b: int, direction: str) -> bool:
        k = self._key(a, b)
        if k not in self.bonds or direction not in ("wedge", "dash"):
            return False
        self._save()
        self.bonds[k] = 1
        previous = self.bond_dirs.get(k, "")
        oriented = direction if a == k[0] else direction+"_reverse"
        if previous == oriented:
            oriented = direction+"_reverse" if a == k[0] else direction
        self.bond_dirs[k] = oriented
        return True

    def set_atom_position(self, i: int, x: float, y: float) -> bool:
        if i not in self.atoms:
            return False
        self._save()
        self.atoms[i].x, self.atoms[i].y = x, y
        return True

    def set_element(self, i: int, element: str) -> None:
        if i in self.atoms and self.atoms[i].element != element:
            self._save()
            self.atoms[i].element = element
            self.atoms[i].h, self.atoms[i].isotope = None, 0

    def change_charge(self, i: int, delta: int) -> None:
        if i in self.atoms:
            self._save()
            self.atoms[i].charge = max(-3, min(3, self.atoms[i].charge + delta))
            self.atoms[i].h = None  # H-Zahl gehörte zur alten Ladung (NH4+ → NH3)

    def remove_atom(self, i: int) -> None:
        if i in self.atoms:
            self._save()
            del self.atoms[i]
            self.bonds = {k: v for k, v in self.bonds.items() if i not in k}
            self.bond_dirs = {k: v for k, v in self.bond_dirs.items() if i not in k}

    def remove_bond(self, a: int, b: int) -> None:
        if self._key(a, b) in self.bonds:
            self._save()
            del self.bonds[self._key(a, b)]
            self.bond_dirs.pop(self._key(a, b), None)

    def clear(self) -> None:
        if self.atoms:
            self._save()
            self.atoms, self.bonds = {}, {}
            self.bond_dirs = {}

    def add_ring(self, n: int, aromatic: bool = False, atom: int | None = None, bond: tuple[int, int] | None = None,
                 pos: tuple[float, float] = (0.0, 0.0)) -> list[int]:
        """Ring mit n Gliedern an einem Atom, an einer Bindung (verschmolzen) oder frei bei `pos`. Liegt ein Eckpunkt auf
        einem vorhandenen Atom, wird es wiederverwendet. Benzol (`aromatic`) bekommt Kekulé-Bindungen."""
        self._save()
        r = BOND / (2 * math.sin(math.pi / n))
        sign = 1
        if bond is not None:
            a, b = (self.atoms[i] for i in bond)
            mx, my = (a.x + b.x) / 2, (a.y + b.y) / 2
            ln = math.hypot(b.x - a.x, b.y - a.y) or 1.0
            r = ln/(2*math.sin(math.pi/n))
            nx, ny = -(b.y - a.y) / ln, (b.x - a.x) / ln
            ap = r * math.cos(math.pi / n)
            others = [o for j, o in self.atoms.items() if j not in bond]

            def room(s):
                cx, cy = mx + s * nx * ap, my + s * ny * ap
                return round(min([math.hypot(o.x - cx, o.y - cy) for o in others] or [1e9]), 1)

            side = 1 if room(1) >= room(-1) else -1
            cx, cy = mx + side * nx * ap, my + side * ny * ap
            start = (a.x, a.y)
            th0 = math.atan2(start[1] - cy, start[0] - cx)
            err = [math.hypot(cx + r * math.cos(th0 + s * 2 * math.pi / n) - b.x,
                              cy + r * math.sin(th0 + s * 2 * math.pi / n) - b.y) for s in (1, -1)]
            sign = 1 if err[0] <= err[1] else -1
        elif atom is not None:
            a = self.atoms[atom]
            ang = self.free_angle(atom)
            cx, cy = a.x + r * math.cos(ang), a.y + r * math.sin(ang)
            th0 = math.atan2(a.y - cy, a.x - cx)
        else:
            cx, cy = pos
            th0 = -math.pi / 2
        ids: list[int] = []
        for k in range(n):
            ang = th0 + sign * k * 2 * math.pi / n
            px, py = cx + r * math.cos(ang), cy + r * math.sin(ang)
            near = self.atom_at(px, py, BOND * 0.35)
            ids.append(near if near is not None and near not in ids else self._atom("C", px, py))
        edges = [self._key(ids[k], ids[(k + 1) % n]) for k in range(n)]
        new = [e for e in edges if e not in self.bonds]
        orders = dict.fromkeys(new, 1)
        if aromatic and new:
            best = -1
            for combo in itertools.product((1, 2), repeat=len(new)):
                trial = {**self.bonds, **dict(zip(new, combo))}
                dbl = {i: sum(1 for k, v in trial.items() if v == 2 and i in k) for i in ids}
                if max(dbl.values()) > 1:
                    continue
                score = sum(1 for v in dbl.values() if v)
                if score > best:
                    best, orders = score, dict(zip(new, combo))
        self.bonds.update(orders)
        return ids

    # ---- Treffer ----
    def atom_at(self, x: float, y: float, radius: float = HIT_ATOM) -> int | None:
        best, best_d = None, radius
        for i, a in self.atoms.items():
            d = math.hypot(a.x - x, a.y - y)
            if d <= best_d:
                best, best_d = i, d
        return best

    def bond_at(self, x: float, y: float, radius: float = HIT_BOND) -> tuple[int, int] | None:
        best, best_d = None, radius
        for (i, j) in self.bonds:
            a, b = self.atoms[i], self.atoms[j]
            dx, dy = b.x - a.x, b.y - a.y
            t = max(0.0, min(1.0, ((x - a.x) * dx + (y - a.y) * dy) / ((dx * dx + dy * dy) or 1.0)))
            d = math.hypot(a.x + t * dx - x, a.y + t * dy - y)
            if d <= best_d:
                best, best_d = (i, j), d
        return best

    # ---- Wertigkeit ----
    def bond_sum(self, i: int) -> int:
        return sum(v for k, v in self.bonds.items() if i in k)

    def implicit_h(self, i: int) -> int:
        """Wasserstoffe, die zum Auffüllen der Wertigkeit fehlen (0 bei Valenzfehler)."""
        a = self.atoms[i]
        if a.h is not None:
            return a.h
        s = self.bond_sum(i)
        fits = [v - s for v in _allowed(a) if v >= s]
        return min(fits) if fits else 0

    def valence_errors(self) -> set[int]:
        """Atome, die RDKit wegen ihrer Wertigkeit ablehnt (dieselbe Prüfung wie beim Lesen der Zeichnung)."""
        m = self.to_rdkit(sanitize=False)
        if m is None:
            return set()
        ids = sorted(self.atoms)
        return {ids[p.GetAtomIdx()] for p in core._rdkit().DetectChemistryProblems(m)
                if p.GetType() == "AtomValenceException"}

    # ---- RDKit ----
    def to_rdkit(self, sanitize: bool = True):
        """RDKit-Molekül (mit 2D-Koordinaten, y gespiegelt); None bei leerer oder nicht sanierbarer Zeichnung."""
        Chem = core._rdkit()
        from rdkit.Geometry import Point3D

        ids = sorted(self.atoms)
        if not ids:
            return None
        m = Chem.RWMol()
        idx = {}
        for i in ids:
            a = self.atoms[i]
            ra = Chem.Atom(a.element)
            ra.SetFormalCharge(a.charge)
            ra.SetIsotope(a.isotope)
            if a.h is not None:
                ra.SetNumExplicitHs(a.h)
                ra.SetNoImplicit(True)
            idx[i] = m.AddAtom(ra)
        kinds = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}
        for (a, b), o in self.bonds.items():
            direction = self.bond_dirs.get((a, b))
            if direction and direction.endswith("_reverse"):
                a,b = b,a
            m.AddBond(idx[a], idx[b], kinds[o])
            if direction:
                rbond = m.GetBondBetweenAtoms(idx[a], idx[b])
                rbond.SetBondDir(Chem.BondDir.EITHERDOUBLE if direction == "either" else
                                 Chem.BondDir.BEGINDASH if direction.startswith("dash") else Chem.BondDir.BEGINWEDGE)
        conf = Chem.Conformer(len(ids))
        for i in ids:
            conf.SetAtomPosition(idx[i], Point3D(self.atoms[i].x / BOND * 1.5, -self.atoms[i].y / BOND * 1.5, 0))
        m.AddConformer(conf)
        mol = m.GetMol()
        if self.bond_dirs:
            try:
                Chem.AssignChiralTypesFromBondDirs(mol, mol.GetConformer().GetId())
            except Exception:
                pass
        if not sanitize:
            mol.UpdatePropertyCache(strict=False)
            Chem.FastFindRings(mol)
            return mol
        try:
            Chem.SanitizeMol(mol)
            Chem.SetDoubleBondNeighborDirections(mol, mol.GetConformer())  # E/Z aus der Zeichnung
            Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
            return Chem.RemoveHs(mol)
        except Exception:
            return None

    def smiles(self) -> str | None:
        m = self.to_rdkit()
        return core._rdkit().MolToSmiles(m) if m is not None else None

    def molblock(self) -> str | None:
        m = self.to_rdkit()
        return core._rdkit().MolToMolBlock(m) if m is not None else None

    def svg(self, width: int = 420, height: int = 320) -> str | None:
        from rdkit.Chem.Draw import rdMolDraw2D

        m = self.to_rdkit()
        if m is None:
            return None
        d = rdMolDraw2D.MolDraw2DSVG(width, height)
        d.drawOptions().clearBackground = False
        rdMolDraw2D.PrepareAndDrawMolecule(d, m)
        d.FinishDrawing()
        return d.GetDrawingText()

    def molecule(self) -> core.Molecule | None:
        m = self.to_rdkit()
        return core.from_rdkit(m, source="Editor") if m is not None else None

    def load_rdkit(self, mol, depict: bool = False) -> None:
        """Zeichnung durch ein RDKit-Molekül ersetzen (ein Undo-Schritt). Ohne brauchbare Koordinaten oder mit `depict`
        werden 2D-Koordinaten berechnet. Nicht angegebene E/Z-Stereochemie bleibt unbestimmt („either“), statt aus der
        Zeichnung eine zu erfinden. # shortcut: Radikale nur über die feste H-Zahl, bei Bedarf eigenes Feld."""
        from rdkit.Chem import rdDepictor

        Chem = core._rdkit()
        mol = Chem.Mol(mol)
        Chem.Kekulize(mol, clearAromaticFlags=True)
        if depict or mol.GetNumConformers() == 0 or not any(abs(p[0]) + abs(p[1]) > 1e-6
                                                             for p in mol.GetConformer().GetPositions()):
            rdDepictor.Compute2DCoords(mol)
        Chem.WedgeMolBonds(mol, mol.GetConformer())
        undefined = {s.centeredOn for s in Chem.FindPotentialStereo(mol)
                     if s.type == Chem.StereoType.Bond_Double and s.specified != Chem.StereoSpecified.Specified}
        pos = mol.GetConformer().GetPositions()
        lens = sorted(math.dist(pos[b.GetBeginAtomIdx()][:2], pos[b.GetEndAtomIdx()][:2]) for b in mol.GetBonds())
        scale = BOND / lens[len(lens) // 2] if lens and lens[len(lens) // 2] > 1e-6 else BOND / 1.5
        n = mol.GetNumAtoms()
        cx = sum(p[0] for p in pos) / max(n, 1)
        cy = sum(p[1] for p in pos) / max(n, 1)
        self._save()
        self.atoms, self.bonds, self.bond_dirs, self._next = {}, {}, {}, 0
        for a in mol.GetAtoms():
            sym = a.GetSymbol()
            i = self._atom(sym, (pos[a.GetIdx()][0] - cx) * scale, -(pos[a.GetIdx()][1] - cy) * scale)
            self.atoms[i].charge = a.GetFormalCharge()
            self.atoms[i].isotope = a.GetIsotope()
            self.atoms[i].h = a.GetNumExplicitHs() if a.GetNoImplicit() else None
        for b in mol.GetBonds():
            o = {Chem.BondType.DOUBLE: 2, Chem.BondType.TRIPLE: 3}.get(b.GetBondType(), 1)
            k = self._key(b.GetBeginAtomIdx(), b.GetEndAtomIdx())
            self.bonds[k] = o
            if b.GetBondDir() == Chem.BondDir.BEGINWEDGE:
                self.bond_dirs[k] = "wedge" if b.GetBeginAtomIdx() == k[0] else "wedge_reverse"
            elif b.GetBondDir() == Chem.BondDir.BEGINDASH:
                self.bond_dirs[k] = "dash" if b.GetBeginAtomIdx() == k[0] else "dash_reverse"
            elif b.GetIdx() in undefined:
                self.bond_dirs[k] = "either"
        for i, a in self.atoms.items():  # feste H-Zahl nur behalten, wo sie vom Auffüllen abweicht (Radikale)
            h, a.h = a.h, None
            if h is not None and h != self.implicit_h(i):
                a.h = h

    def from_smiles(self, text: str) -> bool:
        m = core._rdkit().MolFromSmiles(text.strip())
        if m is None:
            return False
        self.load_rdkit(m, depict=True)
        return True

    def from_molblock(self, text: str) -> bool:
        t = text.lstrip("\ufeff")
        m = core._rdkit().MolFromMolBlock(t if "\n" in t else t.replace("\\n", "\n"))
        if m is None:
            return False
        self.load_rdkit(m)
        return True

    def from_inchi(self, text: str) -> bool:
        m = core._rdkit().MolFromInchi(text.strip())
        if m is None:
            return False
        self.load_rdkit(m, depict=True)
        return True

    def clean(self) -> None:
        """Aufräumen: RDKit berechnet die 2D-Koordinaten neu (Ids und Bindungen bleiben). Die Keile werden zu den neuen
        Koordinaten neu gesetzt, sonst kehrte sich ein Stereozentrum um."""
        from rdkit.Chem import rdDepictor

        m = self.to_rdkit(sanitize=False)
        if m is None:
            return
        self._save()
        full = self.to_rdkit()  # E/Z muss am Molekül stehen, damit die neue Zeichnung sie übernimmt
        if full is not None and full.GetNumAtoms() == m.GetNumAtoms():
            m = full
        Chem = core._rdkit()
        rdDepictor.Compute2DCoords(m)
        ids = sorted(self.atoms)
        if any(a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for a in m.GetAtoms()):
            for b in m.GetBonds():
                b.SetBondDir(Chem.BondDir.NONE)  # sonst bleiben die alten Keile stehen
            Chem.WedgeMolBonds(m, m.GetConformer())
            self.bond_dirs = {k: d for k, d in self.bond_dirs.items() if d == "either"}
            for b in m.GetBonds():
                d = {Chem.BondDir.BEGINWEDGE: "wedge", Chem.BondDir.BEGINDASH: "dash"}.get(b.GetBondDir())
                if d:
                    i, j = ids[b.GetBeginAtomIdx()], ids[b.GetEndAtomIdx()]
                    self.bond_dirs[self._key(i, j)] = d if i < j else d + "_reverse"
        pos = m.GetConformer().GetPositions()
        n = len(pos)
        cx, cy = sum(p[0] for p in pos) / n, sum(p[1] for p in pos) / n
        for k, i in enumerate(ids):
            self.atoms[i].x = (pos[k][0] - cx) / 1.5 * BOND
            self.atoms[i].y = -(pos[k][1] - cy) / 1.5 * BOND


def _clip_data(mime: QtCore.QMimeData) -> str | None:
    """Molfile aus MIME-Daten holen (ChemDraw: „chemical/x-mdl-molfile“, Windows „MDL Molfile“); CDX (binär) wird übergangen."""
    for fmt in mime.formats():
        low = fmt.lower()
        if "mdl" in low or "molfile" in low or "x-mol" in low:
            raw = bytes(mime.data(fmt))
            if raw.startswith(b"VjCD"):  # CDX
                continue
            for enc in ("utf-8", "latin-1"):
                try:
                    text = raw.decode(enc)
                except UnicodeDecodeError:
                    continue
                if "M  END" in text or "V2000" in text or "V3000" in text:
                    return text.replace("\x00", "")
    return mime.text() if mime.hasText() else None


class _View(QtWidgets.QGraphicsView):
    """Fängt Maus und Tasten ab und reicht sie an den Editor."""

    def __init__(self, ed: "StructureEditor") -> None:
        super().__init__(ed.scene)
        self.ed = weakref.proxy(ed)
        self.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing)
        self.setBackgroundBrush(QtGui.QColor("white"))
        self.setMouseTracking(True)
        self._pan = None
        self.grid = True
        self.setFocusPolicy(QtCore.Qt.FocusPolicy.StrongFocus)
        self.setMinimumSize(420, 320)
        self.setSceneRect(-600, -400, 1200, 800)
        self.centerOn(0, 0)

    def _pos(self, ev) -> tuple[float, float]:
        p = self.mapToScene(ev.position().toPoint())
        return p.x(), p.y()

    def drawBackground(self, painter: QtGui.QPainter, rect: QtCore.QRectF) -> None:
        painter.fillRect(rect, QtGui.QColor("white"))
        if self.grid and self.transform().m11() > 0.55:
            pen = QtGui.QPen(QtGui.QColor("#eaf0f4"),0)
            painter.setPen(pen)
            grid = BOND / 2
            x = math.floor(rect.left()/grid)*grid
            while x <= rect.right():
                painter.drawLine(QtCore.QLineF(x,rect.top(),x,rect.bottom()))
                x += grid
            y = math.floor(rect.top()/grid)*grid
            while y <= rect.bottom():
                painter.drawLine(QtCore.QLineF(rect.left(),y,rect.right(),y))
                y += grid
    def mousePressEvent(self, ev):
        self.setFocus()
        if ev.button() == QtCore.Qt.MouseButton.LeftButton:
            self.ed._press(*self._pos(ev))
        elif ev.button() == QtCore.Qt.MouseButton.MiddleButton:
            self._pan = ev.position().toPoint()
            self.viewport().setCursor(QtCore.Qt.CursorShape.ClosedHandCursor)
            ev.accept()

    def mouseDoubleClickEvent(self, ev):
        if self.ed.tool[0] == "select" and ev.button() == QtCore.Qt.MouseButton.LeftButton:
            self.ed._move(*self._pos(ev))
            self.ed._select_component()
            self.ed._press_at = self.ed._press_atom = None
        else:
            super().mouseDoubleClickEvent(ev)

    def mouseMoveEvent(self, ev):
        if self._pan is not None:
            point = ev.position().toPoint()
            delta = point-self._pan
            self._pan = point
            self.horizontalScrollBar().setValue(self.horizontalScrollBar().value()-delta.x())
            self.verticalScrollBar().setValue(self.verticalScrollBar().value()-delta.y())
        else:
            self.ed._move(*self._pos(ev))

    def mouseReleaseEvent(self, ev):
        if ev.button() == QtCore.Qt.MouseButton.LeftButton:
            self.ed._release(*self._pos(ev))
        elif ev.button() == QtCore.Qt.MouseButton.MiddleButton:
            self._pan = None
            self.viewport().unsetCursor()
            ev.accept()

    def wheelEvent(self, ev):
        factor = 1.15 if ev.angleDelta().y() > 0 else 1 / 1.15
        if 0.3 <= self.transform().m11()*factor <= 5:
            self.setTransformationAnchor(QtWidgets.QGraphicsView.ViewportAnchor.AnchorUnderMouse)
            self.scale(factor, factor)

    def keyPressEvent(self, ev):
        if not self.ed._key(ev):
            super().keyPressEvent(ev)

    def keyReleaseEvent(self, ev):
        if ev.key() == QtCore.Qt.Key.Key_Space:
            self.setDragMode(QtWidgets.QGraphicsView.DragMode.NoDrag)
        super().keyReleaseEvent(ev)


class StructureEditor(QtWidgets.QWidget):
    """Zeichenfläche mit Werkzeugleiste. `changed` kommt ~400 ms nach der letzten Änderung (Molecule oder None)."""

    title = "Struktureditor"
    changed = QtCore.Signal(object)

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self.model = Structure()
        self.scene = QtWidgets.QGraphicsScene(self)
        self.view = _View(self)
        font = QtGui.QFont("Segoe UI")
        font.setPixelSize(13)
        self.setFont(font)
        self.element = "C"
        self.tool = ("draw",)  # ("draw",) | ("erase",) | ("ring", n, aromatisch)
        self._press_at: tuple[float, float] | None = None
        self._press_atom: int | None = None
        self._selected: set[int] = set()
        self._selection_rect = None
        self._hover: tuple | None = None
        self._rubber: QtWidgets.QGraphicsPathItem | None = None
        self._hover_item = None
        self._ring_preview = None
        self._timer = QtCore.QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(DELAY_MS)
        self._timer.timeout.connect(self._emit)
        self.status = QtWidgets.QLabel()
        self.status.setObjectName("muted")
        self.status.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        self._build_toolbar()
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self._topbar)
        content = QtWidgets.QHBoxLayout()
        content.setContentsMargins(0, 0, 0, 0)
        content.setSpacing(0)
        content.addWidget(self._toolbar)
        content.addWidget(self.view, 1)
        lay.addLayout(content, 1)
        lay.addWidget(self.status)
        self._redraw()

    # ---- Werkzeugleiste ----
    @staticmethod
    def _tool_icon(kind) -> QtGui.QIcon:
        pm = QtGui.QPixmap(96, 96)  # dreifach gezeichnet, scharf auch bei skalierter Anzeige
        pm.setDevicePixelRatio(3)
        pm.fill(QtGui.QColor(QtCore.Qt.GlobalColor.transparent))
        p = QtGui.QPainter(pm)
        p.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing)
        pen = QtGui.QPen(QtGui.QColor("#202020"), 1.8)
        p.setPen(pen)
        name = kind[0]
        if name == "select":
            p.setPen(QtGui.QPen(QtGui.QColor("#202020"), 1.2, QtCore.Qt.PenStyle.DashLine))
            p.drawRect(7, 7, 18, 18)
        elif name == "erase":  # Radiergummi, nicht mit „Leeren“ zu verwechseln
            p.translate(16, 16)
            p.rotate(-40)
            p.setPen(QtGui.QPen(QtGui.QColor("#202020"), 1.4))
            p.drawRoundedRect(QtCore.QRectF(-10, -5, 20, 10), 2, 2)
            p.fillRect(QtCore.QRectF(-10, -5, 8, 10), QtGui.QColor("#202020"))
        elif name in ("bond", "draw"):
            order = kind[1] if name == "bond" else 1
        elif name == "atom":
            p.drawText(QtCore.QRectF(0, 0, 32, 32), QtCore.Qt.AlignmentFlag.AlignCenter, "C")
        if name in ("bond", "draw"):
            for off in {1: (0,), 2: (-3, 3), 3: (-5, 0, 5)}[order]:
                p.drawLine(QtCore.QLineF(6, 16 + off, 26, 16 + off))
        elif name in ("wedge", "dash"):
            p.setPen(QtGui.QPen(QtGui.QColor("#202020"), 1.4))
            p.drawLine(7, 24, 25, 8)
            if name == "wedge":
                poly = QtGui.QPolygonF([QtCore.QPointF(7, 24), QtCore.QPointF(21, 5), QtCore.QPointF(28, 12)])
                p.setBrush(QtGui.QColor("#202020"))
                p.drawPolygon(poly)
            else:
                for k in range(1,7):
                    t=k/7
                    x,y=7+18*t,24-16*t
                    p.drawLine(QtCore.QLineF(x-4*t,y-4*t,x+4*t,y+4*t))
        elif name == "chain":
            p.drawLine(7, 23, 13, 14)
            p.drawLine(13, 14, 19, 23)
            p.drawLine(19, 23, 25, 14)
        elif name == "charge_plus":
            p.setFont(QtGui.QFont("Arial", 18, QtGui.QFont.Weight.Bold))
            p.drawText(QtCore.QRectF(0, 0, 32, 32), QtCore.Qt.AlignmentFlag.AlignCenter, "+")
        elif name == "charge_minus":
            p.setFont(QtGui.QFont("Arial", 18, QtGui.QFont.Weight.Bold))
            p.drawText(QtCore.QRectF(0, 0, 32, 32), QtCore.Qt.AlignmentFlag.AlignCenter, "−")
        elif name == "ring":
            n = kind[1]
            aromatic = len(kind) > 2 and kind[2]
            cx, cy, r = 16.0, 16.0, 10.0
            pts = [QtCore.QPointF(cx + r * math.cos(-math.pi / 2 + k * 2 * math.pi / n),
                                  cy + r * math.sin(-math.pi / 2 + k * 2 * math.pi / n)) for k in range(n)]
            poly = QtGui.QPolygonF(pts)
            p.drawPolygon(poly)
            if aromatic:
                for i in range(0, n, 2):
                    u, v = pts[i], pts[(i+1) % n]
                    p.drawLine(QtCore.QLineF(QtCore.QPointF(16+(u.x()-16)*0.72, 16+(u.y()-16)*0.72),
                                             QtCore.QPointF(16+(v.x()-16)*0.72, 16+(v.y()-16)*0.72)))
        p.end()
        return QtGui.QIcon(pm)

    def _build_toolbar(self) -> None:
        self._topbar = QtWidgets.QWidget()
        top = QtWidgets.QHBoxLayout(self._topbar)
        top.setContentsMargins(4, 2, 4, 2)
        top.setSpacing(3)
        self._tool_group = QtWidgets.QButtonGroup(self)
        self._tool_buttons: dict[tuple, QtWidgets.QAbstractButton] = {}

        def tool_btn(tool, tip, text=""):
            b = QtWidgets.QToolButton()
            b.setText(text)
            b.setIcon(self._tool_icon(tool))
            b.setIconSize(QtCore.QSize(26, 26))
            b.setCheckable(True)
            b.setAutoRaise(True)
            b.setToolTip(tr(tip))
            b.clicked.connect(lambda _=False, t=tool: self.set_tool(t))
            b.setStyleSheet("QToolButton { padding: 0; } QToolButton:checked { background: #dceaff; border: 1px solid #6c96ce; }")
            self._tool_group.addButton(b)
            self._tool_buttons[tool] = b
            return b

        def action_btn(label, fn, tip):
            b = QtWidgets.QToolButton()
            b.setText(label)
            b.setMinimumWidth(30)
            b.setToolTip(tr(tip))
            b.clicked.connect(lambda _=False: fn())
            return b

        self._toolbar = QtWidgets.QWidget()
        self._toolbar.setObjectName("moleculeTools")
        palette = QtWidgets.QGridLayout(self._toolbar)
        palette.setContentsMargins(4,4,4,4)
        palette.setSpacing(3)

        select = tool_btn(("select",), "Auswahl verschieben (V)")
        erase = tool_btn(("erase",), "Radierer (Entf)")
        single = tool_btn(("draw",), "Einfachbindung / Atom setzen (X)")
        atom = tool_btn(("atom",), "Atom")
        double = tool_btn(("bond", 2), "Doppelbindung (2)")
        triple = tool_btn(("bond", 3), "Dreifachbindung (3)")
        wedge = tool_btn(("wedge",), "Keilbindung")
        dash = tool_btn(("dash",), "Gestrichelte Keilbindung")
        chain = tool_btn(("chain",), "Kette")
        plus = tool_btn(("charge_plus",), "Positive Ladung (+)")
        minus = tool_btn(("charge_minus",), "Negative Ladung (−)")

        rings = [tool_btn(("ring", n, False), "{n}-Ring".format(n=n)) for n in range(3, 9)]
        benzene = tool_btn(("ring", 6, True), "Benzol")
        for j,b in enumerate((select, erase, single, double, triple, wedge, dash, chain, atom, plus, minus, *rings, benzene)):
            b.setFixedSize(34,34)
            palette.addWidget(b,j//2,j%2)
        palette.setRowStretch(10,1)

        self._elem_group = QtWidgets.QButtonGroup(self)
        self._elem_buttons: dict[str, QtWidgets.QAbstractButton] = {}
        for el in ("C", "H", "N", "O", "S", "P", "F", "Cl", "Br", "I"):
            b = QtWidgets.QToolButton()
            b.setText(el)
            b.setCheckable(True)
            b.setAutoRaise(True)
            b.setToolTip(tr("Element wählen (Taste: {k})").format(k=next(k for k, v in KEYS.items() if v == el)))
            b.clicked.connect(lambda _=False, e=el: self.set_element(e))
            self._elem_group.addButton(b)
            self._elem_buttons[el] = b
            b.setStyleSheet("QToolButton { padding: 4px 5px; min-width: 16px; }")
            top.addWidget(b)
        top.addWidget(action_btn("…", self._periodic_table, "Periodensystem"))
        top.addStretch(1)
        grid = QtWidgets.QToolButton()
        grid.setText(tr("Raster"))
        grid.setStyleSheet("QToolButton:checked { background: #dceaff; color: #202020; border: 1px solid #6c96ce; }")
        grid.setToolTip(tr("Raster anzeigen"))
        grid.setCheckable(True)
        grid.setChecked(self.view.grid)
        grid.toggled.connect(self._set_grid)
        top.addWidget(grid)
        top.addWidget(action_btn("↶", self.undo, "Rückgängig (Strg+Z)"))
        top.addWidget(action_btn("↷", self.redo, "Wiederholen (Strg+Y)"))
        top.addWidget(action_btn(tr("Aufräumen"), self.clean, "2D-Koordinaten neu berechnen (RDKit)"))
        top.addWidget(action_btn(tr("Einpassen"), self._fit, "Einpassen"))
        top.addWidget(action_btn(tr("Leeren"), self.clear, "Zeichnung verwerfen"))
        export = QtWidgets.QToolButton()
        export.setText(tr("Exportieren"))
        export.setPopupMode(QtWidgets.QToolButton.ToolButtonPopupMode.InstantPopup)
        menu = QtWidgets.QMenu(export)
        menu.addAction(tr("SMILES kopieren (Strg+C)"), self.copy_smiles)
        menu.addSeparator()
        menu.addAction(tr("Molfile…"), lambda: self.export_molfile())
        menu.addAction(tr("SMILES…"), lambda: self.export_smiles())
        menu.addAction("SVG…", lambda: self.export_svg())
        export.setMenu(menu)
        top.addWidget(export)
        shortcuts = QtWidgets.QToolButton()
        shortcuts.setText("?")
        shortcuts.setToolTip(tr("Tastenkürzel"))
        shortcuts.clicked.connect(self._show_shortcuts)
        top.addWidget(shortcuts)
        single.setChecked(True)
        self._elem_buttons["C"].setChecked(True)

    def _set_grid(self, enabled):
        self.view.grid = enabled
        self.view.viewport().update()

    def _periodic_table(self):
        Chem = core._rdkit()
        periodic = Chem.GetPeriodicTable()
        dialog = QtWidgets.QDialog(self)
        dialog.setWindowTitle(tr("Periodensystem"))
        layout = QtWidgets.QGridLayout(dialog)
        periods = [
            [1]+[None]*16+[2],
            [3,4]+[None]*10+list(range(5,11)),
            [11,12]+[None]*10+list(range(13,19)),
            list(range(19,37)),list(range(37,55)),
            [55,56,None]+list(range(72,87)),
            [87,88,None]+list(range(104,119)),
            [None]*2+list(range(57,72)),
            [None]*2+list(range(89,104)),
        ]
        for row, period in enumerate(periods):
            for col, number in enumerate(period):
                if number is None:
                    continue
                symbol = periodic.GetElementSymbol(number)
                button = QtWidgets.QToolButton()
                button.setText(symbol)
                button.setToolTip(str(number))
                button.setFixedSize(32,32)
                button.clicked.connect(lambda _=False,e=symbol: (self.set_element(e),dialog.accept()))
                layout.addWidget(button,row,col)
        dialog.exec()

    def _edit_label(self, i):
        a = self.model.atoms[i]
        value, ok = QtWidgets.QInputDialog.getText(self,tr("Atom beschriften"),tr("Elementsymbol oder Gruppe"),text=a.element)
        if not ok:
            return
        value = value.strip()
        groups = {"Me":"C", "Et":"CC", "Ph":"c1ccccc1", "Ac":"C(=O)C", "OMe":"OC", "t-Bu":"C(C)(C)C",
                  "Boc":"C(=O)OC(C)(C)C", "COOH":"C(=O)O", "NO2":"[N+](=O)[O-]","CF3":"C(F)(F)F"}
        if value in groups:
            self.model.apply_group(i,groups[value])
        else:
            match = re.fullmatch(r"([A-Z][a-z]?)(?:H(\d*))?([+-])?",value)
            if not match:
                return
            symbol, h, charge = match.groups()
            periodic = core._rdkit().GetPeriodicTable()
            if symbol not in {periodic.GetElementSymbol(n) for n in range(1,119)}:
                return
            self.model._save()
            a.element, a.isotope = symbol, 0
            a.h = None if h is None else int(h or 1)
            a.charge = {"+":1,"-":-1}.get(charge,0)
        self._touch()

    def _show_shortcuts(self):
        message = tr("Über Atom: c/n/o/s/p/f/l/b/i/h = Element. m/e = Methyl/Ethyl, a/P = Phenyl, O = Methoxy, N = Nitro, F = CF3, A = Acetyl, E = Ester, y = Boc, H = Cbz, Q = Fmoc. 1/0 = Kette verlängern, 2 = Carbonyl, 3 = Phenyl, 4/5 = Keile, 6/7 = Cyclohexyl/Cyclopentyl, 8 = Methyliden, 9 = Dimethyl, z = Alkin. Über Bindung: 1/2/3 = Ordnung. X = Einfachbindung, Leertaste = Auswahl, Pfeile = Hotspot weiterbewegen, +/− = Ladung, Entf = Löschen.")
        QtWidgets.QMessageBox.information(self,tr("Tastenkürzel"),message)

    def set_tool(self, tool: tuple) -> None:
        self.tool = tool
        self.view.setFocus()
        if tool in self._tool_buttons:
            self._tool_buttons[tool].setChecked(True)

    def set_element(self, el: str) -> None:
        self.element = el
        atom_button = self._tool_buttons[("atom",)]
        atom_button.setText(el)
        atom_button.setToolButtonStyle(QtCore.Qt.ToolButtonStyle.ToolButtonTextOnly)
        if el in self._elem_buttons:
            self._elem_buttons[el].setChecked(True)
        self.set_tool(("atom",))

    # ---- Modell ändern (jeweils neu zeichnen + verzögertes Signal) ----
    def _touch(self) -> None:
        self._redraw()
        self._timer.start()

    def undo(self) -> None:
        if self.model.undo():
            self._touch()

    def redo(self) -> None:
        if self.model.redo():
            self._touch()

    def clear(self) -> None:
        self.model.clear()
        self._selected.clear()
        self._hover = None
        self._touch()

    def clean(self) -> None:
        self.model.clean()
        self._touch()
        QtCore.QTimer.singleShot(0, self, self._fit)

    def _hover_charge(self, d: int) -> None:
        if self._hover and self._hover[0] == "atom" and self._hover[1] in self.model.atoms:
            self.model.change_charge(self._hover[1], d)
            self._touch()

    def _emit(self) -> None:
        self.changed.emit(self.molecule())

    def molecule(self) -> core.Molecule | None:
        return self.model.molecule()

    def set_molecule(self, m: core.Molecule | None) -> None:
        """Molekül laden, `None` leert (kein `changed`; die Außenwelt hat es ja schon)."""
        if m is None:
            self.model.clear()
        if m is None or self.model.from_smiles(m.smiles):
            self._selected.clear()
            self._hover = None
            self._redraw()
            self._timer.stop()
            QtCore.QTimer.singleShot(0, self, self._fit)

    def _fit(self) -> None:
        if self.model.atoms:
            rect = self.scene.itemsBoundingRect().adjusted(-40, -40, 40, 40)
            self.view.fitInView(rect, QtCore.Qt.AspectRatioMode.KeepAspectRatio)
            zoom = self.view.transform().m11()
            if zoom > 1.8:
                self.view.scale(1.8/zoom,1.8/zoom)

    # ---- Austausch ----
    def load_text(self, text: str) -> bool:
        kind = core.kind(text) if text and text.strip() else ""
        ok = {"molfile": self.model.from_molblock, "smiles": self.model.from_smiles,
              "inchi": self.model.from_inchi}.get(kind, lambda t: False)(text)
        if ok:
            self._selected.clear()
            self._hover = None
            self._touch()
            QtCore.QTimer.singleShot(0, self, self._fit)
        else:
            self.status.setText(tr("Zwischenablage enthält weder SMILES noch Molfile."))
        return ok

    def paste(self) -> bool:
        """SMILES oder Molfile aus der Zwischenablage (Molfile-MIME von ChemDraw vor Text)."""
        text = _clip_data(QtWidgets.QApplication.clipboard().mimeData())
        return self.load_text(text or "")

    def copy_smiles(self) -> None:
        model = self.model
        if self.tool[0] == "select" and self._selected:
            model = Structure()
            model.atoms = {i:a for i,a in self.model.atoms.items() if i in self._selected}
            model.bonds = {k:v for k,v in self.model.bonds.items() if set(k)<=self._selected}
            model.bond_dirs = {k:v for k,v in self.model.bond_dirs.items() if k in model.bonds}
        mol = model.to_rdkit()
        if mol is not None:
            Chem = core._rdkit()
            mime = QtCore.QMimeData()
            mime.setText(Chem.MolToSmiles(mol))
            block = Chem.MolToMolBlock(mol).encode("utf-8")
            mime.setData("chemical/x-mdl-molfile",block)
            if QtCore.QSysInfo.productType() == "windows":
                mime.setData('application/x-qt-windows-mime;value="MDL Molfile"',block)
            QtWidgets.QApplication.clipboard().setMimeData(mime)

    def _export(self, path, title: str, filt: str, suffix: str, text: str | None) -> str | None:
        if text is None:
            self.status.setText(tr("Keine gültige Struktur zum Exportieren."))
            return None
        if not path:
            start = str(Path(QtCore.QStandardPaths.writableLocation(QtCore.QStandardPaths.StandardLocation.DocumentsLocation))
                        / ("struktur" + suffix))
            path, _ = QtWidgets.QFileDialog.getSaveFileName(self, title, start, filt)
        if not path:
            return None
        try:
            Path(path).write_text(text, encoding="utf-8")
        except OSError as e:
            self.status.setText(tr("Speichern fehlgeschlagen: {0}").replace("{0}", str(e)))
            return None
        return str(path)

    def export_molfile(self, path=None):
        return self._export(path, tr("Molfile speichern"), "Molfile (*.mol)", ".mol", self.model.molblock())

    def export_smiles(self, path=None):
        s = self.model.smiles()
        return self._export(path, tr("SMILES speichern"), "SMILES (*.smi)", ".smi", s + "\n" if s else None)

    def export_svg(self, path=None):
        return self._export(path, tr("SVG speichern"), "SVG (*.svg)", ".svg", self.model.svg())

    # ---- Maus und Tasten ----
    def _press(self, x: float, y: float) -> None:
        self._press_at = (x, y)
        self._press_atom = self.model.atom_at(x, y)

    def _move(self, x: float, y: float) -> None:
        m = self.model
        if self._press_at is not None and self.tool[0] == "select" and self._press_atom is None:
            if self._selection_rect is None:
                self._selection_rect = self.scene.addRect(QtCore.QRectF(),QtGui.QPen(QtGui.QColor("#759ace"),1,QtCore.Qt.PenStyle.DashLine))
            self._selection_rect.setRect(QtCore.QRectF(QtCore.QPointF(*self._press_at),QtCore.QPointF(x,y)).normalized())
            return
        if self._press_at is not None and self.tool[0] in ("draw", "bond", "wedge", "dash", "chain", "select"):
            if self._rubber is None:
                self._rubber = self.scene.addPath(QtGui.QPainterPath(), QtGui.QPen(QtGui.QColor("#7293bd"), 1.4, QtCore.Qt.PenStyle.DashLine))
            a = m.atoms.get(self._press_atom)
            sx, sy = (a.x, a.y) if a else self._press_at
            if self.tool[0] in ("draw", "bond", "wedge", "dash", "chain") and math.hypot(x-sx, y-sy) > 2:
                ang = round(math.atan2(y-sy, x-sx) / (math.pi/12)) * (math.pi/12)
                endx, endy = sx + BOND * math.cos(ang), sy + BOND * math.sin(ang)
                hit = m.atom_at(x,y)
                if hit is not None and hit != self._press_atom:
                    b = m.atoms[hit]
                    endx,endy = b.x,b.y
                preview = QtGui.QPainterPath(QtCore.QPointF(sx,sy))
                if self.tool[0] == "chain":
                    count = max(1, round(math.hypot(x-sx,y-sy)/BOND))
                    for step in range(count):
                        theta = ang + (math.pi/3 if step%2 else 0)
                        sx += BOND*math.cos(theta)
                        sy += BOND*math.sin(theta)
                        preview.lineTo(sx,sy)
                else:
                    preview.lineTo(endx,endy)
                self._rubber.setPath(preview)
            else:
                preview = QtGui.QPainterPath(QtCore.QPointF(sx,sy))
                preview.lineTo(x,y)
                self._rubber.setPath(preview)
            return
        if self._ring_preview is not None:
            self.scene.removeItem(self._ring_preview)
            self._ring_preview = None
        if self.tool[0] == "ring" and self._press_at is None:
            n = self.tool[1]
            preview = Structure()
            preview.atoms, preview.bonds, preview._next = copy.deepcopy((m.atoms,m.bonds,m._next))
            atom = m.atom_at(x,y)
            bond = m.bond_at(x,y) if atom is None else None
            ids = preview.add_ring(n,self.tool[2],atom=atom,bond=bond,pos=(x,y))
            pts = [QtCore.QPointF(preview.atoms[i].x,preview.atoms[i].y) for i in ids]
            poly = QtGui.QPolygonF(pts)
            self._ring_preview = self.scene.addPolygon(poly,
                                                        QtGui.QPen(QtGui.QColor("#888"), 1,
                                                                   QtCore.Qt.PenStyle.DashLine))
        i, bond = m.atom_at(x, y), m.bond_at(x, y)
        self._hover = ("atom", i) if i is not None else (("bond", bond) if bond else None)
        if self._hover_item is not None:
            self.scene.removeItem(self._hover_item)
            self._hover_item = None
        if i is not None:
            a = m.atoms[i]
            self._hover_item = self.scene.addEllipse(a.x-14, a.y-14, 28, 28,
                                                     QtGui.QPen(QtGui.QColor("#6aa0ff"), 1.5))
        elif bond:
            a, b = m.atoms[bond[0]], m.atoms[bond[1]]
            self._hover_item = self.scene.addLine(a.x, a.y, b.x, b.y,
                                                  QtGui.QPen(QtGui.QColor("#77a7ff"), 5,
                                                             QtCore.Qt.PenStyle.SolidLine,
                                                             QtCore.Qt.PenCapStyle.RoundCap))
        elif self.tool[0] in ("draw", "bond", "wedge", "dash", "chain"):
            self._hover_item = self.scene.addEllipse(x-7, y-7, 14, 14,
                                                     QtGui.QPen(QtGui.QColor("#77a7ff"), 1.5),
                                                     QtGui.QBrush(QtGui.QColor("#edf4ff")))

    def _release(self, x: float, y: float) -> None:
        if self._press_at is None:
            return
        px, py = self._press_at
        start = self._press_atom
        self._press_at = self._press_atom = None
        m = self.model
        drag = math.hypot(x-px, y-py) > 6
        kind = self.tool[0]
        bond = m.bond_at(px, py) if start is None else None
        target = None
        if kind == "select":
            if start is not None:
                if start not in self._selected:
                    self._selected = {start}
                if drag:
                    m._save()
                    for i in self._selected & m.atoms.keys():
                        m.atoms[i].x += x-px
                        m.atoms[i].y += y-py
            elif drag:
                self._selected = {i for i, a in m.atoms.items()
                                  if min(px,x) <= a.x <= max(px,x) and min(py,y) <= a.y <= max(py,y)}
            else:
                self._selected = set(bond or ())
        elif kind == "erase":
            if start is not None:
                m.remove_atom(start)
            elif bond:
                m.remove_bond(*bond)
        elif kind == "ring":
            m.add_ring(self.tool[1], self.tool[2], atom=start, bond=bond, pos=(px, py))
        elif kind in ("charge_plus", "charge_minus"):
            if start is not None:
                m.change_charge(start, 1 if kind == "charge_plus" else -1)
        elif kind == "atom" and not drag:
            if start is None:
                target = m.add_atom(self.element, px, py)
            else:
                m.set_element(start, self.element)
                target = start
        elif bond and not drag:
            if kind in ("wedge", "dash"):
                m.set_bond_dir(*bond, kind)
            elif kind == "bond":
                m.set_bond_order(*bond, self.tool[1])
            else:
                m.cycle_bond(*bond)
        else:
            a = m.atoms.get(start)
            sx, sy = (a.x, a.y) if a else (px, py)
            angle = (round(math.atan2(y-sy, x-sx)/(math.pi/12))*(math.pi/12)
                     if drag else m.free_angle(start) if start is not None else -math.pi/6)
            ex, ey = sx+BOND*math.cos(angle), sy+BOND*math.sin(angle)
            if kind == "chain":
                target = m.extend_chain(start, (sx,sy), angle, max(1, round(math.hypot(x-sx,y-sy)/BOND)))
            else:
                end = m.atom_at(x,y) if drag else m.atom_at(ex,ey)
                if end == start:
                    end = None
                if end is None:
                    end = m.atom_at(ex,ey)
                order = self.tool[1] if kind == "bond" else 1
                target = m.draw_bond(start, end, (sx,sy), (ex,ey),
                                     self.element if kind == "atom" else "C", order,
                                     kind if kind in ("wedge","dash") else None)
        self._touch()
        if target is not None:
            a = m.atoms[target]
            self._move(a.x,a.y)
        else:
            self._move(x,y)

    def _select_component(self):
        self.set_tool(("select",))
        h = self._hover
        if h:
            todo = [h[1]] if h[0] == "atom" else list(h[1])
            connected = set()
            while todo:
                i = todo.pop()
                if i not in connected and i in self.model.atoms:
                    connected.add(i)
                    todo.extend(self.model.neighbors(i))
            self._selected = connected
        else:
            self._selected = set(self.model.atoms)
        self._redraw()

    def _key(self, ev) -> bool:
        key, mods = ev.key(), ev.modifiers()
        Key = QtCore.Qt.Key
        hotkey = ev.text()
        if mods & QtCore.Qt.KeyboardModifier.ShiftModifier and hotkey.isalpha():
            hotkey = hotkey.upper()
        ctrl = bool(mods & QtCore.Qt.KeyboardModifier.ControlModifier)
        if ctrl:
            if key == Key.Key_A:
                self.set_tool(("select",))
                self._selected = set(self.model.atoms)
                self._redraw()
            elif key == Key.Key_Z and not mods & QtCore.Qt.KeyboardModifier.ShiftModifier:
                self.undo()
            elif key == Key.Key_Y or key == Key.Key_Z:
                self.redo()
            elif key == Key.Key_K and mods & QtCore.Qt.KeyboardModifier.ShiftModifier:
                self.clean()
            elif key == Key.Key_V:
                self.paste()
            elif key == Key.Key_C:
                self.copy_smiles()
            else:
                return False
            return True
        h = self._hover
        if key in (Key.Key_Delete, Key.Key_Backspace):
            h = self._hover
            if self._selected and self.tool[0] == "select":
                self.model._save()
                for i in self._selected:
                    self.model.atoms.pop(i, None)
                self.model.bonds = {k:v for k,v in self.model.bonds.items() if not self._selected.intersection(k)}
                self.model.bond_dirs = {k:v for k,v in self.model.bond_dirs.items() if k in self.model.bonds}
                self._selected.clear()
            elif h and h[0] == "atom" and h[1] in self.model.atoms:
                self.model.remove_atom(h[1])
            elif h and h[0] == "bond" and h[1] in self.model.bonds:
                self.model.remove_bond(*h[1])
            else:
                return True
            self._hover = None
            self._touch()
        elif key in (Key.Key_Plus, Key.Key_Minus):
            self._hover_charge(1 if key == Key.Key_Plus else -1)
        elif key in (Key.Key_1, Key.Key_2, Key.Key_3):
            h = self._hover
            if h and h[0] == "bond" and h[1] in self.model.bonds:
                order = {Key.Key_1: 1, Key.Key_2: 2, Key.Key_3: 3}[key]
                self.model.set_bond_order(*h[1], order)
                self._touch()
            elif h and h[0] == "atom" and h[1] in self.model.atoms:
                i = h[1]
                a = self.model.atoms[i]
                if key == Key.Key_2:
                    m = self.model
                    if m.bond_sum(i) == 2 and len(m.neighbors(i)) == 2:
                        angle = m.free_angle(i)
                        m.draw_bond(i,None,(a.x,a.y),(a.x+BOND*math.cos(angle),a.y+BOND*math.sin(angle)),"O",2)
                    else:
                        m.apply_group(i,"C(=O)C")
                    self._touch()
                elif key == Key.Key_1:
                    j = self.model.extend_chain(i,(a.x,a.y),self.model.free_angle(i),1)
                    self._touch()
                    self._move(self.model.atoms[j].x,self.model.atoms[j].y)
                else:
                    self.model.apply_group(i,"c1ccccc1")
                    self._touch()
            else:
                self.set_tool(("draw",) if key == Key.Key_1 else ("bond", 2 if key == Key.Key_2 else 3))
        elif hotkey in ("0","4","5","6","7","8","9") and h and h[0] == "atom" and h[1] in self.model.atoms:
            i = h[1]
            m = self.model
            a = m.atoms[i]
            angle = m.free_angle(i)
            digit = hotkey
            if digit in ("0","4","5","8"):
                j = m.draw_bond(i,None,(a.x,a.y),(a.x+BOND*math.cos(angle),a.y+BOND*math.sin(angle)),
                                order=2 if digit == "8" else 1,
                                direction={"4":"wedge","5":"dash"}.get(digit))
                self._touch()
                self._move(m.atoms[j].x,m.atoms[j].y)
            elif digit in ("6","7"):
                n = 6 if digit == "6" else 5
                if len(m.neighbors(i)) == 2 and m.bond_sum(i) == 2:
                    m.add_ring(n,atom=i)
                else:
                    m.apply_group(i,"C1"+"C"*(n-1)+"1")
                self._touch()
            else:
                m._save()
                for _ in range(2):
                    angle = m.free_angle(i)
                    j = m._atom("C",a.x+BOND*math.cos(angle),a.y+BOND*math.sin(angle))
                    m.bonds[m._key(i,j)] = 1
                self._touch()
        elif h and h[0] == "bond" and h[1] in self.model.bonds and hotkey in ("a","4","5","6","7","8","w","h"):
            if hotkey in ("w","h"):
                self.model.set_bond_dir(*h[1], "wedge" if hotkey=="w" else "dash")
            else:
                self.model.add_ring(6 if hotkey=="a" else int(hotkey),hotkey=="a",bond=h[1])
            self._touch()
        elif hotkey == "x":
            self.set_tool(("draw",))
        elif key in (Key.Key_Return, Key.Key_Enter) and h and h[0] == "atom" and h[1] in self.model.atoms:
            self._edit_label(h[1])
        elif key == Key.Key_Space:
            self._select_component()
        elif key in (Key.Key_Left, Key.Key_Right, Key.Key_Up, Key.Key_Down):
            if h:
                dx, dy = {Key.Key_Left:(-1,0), Key.Key_Right:(1,0), Key.Key_Up:(0,-1), Key.Key_Down:(0,1)}[key]
                m = self.model
                if h[0] == "atom" and h[1] in m.atoms:
                    i = h[1]
                    a = m.atoms[i]
                    candidates = [m.atoms[j] for j in m.neighbors(i)]
                    positions = [((a.x+b.x)/2,(a.y+b.y)/2) for b in candidates]
                    origin = a.x,a.y
                elif h[0] == "bond" and h[1] in m.bonds:
                    a,b = (m.atoms[i] for i in h[1])
                    origin = (a.x+b.x)/2,(a.y+b.y)/2
                    positions = [(a.x,a.y),(b.x,b.y)]
                else:
                    positions = []
                    origin = (0,0)
                forward = [(x,y) for x,y in positions if (x-origin[0])*dx+(y-origin[1])*dy > 0.1]
                if forward:
                    x,y = max(forward,key=lambda p: ((p[0]-origin[0])*dx+(p[1]-origin[1])*dy) /
                               max(math.hypot(p[0]-origin[0],p[1]-origin[1]),1))
                    self._move(x,y)
        elif hotkey in GROUP_KEYS and self._hover and self._hover[0] == "atom" and self._hover[1] in self.model.atoms:
            i = self.model.apply_group(self._hover[1], GROUP_KEYS[hotkey])
            self._touch()
            if i is not None:
                self._move(self.model.atoms[i].x,self.model.atoms[i].y)
        elif (hotkey.upper() in KEYS or hotkey in ("q","w")) and not mods & QtCore.Qt.KeyboardModifier.AltModifier:
            element = {"q":"O","w":"N"}.get(hotkey) or KEYS[hotkey.upper()]
            if self._hover and self._hover[0] == "atom" and self._hover[1] in self.model.atoms:
                self.model.set_element(self._hover[1], element)
                self.element = element
                self._elem_buttons[element].setChecked(True)
                self._tool_buttons[("atom",)].setText(element)
                self._tool_buttons[("atom",)].setToolButtonStyle(QtCore.Qt.ToolButtonStyle.ToolButtonTextOnly)
                self._touch()
                a = self.model.atoms[self._hover[1]]
                self._move(a.x,a.y)
            else:
                self.set_element(element)
        else:
            return False
        return True

    # ---- Zeichnung ----
    def _label(self, i: int) -> str:
        a = self.model.atoms[i]
        h = self.model.implicit_h(i)
        if a.element == "C" and a.charge == 0 and a.h is None and not a.isotope and self.model.neighbors(i):
            return ""
        s = "D" if a.element == "H" and a.isotope == 2 else (f"<sup>{a.isotope}</sup>" if a.isotope else "") + a.element
        s += (("H" + (f"<sub>{h}</sub>" if h > 1 else "")) if h and a.element != "H" else "")
        if a.charge:
            s += "<sup>" + ("" if abs(a.charge) == 1 else str(abs(a.charge))) + ("+" if a.charge > 0 else "−") + "</sup>"
        return s

    def _redraw(self) -> None:
        sc, m = self.scene, self.model
        sc.clear()
        self._rubber = None
        self._selection_rect = None
        self._hover_item = None
        self._ring_preview = None
        errors = m.valence_errors()
        if m.atoms:
            points = [QtCore.QPointF(a.x,a.y) for a in m.atoms.values()]
            bounds = QtGui.QPolygonF(points).boundingRect().adjusted(-160,-160,160,160)
            self.view.setSceneRect(QtCore.QRectF(-600,-400,1200,800).united(bounds))
        self._selected.intersection_update(m.atoms)
        for i in self._selected:
            a = m.atoms[i]
            sc.addEllipse(a.x-10,a.y-10,20,20,QtGui.QPen(QtGui.QColor("#759ace")),QtGui.QBrush(QtGui.QColor("#e2edfa")))
        labelled = {i for i in m.atoms if self._label(i)}
        black = QtGui.QPen(QtGui.QColor("#202020"), 1.8)
        for (i, j), o in m.bonds.items():
            a, b = m.atoms[i], m.atoms[j]
            dx, dy = b.x - a.x, b.y - a.y
            ln = math.hypot(dx, dy) or 1.0
            ux, uy = dx / ln, dy / ln
            x1, y1, x2, y2 = a.x, a.y, b.x, b.y
            if i in labelled:
                x1, y1 = x1 + ux * 10, y1 + uy * 10
            if j in labelled:
                x2, y2 = x2 - ux * 10, y2 - uy * 10
            nx, ny = -uy, ux
            direction = m.bond_dirs.get((i, j))
            if direction == "either":  # E/Z unbestimmt: gekreuzte Doppelbindung
                for s in (1, -1):
                    sc.addLine(x1 + nx*2.5*s, y1 + ny*2.5*s, x2 - nx*2.5*s, y2 - ny*2.5*s, black)
                continue
            if direction:
                if direction.endswith("_reverse"):
                    x1,y1,x2,y2 = x2,y2,x1,y1
                if direction.startswith("wedge"):
                    cx, cy = (x1+x2)/2, (y1+y2)/2
                    poly = QtGui.QPolygonF([
                        QtCore.QPointF(x1, y1),
                        QtCore.QPointF(x2-nx*4, y2-ny*4),
                        QtCore.QPointF(x2+nx*4, y2+ny*4),
                    ])
                    sc.addPolygon(poly, QtGui.QPen(QtGui.QColor("#202020"), 1.2),
                                  QtGui.QBrush(QtGui.QColor("#202020")))
                else:
                    for step in range(1, 8):
                        f = step/8
                        cx, cy = x1+(x2-x1)*f, y1+(y2-y1)*f
                        sc.addLine(cx-nx*4*f, cy-ny*4*f, cx+nx*4*f, cy+ny*4*f, black)
                continue
            if o == 2:
                # Kürzester alternativer Pfad identifiziert die Ringinnenseite.
                paths = [[i]]
                seen = {i}
                ring = None
                while paths and not ring:
                    path = paths.pop(0)
                    for k in m.neighbors(path[-1]):
                        if {path[-1],k} == {i,j} or k in seen:
                            continue
                        if k == j:
                            ring = path+[j]
                            break
                        seen.add(k)
                        paths.append(path+[k])
                if ring:
                    cx = sum(m.atoms[k].x for k in ring)/len(ring)
                    cy = sum(m.atoms[k].y for k in ring)/len(ring)
                    offset = 4 if (cx-a.x)*nx+(cy-a.y)*ny > 0 else -4
                    sc.addLine(x1,y1,x2,y2,black)
                    sc.addLine(x1+ux*6+nx*offset,y1+uy*6+ny*offset,
                               x2-ux*6+nx*offset,y2-uy*6+ny*offset,black)
                    continue
            for off in {1: (0,), 2: (-2.5, 2.5), 3: (-4, 0, 4)}[o]:
                sc.addLine(x1 + nx * off, y1 + ny * off, x2 + nx * off, y2 + ny * off, black)
        for i, a in m.atoms.items():
            bad = i in errors
            if bad:
                ring = sc.addEllipse(a.x - 12, a.y - 12, 24, 24, QtGui.QPen(QtGui.QColor("#e00000"), 2))
                ring.setToolTip(tr("Valenzfehler") + ": " + tr("Atom hat zu viele oder zu wenige Bindungen."))
            html = self._label(i)
            if html:
                t = sc.addText("")
                f = QtGui.QFont("Arial")
                f.setPixelSize(14)
                t.document().setDocumentMargin(1)
                t.setFont(f)
                t.setHtml(html)
                t.setDefaultTextColor(QtGui.QColor("#e00000" if bad else COLORS.get(a.element, "#202020")))
                r = t.boundingRect()
                sc.addRect(a.x-r.width()/2-2, a.y-r.height()/2-1, r.width()+4, r.height()+2,
                           QtGui.QPen(QtGui.QColor("white"), 0),
                           QtGui.QBrush(QtGui.QColor("white")))
                t.setZValue(2)
                t.setPos(a.x - r.width() / 2, a.y - r.height() / 2)
        smi = None
        mol = None
        if m.atoms:
            try:
                mol = m.to_rdkit()
                smi = core._rdkit().MolToSmiles(mol) if mol is not None else None
            except Exception:
                smi = None
            if smi:
                from rdkit.Chem import rdMolDescriptors, Descriptors
                formula = rdMolDescriptors.CalcMolFormula(mol)
                self.status.setText(f"{formula}  ·  M = {Descriptors.MolWt(mol):.3f} g/mol  ·  {rdMolDescriptors.CalcExactMolWt(mol):.4f} Da  ·  {smi}")
            else:
                self.status.setText(tr("Ungültige Struktur (Valenz)") if errors else tr("Ungültige Struktur"))
        else:
            self.status.setText("")


class EditorDialog(QtWidgets.QDialog):
    """Struktureditor mit OK/Abbrechen; `molecule()` liefert das Ergebnis (oder None)."""

    def __init__(self, parent=None, molecule: core.Molecule | None = None) -> None:
        super().__init__(parent)
        self.setWindowTitle(tr("Struktureditor"))
        self.editor = StructureEditor()
        if molecule is not None:
            self.editor.set_molecule(molecule)
        box = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok
                                         | QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        box.accepted.connect(self.accept)
        box.rejected.connect(self.reject)
        lay = QtWidgets.QVBoxLayout(self)
        lay.addWidget(self.editor)
        lay.addWidget(box)
        self.resize(760, 560)

    def molecule(self) -> core.Molecule | None:
        return self.editor.molecule()
