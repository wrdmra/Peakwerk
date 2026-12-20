"""Struktureditor: Moleküle zeichnen (Atome, Bindungen, Ringvorlagen, Ladung), Austausch über Zwischenablage und Dateien.
`Structure` ist das Datenmodell ohne Qt, `StructureEditor` die Oberfläche auf QGraphicsScene. RDKit wird nur lazy geladen."""

from __future__ import annotations

import copy
import itertools
import math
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
COLORS = {"N": "#1f3fbf", "O": "#d05a00", "S": "#a08000", "P": "#a05000", "F": "#2a8a2a", "Cl": "#2a8a2a", "Br": "#2a8a2a",
          "I": "#2a8a2a"}


@dataclass
class Atom:
    element: str = "C"
    charge: int = 0
    x: float = 0.0
    y: float = 0.0
    h: int | None = None  # explizite H-Zahl; None = automatisch auffüllen


def _allowed(a: Atom) -> list[int]:
    """Wertigkeiten, die das Atom mit seiner Ladung haben darf (C und H: Ladung senkt, sonst verschiebt sie)."""
    base = VALENCE[a.element]
    if a.element in ("C", "H"):
        return [max(v - abs(a.charge), 0) for v in base]
    return [max(v + a.charge, 0) for v in base]


class Structure:
    """Zeichnung als Atom- und Bindungsliste mit Undo/Redo. y wächst nach unten (Bildschirm)."""

    def __init__(self) -> None:
        self.atoms: dict[int, Atom] = {}
        self.bonds: dict[tuple[int, int], int] = {}  # (kleinere Id, größere Id) -> Ordnung 1..3
        self.bond_dirs: dict[tuple[int, int], str] = {}  # wedge | dash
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
        for k in range(12):
            ang = k * math.pi / 6
            px, py = a.x + BOND * math.cos(ang), a.y + BOND * math.sin(ang)
            d = min([math.hypot(o.x - px, o.y - py) for j, o in self.atoms.items() if j != i] or [1e9])
            if round(d, 1) > round(best_d, 1):
                best, best_d = ang, d
        return best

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
        self.bond_dirs[k] = direction
        return True

    def set_atom_position(self, i: int, x: float, y: float) -> bool:
        if i not in self.atoms:
            return False
        self._save()
        self.atoms[i].x, self.atoms[i].y = x, y
        return True

    def set_element(self, i: int, element: str) -> None:
        if i in self.atoms and element in VALENCE and self.atoms[i].element != element:
            self._save()
            self.atoms[i].element = element

    def change_charge(self, i: int, delta: int) -> None:
        if i in self.atoms:
            self._save()
            self.atoms[i].charge = max(-3, min(3, self.atoms[i].charge + delta))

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
        out = set()
        for i, a in self.atoms.items():
            s = self.bond_sum(i) + (a.h or 0)
            if not any(v >= s for v in _allowed(a)):
                out.add(i)
        return out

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
            if a.h is not None:
                ra.SetNumExplicitHs(a.h)
                ra.SetNoImplicit(True)
            idx[i] = m.AddAtom(ra)
        kinds = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}
        for (a, b), o in self.bonds.items():
            m.AddBond(idx[a], idx[b], kinds[o])
            direction = self.bond_dirs.get((a, b))
            if direction:
                rbond = m.GetBondBetweenAtoms(idx[a], idx[b])
                rbond.SetBondDir(Chem.BondDir.BEGINDASH if direction == "dash" else Chem.BondDir.BEGINWEDGE)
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
        werden 2D-Koordinaten berechnet. # shortcut: Stereo (Keile) und Radikale gehen verloren, bei Bedarf nachrüsten."""
        from rdkit.Chem import rdDepictor

        Chem = core._rdkit()
        mol = Chem.Mol(mol)
        Chem.Kekulize(mol, clearAromaticFlags=True)
        if depict or mol.GetNumConformers() == 0 or not any(abs(p[0]) + abs(p[1]) > 1e-6
                                                             for p in mol.GetConformer().GetPositions()):
            rdDepictor.Compute2DCoords(mol)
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
            i = self._atom(sym if sym in VALENCE else "C", (pos[a.GetIdx()][0] - cx) * scale, -(pos[a.GetIdx()][1] - cy) * scale)
            self.atoms[i].charge = a.GetFormalCharge()
        for b in mol.GetBonds():
            o = {Chem.BondType.DOUBLE: 2, Chem.BondType.TRIPLE: 3}.get(b.GetBondType(), 1)
            k = self._key(b.GetBeginAtomIdx(), b.GetEndAtomIdx())
            self.bonds[k] = o
            if b.GetBondDir() == Chem.BondDir.BEGINWEDGE:
                self.bond_dirs[k] = "wedge"
            elif b.GetBondDir() == Chem.BondDir.BEGINDASH:
                self.bond_dirs[k] = "dash"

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
        """Aufräumen: RDKit berechnet die 2D-Koordinaten neu (Ids und Bindungen bleiben)."""
        from rdkit.Chem import rdDepictor

        m = self.to_rdkit(sanitize=False)
        if m is None:
            return
        self._save()
        rdDepictor.Compute2DCoords(m)
        pos = m.GetConformer().GetPositions()
        n = len(pos)
        cx, cy = sum(p[0] for p in pos) / n, sum(p[1] for p in pos) / n
        for k, i in enumerate(sorted(self.atoms)):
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
        self.ed = ed
        self.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing)
        self.setBackgroundBrush(QtGui.QColor("white"))
        self.setMouseTracking(True)
        self.setFocusPolicy(QtCore.Qt.FocusPolicy.StrongFocus)
        self.setMinimumSize(420, 320)
        self.setSceneRect(-600, -400, 1200, 800)
        self.centerOn(0, 0)

    def _pos(self, ev) -> tuple[float, float]:
        p = self.mapToScene(ev.position().toPoint())
        return p.x(), p.y()

    def drawBackground(self, painter: QtGui.QPainter, rect: QtCore.QRectF) -> None:
        painter.fillRect(rect, QtGui.QColor("white"))
        grid = 20.0
        left = math.floor(rect.left()/grid)*grid
        top = math.floor(rect.top()/grid)*grid
        painter.setPen(QtGui.QPen(QtGui.QColor("#e8edf2"), 0.6))
        x = left
        while x <= rect.right():
            painter.drawLine(QtCore.QLineF(x, rect.top(), x, rect.bottom()))
            x += grid
        y = top
        while y <= rect.bottom():
            painter.drawLine(QtCore.QLineF(rect.left(), y, rect.right(), y))
            y += grid
        painter.setPen(QtGui.QPen(QtGui.QColor("#d8e0e7"), 0.8))
        major = 100.0
        x = math.floor(rect.left()/major)*major
        while x <= rect.right():
            painter.drawLine(QtCore.QLineF(x, rect.top(), x, rect.bottom()))
            x += major
        y = math.floor(rect.top()/major)*major
        while y <= rect.bottom():
            painter.drawLine(QtCore.QLineF(rect.left(), y, rect.right(), y))
            y += major

    def mousePressEvent(self, ev):
        self.setFocus()
        if ev.button() == QtCore.Qt.MouseButton.LeftButton:
            self.ed._press(*self._pos(ev))
        elif ev.button() == QtCore.Qt.MouseButton.MiddleButton:
            self.setDragMode(QtWidgets.QGraphicsView.DragMode.ScrollHandDrag)
            super().mousePressEvent(ev)

    def mouseMoveEvent(self, ev):
        if ev.buttons() & QtCore.Qt.MouseButton.MiddleButton:
            super().mouseMoveEvent(ev)
        else:
            self.ed._move(*self._pos(ev))

    def mouseReleaseEvent(self, ev):
        if ev.button() == QtCore.Qt.MouseButton.LeftButton:
            self.ed._release(*self._pos(ev))
        elif ev.button() == QtCore.Qt.MouseButton.MiddleButton:
            super().mouseReleaseEvent(ev)
            self.setDragMode(QtWidgets.QGraphicsView.DragMode.NoDrag)

    def wheelEvent(self, ev):
        factor = 1.15 if ev.angleDelta().y() > 0 else 1 / 1.15
        self.scale(factor, factor)

    def keyPressEvent(self, ev):
        if ev.key() == QtCore.Qt.Key.Key_Space:
            self.setDragMode(QtWidgets.QGraphicsView.DragMode.ScrollHandDrag)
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
        self.element = "C"
        self.tool = ("draw",)  # ("draw",) | ("erase",) | ("ring", n, aromatisch)
        self._press_at: tuple[float, float] | None = None
        self._press_atom: int | None = None
        self._hover: tuple | None = None
        self._rubber: QtWidgets.QGraphicsLineItem | None = None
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
        pm = QtGui.QPixmap(32, 32)
        pm.fill(QtGui.QColor(QtCore.Qt.GlobalColor.transparent))
        p = QtGui.QPainter(pm)
        p.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing)
        pen = QtGui.QPen(QtGui.QColor("#202020"), 1.8)
        p.setPen(pen)
        name = kind[0]
        if name == "select":
            p.setPen(QtGui.QPen(QtGui.QColor("#202020"), 1.2, QtCore.Qt.PenStyle.DashLine))
            p.drawRect(7, 7, 18, 18)
        elif name == "erase":
            p.setPen(QtGui.QPen(QtGui.QColor("#202020"), 1.6))
            p.drawLine(8, 24, 24, 8)
            p.drawLine(24, 24, 8, 8)
        elif name == "bond":
            order = kind[1]
            for off in {1: (0,), 2: (-2.5, 2.5), 3: (-4, 0, 4)}[order]:
                p.drawLine(7, 16 + off, 25, 16 + off)
        elif name in ("wedge", "dash"):
            p.setPen(QtGui.QPen(QtGui.QColor("#202020"), 1.4))
            p.drawLine(7, 24, 25, 8)
            if name == "wedge":
                poly = QtGui.QPolygonF([QtCore.QPointF(7, 24), QtCore.QPointF(14, 17), QtCore.QPointF(8, 20)])
                p.setBrush(QtGui.QColor("#202020"))
                p.drawPolygon(poly)
            else:
                p.setPen(QtGui.QPen(QtGui.QColor("#202020"), 1.2, QtCore.Qt.PenStyle.DashLine))
                p.drawLine(7, 24, 25, 8)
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
                p.drawLine(pts[1].x(), pts[1].y(), pts[3].x(), pts[3].y())
                p.drawLine(pts[2].x(), pts[2].y(), pts[4].x(), pts[4].y())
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
            b.setIconSize(QtCore.QSize(28, 28))
            b.setCheckable(True)
            b.setAutoRaise(True)
            b.setToolTip(tr(tip))
            b.clicked.connect(lambda _=False, t=tool: self.set_tool(t))
            self._tool_group.addButton(b)
            self._tool_buttons[tool] = b
            return b

        def action_btn(label, fn, tip):
            b = QtWidgets.QToolButton()
            b.setText(label)
            b.setToolTip(tr(tip))
            b.clicked.connect(lambda _=False: fn())
            return b

        self._toolbar = QtWidgets.QToolBar()
        self._toolbar.setOrientation(QtCore.Qt.Orientation.Vertical)
        self._toolbar.setMovable(False)
        self._toolbar.setIconSize(QtCore.QSize(28, 28))
        self._toolbar.setToolButtonStyle(QtCore.Qt.ToolButtonStyle.ToolButtonIconOnly)

        select = tool_btn(("select",), "Auswahl verschieben (V)")
        erase = tool_btn(("erase",), "Radierer (Entf)")
        for tool in (("bond", 1), ("bond", 2), ("bond", 3)):
            pass
        single = tool_btn(("draw",), "Einfachbindung / Atom setzen (X)")
        double = tool_btn(("bond", 2), "Doppelbindung (2)")
        triple = tool_btn(("bond", 3), "Dreifachbindung (3)")
        wedge = tool_btn(("wedge",), "Keilbindung")
        dash = tool_btn(("dash",), "Gestrichelte Keilbindung")
        chain = tool_btn(("chain",), "Kette")
        plus = tool_btn(("charge_plus",), "Positive Ladung (+)")
        minus = tool_btn(("charge_minus",), "Negative Ladung (−)")
        for b in (select, erase, single, double, triple, wedge, dash, chain, plus, minus):
            self._toolbar.addWidget(b)
        self._toolbar.addSeparator()
        rings = [tool_btn(("ring", n, False), "{n}-Ring".format(n=n)) for n in range(3, 9)]
        benzene = tool_btn(("ring", 6, True), "Benzol")
        for b in (*rings, benzene):
            self._toolbar.addWidget(b)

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
            top.addWidget(b)
        top.addStretch(1)
        top.addWidget(action_btn(tr("Rückgängig"), self.undo, "Strg+Z"))
        top.addWidget(action_btn(tr("Wiederholen"), self.redo, "Strg+Y"))
        top.addWidget(action_btn(tr("Aufräumen"), self.clean, "2D-Koordinaten neu berechnen (RDKit)"))
        top.addWidget(action_btn(tr("Leeren"), self.clear, "Zeichnung verwerfen"))
        top.addWidget(action_btn(tr("Einfügen"), self.paste, "SMILES oder Molfile aus der Zwischenablage (Strg+V)"))
        top.addWidget(action_btn(tr("Kopieren"), self.copy_smiles, "Strg+C"))
        export = QtWidgets.QToolButton()
        export.setText(tr("Exportieren"))
        export.setPopupMode(QtWidgets.QToolButton.ToolButtonPopupMode.InstantPopup)
        menu = QtWidgets.QMenu(export)
        menu.addAction(tr("Molfile…"), lambda: self.export_molfile())
        menu.addAction(tr("SMILES…"), lambda: self.export_smiles())
        menu.addAction("SVG…", lambda: self.export_svg())
        export.setMenu(menu)
        top.addWidget(export)
        single.setChecked(True)
        self._elem_buttons["C"].setChecked(True)

    def set_tool(self, tool: tuple) -> None:
        self.tool = tool
        if tool in self._tool_buttons:
            self._tool_buttons[tool].setChecked(True)

    def set_element(self, el: str) -> None:
        self.element = el
        if el in self._elem_buttons:
            self._elem_buttons[el].setChecked(True)
        self.set_tool(("draw",))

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
        self._touch()

    def clean(self) -> None:
        self.model.clean()
        self._touch()
        QtCore.QTimer.singleShot(0, self._fit)

    def _hover_charge(self, d: int) -> None:
        if self._hover and self._hover[0] == "atom" and self._hover[1] in self.model.atoms:
            self.model.change_charge(self._hover[1], d)
            self._touch()

    def _emit(self) -> None:
        self.changed.emit(self.molecule())

    def molecule(self) -> core.Molecule | None:
        return self.model.molecule()

    def set_molecule(self, m: core.Molecule) -> None:
        """Molekül laden (kein `changed`; die Außenwelt hat es ja schon)."""
        if self.model.from_smiles(m.smiles):
            self._redraw()
            self._timer.stop()
            QtCore.QTimer.singleShot(0, self._fit)

    def _fit(self) -> None:
        if self.model.atoms:
            rect = self.scene.itemsBoundingRect().adjusted(-40, -40, 40, 40)
            self.view.fitInView(rect, QtCore.Qt.AspectRatioMode.KeepAspectRatio)

    # ---- Austausch ----
    def load_text(self, text: str) -> bool:
        kind = core.kind(text) if text and text.strip() else ""
        ok = {"molfile": self.model.from_molblock, "smiles": self.model.from_smiles,
              "inchi": self.model.from_inchi}.get(kind, lambda t: False)(text)
        if ok:
            self._touch()
            QtCore.QTimer.singleShot(0, self._fit)
        else:
            self.status.setText(tr("Zwischenablage enthält weder SMILES noch Molfile."))
        return ok

    def paste(self) -> bool:
        """SMILES oder Molfile aus der Zwischenablage (Molfile-MIME von ChemDraw vor Text)."""
        text = _clip_data(QtWidgets.QApplication.clipboard().mimeData())
        return self.load_text(text or "")

    def copy_smiles(self) -> None:
        s = self.model.smiles()
        if s:
            QtWidgets.QApplication.clipboard().setText(s)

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
        Path(path).write_text(text, encoding="utf-8")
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
        if self._press_at is not None and self.tool[0] in ("draw", "bond", "wedge", "dash", "chain", "select"):
            if self._rubber is None:
                self._rubber = self.scene.addLine(0, 0, 0, 0, QtGui.QPen(QtGui.QColor("#888"), 1, QtCore.Qt.PenStyle.DashLine))
            a = m.atoms.get(self._press_atom)
            sx, sy = (a.x, a.y) if a else self._press_at
            if self.tool[0] in ("draw", "bond", "wedge", "dash", "chain") and math.hypot(x-sx, y-sy) > 2:
                ang = round(math.atan2(y-sy, x-sx) / (math.pi/12)) * (math.pi/12)
                endx, endy = sx + BOND * math.cos(ang), sy + BOND * math.sin(ang)
                self._rubber.setLine(sx, sy, endx, endy)
            else:
                self._rubber.setLine(sx, sy, x, y)
            return
        if self._ring_preview is not None:
            self.scene.removeItem(self._ring_preview)
            self._ring_preview = None
        if self.tool[0] == "ring" and self._press_at is None:
            n = self.tool[1]
            r = BOND/(2*math.sin(math.pi/n))
            pts = [QtCore.QPointF(x+r*math.cos(-math.pi/2+k*2*math.pi/n),
                                  y+r*math.sin(-math.pi/2+k*2*math.pi/n)) for k in range(n)]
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
        drag = math.hypot(x - px, y - py) > 6
        if self._rubber is not None:
            self.scene.removeItem(self._rubber)
            self._rubber = None
        kind = self.tool[0]
        if kind == "select":
            if start is not None and drag:
                m.set_atom_position(start, x, y)
        elif kind == "erase":
            bond = m.bond_at(px, py)
            if start is not None:
                m.remove_atom(start)
            elif bond:
                m.remove_bond(*bond)
        elif kind == "ring":
            n, arom = self.tool[1], self.tool[2]
            bond = m.bond_at(px, py)
            if start is not None:
                m.add_ring(n, arom, atom=start)
            elif bond:
                m.add_ring(n, arom, bond=bond)
            else:
                m.add_ring(n, arom, pos=(px, py))
        elif kind == "charge_plus":
            if start is not None:
                m.change_charge(start, 1)
        elif kind == "charge_minus":
            if start is not None:
                m.change_charge(start, -1)
        elif kind in ("wedge", "dash") and m.bond_at(px, py):
            m.set_bond_dir(*m.bond_at(px, py), "wedge" if kind == "wedge" else "dash")
        elif kind in ("wedge", "dash"):
            if drag:
                ang = round(math.atan2(y-py, x-px)/(math.pi/12))*(math.pi/12)
                ex, ey = px + BOND*math.cos(ang), py + BOND*math.sin(ang)
                end = m.atom_at(ex, ey)
                if start is None:
                    start = m.add_atom("C", px, py)
                    end = m.add_bonded_atom(start, self.element, ex, ey)
                    m.set_bond_dir(start, end, "wedge" if kind == "wedge" else "dash")
                elif end is not None and end != start:
                    m.add_bond(start, end)
                    m.set_bond_dir(start, end, "wedge" if kind == "wedge" else "dash")
                else:
                    end = m.add_bonded_atom(start, self.element, ex, ey)
                    m.set_bond_dir(start, end, "wedge" if kind == "wedge" else "dash")
        elif kind == "bond":
            bond = m.bond_at(px, py)
            if drag:
                end = m.atom_at(x, y)
                if start is None:
                    start = m.add_atom("C", px, py)
                if end is not None and end != start:
                    m.add_bond(start, end, self.tool[1])
                else:
                    ang = round(math.atan2(y-py, x-px)/(math.pi/12))*(math.pi/12)
                    ex, ey = px + BOND*math.cos(ang), py + BOND*math.sin(ang)
                    j = m.add_bonded_atom(start, self.element, ex, ey)
                    m.set_bond_order(start, j, self.tool[1])
            elif bond:
                m.set_bond_order(*bond, self.tool[1])
            elif start is not None:
                m.set_element(start, self.element)
            else:
                m.add_atom("C", px, py)
        elif drag:
            end = m.atom_at(x, y)
            if start is None:
                start = m.add_atom("C", px, py)
            if end is not None and end != start:
                if not m.add_bond(start, end):
                    m.cycle_bond(start, end)
            else:
                a = m.atoms[start]
                ang = round(math.atan2(y - a.y, x - a.x) / (math.pi / 12)) * (math.pi / 12)
                ex, ey = a.x + BOND * math.cos(ang), a.y + BOND * math.sin(ang)
                j = m.add_bonded_atom(start, self.element, ex, ey)
                if self.tool == ("bond", 2):
                    m.set_bond_order(start, j, 2)
                elif self.tool == ("bond", 3):
                    m.set_bond_order(start, j, 3)
        elif start is not None:
            m.set_element(start, self.element)
        elif m.bond_at(px, py):
            m.cycle_bond(*m.bond_at(px, py))
        else:
            m.add_atom("C", px, py)
        self._move(x, y)  # Ziel unter der Maus merken: Tasten (+, −, Entf, Element) wirken auch ohne weitere Bewegung
        self._touch()

    def _key(self, ev) -> bool:
        key, mods = ev.key(), ev.modifiers()
        Key = QtCore.Qt.Key
        ctrl = bool(mods & QtCore.Qt.KeyboardModifier.ControlModifier)
        if ctrl:
            if key == Key.Key_A:
                self.set_tool(("select",))
            elif key == Key.Key_Z and not mods & QtCore.Qt.KeyboardModifier.ShiftModifier:
                self.undo()
            elif key == Key.Key_Y or key == Key.Key_Z:
                self.redo()
            elif key == Key.Key_V:
                self.paste()
            elif key == Key.Key_C:
                self.copy_smiles()
            else:
                return False
            return True
        if key in (Key.Key_Delete, Key.Key_Backspace):
            h = self._hover
            if h and h[0] == "atom" and h[1] in self.model.atoms:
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
            else:
                return True
        elif ev.text().upper() in KEYS and not mods & QtCore.Qt.KeyboardModifier.AltModifier:
            self.set_element(KEYS[ev.text().upper()])
            if self._hover and self._hover[0] == "atom":  # Taste über einem Atom ändert es gleich
                self.model.set_element(self._hover[1], self.element)
                self._touch()
        else:
            return False
        return True

    # ---- Zeichnung ----
    def _label(self, i: int) -> str:
        a = self.model.atoms[i]
        h = self.model.implicit_h(i)
        if a.element == "C" and a.charge == 0 and a.h is None:
            return ""
        s = a.element + (("H" + (f"<sub>{h}</sub>" if h > 1 else "")) if h and a.element != "H" else "")
        if a.charge:
            s += "<sup>" + ("" if abs(a.charge) == 1 else str(abs(a.charge))) + ("+" if a.charge > 0 else "−") + "</sup>"
        return s

    def _redraw(self) -> None:
        sc, m = self.scene, self.model
        sc.clear()
        self._rubber = None
        self._hover_item = None
        self._ring_preview = None
        errors = m.valence_errors()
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
            if direction:
                if direction == "wedge":
                    cx, cy = (x1+x2)/2, (y1+y2)/2
                    poly = QtGui.QPolygonF([
                        QtCore.QPointF(x1+nx*1.5, y1+ny*1.5),
                        QtCore.QPointF(cx-nx*5, cy-ny*5),
                        QtCore.QPointF(cx+nx*5, cy+ny*5),
                    ])
                    sc.addPolygon(poly, QtGui.QPen(QtGui.QColor("#202020"), 1.2),
                                  QtGui.QBrush(QtGui.QColor("#202020")))
                else:
                    sc.addLine(x1, y1, x2, y2, QtGui.QPen(QtGui.QColor("#202020"), 1.8, QtCore.Qt.PenStyle.DashLine))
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
                f = t.font()
                f.setPointSize(11)
                f.setBold(True)
                t.setFont(f)
                t.setHtml(html)
                t.setDefaultTextColor(QtGui.QColor("#e00000" if bad else COLORS.get(a.element, "#202020")))
                r = t.boundingRect()
                sc.addRect(a.x-r.width()/2-2, a.y-r.height()/2-1, r.width()+4, r.height()+2,
                           QtGui.QPen(QtGui.QColor("white"), 0),
                           QtGui.QBrush(QtGui.QColor("white")))
                t.setPos(a.x - r.width() / 2, a.y - r.height() / 2)
        smi = None
        if m.atoms:
            try:
                smi = m.smiles()
            except Exception:
                smi = None
            self.status.setText(smi if smi else (tr("Ungültige Struktur (Valenz)") if errors else tr("Ungültige Struktur")))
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
