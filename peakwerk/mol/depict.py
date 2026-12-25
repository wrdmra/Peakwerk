"""Strukturbild (SVG) mit Zahlen an den Atomen, z. B. chemische Verschiebungen.

RDKit setzt Atomnotizen je nach Platz verschieden weit weg und an wechselnde Seiten. Hier steht jede Zahl waagerecht in
der größten Lücke zwischen den Bindungen, mit gleichem Abstand zum Atom bzw. zum Atomsymbol."""
from __future__ import annotations

import math
import re

import numpy as np

BOND = 46.0  # Bindungslänge
FONT = 14.0
GAP = 7.0  # Abstand Atom – Zahl
GAP_SYMBOL = 4.0  # neben einem Atomsymbol; wirkt gleich weit, weil der Buchstabe schon Luft hat
CLEAR = 3.5  # Mindestabstand der Zahl zu Bindungen, Symbolen und anderen Zahlen
MARGIN = 12.0
MIN_SIZE = (600.0, 200.0)  # kleine Moleküle werden dadurch nicht aufgeblasen
COLOR = "#1f6f9f"

Box = tuple[float, float, float, float]  # links, oben, rechts, unten


def _segment_points(p: tuple[float, float], q: tuple[float, float]) -> list[Box]:
    n = max(1, math.ceil(math.dist(p, q) / 2))
    pts = [(p[0] + (q[0] - p[0]) * k / n, p[1] + (q[1] - p[1]) * k / n) for k in range(n + 1)]
    return [(x, y, x, y) for x, y in pts]


def _text_box(text: str, x: float, y: float) -> Box:
    w = FONT * sum(0.25 if c in ",. " else 0.4 if c == "/" else 0.56 for c in text) / 2
    return x - w, y - 0.37 * FONT, x + w, y + 0.37 * FONT


def _drawn(svg: str) -> tuple[dict[int, Box], list[Box]]:
    """Umrisse der Atomsymbole und Punkte entlang aller gezeichneten Bindungsstriche."""
    symbols: dict[int, Box] = {}
    bonds: list[Box] = []
    for cls, d in re.findall(r"<path class='([^']*)' d='([^']*)'", svg):
        num = [float(v) for v in re.findall(r"-?\d+\.?\d*", d)]
        pts = list(zip(num[::2], num[1::2]))
        if cls.startswith("bond-"):
            for p, q in zip(pts, pts[1:]):
                bonds += _segment_points(p, q)
        elif m := re.fullmatch(r"atom-(\d+)", cls):
            old = symbols.get(int(m[1]))
            xs, ys = [p[0] for p in pts], [p[1] for p in pts]
            box = min(xs), min(ys), max(xs), max(ys)
            symbols[int(m[1])] = box if old is None else (*map(min, old[:2], box[:2]), *map(max, old[2:], box[2:]))
    return symbols, bonds


def _place(text: str, pos: tuple[float, float], own: Box, nbrs: list[tuple[float, float]],
           obstacles: list[Box]) -> tuple[float, float]:
    """Mittelpunkt der Zahl: Richtung mit viel Platz, dort so nah wie der einheitliche Abstand erlaubt."""
    bonds = [math.atan2(y - pos[1], x - pos[0]) for x, y in nbrs]
    free = [(min((abs(math.remainder(a - b, math.tau)) for b in bonds), default=math.pi), a)
            for a in (math.radians(k) for k in range(-90, 270, 5))]
    widest = max(f for f, _ in free)
    gap = GAP if own[0] == own[2] else GAP_SYMBOL
    w, h = _text_box(text, 0, 0)[2:]
    steps = np.arange(0, 70, 0.5)
    blocks = np.array([own, *obstacles])
    blocks = blocks[(blocks[:, 0] < pos[0] + 110) & (blocks[:, 2] > pos[0] - 110)
                    & (blocks[:, 1] < pos[1] + 110) & (blocks[:, 3] > pos[1] - 110)]  # own bleibt Zeile 0
    best = None
    for f, a in free:
        turn = math.degrees(widest - f)
        if turn > 60 or best and 0.12 * turn >= best[0] - 1e-6:  # kann nicht mehr besser werden
            continue
        x, y = pos[0] + steps * math.cos(a), pos[1] + steps * math.sin(a)
        dx = np.maximum(np.maximum(x[:, None] - w - blocks[:, 2], blocks[:, 0] - x[:, None] - w), 0)
        dy = np.maximum(np.maximum(y[:, None] - h - blocks[:, 3], blocks[:, 1] - y[:, None] - h), 0)
        dist = np.hypot(dx, dy)
        ok = (dist[:, 0] >= gap) & (dist[:, 1:] >= CLEAR).all(axis=1)
        if not ok.any():
            continue
        k = int(ok.argmax())
        c = float(x[k]), float(y[k])
        cost = dist[k, 0] - gap + 0.12 * turn
        if best is None or cost < best[0] - 1e-6:
            best = cost, c
    if best:
        return best[1]
    a = max(free)[1]  # shortcut: völlig zugebaute Atome überlappen, Hinweislinien nachrüsten, falls das vorkommt
    return pos[0] + 2 * GAP * math.cos(a), pos[1] + 2 * GAP * math.sin(a)


def labelled(mol, labels: dict[int, str], color: str = COLOR, positions: dict | None = None) -> str:
    """SVG der Struktur (RDKit-Molekül, Bindungen auf 30°-Raster) mit ``labels`` (Atomindex → Text).
    ``positions`` wird, falls übergeben, mit Atomindex → (x, y) in SVG-Koordinaten gefüllt (für Klicktreffer)."""
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    from rdkit.Chem.Draw import rdMolDraw2D

    mol = Chem.Mol(mol)
    rdDepictor.Compute2DCoords(mol)
    rdDepictor.StraightenDepiction(mol)
    drawer = rdMolDraw2D.MolDraw2DSVG(-1, -1)
    options = drawer.drawOptions()
    options.clearBackground = False
    options.scalingFactor = BOND / 1.5  # RDKit zeichnet mit 1,5 Å je Bindung
    options.fixedFontSize = 16
    options.useBWAtomPalette()  # Farbe bleibt den Zahlen vorbehalten
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
    drawer.FinishDrawing()
    svg = drawer.GetDrawingText()

    symbols, bonds = _drawn(svg)
    pos = {i: (p.x, p.y) for i in range(mol.GetNumAtoms()) for p in [drawer.GetDrawCoords(i)]}
    if positions is not None:
        positions.update(pos)
    placed: dict[int, Box] = {}
    texts = []
    for i in sorted((i for i in labels if i in pos), key=lambda i: (-mol.GetAtomWithIdx(i).GetDegree(), i)):
        own = symbols.get(i, (*pos[i], *pos[i]))
        nbrs = [pos[n.GetIdx()] for n in mol.GetAtomWithIdx(i).GetNeighbors()]
        obstacles = bonds + [b for k, b in symbols.items() if k != i] + list(placed.values())
        x, y = _place(labels[i], pos[i], own, nbrs, obstacles)
        placed[i] = _text_box(labels[i], x, y)
        texts.append(f"<text class='label-{i}' x='{x:.1f}' y='{y + 0.36 * FONT:.1f}' text-anchor='middle' "
                     f"font-family='Segoe UI, sans-serif' font-size='{FONT:g}' fill='{color}'>{labels[i]}</text>")

    boxes = [*bonds, *symbols.values(), *placed.values(), *((*p, *p) for p in pos.values())]
    left, top = min(b[0] for b in boxes) - MARGIN, min(b[1] for b in boxes) - MARGIN
    w, h = max(b[2] for b in boxes) + MARGIN - left, max(b[3] for b in boxes) + MARGIN - top
    full_w, full_h = max(w, MIN_SIZE[0]), max(h, MIN_SIZE[1])
    view = f"{left - (full_w - w) / 2:.1f} {top - (full_h - h) / 2:.1f} {full_w:.1f} {full_h:.1f}"
    svg = re.sub(r"width='[^']*' height='[^']*' viewBox='[^']*'",
                 f"width='{full_w:.0f}px' height='{full_h:.0f}px' viewBox='{view}'", svg, count=1)
    return svg.replace("</svg>", "\n".join(texts) + "\n</svg>")
