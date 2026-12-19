"""CIF-Modul: drehbares Strukturbild (StructurePlot) mit Hilfsklassen."""

from __future__ import annotations

from pathlib import Path
from typing import Callable

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets

from . import core, rings


_BRUSHES: dict[str, QtGui.QBrush] = {}


def _shaded(color: str) -> QtGui.QBrush:
    """Kugel mit Lichtverlauf von links oben (bleibt beim Zoomen erhalten, da relativ zur Kugelgröße)."""
    if color not in _BRUSHES:
        g = QtGui.QRadialGradient(0.35, 0.3, 0.8)
        g.setCoordinateMode(QtGui.QGradient.CoordinateMode.ObjectBoundingMode)
        c = QtGui.QColor(color)
        g.setColorAt(0.0, c.lighter(160) if c.lightness() < 230 else QtGui.QColor("#ffffff"))
        g.setColorAt(0.55, c)
        g.setColorAt(1.0, c.darker(150))
        _BRUSHES[color] = QtGui.QBrush(g)
    return _BRUSHES[color]


class _RotateBox(pg.ViewBox):
    """Linksziehen dreht das Modell (``on_rotate(dx, dy)``), Mausrad zoomt, Doppelklick: Molekül einpassen."""

    def __init__(self) -> None:
        super().__init__(lockAspect=True, enableMenu=False)
        self.on_rotate: Callable[[float, float], None] = lambda dx, dy: None
        self.on_fit: Callable[[], None] = lambda: None
        self.on_click: Callable[[QtCore.QPointF], None] = lambda pos: None

    def mouseDragEvent(self, ev, axis=None):  # noqa: N802
        if ev.button() != QtCore.Qt.MouseButton.LeftButton:
            return super().mouseDragEvent(ev, axis)
        ev.accept()
        d = ev.pos() - ev.lastPos()
        self.on_rotate(d.x(), d.y())

    def mouseClickEvent(self, ev):  # noqa: N802
        if ev.double():
            ev.accept()
            self.on_fit()
        elif ev.button() == QtCore.Qt.MouseButton.LeftButton:
            ev.accept()
            self.on_click(ev.scenePos())


NONMETALS = set("H He B C N O F Ne Si P S Cl Ar Ge As Se Br Kr Sb Te I Xe".split())


_pretty = core.pretty


def _radius(el: str) -> float:
    return 0.22 + 0.25 * core.COV.get(el, 1.5)


class _Label(QtWidgets.QGraphicsItem):
    """Atomname ohne Kasten: dunkle Schrift mit weißem Rand (Halo), immer in Bildschirmpixeln."""

    def __init__(self, text: str, font: QtGui.QFont) -> None:
        super().__init__()
        self.path = QtGui.QPainterPath()
        self.path.addText(0, 0, font, text)
        r = self.path.boundingRect()
        self.path.translate(-r.left(), -r.top())  # (0, 0) = linke obere Ecke
        self.size = (r.width(), r.height())
        self._br = QtCore.QRectF(-3, -3, r.width() + 6, r.height() + 6)
        self.setFlag(QtWidgets.QGraphicsItem.GraphicsItemFlag.ItemIgnoresTransformations)
        self._halo = QtGui.QPen(QtGui.QColor(255, 255, 255, 235), 3.5)
        self._halo.setJoinStyle(QtCore.Qt.PenJoinStyle.RoundJoin)

    def boundingRect(self) -> QtCore.QRectF:  # noqa: N802
        return self._br

    def paint(self, painter: QtGui.QPainter, *_) -> None:
        painter.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing)
        painter.strokePath(self.path, self._halo)
        painter.fillPath(self.path, QtGui.QColor("#11151a"))


# Kandidaten für die Lage eines Namens relativ zum Atom: (dx, dy) in Einheiten von (Atomradius + Abstand),
# Bildschirm-y nach unten; rechts oben zuerst wie üblich
_SPOTS = [(1, -1), (1, 1), (-1, -1), (-1, 1), (0, -1.3), (0, 1.3), (1.3, 0), (-1.3, 0)]


class StructurePlot(pg.PlotWidget):
    """Strukturbild in Parallelprojektion, angelehnt an Olex2: Bindungen zweifarbig nach den Atomen, Atome als
    Kugeln oder 50-%-Ellipsoide nach Tiefe sortiert (vorne verdeckt hinten). Die Zeichenobjekte werden nur bei
    neuer Struktur oder neuen Optionen erzeugt (``redraw``); beim Drehen werden sie nur verschoben (``_update``)."""

    LABEL_MODES = ("automatisch", "alle", "Heteroatome", "keine")
    PROBABILITIES = {f"Ellipsoide ({p} %)": p for p in core.TELP}
    STYLES = ("Ellipsoide (50 %)", "Kugeln und Stäbe", "Stäbe", "Kalotten (van der Waals)",
              "Ellipsoide (30 %)", "Ellipsoide (70 %)", "Ellipsoide (90 %)")

    @property
    def ellipsoids(self) -> bool:
        return self.style in self.PROBABILITIES

    @property
    def factor(self):
        return core.TELP[self.PROBABILITIES[self.style]]

    def color(self, element):
        return self.colors.get(element, core.COLOR.get(element, "#e0a0c0"))

    def bond_key(self, i, j):
        return "–".join(sorted(self.s.labels[k].rstrip("'") for k in (i, j)))

    def atom_color(self, i):
        return self.colors.get("@" + self.s.labels[i].rstrip("'"), self.color(self.s.elements[i]))

    # Hauptachsen-Ringe kosten je anisotropem Atom und Drehschritt Zeit; große Packungen ohne Ringe
    RIM_MAX = 600

    def __init__(self) -> None:
        self.box = _RotateBox()
        super().__init__(viewBox=self.box)
        self.setBackground("w")
        for ax in ("left", "bottom"):
            self.getPlotItem().hideAxis(ax)
        self.s: core.Structure | None = None
        self.rot = np.eye(3)
        self.show_h, self.show_cell = True, False
        self.show_poly = False  # Koordinationspolyeder um Metalle
        self.esd: dict[tuple[str, ...], str] = {}  # CIF-Werte mit Standardabweichung (core.geom_esd)
        self._polys: list[tuple[QtWidgets.QGraphicsPathItem, np.ndarray]] = []
        self.label_mode = "keine"
        self.style = self.STYLES[0]
        self.colors = {}
        self.bond_scale = 1.
        self.widths = {}
        self.offsets = {}
        self._drag = None
        self.fragment: list[int] | None = None  # nur diese Atome zeigen (ein Molekül), None = alle
        self.hb: list[core.HBond] = []
        self.net_edges = []
        self.counts = (1, 1, 1)
        self._ells: list[QtWidgets.QGraphicsEllipseItem] = []
        self._rims: list[QtWidgets.QGraphicsPathItem | None] = []
        self.legend = QtWidgets.QLabel(self)  # Elemente oben links wie in Olex2
        self.legend.setStyleSheet("background: transparent; color: #2f3437; font-size: 13px;")
        self.legend.move(10, 8)
        self._labels: list[_Label] = []
        self._label_atoms: list[int] = []
        self._bond_items: list[tuple[pg.PlotDataItem, np.ndarray, np.ndarray]] = []
        self.hb_item = pg.PlotDataItem(pen=pg.mkPen("#3a7bd5", width=1.4, style=QtCore.Qt.PenStyle.DashLine),
                                       connect="pairs")
        self.metal_item = pg.PlotDataItem(pen=pg.mkPen("#4a5a8a", width=1.2), connect="pairs")  # M···M dünn
        self.cell_item = pg.PlotDataItem(pen=pg.mkPen("#b8b6b0", width=1, style=QtCore.Qt.PenStyle.DashLine),
                                         connect="pairs")
        self.atom_item = pg.ScatterPlotItem(pxMode=False)
        self.overlay_xyz = np.empty((0, 3))
        self.overlay_bonds = []
        self.overlay_atoms = pg.ScatterPlotItem(size=8, brush=pg.mkBrush(220, 100, 30, 140), pen=None)
        self.overlay_lines = pg.PlotDataItem(pen=pg.mkPen("#dc641e", width=2), connect="pairs")
        for item in (self.overlay_lines, self.overlay_atoms):
            item.setZValue(7)
            self.addItem(item)
        self.peaks = np.empty((0, 3))
        self.show_peaks = False
        self.peak_item = pg.ScatterPlotItem(symbol="d", size=12, brush="#bf2875", pen="w")
        self.peak_label = pg.TextItem(color="#bf2875", anchor=(0.5, 1))
        self.peak_index = None
        self.surfaces: list[tuple[np.ndarray, np.ndarray, str]] = []  # Isoflächen: (kartesisch Å, Dreiecke, Farbe)
        self.surface_opacity = .35
        self.surface_items = [QtWidgets.QGraphicsPathItem() for _ in range(2)]
        for it in self.surface_items:
            it.setZValue(4)  # über den Atomen, halbtransparent
            self.addItem(it)
        for z, it in ((-3, self.cell_item), (-2, self.hb_item), (-0.8, self.metal_item),
                      (1, self.atom_item), (5, self.peak_item), (6, self.peak_label)):
            it.setZValue(z)
            self.addItem(it)
        self._axes = [pg.TextItem(n, color="#9a9893", anchor=(0.5, 0.5)) for n in "abc"]
        for it in self._axes:
            it.setZValue(3)
            self.addItem(it)
        self.box.on_rotate = self._rotate
        self.box.on_fit = self.fit
        self.box.on_click = self._clicked
        self.selection: list[int] = []  # angeklickte Atome (Messen wie in Olex2)
        self.sel_item = pg.ScatterPlotItem(pxMode=False, brush=pg.mkBrush(None),
                                           pen=pg.mkPen("#e67e22", width=2.5))
        self.sel_line = pg.PlotDataItem(pen=pg.mkPen("#e67e22", width=1.5, style=QtCore.Qt.PenStyle.DashLine))
        for z, it in ((4, self.sel_item), (3.9, self.sel_line)):
            it.setZValue(z)
            self.addItem(it)
        self.measure_label = QtWidgets.QLabel(self)
        self.measure_label.setTextFormat(QtCore.Qt.TextFormat.PlainText)
        self.measure_label.setWordWrap(True)
        self.measure_label.setStyleSheet("background: rgba(255,255,255,225); color: #11151a; font-size: 13px;"
                                         "border: 1px solid #e67e22; border-radius: 4px; padding: 3px 6px;")
        self.measure_label.hide()
        self.focus = []
        self.detail = ""
        self.atom_filter = None
        self.outline = pg.PlotDataItem(pen=pg.mkPen("#007e83", width=2), connect="finite")
        self.centers = pg.ScatterPlotItem(symbol="d", size=12, brush="#007e83", pen="w")
        self.caption = pg.TextItem(color="#103c45", fill="#ffffffdf", anchor=(0.5, 1.15))
        for item in (self.outline, self.centers, self.caption):
            item.setZValue(5)
            self.addItem(item, ignoreBounds=True)
        self._p = np.zeros((0, 3))
        self._pick_r = np.zeros(0)
        self.scene().sigMouseMoved.connect(self._hover)
        self.leader_item = pg.PlotDataItem(pen=pg.mkPen("#5d6670", width=1.2, style=QtCore.Qt.PenStyle.DotLine),
                                         connect="pairs")  # Namen → Atom, gepunktet: nicht mit Bindungen verwechseln
        self.leader_item.setZValue(2.9)
        self.addItem(self.leader_item)
        self.box.sigRangeChanged.connect(lambda *_: self._place_labels(self._p) if len(self._p) else None)  # Zoom

    # -------------------------------------------------------------- Aufbau

    def set_structure(self, s: core.Structure | None) -> None:
        self._drag = None
        self.s = s
        self.set_overlay(None)
        self.selection = []
        self.focus, self.detail = [], ""
        self._draw_selection()
        if s is not None and len(s.xyz) > 2:  # Anfangsblick: größte Ausdehnung in der Bildebene
            x = s.xyz - s.xyz.mean(axis=0)
            w, v = np.linalg.eigh(x.T @ x)
            self.rot = v[:, ::-1].T
            if np.linalg.det(self.rot) < 0:
                self.rot[2] *= -1
        self.redraw()
        self.fit()

    def _visible(self) -> np.ndarray:
        s = self.s
        vis = np.array([self.show_h or e != "H" for e in s.elements], bool)
        if self.atom_filter:
            element, occ, u = self.atom_filter
            if element:
                vis &= np.array(s.elements) == element
            if s.occ is not None:
                vis &= s.occ <= occ
            vis &= np.trace(s.u, axis1=1, axis2=2) / 3 >= u
        if self.fragment is not None:
            only = np.zeros(len(vis), bool)
            only[[i for i in self.fragment if i < len(vis)]] = True
            vis &= only
        return vis

    def labelled(self) -> list[int]:
        """Atome mit Beschriftung: Atome der asymmetrischen Einheit ohne H; „automatisch“ = alle bei höchstens 30
        solchen Atomen, sonst nur Heteroatome (nicht C) – sonst überdecken die Namen das Bild."""
        s = self.s
        if s is None or self.label_mode == "keine":
            return []
        vis = self._visible()
        cand = [i for i in range(len(s.labels)) if s.asym[i] and s.elements[i] != "H" and vis[i]]
        mode = self.label_mode
        if mode == "automatisch":
            mode = "alle" if len(cand) <= 30 else "Heteroatome"
        return cand if mode == "alle" else [i for i in cand if s.elements[i] != "C"]

    def redraw(self) -> None:
        """Zeichenobjekte für die aktuelle Struktur und die Optionen neu anlegen, dann zeichnen."""
        for it in (self._labels + self._ells + [r for r in self._rims if r] + [b[0] for b in self._bond_items]
                   + [q[0] for q in self._polys]):
            self.removeItem(it)
        self._polys = []
        self._labels, self._ells, self._rims, self._bond_items = [], [], [], []
        self._legend()
        s = self.s
        if s is None:
            self.peak_label.hide()
            for it in (self.peak_item, self.atom_item, self.cell_item, self.hb_item, self.metal_item, self.leader_item):
                it.setData([], [])
            for it in self._axes:
                it.setVisible(False)
            for it in self.surface_items:
                it.setPath(QtGui.QPainterPath())
            return
        vis = self._visible()
        self._vis = vis
        bonds = np.array([(i, j) for i, j in s.bonds if vis[i] and vis[j]], int).reshape(-1, 2)
        metal = np.array([e not in NONMETALS for e in s.elements], bool)
        mm = metal[bonds[:, 0]] & metal[bonds[:, 1]] if len(bonds) else np.zeros(0, bool)
        self._metal_bonds, bonds = bonds[mm], bonds[~mm]  # Metall···Metall-Kontakte nur als dünne Linie
        self._bonds = bonds
        if self.show_poly:
            self._make_polys(bonds, metal)
        # Beide Bindungshälften und ihre Ränder nach Farbe und Strichstärke bündeln.
        tubes, space = self.style == self.STYLES[2], self.style == self.STYLES[3]
        groups = {}
        for i, j in bonds:
            scale = self.widths.get(self.bond_key(i, j), self.bond_scale)
            for a, b in ((i, j), (j, i)):
                groups.setdefault((None, scale), []).append((a, b))
                groups.setdefault((self.atom_color(a), scale), []).append((a, b))
        for (color, scale), pairs in groups.items():
            width = (5.5 if tubes else 2.2) if color else (7 if tubes else 3.6)
            ink = QtGui.QColor(color).darker(110) if color else "#4a4c55"
            it = pg.PlotDataItem(pen=pg.mkPen(ink, width=scale * width), connect="pairs")
            it.setVisible(not space)
            it.setZValue(-0.5 if color else -1)
            self.addItem(it)
            a, b = np.array(pairs).T
            self._bond_items.append((it, a, b))
        self._atoms = np.flatnonzero(vis)
        self._pick_r = np.array([self._size(i) for i in range(len(s.elements))])
        self.metal_item.setVisible(not space)
        self.selection = [i for i in self.selection if i < len(vis) and vis[i]]
        self._brush = [_shaded(self.atom_color(i)) for i in range(len(s.labels))]
        self._pen = [pg.mkPen("#4a4845" if a else "#9a9893", width=1) for a in s.asym]
        if self.ellipsoids:
            for i in self._atoms:
                it = QtWidgets.QGraphicsEllipseItem(-1, -1, 2, 2)
                it.setBrush(self._brush[i])
                pen = pg.mkPen("#4a4845" if s.asym[i] else "#9a9893", width=1)
                pen.setCosmetic(True)
                if not s.aniso[i]:
                    pen.setStyle(QtCore.Qt.PenStyle.DotLine)  # isotrop: Kugel aus U_iso
                it.setPen(pen)
                self.addItem(it)
                self._ells.append(it)
                rim = None
                if s.aniso[i] and s.aniso[self._atoms].sum() <= self.RIM_MAX:
                    rim = QtWidgets.QGraphicsPathItem()
                    rp = pg.mkPen("#33343c", width=0.8)
                    rp.setCosmetic(True)
                    rim.setPen(rp)
                    self.addItem(rim)
                self._rims.append(rim)
        font = QtGui.QFont(["Segoe UI Variable Text", "Segoe UI"])
        font.setPointSizeF(9.5)
        font.setWeight(QtGui.QFont.Weight.DemiBold)
        self._label_atoms = self.labelled()
        for i in self._label_atoms:
            t = _Label(_pretty(s.labels[i], s.elements[i]), font)
            t.setZValue(3)
            self.addItem(t)
            self._labels.append(t)
        for it in self._axes:
            it.setVisible(self.show_cell)
        self._update()

    # -------------------------------------------------------------- Drehen

    def _rotate(self, dx: float, dy: float) -> None:
        a, b = np.radians(dx * 0.5), np.radians(dy * 0.5)
        ry = np.array([[np.cos(a), 0, np.sin(a)], [0, 1, 0], [-np.sin(a), 0, np.cos(a)]])
        rx = np.array([[1, 0, 0], [0, np.cos(b), -np.sin(b)], [0, np.sin(b), np.cos(b)]])
        self.rot = rx @ ry @ self.rot
        self._update()

    def view_along(self, k: int) -> None:
        """Blick entlang der Kristallachse a, b oder c (k = 0, 1, 2) wie in Olex2: diese Achse zeigt in den
        Bildschirm, die nächste (b bzw. c bzw. a) nach rechts."""
        if self.s is None:
            return
        cols = self.s.cell_m.T  # Zeilen: a, b, c kartesisch
        z = cols[k] / np.linalg.norm(cols[k])
        x = cols[(k + 1) % 3] - (cols[(k + 1) % 3] @ z) * z
        x /= np.linalg.norm(x)
        self.rot = np.array([x, np.cross(z, x), z])  # rechtshändig, det = +1
        self._update()
        self.fit()

    def _draw_surfaces(self, centre: np.ndarray) -> None:
        """Isoflächen als gefüllte Dreiecke mit Netzlinien in der aktuellen Drehung."""
        for k, item in enumerate(self.surface_items):
            if k >= len(self.surfaces):
                item.setPath(QtGui.QPainterPath())
                continue
            xyz, faces, color = self.surfaces[k]
            tri = ((xyz - centre) @ self.rot.T)[faces][:, [0, 1, 2, 0], :2].reshape(-1, 2)
            path = pg.arrayToQPath(tri[:, 0], tri[:, 1], connect=np.tile([1, 1, 1, 0], len(faces)))
            path.setFillRule(QtCore.Qt.FillRule.WindingFill)
            fill, edge = QtGui.QColor(color), QtGui.QColor(color)
            fill.setAlphaF(self.surface_opacity)
            edge.setAlphaF(min(1.0, self.surface_opacity + .3))
            item.setBrush(fill)
            item.setPen(QtGui.QPen(edge, 0))  # 0 = haarfein, unabhängig vom Zoom
            item.setPath(path)

    def _project(self) -> tuple[np.ndarray, np.ndarray]:
        s = self.s
        centre = s.xyz[self._vis].mean(axis=0) if self._vis.any() else np.zeros(3)
        return (s.xyz - centre) @ self.rot.T, centre

    def set_overlay(self, xyz, bonds=()):
        self.overlay_xyz = np.asarray(xyz, float) if xyz is not None else np.empty((0, 3))
        self.overlay_bonds = list(bonds)
        if not len(self.overlay_xyz):
            self.overlay_atoms.setData([], [])
            self.overlay_lines.setData([], [])
        elif self.s is not None:
            self._update()

    def _update(self) -> None:
        """Vorhandene Zeichenobjekte auf die aktuelle Drehung setzen."""
        s = self.s
        if s is None:
            return
        p, centre = self._project()
        if len(self.overlay_xyz):
            q = (self.overlay_xyz - centre) @ self.rot.T
            self.overlay_atoms.setData(q[:, 0], q[:, 1])
            lines = q[np.asarray(self.overlay_bonds).ravel()] if self.overlay_bonds else np.empty((0, 3))
            self.overlay_lines.setData(lines[:, 0], lines[:, 1])
        self.peak_label.hide()
        self.peak_item.setVisible(self.show_peaks)
        if self.show_peaks:
            points = (self.peaks @ s.cell_m.T - centre) @ self.rot.T
            self.peak_item.setData(points[:, 0], points[:, 1])
            if self.peak_index is not None:
                self.peak_label.setPos(*points[self.peak_index, :2])
                self.peak_label.show()
        self._draw_surfaces(centre)
        self._p = p
        self._draw_selection()
        order = self._atoms[np.argsort(p[self._atoms, 2])]  # hinten zuerst
        if self.ellipsoids:
            self.atom_item.setData([], [])
            rank = {i: k for k, i in enumerate(order)}
            for it, i in zip(self._ells, self._atoms):
                self._place_ellipsoid(it, i, p)
                it.setZValue(1 + rank[i] * 1e-4)
            rims = [(r, i) for r, i in zip(self._rims, self._atoms) if r is not None]
            if rims:
                for (rim, i), path in zip(rims, self._rim_paths(np.array([i for _, i in rims]), p)):
                    rim.setPath(path)
                    rim.setZValue(1 + rank[i] * 1e-4 + 5e-5)
        elif self.style == self.STYLES[2]:  # Stäbe: keine Atomkugeln
            self.atom_item.setData([], [])
        else:
            self.atom_item.setData(x=p[order, 0], y=p[order, 1], size=[2 * self._pick_r[i] for i in order],
                                   brush=[self._brush[i] for i in order], pen=[self._pen[i] for i in order])
        mb = self._metal_bonds
        self.metal_item.setData(*np.stack([p[mb[:, 0], :2], p[mb[:, 1], :2]], 1).reshape(-1, 2).T) if len(mb)             else self.metal_item.setData([], [])
        for it, tri in self._polys:
            path = QtGui.QPainterPath()
            for t3 in tri:
                path.addPolygon(QtGui.QPolygonF([QtCore.QPointF(*p[k, :2]) for k in t3]))
                path.closeSubpath()
            it.setPath(path)
        for it, i, j in self._bond_items:  # vom Atom bis zur Bindungsmitte
            seg = np.stack([p[i, :2], (p[i, :2] + p[j, :2]) / 2], 1).reshape(-1, 2)
            it.setData(seg[:, 0], seg[:, 1])
        hb = [x for h in self.hb if self._vis[h.h_i] and not self.atom_filter
              for x in (p[h.h_i, :2], ((h.a_xyz - centre) @ self.rot.T)[:2])]
        if not self.atom_filter:
            hb.extend(p[k, :2] for i, j in self.net_edges if self._vis[i] and self._vis[j] for k in (i, j))
        self.hb_item.setData(*np.array(hb).T) if hb else self.hb_item.setData([], [])
        if self.show_cell:
            corners = np.array(list(np.ndindex(*(n + 1 for n in self.counts))))
            edges = []
            for k, axis in enumerate(np.eye(3)):
                starts = corners[corners[:, k] < self.counts[k]]
                edges.append(np.stack((starts, starts + axis), axis=1))
            e = ((np.vstack(edges).reshape(-1, 3) @ s.cell_m.T - centre) @ self.rot.T)[:, :2]
            self.cell_item.setData(e[:, 0], e[:, 1])
            for it, end in zip(self._axes, (s.cell_m.T - centre) @ self.rot.T):
                it.setPos(*end[:2])
        else:
            self.cell_item.setData([], [])
        self._place_labels(p)

    def mousePressEvent(self, ev):
        if ev.button() == QtCore.Qt.MouseButton.LeftButton:
            for label, i in zip(self._labels, self._label_atoms):
                origin = self.mapFromScene(label.scenePos())
                if label.boundingRect().contains(ev.position() - QtCore.QPointF(origin)):
                    self._drag = (i, ev.position() - QtCore.QPointF(origin))
                    ev.accept()
                    return
        super().mousePressEvent(ev)

    def mouseMoveEvent(self, ev):
        if self._drag is not None:
            i, anchor = self._drag
            atom = self.box.mapViewToScene(QtCore.QPointF(*self._p[i, :2]))
            delta = ev.position() - anchor - QtCore.QPointF(self.mapFromScene(atom))
            self.offsets[self.s.labels[i]] = [delta.x(), delta.y()]
            self._place_labels(self._p)
            ev.accept()
            return
        super().mouseMoveEvent(ev)

    def mouseReleaseEvent(self, ev):
        if self._drag is not None:
            self._drag = None
            ev.accept()
            return
        super().mouseReleaseEvent(ev)

    def _place_labels(self, p: np.ndarray) -> None:
        """Namen gierig ohne Überlappung setzen: je Name die erste von acht Lagen rund um das Atom (drei Abstände, abgerückte mit Hinweislinie),
        die weder einen schon gesetzten Namen noch ein anderes Atom verdeckt; sonst die mit den wenigsten
        Überschneidungen. Gerechnet in Bildschirmpixeln, damit es bei jedem Zoom passt."""
        if not self._labels:
            self.leader_item.setData([], [])
            return
        sx, sy = self.box.viewPixelSize()
        if not sx or not sy:
            return
        vis = self._atoms
        ax, ay = p[vis, 0] / sx, -p[vis, 1] / sy  # Pixel, y nach unten
        ar = self._pick_r[vis] / sx
        placed: list[tuple[float, float, float, float]] = []
        lines: list[float] = []
        order = sorted(range(len(self._labels)), key=lambda k: (
            self.s.labels[self._label_atoms[k]] not in self.offsets, -p[self._label_atoms[k], 2]))
        for k in order:
            t, i = self._labels[k], self._label_atoms[k]
            w, h = t.size
            cx, cy, r = p[i, 0] / sx, -p[i, 1] / sy, self._pick_r[i] / sx
            best = None
            pinned = self.offsets.get(self.s.labels[i])
            if pinned:
                x0, y0 = cx + pinned[0], cy + pinned[1]
                best = (0, x0, y0, x0 + w, y0 + h, 14)
            for gap in (() if pinned else (3, 14, 30)):
                for dx, dy in _SPOTS:
                    # Rechteck so an den Kreis legen, dass die zum Atom zeigende Ecke/Kante den Abstand hält
                    x0 = cx + dx * (r + gap) - (w if dx < 0 else w / 2 if dx == 0 else 0)
                    y0 = cy + dy * (r + gap) - (h if dy < 0 else h / 2 if dy == 0 else 0)
                    x1, y1 = x0 + w, y0 + h
                    nx = np.clip(ax, x0, x1) - ax
                    ny = np.clip(ay, y0, y1) - ay
                    hit_atoms = int(np.count_nonzero(nx * nx + ny * ny < ar * ar))
                    hit_labels = sum(not (x1 + 2 < a or x0 - 2 > c or y1 + 2 < b or y0 - 2 > d)  # 2 px Luft
                                     for a, b, c, d in placed)
                    score = 10 * hit_labels + hit_atoms + gap / 30  # bei Gleichstand nah am Atom
                    if best is None or score < best[0]:
                        best = (score, x0, y0, x1, y1, gap)
                    if score == 0:
                        break
                if best[0] == 0:
                    break
            _, x0, y0, x1, y1, gap = best
            placed.append((x0, y0, x1, y1))
            t.setPos(x0 * sx, -y0 * sy)  # linke obere Ecke zurück in Ansichtskoordinaten
            # Hinweislinie vom Atomrand zum nächsten Punkt des Namens, nur für abgerückte Namen
            qx, qy = np.clip(cx, x0, x1), np.clip(cy, y0, y1)
            d = np.hypot(qx - cx, qy - cy)
            if gap > 3 and d - r > 5:
                ex, ey = cx + (qx - cx) * r / d, cy + (qy - cy) * r / d
                lines += [ex * sx, -ey * sy, qx * sx, -qy * sy]
        xy = np.array(lines).reshape(-1, 2)
        self.leader_item.setData(xy[:, 0], xy[:, 1]) if len(xy) else self.leader_item.setData([], [])

    def _place_ellipsoid(self, it: QtWidgets.QGraphicsEllipseItem, i: int, p: np.ndarray) -> None:
        """Kartesisches U in die Blickrichtung drehen und das Ellipsoid in die Bildebene projizieren."""
        s = self.s
        w, v = np.linalg.eigh((self.rot @ s.u[i] @ self.rot.T)[:2, :2])
        a = self.factor * np.sqrt(np.clip(w, 1e-6, None))
        if s.elements[i] == "H" and not s.aniso[i]:
            a = np.array([0.12, 0.12])  # ORTEP-Konvention: isotropes H als kleine Kugel mit festem Radius
        # Einheitskreis → Ellipse: Spalten von v·diag(a), verschoben auf die Atomlage
        it.setTransform(QtGui.QTransform(v[0, 0] * a[0], v[1, 0] * a[0], v[0, 1] * a[1], v[1, 1] * a[1],
                                         p[i, 0], p[i, 1]))

    # -------------------------------------------------------------- Maus: Überfahren und Messen

    def _make_polys(self, bonds: np.ndarray, metal: np.ndarray) -> None:
        """Koordinationspolyeder: konvexe Hülle der gebundenen Nichtmetall-Nachbarn (ohne H) jedes Metalls mit
        mindestens drei Nachbarn; drei Nachbarn ergeben ein Dreieck. Durchscheinend in der Metallfarbe."""
        from scipy.spatial import ConvexHull, QhullError

        s = self.s
        nb: dict[int, list[int]] = {}
        for i, j in bonds:
            for m, l in ((i, j), (j, i)):
                if metal[m] and not metal[l] and s.elements[l] != "H":
                    nb.setdefault(int(m), []).append(int(l))
        for m, ls in nb.items():
            ls = np.array(sorted(set(ls)))
            if len(ls) < 3:
                continue
            try:
                tri = ls[ConvexHull(s.xyz[ls]).simplices] if len(ls) > 3 else ls[None, :]
            except QhullError:  # alle Nachbarn in einer Ebene
                tri = ls[None, :3]
            col = QtGui.QColor(self.atom_color(m))
            it = QtWidgets.QGraphicsPathItem()
            it.setBrush(QtGui.QColor(col.red(), col.green(), col.blue(), 45))
            pen = QtGui.QPen(col.darker(130), 1)
            pen.setCosmetic(True)
            it.setPen(pen)
            it.setZValue(-0.9)  # hinter Bindungen und Atomen
            self.addItem(it)
            self._polys.append((it, tri))

    def _size(self, i: int) -> float:
        """Gezeichneter Radius (Å) von Atom ``i`` im aktuellen Stil; zugleich Fangradius der Maus."""
        s, e = self.s, self.s.elements[i]
        if self.style == self.STYLES[3]:
            return core.VDW.get(e, 2.0)
        if self.style == self.STYLES[2]:
            return 0.2
        if self.ellipsoids:
            if e == "H" and not s.aniso[i]:
                return 0.15
            return max(0.2, self.factor * float(np.sqrt(max(np.linalg.eigvalsh(s.u[i])[-1], 0))))
        return _radius(e)

    def atom_at(self, pos: QtCore.QPointF) -> int | None:
        """Vorderstes sichtbares Atom unter der Szenenposition ``pos``."""
        if self.s is None or not len(self._p):
            return None
        v = self.box.mapSceneToView(pos)
        idx = self._atoms
        d = np.hypot(self._p[idx, 0] - v.x(), self._p[idx, 1] - v.y())
        hit = idx[d <= self._pick_r[idx]]
        return int(hit[np.argmax(self._p[hit, 2])]) if len(hit) else None

    def bond_at(self, pos: QtCore.QPointF) -> tuple[int, int] | None:
        if self.s is None or not len(self._p):
            return None
        v = self.box.mapSceneToView(pos)
        b = np.array(list(self._bonds) + list(self._metal_bonds), int).reshape(-1, 2)
        if not len(b):
            return None
        a, ab = self._p[b[:, 0], :2], self._p[b[:, 1], :2] - self._p[b[:, 0], :2]
        q = np.array([v.x(), v.y()])
        t = np.clip(np.einsum("ij,ij->i", q - a, ab) / np.maximum(np.einsum("ij,ij->i", ab, ab), 1e-9), 0, 1)
        d = np.linalg.norm(a + t[:, None] * ab - q, axis=1)  # Abstand Maus ↔ Strecke
        k = int(np.argmin(d))
        return (int(b[k, 0]), int(b[k, 1])) if d[k] < 0.12 else None

    def _hover(self, pos: QtCore.QPointF) -> None:
        """Daten zum Atom bzw. zur Bindung unter der Maus als Tooltip (wie Olex2)."""
        i = self.atom_at(pos)
        if i is not None:
            text = "<br>".join(core.atom_info(self.s, i))
            text = "<b>" + text.replace("<br>", "</b><br>", 1)
        elif (b := self.bond_at(pos)) is not None:
            text = core.measure(self.s, list(b), self.esd)
        else:
            QtWidgets.QToolTip.hideText()
            return
        QtWidgets.QToolTip.showText(QtGui.QCursor.pos(), text, self)

    def _clicked(self, pos: QtCore.QPointF) -> None:
        """Klick auf ein Atom wählt es (nochmal: abwählen), Klick ins Leere leert die Auswahl."""
        self.focus, self.detail = [], ""
        i = self.atom_at(pos)
        if i is None:
            self.selection = []
        elif i in self.selection:
            self.selection.remove(i)
        else:
            self.selection.append(i)
        self._draw_selection()

    def _draw_selection(self) -> None:
        sel = self.selection
        self.caption.hide()
        self.centers.setData([], [])
        self.outline.setData([], [])
        if self.s is None or not (sel or self.focus) or not len(self._p):
            self.sel_item.setData([], [])
            self.sel_line.setData([], [])
            self.measure_label.hide()
            return
        p = self._p
        self.sel_item.setData(x=p[sel, 0], y=p[sel, 1], size=[2.6 * self._pick_r[i] for i in sel])
        self.sel_line.setData(p[sel, 0], p[sel, 1]) if 2 <= len(sel) <= 4 and not self.focus else self.sel_line.setData([], [])
        text = self.detail or core.measure(self.s, sel, self.esd) or ", ".join(_pretty(self.s.labels[i], self.s.elements[i]) for i in sel)
        if self.focus:
            center = self.s.xyz[self._vis].mean(axis=0)
            paths = [((xyz - center) @ self.rot.T)[:, :2] for xyz in self.focus]
            points = np.array([q.mean(axis=0) for q in paths])
            self.centers.setData(pos=points)
            lines = np.vstack([np.vstack((q, q[0], [np.nan, np.nan])) for q in paths] + [points])
            self.outline.setData(lines[:, 0], lines[:, 1])
            self.caption.setText(text.split(" · ")[0])
            self.caption.setPos(*points.mean(axis=0))
            self.caption.show()
        elif 2 <= len(sel) <= 4:
            self.caption.setText(text.split(" · ")[0] if self.detail else text.split("  ")[-1])
            self.caption.setPos(*p[sel, :2].mean(axis=0))
            self.caption.show()
        self.measure_label.setText(text)
        self.measure_label.setMaximumWidth(max(140, self.width() - 24))
        self.measure_label.adjustSize()
        self.measure_label.move(10, self.height() - self.measure_label.height() - 10)
        self.measure_label.show()

    _T = np.linspace(0, 2 * np.pi, 41)

    def _rim_paths(self, idx: np.ndarray, p: np.ndarray) -> list[QtGui.QPainterPath]:
        """Hauptachsen-Ringe (wie ORTEP/Olex2) für die Atome ``idx`` auf einmal: je Atom die drei Ellipsen in den
        Ebenen je zweier Hauptachsen, nur wo die Oberfläche zum Betrachter zeigt (Normale ∝ U⁻¹·x, z > 0)."""
        u = np.einsum("ij,njk,lk->nil", self.rot, self.s.u[idx], self.rot)
        w, v = np.linalg.eigh(u)
        ax = v * (self.factor * np.sqrt(np.clip(w, 1e-6, None)))[:, None, :]  # (n, 3, 3), Spalten: Halbachsen
        uz = np.linalg.inv(u + 1e-9 * np.eye(3))[:, 2, :]  # z-Zeile von U⁻¹
        c, s = np.cos(self._T)[None, :, None], np.sin(self._T)[None, :, None]
        rings = np.concatenate([c * ax[:, None, :, a] + s * ax[:, None, :, b] for a, b in ((0, 1), (0, 2), (1, 2))],
                               axis=1)  # (n, 3·41, 3)
        front = np.einsum("ntj,nj->nt", rings, uz) > 0
        conn = front & np.roll(front, -1, axis=1)
        conn[:, len(self._T) - 1::len(self._T)] = False  # Ringe nicht miteinander verbinden
        xs, ys = rings[:, :, 0] + p[idx, 0, None], rings[:, :, 1] + p[idx, 1, None]
        return [pg.arrayToQPath(xs[k], ys[k], connect=conn[k]) for k in range(len(idx))]

    def _legend(self) -> None:
        s = self.s
        els = [] if s is None else sorted({e for e, v in zip(s.elements, self._visible()) if v},
                                         key=lambda e: (e != "C", e != "H", e))
        dot = lambda e: self.color(e) if QtGui.QColor(self.color(e)).lightness() < 225             else "#c4c7cc"  # weiße Elemente (H) auf weißem Grund grau  # noqa: E731
        self.legend.setText("<br>".join(f"<font size='+2' color='{dot(e)}'>●</font>&nbsp;<b>{e}</b>" for e in els))
        self.legend.adjustSize()

    def drawBackground(self, painter: QtGui.QPainter, rect: QtCore.QRectF) -> None:  # noqa: N802
        """Einheitlich weiß (Olex2 hat einen blauen Verlauf; Weiß ist ruhiger und druckt sauber); beim Export
        als PNG durchsichtig."""
        if not self._transparent:
            painter.fillRect(rect, QtGui.QColor("#ffffff"))

    _transparent = False

    def export(self, path: str, scale: int = 3, transparent: bool = True) -> None:
        """Strukturbild im Seitenverhältnis der Ansicht. Erst nach erfolgreichem Zeichnen ersetzen."""
        w, h = self.viewport().width(), self.viewport().height()
        suffix = Path(path).suffix.lower()
        if not self.s or not self._vis.any() or min(w, h) <= 0:
            raise ValueError("Keine sichtbare Struktur zum Exportieren.")
        if suffix not in (".pdf", ".svg", ".png"):
            raise ValueError("Bitte PNG, SVG oder PDF wählen.")
        if suffix != ".png":
            scale = 1
        if scale not in (1, 2, 3, 4, 6) or w * h * scale**2 > 80_000_000:
            raise ValueError("Bild zu groß. Bitte eine kleinere PNG-Vergrößerung wählen.")
        output = QtCore.QSaveFile(str(path))
        if not output.open(QtCore.QIODevice.OpenModeFlag.WriteOnly):
            raise OSError(output.errorString())
        if suffix == ".svg":
            from PySide6 import QtSvg
            dev = QtSvg.QSvgGenerator()
            dev.setOutputDevice(output)
            dev.setSize(QtCore.QSize(w, h))
            dev.setViewBox(QtCore.QRect(0, 0, w, h))
        elif suffix == ".pdf":
            dev = QtGui.QPdfWriter(output)
            dev.setResolution(96)
            dev.setPageSize(QtGui.QPageSize(QtCore.QSizeF(w * .75, h * .75), QtGui.QPageSize.Unit.Point,
                                          "Kristall", QtGui.QPageSize.SizeMatchPolicy.ExactMatch))
            dev.setPageMargins(QtCore.QMarginsF())
        else:
            dev = QtGui.QImage(w * scale, h * scale, QtGui.QImage.Format.Format_ARGB32)
            if dev.isNull():
                raise OSError("Nicht genügend Speicher für das Bild.")
            dev.fill(QtCore.Qt.GlobalColor.transparent)
        painter = QtGui.QPainter(dev)
        if not painter.isActive():
            raise OSError("Bildausgabe konnte nicht gestartet werden.")
        self._transparent = transparent and suffix != ".pdf"
        try:
            for lab in self._labels:
                lab.setTransform(QtGui.QTransform.fromScale(scale, scale))
            painter.setRenderHints(QtGui.QPainter.RenderHint.Antialiasing | QtGui.QPainter.RenderHint.TextAntialiasing)
            painter.scale(scale, scale)
            self.render(painter, QtCore.QRectF(0, 0, w, h), self.viewport().rect())
            self.legend.render(painter, self.legend.pos())
        finally:
            painter.end()
            self._transparent = False
            for lab in self._labels:
                lab.setTransform(QtGui.QTransform())
        if suffix == ".png" and not dev.save(output, "PNG"):
            raise OSError("PNG konnte nicht gespeichert werden.")
        del dev
        if output.size() == 0 or not output.commit():
            raise OSError(output.errorString())

    def fit(self, indices=None) -> None:
        """Ansicht auf Struktur, Packung oder eine ausgewählte Kontaktgruppe einpassen."""
        if self.s is None or not self._vis.any():
            return
        p, _c = self._project()
        q = p[self._vis if indices is None else indices, :2]
        if len(self.overlay_xyz) and indices is None:
            q = np.vstack((q, ((self.overlay_xyz - _c) @ self.rot.T)[:, :2]))
        if self.show_peaks and indices is None:
            q = np.vstack((q, ((self.peaks @ self.s.cell_m.T - _c) @ self.rot.T)[:, :2]))
        if self.show_cell and indices is None and self.counts != (1, 1, 1):
            corners = np.array(list(np.ndindex(2, 2, 2))) * self.counts
            q = np.vstack((q, ((corners @ self.s.cell_m.T - _c) @ self.rot.T)[:, :2]))
        if indices is None:
            for xyz, _faces, _color in self.surfaces:
                q = np.vstack((q, ((xyz - _c) @ self.rot.T)[:, :2]))
        for xyz in self.focus:
            q = np.vstack((q, ((xyz - _c) @ self.rot.T)[:, :2]))
        lo, hi = q.min(axis=0) - 1.2, q.max(axis=0) + 1.2
        self.box.setRange(xRange=(lo[0], hi[0]), yRange=(lo[1], hi[1]), padding=0.02)
