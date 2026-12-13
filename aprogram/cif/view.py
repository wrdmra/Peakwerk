"""CIF-Modul: Kristalldaten aus der Einkristallstrukturanalyse (CIF oder SHELX .res/.ins), drehbares
Strukturbild, Bindungslängen und -winkel, Absatz für den Experimentalteil, Formelabgleich."""

from __future__ import annotations

from pathlib import Path
from typing import Callable

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets

from .. import ui
from ..ms import core as ms
from ..nmr.view import _fill, _table
from . import checks, contacts, core, rings
from .compare_view import CompareView
from .map_view import MapView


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

    def _update(self) -> None:
        """Vorhandene Zeichenobjekte auf die aktuelle Drehung setzen."""
        s = self.s
        if s is None:
            return
        p, centre = self._project()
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


class CifView(QtWidgets.QWidget):
    title = "Kristall (CIF)"

    def __init__(self) -> None:
        super().__init__()
        self.path: Path | None = None
        self.d: dict[str, str] = {}
        self.lps: list[dict[str, list[str]]] = []
        self.struct: core.Structure | None = None
        self.expected: Callable[[], dict | None] = lambda: None  # setzt das Hauptfenster (MS-Formel/SMILES)
        self.to_pxrd: Callable[[Path], None] = lambda p: None  # setzt das Hauptfenster

        self.name = QtWidgets.QLabel("Keine CIF-Datei geladen.")
        self.name.setObjectName("infoCard")
        self.name.setWordWrap(True)
        self.label = QtWidgets.QLineEdit(placeholderText="z. B. 3a (sonst die Summenformel)")
        self.label.setToolTip("Bezeichnung der Verbindung im Absatz „Crystal data for …“")
        self.label.editingFinished.connect(self.analyse)
        f = QtWidgets.QFormLayout()
        f.addRow("Verbindung", self.label)
        f.addRow(ui.button("Als PXRD-Referenz verwenden", lambda: self.path and self.to_pxrd(self.path),
                           "Pulverdiagramm aus Zelle, Raumgruppe und Atomlagen berechnen und im PXRD-Reiter "
                           "mit der Messung vergleichen (Phasenreinheit)"))
        self.plot = StructurePlot()
        self.grow = QtWidgets.QCheckBox("Moleküle vervollständigen")
        self.grow.setToolTip("Über die Symmetrie fortgesetzte Molekülteile ergänzen (z. B. Molekül auf einem "
                             "Inversionszentrum). Bei periodischen Bindungsnetzen wird eine Zelle angezeigt.")
        self.grow.setChecked(False)  # wie Olex2: zuerst die asymmetrische Einheit
        self.grow.toggled.connect(lambda _: self._build())
        self.show_h = QtWidgets.QCheckBox("Wasserstoff")
        self.show_cell = QtWidgets.QCheckBox("Elementarzelle")
        self.show_peaks = QtWidgets.QCheckBox("Q-Peaks anzeigen")
        self.show_peaks.setVisible(False)
        self.show_peaks.toggled.connect(lambda _: (self._options(), self.plot.fit()))
        self.label_mode = QtWidgets.QComboBox()
        self.label_mode.addItems(StructurePlot.LABEL_MODES)
        self.label_mode.setCurrentText("keine")  # wie Olex2; die Legende zeigt die Elemente
        self.label_mode.setToolTip("„automatisch“: alle Nicht-H-Atome bis 30 Atome, darüber nur Heteroatome")
        self.label_mode.currentTextChanged.connect(lambda _: self._options())
        self.minor = QtWidgets.QCheckBox("Fehlordnung: alle Lagen")
        self.minor.setToolTip("Sonst nur die Hauptlage fehlgeordneter Gruppen (PART mit Besetzung > 0,5); "
                              "Bindungen nie zwischen verschiedenen Lagen")
        self.minor.toggled.connect(lambda _: self._build())
        self.fragment = QtWidgets.QComboBox()
        self.fragment.setToolTip("Nur ein Molekül zeigen (z. B. bei mehreren unabhängigen Molekülen oder "
                                 "Lösungsmittel); die Tabellen gelten weiter für alle")
        self.fragment.currentIndexChanged.connect(lambda _: (self._options(), self.plot.fit()))
        self._frags: list[list[int]] = []
        self.show_hb = QtWidgets.QCheckBox("Wasserstoffbrücken")
        self.show_hb.setToolTip("D–H···A mit D, A = N, O, F, S, Cl, Br; D···A ≤ 3,2 Å, Winkel ≥ 120°; gestrichelt, "
                                "auch zu Nachbarmolekülen")
        self.style = QtWidgets.QComboBox()
        self.style.addItems(StructurePlot.STYLES)
        self.style.setToolTip("Ellipsoide: thermische Auslenkung aus den Uij (30, 50, 70 oder 90 %), "
                              "isotrope Atome punktiert · Kugeln und Stäbe · Stäbe · Kalotten mit van-der-Waals-Radien")
        self.style.currentTextChanged.connect(lambda _: self._options())
        self.show_poly = QtWidgets.QCheckBox("Polyeder um Metalle")
        self.show_poly.setToolTip("Koordinationspolyeder: Hülle der gebundenen Nichtmetall-Nachbarn jedes Metalls "
                                  "(ab drei Nachbarn), durchscheinend in der Metallfarbe")
        self.packing = QtWidgets.QCheckBox("Kristallpackung")
        self.packing.setToolTip("Alle symmetrieäquivalenten Moleküle, deren Schwerpunkt in der Elementarzelle liegt")
        self.packing.toggled.connect(lambda _: self._build())
        g = QtWidgets.QVBoxLayout()
        g.addWidget(self.packing)
        cells = QtWidgets.QHBoxLayout()
        cells.setSpacing(4)
        self.repeats = []
        for axis in "abc":
            spin = QtWidgets.QSpinBox(minimum=1, maximum=3, value=1)
            spin.setPrefix(axis + " ")
            spin.setFixedWidth(74)
            spin.setAccessibleName(f"Zellen entlang {axis}")
            spin.setEnabled(False)
            self.packing.toggled.connect(spin.setEnabled)
            spin.valueChanged.connect(lambda _: self._build())
            self.repeats.append(spin)
            cells.addWidget(spin)
        g.addLayout(cells)
        self.pack_info = ui.muted("")
        g.addWidget(self.pack_info)
        g.addWidget(ui.button("Verfeinerungen vergleichen", lambda: self.tabs.setCurrentWidget(self.comparison)))
        g.addWidget(ui.button("Kontakte und H-Brückennetze", lambda: self.tabs.setCurrentWidget(self.neighbor_page)))
        for w in (self.grow, self.minor, self.show_h, self.show_hb, self.show_poly, self.show_cell, self.show_peaks):
            if w not in (self.grow, self.minor, self.show_peaks):
                w.setChecked(w in (self.show_h, self.show_hb))
                w.toggled.connect(lambda _: self._options())
            g.addWidget(w)
        for name, w in (("Stil", self.style), ("Beschriftung", self.label_mode), ("Molekül", self.fragment)):
            row = QtWidgets.QHBoxLayout()
            row.addWidget(QtWidgets.QLabel(name))
            row.addWidget(w, 1)
            g.addLayout(row)
        along = QtWidgets.QHBoxLayout()
        along.addWidget(QtWidgets.QLabel("Blick entlang"))
        for k, ax in enumerate("abc"):
            along.addWidget(ui.button(ax, lambda k=k: self.plot.view_along(k), f"Struktur entlang der Achse {ax} "
                                      "ausrichten (für Packungsbilder)"), 1)
        g.addLayout(along)
        g.addWidget(ui.button("Ringe und π–π-Kontakte", lambda: self.tabs.setCurrentWidget(self.ring_page)))
        self.filter_button = ui.button("Atomfilter …", self._filter_atoms)
        g.addWidget(self.filter_button)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(ui.button("Ebene A setzen", lambda: self._plane(False), "Mindestens drei Atome anklicken"))
        row.addWidget(ui.button("Mit B vergleichen", lambda: self._plane(True), "Zweite Gruppe anklicken und Ebenenwinkel messen"))
        g.addLayout(row)
        self.plane_hint = ui.muted("")
        g.addWidget(self.plane_hint)
        g.addWidget(ui.button("Messung merken", self.keep_measure,
                              "Die angezeigte Messung (Abstand, Winkel, Torsion, Ebene) in die Liste „Messungen“ "
                              "übernehmen; die Liste kommt in den PDF-Bericht"))
        self.bond_width = QtWidgets.QSpinBox(minimum=50, maximum=250, singleStep=10, value=100, suffix=" %")
        self.bond_width.valueChanged.connect(self._bond_width)
        self.png_scale = QtWidgets.QComboBox()
        self.png_scale.addItems(["1×", "2×", "3×", "4×", "6×"])
        self.png_scale.setCurrentText("3×")
        self.transparent = QtWidgets.QCheckBox("PNG und SVG transparent")
        self.transparent.setChecked(True)
        figure = QtWidgets.QFormLayout()
        figure.addRow("Bindungsstärke", self.bond_width)
        figure.addRow(ui.button("Einzelne Bindung …", self._choose_bond, "Zwei verbundene Atome auswählen"))
        figure.addRow(ui.button("Atomfarbe wählen …", self._choose_color))
        figure.addRow(ui.muted("Beschriftungen mit der Maus verschieben. Ein Doppelklick ins Bild passt die Struktur ein."))
        figure.addRow(ui.button("Anpassungen zurücksetzen", self._reset_figure))
        figure.addRow("PNG-Größe", self.png_scale)
        figure.addRow(self.transparent)
        figure.addRow(ui.button("Bildunterschrift …", self._show_caption))
        figure.addRow(ui.button("Bild speichern …", lambda: self.window().export_image(), "PNG, SVG oder einseitiges PDF"))
        g.addWidget(ui.muted("Ziehen dreht, Mausrad zoomt, Doppelklick zeigt alles. Maus über einem Atom: Daten; "
                             "Klick auf 2–4 Atome: Abstand, Winkel, Torsion, ab 5: Ebene; Klick ins Leere: aufheben."))
        side = ui.inspector(
            ui.column(ui.button("Struktur öffnen …", self.open_dialog, "CIF aus SHELXL/Olex2 oder SHELX .res/.ins",
                                primary=True), self.name),
            ui.Section("Abbildung", figure, open_=False), ui.Section("Ansicht", g), ui.Section("Absatz", f))

        self.table = _table(["Größe", "Wert"])
        self.bond_table = _table(["Atom 1", "Atom 2", "d / Å"])
        self.angle_table = _table(["Atom 1", "Atom 2", "Atom 3", "Winkel / °"])
        self.tors_table = _table(["Atom 1", "Atom 2", "Atom 3", "Atom 4", "Torsion / °"])
        self.hb_table = _table(["D–H···A", "d(D–H) / Å", "d(H···A) / Å", "d(D···A) / Å", "∠DHA / °", "Symmetrie A"])
        self.hb: list[core.HBond] = []
        self.measure_table = _table(["Messung"])
        self.quality_table = _table(["Größe", "Wert", "Bewertung"])
        self.info = ui.muted("")
        self.info.setWordWrap(True)
        self.text = ui.exp_text()
        self.tabs = QtWidgets.QTabWidget()
        self.tabs.setDocumentMode(True)
        self.tabs.setObjectName("bottomTabs")
        self.tabs.addTab(self.plot, "Struktur")
        self.tabs.addTab(self.table, "Kristalldaten")
        self.tabs.addTab(self.quality_table, "Prüfung")
        geo = QtWidgets.QSplitter()
        geo.addWidget(self.bond_table)
        geo.addWidget(self.angle_table)
        self.tabs.addTab(geo, "Bindungen && Winkel")
        self.tabs.addTab(self.tors_table, "Torsionen")
        self.tabs.addTab(self.hb_table, "Wasserstoffbrücken")
        self.tabs.addTab(self.measure_table, "Messungen")
        self.ring_table = _table(["Ring", "Atome", "RMS / Å", "Max. / Å", "Zentrum x, y, z / Å"])
        self.contact_table = _table(["Ringe", "Zentren / Å", "Höhe / Å", "Versatz / Å", "Winkel / °", "Symmetrie B"])
        self.ring_table.cellDoubleClicked.connect(self._show_ring)
        self.contact_table.cellDoubleClicked.connect(self._show_contact)
        self.ring_page = ui.column(
            "Doppelklick zeigt die Geometrie im Bild. Bei geteilten Ringen „Moleküle vervollständigen“ aktivieren.",
            self.ring_table,
            "Mögliche π–π-Kontakte einschließlich Nachbarzellen. Höhe und Versatz beziehen sich auf den ersten Ring. "
            "Die Geometrie allein belegt weder Aromatizität noch eine Wechselwirkung.",
            self.contact_table)
        self.tabs.addTab(self.ring_page, "Ringe und π–π")
        self.ring_list, self.contacts, self.plane_a = [], [], []
        self.neighbors = []
        self.network = QtWidgets.QComboBox()
        self.network.currentIndexChanged.connect(lambda _: self._network_changed())
        self.neighbor_table = _table(["Typ", "Atome", "d / Å", "Winkel / °", "Symmetrie A", "Symmetrie B", "Netz"])
        self.neighbor_table.cellDoubleClicked.connect(self._show_neighbor)
        controls = QtWidgets.QHBoxLayout()
        controls.addWidget(self.network, 1)
        controls.addWidget(ui.button("Netz anzeigen", self._show_network))
        self.neighbor_page = ui.column(
            "Intermolekulare Geometrie im gewählten Ausschnitt. Für Nachbarzellen die Kristallpackung erweitern. "
            "Doppelklick zeigt den Kontakt. Abstände ab H bzw. Halogen, bei C–H···π bis zum Ringzentrum. "
            "Die Treffer sind geometrische Vorschläge.",
            controls, self.neighbor_table)
        self.tabs.addTab(self.neighbor_page, "Kontakte")
        self.peak_table = _table(["Q-Peak", "x", "y", "z", "Höhe / e Å⁻³"])
        self.peak_table.setToolTip("Doppelklick markiert den Peak in der Struktur")
        self.peak_table.cellDoubleClicked.connect(self._select_peak)
        self.peak_tab = self.tabs.addTab(self.peak_table, "Q-Peaks")
        self.tabs.setTabVisible(self.peak_tab, False)
        self.maps = MapView(self)
        self.tabs.addTab(self.maps, "Elektronendichte")
        self.comparison = CompareView(self)
        self.tabs.addTab(self.comparison, "Verfeinerungen")
        main = ui.column(self.tabs, self.info, ui.exp_card(self.text, self.exp_line))
        split = QtWidgets.QSplitter()
        split.addWidget(main)
        split.addWidget(side)
        split.setStretchFactor(0, 1)
        split.setSizes([1000, 310])  # sonst bleibt rechts neben der festen Seitenleiste ein leerer Streifen
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(8, 6, 0, 0)
        lay.addWidget(split)
        self._options()  # Plot-Voreinstellungen = Häkchen

    def open_dialog(self) -> None:
        start = ui.settings().value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Struktur öffnen", start,
                                                     "Kristallstruktur (*.cif *.res *.ins);;Alle (*)")
        if f:
            self.open_path(Path(f))

    def open_path(self, path: Path, auto: bool = True) -> None:
        """Struktur laden; mit ``auto`` Polyeder an, sobald Metalle darin sind (aus einer Sitzung: wie gespeichert)."""
        if path.suffix.lower() in (".hkl", ".fcf"):
            self.maps.load(path)
            return
        try:
            self.d, self.lps = core.read(path)
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, "Kristallstruktur", str(e))
            return
        if auto:
            self.show_poly.blockSignals(True)
            self.show_poly.setChecked(any(x[3] and x[1] not in NONMETALS for x in core._sites(self.lps)))
            self.show_poly.blockSignals(False)
            self.plot.show_poly = self.show_poly.isChecked()  # _build zeichnet gleich neu
        self.path = path
        self.maps.reset()
        self.comparison.reset()
        peaks = core._loop(self.lps, "_aprogram_peak_label")
        rows = list(zip(*(peaks.get("_aprogram_peak_" + key, []) for key in ("label", "x", "y", "z", "height"))))
        _fill(self.peak_table, rows)
        self.plot.peak_index = None
        self.plot.peaks = np.array([row[1:4] for row in rows], float).reshape(-1, 3)
        self.show_peaks.setVisible(bool(rows))
        self.tabs.setTabVisible(self.peak_tab, bool(rows))
        self.plot.show_peaks = self.show_peaks.isChecked() and bool(rows)
        self.plot.widths.clear()
        self.plot.colors.clear()
        self.plot.offsets.clear()
        self.plot.atom_filter = None
        self.filter_button.setText("Atomfilter …")
        _fill(self.measure_table, [])  # Messungen gehören zur alten Struktur
        self.name.setText(f"<b>{path.name}</b><br>{core.formula(self.d) or 'ohne Summenformel'}")
        self._build()

    def _bond_width(self, value):
        self.plot.bond_scale = value / 100
        self.plot.redraw()

    def _choose_bond(self):
        p = self.plot
        if len(p.selection) != 2 or not any(set(pair) == set(p.selection) for pair in p._bonds):
            QtWidgets.QMessageBox.information(self, "Bindung", "Bitte zwei verbundene Atome auswählen.")
            return
        key = p.bond_key(*p.selection)
        value, ok = QtWidgets.QInputDialog.getInt(self, "Einzelne Bindung", f"{key} in %",
                                                  round(100 * p.widths.get(key, p.bond_scale)), 50, 250, 10)
        if ok:
            p.widths[key] = value / 100
            p.redraw()

    def _choose_color(self):
        s = self.plot.s
        if s is None:
            return
        elements = sorted(set(s.elements))
        keys = ["@" + s.labels[i].rstrip("'") for i in self.plot.selection]
        if keys:
            elements.insert(0, "Ausgewählte Atome")
        choice, ok = QtWidgets.QInputDialog.getItem(self, "Atomfarbe", "Element oder Auswahl", elements, 0, False)
        if not ok:
            return
        selected = choice == "Ausgewählte Atome"
        initial = self.plot.atom_color(self.plot.selection[0]) if selected else self.plot.color(choice)
        color = QtWidgets.QColorDialog.getColor(QtGui.QColor(initial), self, "Atomfarbe")
        if color.isValid():
            for key in keys if selected else [choice]:
                self.plot.colors[key] = color.name()
            self.plot.redraw()

    def _reset_figure(self):
        self.bond_width.setValue(100)
        self.plot.widths.clear()
        self.plot.colors.clear()
        self.plot.offsets.clear()
        self.plot.redraw()

    def figure_caption(self):
        p = self.plot
        if p.s is None or not p._vis.any():
            return ""
        subject = self.label.text().strip() or core.formula(self.d) or self.path.stem
        title = "Kristallpackung" if self.packing.isChecked() else "Kristallstruktur"
        parts = [f"{title} von {subject}."]
        if self.packing.isChecked():
            parts.append(f"Ausschnitt mit {' × '.join(map(str, p.counts))} Elementarzellen.")
        if p.ellipsoids:
            if p.s.aniso[p._vis].any():
                parts.append(f"Die Auslenkungsellipsoide zeigen eine Aufenthaltswahrscheinlichkeit von {p.PROBABILITIES[p.style]} %.")
            if (~p.s.aniso[p._vis]).any():
                parts.append("Isotrop verfeinerte Atome sind als Kugeln dargestellt.")
        else:
            parts.append(f"Darstellung im Modell „{p.style}“.")
        if "H" in p.s.elements and not any(p.s.elements[i] == "H" for i in p._atoms):
            parts.append("Wasserstoffatome sind ausgeblendet.")
        if p.fragment is not None or p.atom_filter:
            parts.append("Die Ansicht zeigt eine Auswahl der Atome.")
        if p.hb_item.xData is not None and len(p.hb_item.xData):
            parts.append("Blau gestrichelte Linien markieren mögliche Wasserstoffbrücken.")
        return " ".join(parts)

    def _show_caption(self):
        text = self.figure_caption()
        if not text:
            return
        box = QtWidgets.QMessageBox(self)
        box.setWindowTitle("Bildunterschrift")
        box.setTextFormat(QtCore.Qt.TextFormat.PlainText)
        box.setText(text)
        copy = box.addButton("Kopieren", QtWidgets.QMessageBox.ButtonRole.AcceptRole)
        box.addButton("Schließen", QtWidgets.QMessageBox.ButtonRole.RejectRole)
        box.exec()
        if box.clickedButton() is copy:
            QtWidgets.QApplication.clipboard().setText(text)

    def _build(self) -> None:
        """Strukturmodell, Bild und Geometrietabellen neu aufbauen."""
        self.struct = core.structure(self.d, self.lps, self.grow.isChecked(), self.minor.isChecked()) if self.d else None
        self.hb = core.hbonds(self.struct, self.lps) if self.struct else []
        self.plot.esd = core.geom_esd(self.lps)
        shown = core.pack(self.struct, self.lps) if self.struct and self.packing.isChecked() else self.struct
        self.plot.counts = (1, 1, 1)
        self.pack_info.clear()
        if shown and self.packing.isChecked():
            counts = tuple(w.value() for w in self.repeats)
            try:
                shown = contacts.repeat(shown, counts)
                self.plot.counts = counts
                self.pack_info.setText(f"{' × '.join(map(str, counts))} Zellen · {len(shown.labels)} Atome")
            except ValueError as exc:
                self.pack_info.setText(f"{exc} Eine Zelle angezeigt.")
        self._neighbors(shown)
        self._fill_fragments(shown)
        self.plot.fragment = self._frags[self.fragment.currentIndex() - 1] if self.fragment.currentIndex() > 0 else None
        self.plot.set_structure(shown)  # Tabellen bleiben bei der asymmetrischen Einheit
        self.plane_a = []
        self.plane_hint.clear()
        self.ring_list = list(rings.find(self.struct)) if self.struct else []
        self.contacts = sorted(rings.contacts(self.struct, self.ring_list, self.lps),
                               key=lambda c: c.distance) if self.ring_list else []
        _fill(self.ring_table, [[f"R{i}", self._names(ids), f"{p.rms:.3f}", f"{max(abs(p.deviations)):.3f}",
                                 ", ".join(f"{x:.3f}" for x in p.center)]
                                for i, (ids, p) in enumerate(self.ring_list, 1)])
        _fill(self.contact_table, [[f"R{c.first+1} · R{c.second+1}", f"{c.distance:.3f}", f"{c.height:.3f}",
                                    f"{c.offset:.3f}", f"{c.tilt:.2f}", c.symmetry] for c in self.contacts])
        _fill(self.tors_table, [[a, b, c, e, f"{x:.1f}"] for a, b, c, e, x in
                                (core.torsions(self.struct) if self.struct else [])])
        _fill(self.hb_table, [[f"{b.d}–{b.h}···{b.a}", f"{b.d_dh:.2f}", f"{b.d_ha:.2f}", f"{b.d_da:.3f}",
                               f"{b.angle:.0f}", b.sym or "x,y,z"] for b in self.hb])
        bonds, angles = core.geometry(self.struct) if self.struct else ([], [])
        self._geometry = bonds, angles
        self.analyse()
        _fill(self.bond_table, [[a, b, core.with_esd(self.plot.esd, [a, b], x, 0.01) or f"{x:.3f}"] for a, b, x in bonds])
        _fill(self.angle_table, [[a, b, c, core.with_esd(self.plot.esd, [a, b, c], x, 0.2) or f"{x:.1f}"]
                                 for a, b, c, x in angles])

    def _neighbors(self, s):
        self.neighbors, groups = contacts.analyze(s) if s else ([], [])
        self.network.blockSignals(True)
        self.network.clear()
        self.network.addItem(f"Alle Kontakte ({len(self.neighbors)})")
        for i, group in enumerate(groups, 1):
            self.network.addItem(f"Netz {i} · {len(group)} Moleküle")
        self.network.blockSignals(False)
        self.network.setEnabled(bool(groups))
        rows = []
        for c in self.neighbors:
            atoms = (s.labels[c.donor] + "–" if c.donor is not None else "") + s.labels[c.i]
            target = "Zentrum " + "–".join(s.labels[i] for i in c.ring) if c.ring else s.labels[c.j]
            rows.append([c.kind, atoms + "···" + target, f"{c.distance:.3f}",
                         f"{c.angle:.1f}" if c.angle is not None else "", s.symmetry(c.i), s.symmetry(c.j),
                         str(c.network) if c.network else ""])
        _fill(self.neighbor_table, rows)
        self._network_changed(redraw=False)

    def _network_changed(self, redraw=True):
        index = self.network.currentIndex()
        for row, c in enumerate(self.neighbors):
            self.neighbor_table.setRowHidden(row, index > 0 and c.network != index)
        self._bridge_lines()
        if redraw:
            self.plot._update()

    def _bridge_lines(self):
        index = self.network.currentIndex()
        finite = self.packing.isChecked() or index > 0
        self.plot.hb = self.hb if self.show_hb.isChecked() and not finite else []
        self.plot.net_edges = []
        if finite and self.show_hb.isChecked():
            self.plot.net_edges = [(c.i, c.j) for c in self.neighbors
                                   if c.network and (not index or index == c.network)]

    def _show_network(self):
        self._reset_visibility()
        self.show_h.setChecked(True)
        self.show_hb.setChecked(True)
        self.tabs.setCurrentWidget(self.plot)
        self.plot.selection, self.plot.focus, self.plot.detail = [], [], ""
        self.plot._draw_selection()
        ids = [i for pair in self.plot.net_edges for i in pair]
        self.plot.fit(ids if ids and self.network.currentIndex() > 0 else None)

    def _show_neighbor(self, row, column):
        c = self.neighbors[row]
        self._show_network()
        ids = ([c.donor] if c.donor is not None else []) + [c.i, c.j]
        paths = []
        if c.ring:
            ids = ids[:-1] + c.ring
            paths = [self.plot.s.xyz[[c.i]], self.plot.s.xyz[c.ring]]
        line = f"{c.distance:.3f} Å" + (f"  {c.angle:.1f}°" if c.angle is not None else "")
        self._focus(ids, paths, f"{line} · {c.kind} · {self.neighbor_table.item(row, 1).text()} · "
                    f"{self.plot.s.symmetry(c.i)} → {self.plot.s.symmetry(c.j)}")
        self.plot.fit(ids)

    def _names(self, ids):
        return "–".join(core.pretty(self.plot.s.labels[i], self.plot.s.elements[i]) for i in ids)

    def _focus(self, ids, paths, text):
        self.tabs.setCurrentWidget(self.plot)
        self.plot.selection = list(ids)
        self.plot.focus, self.plot.detail = paths, text
        self.plot._draw_selection()
        self.plot.fit()

    def _show_ring(self, row, column):
        ids, p = self.ring_list[row]
        self._reset_visibility()
        self._focus(ids, [self.struct.xyz[ids]], f"R{row+1} · {self._names(ids)} · RMS {p.rms:.3f} Å")

    def _show_contact(self, row, column):
        c = self.contacts[row]
        ids = self.ring_list[c.first][0]
        self._reset_visibility()
        delta = (c.partner.mean(axis=0) - self.ring_list[c.first][1].center) @ self.plot.rot.T
        if np.linalg.norm(delta[:2]) < c.distance * 0.5:
            self.plot._rotate(0, 100)
        self._focus(ids, [self.struct.xyz[ids], c.partner],
                    f"R{c.first+1}–R{c.second+1}  {c.distance:.3f} Å · Höhe {c.height:.3f} Å · "
                    f"Versatz {c.offset:.3f} Å · {c.tilt:.2f}° · {c.symmetry}")

    def _plane(self, compare):
        ids = self.plot.selection.copy()
        if compare and not self.plane_a:
            self.plane_hint.setText("Zuerst Ebene A setzen.")
            return
        if len(ids) < 3:
            self.plane_hint.setText("Mindestens drei Atome auswählen.")
            return
        x = self.plot.s.xyz
        try:
            fit = rings.plane(x[ids])
        except ValueError as exc:
            self.plane_hint.setText(str(exc))
            return
        if not compare:
            self.plane_a = ids
            self.plane_hint.setText(f"A = {self._names(ids)}. Jetzt Ebene B auswählen.")
            self.plot.selection, self.plot.focus, self.plot.detail = [], [], ""
            self.plot._draw_selection()
            return
        a = x[self.plane_a]
        angle = rings.angle(rings.plane(a), fit)
        self._focus(ids, [a, x[ids]], f"{angle:.2f}° · A {self._names(self.plane_a)} · B {self._names(ids)}")
        self.plane_hint.setText(f"Ebenenwinkel {angle:.2f}°")

    def _reset_visibility(self):
        self.fragment.setCurrentIndex(0)
        self.plane_hint.setText(f"A = {self._names(self.plane_a)}" if self.plane_a else "")
        self.plot.atom_filter = None
        self.filter_button.setText("Atomfilter …")
        self._options()

    def _filter_atoms(self):
        if self.plot.s is None:
            return
        dialog = QtWidgets.QDialog(self)
        dialog.setWindowTitle("Atomfilter")
        form = QtWidgets.QFormLayout(dialog)
        el = QtWidgets.QComboBox()
        el.addItems(["Alle"] + sorted(set(self.plot.s.elements)))
        occ = QtWidgets.QDoubleSpinBox(maximum=1, decimals=3, singleStep=0.05)
        u = QtWidgets.QDoubleSpinBox(maximum=100, decimals=4, singleStep=0.01)
        element, maximum, minimum = self.plot.atom_filter or ("", 1., 0.)
        el.setCurrentText(element or "Alle")
        occ.setValue(maximum)
        u.setValue(minimum)
        form.addRow("Element", el)
        form.addRow("Besetzung höchstens", occ)
        form.addRow("Ueq / Å² mindestens", u)
        form.addRow(ui.muted("Nur die Ansicht wird gefiltert. Wasserstoffbrücken sind bei aktivem Filter ausgeblendet."))
        form.addRow(ui.button("Zurücksetzen", lambda: dialog.done(2)), ui.button("Anwenden", dialog.accept, primary=True))
        result = dialog.exec()
        if not result:
            return
        self.plane_hint.clear()
        self.plane_a = []
        if result == 2 or (not el.currentIndex() and occ.value() == 1 and u.value() == 0):
            self._reset_visibility()
        else:
            self.plot.atom_filter = (el.currentText() if el.currentIndex() else "", occ.value(), u.value())
            if el.currentText() == "H":
                self.show_h.setChecked(True)
            self.filter_button.setText("Atomfilter aktiv …")
            self._options()
        self.tabs.setCurrentWidget(self.plot)
        self.plot.fit()
        if not self.plot._vis.any():
            self.plane_hint.setText("Keine sichtbaren Treffer. Atomfilter oder Ansicht ändern.")

    def _fill_fragments(self, s: core.Structure | None) -> None:
        """Auswahl „Molekül“: zusammenhängende Teile mit Summenformel, größte zuerst."""
        self._frags = sorted((g for g in core._components(len(s.labels), s.bonds) if len(g) > 1), key=len,
                             reverse=True) if s else []
        self.fragment.blockSignals(True)
        self.fragment.clear()
        self.fragment.addItem("alle")
        for k, g in enumerate(self._frags, 1):
            f: dict[str, int] = {}
            for i in g:
                f[s.elements[i]] = f.get(s.elements[i], 0) + 1
            self.fragment.addItem(f"{k}: {ms.hill(f)}")
        self.fragment.setEnabled(len(self._frags) > 1)
        self.fragment.blockSignals(False)

    def _select_peak(self, row, column):
        self.plot.peak_index = row
        self.plot.peak_label.setText(self.peak_table.item(row, 0).text())
        self.show_peaks.setChecked(True)
        self.tabs.setCurrentWidget(self.plot)
        self.plot._update()
        self.plot.fit()
        frac = [float(self.peak_table.item(row, k).text()) for k in (1, 2, 3)]
        self.maps.show_point(self.peak_table.item(row, 0).text(), frac)  # mit geladenen Reflexen: Kartenschnitt

    def _options(self) -> None:
        self.plot.show_peaks = self.show_peaks.isChecked() and bool(len(self.plot.peaks))
        if self.plot.focus:
            self.plot.focus, self.plot.detail = [], ""
            self.plot.selection = []
        self.plot.show_h, self.plot.show_cell, self.plot.show_poly = (
            w.isChecked() for w in (self.show_h, self.show_cell, self.show_poly))
        self.plot.label_mode = self.label_mode.currentText()
        k = self.fragment.currentIndex()
        self.plot.fragment = self._frags[k - 1] if 0 < k <= len(self._frags) else None
        self.plot.style = self.style.currentText()
        self._bridge_lines()
        self.plot.redraw()

    def formula_check(self) -> str:
        """Vergleich mit der erwarteten Formel; Überschuss in der CIF meist Lösungsmittel im Kristall."""
        exp, f = self.expected(), core.formula(self.d)
        if not exp or not f:
            return ""
        try:
            got = ms.parse_formula(f)
        except (ValueError, KeyError):
            return ""
        z = None
        for k in (1, 2, 0.5, 4, 0.25):  # Z' ≠ 1: CIF-Formel ist ein Vielfaches
            if all(abs(got.get(e, 0) - k * n) < 1e-6 for e, n in exp.items()) and set(got) <= set(exp):
                z = k
                break
        if z == 1:
            return "Summenformel stimmt mit MS/SMILES überein"
        if z:
            return f"CIF-Formel = {z:g} × erwartete Formel (Z′ ≠ 1)"
        diff = {e: got.get(e, 0) - exp.get(e, 0) for e in set(got) | set(exp)}
        extra = ms.hill({e: n for e, n in diff.items() if n > 0})
        miss = ms.hill({e: -n for e, n in diff.items() if n < 0})
        return ("Summenformel weicht ab: CIF " + f + ", erwartet " + ms.hill(exp)
                + (f"; CIF enthält zusätzlich {extra} (Lösungsmittel? Gegenion?)" if extra else "")
                + (f"; in der CIF fehlt {miss}" if miss else ""))

    def analyse(self) -> None:
        if not self.d:
            return
        _fill(self.table, [list(r) for r in core.table(self.d)])
        info = [x for x in (self.d.get("symmetry_note"), self.formula_check(), *core.checks(self.d)) if x]
        self.info.setText("; ".join(info) + ("." if info else ""))
        self.text.setText(self.exp_line())
        q = checks.report(self.d, self.lps, self.struct, *self._geometry)
        levels = ("OK", "Prüfen", "Auffällig")
        _fill(self.quality_table, [[name, value, f"{levels[lv]} · {hint}"] for name, value, lv, hint in q])
        colours = (("#d5f5e3", "#1e5631", "gut"), ("#fdebd0", "#5a3a00", "prüfen"), ("#fadbd8", "#7b1d16", "auffällig"))
        for r, (*_x, lv, _h) in enumerate(q):
            bg, fg, word = colours[lv]
            it = self.quality_table.item(r, 1)
            it.setBackground(QtGui.QColor(bg))
            it.setForeground(QtGui.QColor(fg))
            it.setToolTip(word)
        worst = max((lv for *_x, lv, _h in q), default=0)
        self.tabs.setTabText(self.tabs.indexOf(self.quality_table),
                             "Prüfung" + ("" if not q else (" ●" if worst else " ✓")))

    def exp_line(self) -> str:
        return core.paragraph(self.d, self.label.text().strip()) if self.d else ""

    def write_pdf(self, path: Path) -> None:
        import html

        ui.write_pdf(path, self.plot if self.struct else None, "".join([
            f"<p><i>{html.escape(self.figure_caption())}</i></p>",
            f"<h3>Experimentalteil</h3><p>{html.escape(self.exp_line())}</p>",
            f"<p>{html.escape(self.info.text())}</p>" if self.info.text() else "",
            "<h3>Kristalldaten</h3>" + ui.html_table(self.table) if self.table.rowCount() else "",
            "<h3>Lokale Plausibilitätsprüfung</h3><p>Geometrie des angezeigten Modells. "
            "Besetzungen und Ellipsoide einschließlich Nebenlagen. Kein offizieller checkCIF-Bericht.</p>"
            + ui.html_table(self.quality_table) if self.quality_table.rowCount() else "",
            self.comparison.report(),
            "<h3>Q-Peaks (Bruchkoordinaten)</h3>" + ui.html_table(self.peak_table) if self.peak_table.rowCount() else "",
            "<h3>Bindungslängen (ohne H)</h3>" + ui.html_table(self.bond_table) if self.bond_table.rowCount() else "",
            "<h3>Wasserstoffbrücken</h3>" + ui.html_table(self.hb_table) if self.hb_table.rowCount() else "",
            f"<h3>Geometrische Kontaktvorschläge ({html.escape(self.pack_info.text() or 'Struktur ohne Packung')})</h3>"
            + ui.html_table(self.neighbor_table, len(self.neighbors)) if self.neighbors else "",
            "<h3>Ringe</h3>" + ui.html_table(self.ring_table) if self.ring_table.rowCount() else "",
            "<h3>Mögliche π–π-Kontakte (Geometrie)</h3>" + ui.html_table(self.contact_table) if self.contact_table.rowCount() else "",
            "<h3>Messungen</h3>" + ui.html_table(self.measure_table) if self.measure_table.rowCount() else "",
        ]), self.path.name if self.path else "Kristallstruktur")

    def state(self) -> dict:
        return {"path": str(self.path) if self.path else None, "label": self.label.text(),
                "grow": self.grow.isChecked(), "h": self.show_h.isChecked(), "labels": self.label_mode.currentText(),
                "minor": self.minor.isChecked(),
                "atom_filter": self.plot.atom_filter,
                "widths": dict(self.plot.widths),
                "colors": dict(self.plot.colors), "offsets": dict(self.plot.offsets),
                "bond_width": self.bond_width.value(), "png_scale": self.png_scale.currentText(),
                "transparent": self.transparent.isChecked(), "rotation": self.plot.rot.tolist(),
                "repeats": [w.value() for w in self.repeats],
                "network": self.network.currentIndex(),
                "peaks": self.show_peaks.isChecked(),
                "comparison": self.comparison.state(),
                "reflections": str(self.maps.path) if self.maps.path else None,
                "map_slice": [self.maps.mode.currentIndex(), self.maps.axis.currentIndex(), self.maps.slider.value()],
                "map_contours": [box.value() for box in self.maps.levels_sigma],
                "map_iso": [self.maps.iso.isChecked(), self.maps.opacity.value()],
                "cell": self.show_cell.isChecked(), "hb": self.show_hb.isChecked(), "poly": self.show_poly.isChecked(),
                "style": self.style.currentText(), "packing": self.packing.isChecked(), "measures": self.measures()}

    def restore(self, s: dict, path: Path | None) -> None:
        self.label.setText(s.get("label", ""))
        counts = s.get("repeats")
        if not isinstance(counts, list) or len(counts) != 3 or not all(type(n) is int and 1 <= n <= 3 for n in counts):
            counts = [1, 1, 1]
        for spin, value in zip(self.repeats, counts):
            spin.blockSignals(True)
            spin.setValue(value)
            spin.setEnabled(bool(s.get("packing")))
            spin.blockSignals(False)
        for w, k in ((self.grow, "grow"), (self.show_h, "h"), (self.show_cell, "cell"), (self.minor, "minor"), (self.show_poly, "poly"),
                     (self.show_hb, "hb"), (self.packing, "packing"), (self.show_peaks, "peaks")):
            w.blockSignals(True)
            w.setChecked(s.get(k, w in (self.show_h, self.show_hb)))
            w.blockSignals(False)
        style = s.get("style") or StructurePlot.STYLES[0 if s.get("ellipsoids", True) else 1]  # ältere Sitzungen
        self.style.blockSignals(True)
        self.style.setCurrentText(style)
        self.style.blockSignals(False)
        mode = s.get("labels", "keine")  # ältere Sitzungen: True/False
        self.label_mode.blockSignals(True)
        self.label_mode.setCurrentText(mode if isinstance(mode, str) else ("automatisch" if mode else "keine"))
        self.label_mode.blockSignals(False)
        self._options()
        if path:
            self.open_path(path, auto=False)
            if self.path == path:
                self.comparison.restore(s.get("comparison"))
            reflections = s.get("reflections")
            if self.path == path and isinstance(reflections, str) and Path(reflections).suffix.lower() in (".fcf", ".hkl"):
                settings = s.get("map_slice")
                self.maps.load(Path(reflections))
                if (isinstance(settings, list) and len(settings) == 3 and
                        all(type(i) is int and 0 <= i <= limit for i, limit in zip(settings, (1, 2, 2048)))):
                    self.maps.mode.setCurrentIndex(settings[0])
                    self.maps.axis.setCurrentIndex(settings[1])
                    self.maps.slider.setValue(settings[2])
                contours = s.get("map_contours")
                if isinstance(contours, list) and len(contours) == 2 and all(type(x) in (int, float) for x in contours):
                    for box, value in zip(self.maps.levels_sigma, contours):
                        box.setValue(value)  # Spinbox begrenzt auf 0 … 50 σ
                iso = s.get("map_iso")
                if isinstance(iso, list) and len(iso) == 2 and type(iso[0]) is bool and type(iso[1]) is int:
                    self.maps.opacity.setValue(iso[1])  # Schieber begrenzt auf 5 … 100 %
                    self.maps.iso.setChecked(iso[0])
            colors, offsets = s.get("colors"), s.get("offsets")
            if isinstance(colors, dict):
                self.plot.colors = {k: v for k, v in colors.items() if isinstance(v, str)
                                    and v.startswith("#") and len(v) == 7 and QtGui.QColor(v).isValid()}
            if isinstance(offsets, dict):
                self.plot.offsets = {k: v for k, v in offsets.items() if isinstance(v, list) and len(v) == 2
                                     and all(type(x) in (float, int) and abs(x) <= 20000 for x in v)}
            if isinstance(s.get("widths"), dict):
                self.plot.widths = {k: v for k, v in s["widths"].items() if type(v) in (float, int) and .5 <= v <= 2.5}
            width = s.get("bond_width")
            self.bond_width.setValue(width if type(width) is int and 50 <= width <= 250 else 100)
            self.png_scale.setCurrentText(str(s.get("png_scale", "3×")))
            self.transparent.setChecked(bool(s.get("transparent", True)))
            try:
                rot = np.asarray(s.get("rotation"), float)
                if rot.shape == (3, 3) and np.allclose(rot @ rot.T, np.eye(3)) and np.linalg.det(rot) > 0:
                    self.plot.rot = rot
            except (TypeError, ValueError, OverflowError):
                pass
            self.plot.redraw()
            self.plot.fit()
            network = s.get("network")
            if type(network) is int and 0 < network < self.network.count():
                self.network.setCurrentIndex(network)
            filt = s.get("atom_filter")
            if (isinstance(filt, (list, tuple)) and len(filt) == 3 and isinstance(filt[0], str)
                    and all(isinstance(v, (int, float)) and 0 <= v <= limit for v, limit in zip(filt[1:], (1, 100)))):
                self.plot.atom_filter = tuple(filt)
                self.filter_button.setText("Atomfilter aktiv …")
                self._options()
                self.plot.fit()
        _fill(self.measure_table, [[m] for m in s.get("measures", [])])
        self.analyse()

    def measures(self) -> list[str]:
        return [self.measure_table.item(r, 0).text() for r in range(self.measure_table.rowCount())]

    def keep_measure(self) -> None:
        """Angezeigte Messung an die Liste anhängen (doppelte nicht)."""
        text = self.plot.measure_label.text() if len(self.plot.selection) >= 2 else ""
        if text and text not in self.measures():
            _fill(self.measure_table, [[m] for m in self.measures() + [text]])
