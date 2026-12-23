"""Interaktiver Abgleich einer Struktur mit den Signalen der ausgewählten Probe."""

from . import i18n
from .i18n import tr, translated_items
from collections import deque
from cmath import phase, rect
from math import pi

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore as C, QtGui as G, QtWidgets as W

from . import candidates, chem
from .marks import marked
from .nmr import structure

COLORS = {"passt": "#bcebd7", "prüfen": "#ffd49b", "offen": "#e4eaf1", "ohne Signal": "#f8fafc"}
KINDS = {"passt": "ok", "prüfen": "warn", "offen": "open"}
OUTLINE = {"prüfen": C.Qt.PenStyle.DashLine, "offen": C.Qt.PenStyle.DotLine}
BLUE = "#1254b1"


def positions(mol):
    """Schematische 2D-Koordinaten. Einfache Ringe als regelmäßige Vielecke aufbauen."""
    atoms = mol.atoms
    pos = {0: 0j}

    def ring(start, first):
        queue = deque([[first]])
        seen = {first}
        while queue:
            path = queue.popleft()
            for j, _ in atoms[path[-1]].nbrs:
                if j == start and len(path) > 1:
                    return path
                if j != start and j not in seen and (j not in pos or any(k == start for k, _ in atoms[j].nbrs)):
                    seen.add(j)
                    queue.append(path + [j])
        return []

    def clearance(points):
        return min((abs(p - q) for p in points for q in pos.values()), default=1)

    for i in range(len(atoms)):
        center = pos[i]
        neighbors = [j for j, _ in atoms[i].nbrs]
        for j in neighbors:
            if j in pos:
                continue
            known = [pos[k] - center for k in neighbors if k in pos]
            direction = phase(-sum(known)) if known else 0
            loop = ring(i, j)
            if loop:
                turn = 2 * pi / (len(loop) + 1)
                radius = 0.5 / abs(rect(1, turn / 2).imag)
                if loop[-1] in pos:
                    angle = phase(pos[loop.pop()] - center)
                    options = [(angle - sign * (pi - turn) / 2, sign) for sign in (1, -1)]
                else:
                    options = [(direction, 1)]
                polygons = [[center + rect(radius, angle) * (1 - rect(1, sign * turn * n))
                             for n in range(1, len(loop) + 1)] for angle, sign in options]
                points = max(polygons, key=clearance)
                pos.update(zip(loop, points))
            else:
                linear = any(order == 3 for _, order in atoms[i].nbrs)
                if not known:
                    angles = [-pi / 6]
                elif len(neighbors) == 4:
                    angles = [phase(known[0]) + k * pi / 2 for k in (1, -1, 2)]
                elif len(known) == 1 and not linear:
                    angles = [direction + pi / 3, direction - pi / 3]
                else:
                    angles = [direction]
                choices = [center + rect(1, a) for a in angles]
                if max(clearance([p]) for p in choices) < 0.8:
                    choices.extend(center + rect(1, k*pi/12) for k in range(24))
                pos[j] = max(choices, key=lambda p: clearance([p]))
    z = np.array([pos[i] for i in range(len(atoms))])
    # shortcut: Für komplexe Ringsysteme nur schematische Abstände, keine Stereochemie.
    if (any(abs(z[i]-z[j]) > 1.3 for i, a in enumerate(atoms) for j, _ in a.nbrs)
            or any(np.any(abs(z[i+1:]-p) < 0.6) for i, p in enumerate(z))):
        from scipy.optimize import minimize

        u, v = np.triu_indices(len(z), 1)
        neighbors = [dict(a.nbrs) for a in atoms]
        bonded = np.array([j in neighbors[i] for i, j in zip(u, v)])

        def energy(x):
            delta = x.reshape(-1, 2)[u] - x.reshape(-1, 2)[v]
            length = np.maximum(np.linalg.norm(delta, axis=1), 1e-8)
            error = np.where(bonded, length - 1, np.minimum(length - 1.55, 0) * 0.5)
            force = delta * (error * np.where(bonded, 2, 1) / length)[:, None]
            grad = np.zeros((len(z), 2))
            np.add.at(grad, u, force)
            np.add.at(grad, v, -force)
            return error @ error, grad.ravel()

        z = minimize(energy, z.view(float), jac=True, method="L-BFGS-B", options={"maxiter": 80}).x.view(complex)
    z -= z.mean()
    return z * rect(1, -phase(sum(z*z)) / 2)


class Molecule(W.QGraphicsView):
    picked = C.Signal(int)

    def __init__(self):
        super().__init__()
        self.setScene(W.QGraphicsScene(self))
        self.setBackgroundBrush(G.QColor("#ffffff"))
        self.setRenderHint(G.QPainter.RenderHint.Antialiasing)
        self.setMinimumSize(300, 225)
        self.setAccessibleName("Nummerierte Molekülstruktur")
        self.setDragMode(W.QGraphicsView.DragMode.ScrollHandDrag)
        self.setTransformationAnchor(W.QGraphicsView.ViewportAnchor.AnchorUnderMouse)
        self.zoom = 1.0
        self.setHorizontalScrollBarPolicy(C.Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.setVerticalScrollBarPolicy(C.Qt.ScrollBarPolicy.ScrollBarAlwaysOff)

    def mousePressEvent(self, event):
        item = self.itemAt(event.position().toPoint())
        if item is not None and item.data(0) is not None:
            self.picked.emit(item.data(0))
            return
        super().mousePressEvent(event)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self.zoom = 1.0
        self.fitInView(self.sceneRect(), C.Qt.AspectRatioMode.KeepAspectRatio)

    def wheelEvent(self, event):
        zoom = min(12, max(1, self.zoom * 1.2 ** (event.angleDelta().y() / 120)))
        self.scale(zoom / self.zoom, zoom / self.zoom)
        self.zoom = zoom
        event.accept()

    def draw(self, mol, xy, states, selected, partners):
        scene = self.scene()
        scene.clear()
        points = [C.QPointF(z.real * 100, z.imag * 100) for z in xy]
        for i, atom in enumerate(mol.atoms):
            for j, order in atom.nbrs:
                if j <= i:
                    continue
                line = C.QLineF(points[i], points[j])
                normal = line.normalVector().unitVector()
                for k in range(2 if order == 1.5 else int(order)):
                    shift = 6 * (k - (int(order + 0.5) - 1) / 2)
                    pen = G.QPen(G.QColor("#475569"), 2.6)
                    if order == 1.5 and k:
                        pen.setStyle(C.Qt.PenStyle.DashLine)
                    scene.addLine(line.translated(normal.dx() * shift, normal.dy() * shift), pen)
        if len(selected) == len(partners) == 1 and selected != partners:
            a, b = points[next(iter(selected))], points[next(iter(partners))]
            path = G.QPainterPath(a)
            path.quadTo((a + b) / 2 + C.QPointF((a.y()-b.y())*.24, (b.x()-a.x())*.24), b)
            scene.addPath(path, G.QPen(G.QColor("#9a42ab"), 3, C.Qt.PenStyle.DashLine))
        for i, point in enumerate(points):
            color = BLUE if i in selected else "#9a42ab" if i in partners else "#637489"
            if i in partners:
                scene.addEllipse(point.x()-29, point.y()-29, 58, 58, G.QPen(G.QColor("#9a42ab"), 3))
            state = states.get(i, "ohne Signal")
            pen = G.QPen(G.QColor(color), 4 if i in selected | partners else 3 if state in OUTLINE else 1.6)
            pen.setStyle(OUTLINE.get(state, C.Qt.PenStyle.SolidLine))  # Befund auch an der Umrandung, nicht nur Farbe
            disk = scene.addEllipse(point.x()-23, point.y()-23, 46, 46, pen, G.QBrush(G.QColor(COLORS[state])))
            atom = mol.atoms[i]
            text = scene.addSimpleText(f"{atom.el}{i+1}", G.QFont("Segoe UI", 10, G.QFont.Weight.Bold))
            text.setBrush(G.QColor("#102b43"))
            text.setPos(point - text.boundingRect().center())
            for item in (disk, text):
                item.setData(0, i)
                item.setCursor(C.Qt.CursorShape.PointingHandCursor)
                item.setToolTip(f"{atom.el}{i+1} · {atom.h} H · {tr(states.get(i, 'ohne Signal'))}")
        if self.sceneRect().isEmpty() or self.zoom == 1:
            bounds = G.QPolygonF(points).boundingRect().adjusted(-54, -54, 54, 54)
            self.setSceneRect(bounds.united(C.QRectF(-110, -80, 220, 160)))
            self.fitInView(self.sceneRect(), C.Qt.AspectRatioMode.KeepAspectRatio)


class AssignmentDialog(W.QDialog):
    def __init__(self, parent, smiles, data, notes=""):
        super().__init__(parent, windowTitle="Molekül und Signale")
        self.mol = candidates.parse_candidate(smiles)
        self.xy = positions(self.mol)
        self.data = data
        self.matches = {"1H": structure.match_h(self.mol, data.h, data.spectra.get("1H")), "13C": structure.match_c(self.mol, data.c)}
        signals = [[(r.ppm, r.env.atoms) for r in m.rows if r.ppm is not None] for m in self.matches.values()]
        self.links = list(candidates.assigned_contacts(self.mol, data.contacts, *signals))
        self.resize(1060, 715)
        layout = W.QVBoxLayout(self)
        top = W.QHBoxLayout()
        title = W.QLabel("\n".join([f"{chem.formula(self.mol)}   ·   {smiles}", *self.mol.hints]),
                         textFormat=C.Qt.TextFormat.PlainText)
        title.setWordWrap(True)
        title.setTextInteractionFlags(C.Qt.TextInteractionFlag.TextSelectableByMouse)
        top.addWidget(title, 1)
        self.nucleus = W.QComboBox(accessibleName="NMR-Kern")
        self.nucleus.addItems(["¹H", "¹³C"])
        if not data.h and data.c:
            self.nucleus.setCurrentIndex(1)
        top.addWidget(self.nucleus)
        self.contact = W.QComboBox(accessibleName="Kreuzpeak")
        self.contact.addItem(tr("2D-Kontakte · {a} von {b} zugeordnet").format(a=len(self.links), b=len(data.contacts)))
        for kind, x, y, _, _, fits in self.links:
            self.contact.addItem(f"{kind}   {x:.3f} / {y:.3f} ppm   ·   " + tr("vereinbar" if fits else "prüfen"))
        self.contact.setEnabled(bool(self.links))
        top.addWidget(self.contact)
        layout.addLayout(top)
        split = W.QSplitter()
        self.graph = Molecule()
        split.addWidget(self.graph)
        self.plot = pg.PlotWidget(background="w")
        self.plot.setMinimumWidth(300)
        self.plot.hideAxis("left")
        self.plot.getAxis("bottom").setTextPen("#314a65")
        self.plot.getAxis("bottom").setPen("#627994")
        self.plot.invertX()
        self.plot.setMenuEnabled(False)
        self.plot.setMouseEnabled(x=True, y=False)
        split.addWidget(self.plot)
        split.setSizes([480, 540])
        layout.addWidget(split, 3)
        self.info = W.QLabel(wordWrap=True, textFormat=C.Qt.TextFormat.PlainText)
        layout.addWidget(self.info)
        self.table = W.QTableWidget(0, 5)
        self.table.setHorizontalHeaderLabels(translated_items(["Atome", "Umgebung", "Erwartet (ppm)", "Gemessen (ppm)", "Bewertung"]))
        self.table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(W.QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(W.QAbstractItemView.SelectionMode.SingleSelection)
        self.table.horizontalHeader().setSectionResizeMode(W.QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(1, W.QHeaderView.ResizeMode.Stretch)
        self.table.verticalHeader().hide()
        layout.addWidget(self.table, 2)
        footer = W.QHBoxLayout()
        footer.addWidget(W.QLabel("√ Grün, durchgezogen · passt     ! Orange, gestrichelt · prüfen     ? Grau, gepunktet · offen"
                                 "     |     Bereiche sind Schätzungen."))
        footer.addStretch()
        source = W.QPushButton("Messdaten …")
        source.clicked.connect(lambda: W.QMessageBox.information(self, tr("Messdaten"), tr(notes or "Keine Messdaten ausgewählt.")))
        footer.addWidget(source)
        close = W.QPushButton("Schließen")
        close.clicked.connect(self.accept)
        footer.addWidget(close)
        layout.addLayout(footer)
        self.table.currentCellChanged.connect(self.select_row)
        self.graph.picked.connect(self.select_atom)
        self.plot.scene().sigMouseClicked.connect(self.pick_signal)
        self.nucleus.currentIndexChanged.connect(self.refresh)
        self.contact.currentIndexChanged.connect(self.show_contact)
        i18n.translate_tree(self)
        self.refresh()

    def refresh(self):
        with C.QSignalBlocker(self.contact):
            self.contact.setCurrentIndex(0)
        self.key = ("1H", "13C")[self.nucleus.currentIndex()]
        match = self.matches[self.key]
        self.rows, self.states = [], {}
        for r in match.rows:
            e = r.env
            status = "offen" if r.ppm is None else (
                "passt" if r.ok and not r.note and not r.unjudged and e.lo <= r.ppm <= e.hi else "prüfen")
            self.states.update(dict.fromkeys(e.atoms, status))
            self.rows.append((set(e.atoms), r.ppm, e.label, f"{e.lo:g} – {e.hi:g}", status, f"{r.note} {r.info}".strip()))
        self.rows.extend((set(), ppm, tr("Nicht zugeordnet"), "–", "offen", "") for ppm in match.extra)
        with C.QSignalBlocker(self.table):
            self.table.setRowCount(0)
            self.table.setRowCount(len(self.rows))
            for i, (atoms, ppm, label, expected, status, note) in enumerate(self.rows):
                ids = ", ".join(f"{self.mol.atoms[k].el}{k+1}" for k in sorted(atoms))
                shown = marked(tr(status), KINDS[status])
                for j, value in enumerate((ids or "–", label, expected, "–" if ppm is None else f"{ppm:.3f}", shown)):
                    cell = W.QTableWidgetItem(value)
                    if j == 4:
                        cell.setBackground(G.QColor(COLORS[status]))
                        cell.setForeground(G.QColor("#102b43"))
                    cell.setToolTip(tr(note or value))
                    self.table.setItem(i, j, cell)
        self.plot.clear()
        spec = self.data.spectra.get(self.key)
        if spec is not None:
            self.plot.plot(spec.ppm, spec.real / (np.max(np.abs(spec.real)) or 1), pen=pg.mkPen("#1a596f", width=1.3))
        self.plot.setLabel("bottom", tr(f"{self.nucleus.currentText()}   δ (ppm)"), color="#314a65")
        self.marker = pg.InfiniteLine(pen=pg.mkPen(BLUE, width=2), movable=False,
                                      label="{value:.3f}", labelOpts={"position": .90, "color": "w", "fill": BLUE})
        self.plot.addItem(self.marker, ignoreBounds=True)
        self.marker.hide()
        self.second = pg.InfiniteLine(pen=pg.mkPen("#9a42ab", width=2), movable=False)
        self.plot.addItem(self.second, ignoreBounds=True)
        self.second.hide()
        self.plot.autoRange()
        self.highlight(set())
        self.info.setText(tr("Atom, Tabellenzeile oder Signal auswählen. Gleichwertige Atome sind gemeinsam markiert."
                             if spec is not None else "Kein passendes Spektrum. Angezeigt werden die erwarteten Umgebungen."))

    def highlight(self, atoms, partners=None):
        self.selected = atoms
        self.graph.draw(self.mol, self.xy, self.states, atoms, partners or set())

    def select_atom(self, index):
        for i, row in enumerate(self.rows):
            if index in row[0]:
                self.table.selectRow(i)
                return
        self.table.setCurrentCell(-1, -1)
        self.contact.setCurrentIndex(0)
        self.marker.hide()
        self.highlight({index})
        self.info.setText(tr(f"{self.mol.atoms[index].el}{index+1} hat keine {self.nucleus.currentText()}-Umgebung."))

    def select_row(self, i):
        if not 0 <= i < len(self.rows):
            return
        with C.QSignalBlocker(self.contact):
            self.contact.setCurrentIndex(0)
        self.second.hide()
        atoms, ppm, label, expected, status, note = self.rows[i]
        self.highlight(atoms)
        self.marker.setPen(BLUE, width=2)
        self.marker.setVisible(ppm is not None)
        if ppm is not None:
            self.marker.setValue(ppm)
            lo, hi = self.plot.viewRange()[0]
            if not lo <= ppm <= hi:
                self.plot.setXRange(ppm-(hi-lo)/2, ppm+(hi-lo)/2, padding=0)
        obs = "offen" if ppm is None else f"{ppm:.3f} ppm"
        self.info.setText(f"{label}   ·   Erwartet {expected} ppm   ·   Gemessen {obs}   ·   {status} {note}".strip())

    def pick_signal(self, event):
        box = self.plot.getViewBox()
        if event.button() != C.Qt.MouseButton.LeftButton or not box.sceneBoundingRect().contains(event.scenePos()):
            return
        x = box.mapSceneToView(event.scenePos()).x()
        points = [(abs(ppm-x), i) for i, (_, ppm, *_) in enumerate(self.rows) if ppm is not None]
        if points:
            distance, row = min(points)
            tol = max(abs(box.viewPixelSize()[0])*9, 0.04 if self.key == "1H" else 0.3)
            if distance <= tol:
                self.table.selectRow(row)

    def show_contact(self, index):
        if index <= 0:
            self.second.hide()
            self.marker.hide()
            self.highlight(set())
            self.info.setText(tr("Atom, Tabellenzeile oder Signal auswählen."))
            return
        kind, x, y, a, b, fits = self.links[index-1]
        self.table.setCurrentCell(-1, -1)
        self.highlight(a, b)
        self.marker.setValue(x if self.key == "1H" else y)
        self.marker.setPen(BLUE if self.key == "1H" else "#9a42ab", width=2)
        self.marker.setVisible(self.key == "1H" or kind != "COSY")
        self.second.setValue(y)
        self.second.setVisible(kind == "COSY" and self.key == "1H")
        self.plot.autoRange()
        self.info.setText(f"{kind}   ·   Blau {x:.3f} ppm   ·   Violett {y:.3f} ppm   ·   "
                          + ("vereinbar" if fits else "prüfen") + "   ·   Kontakt, keine zusätzliche Bindung.")
