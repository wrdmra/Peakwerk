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
from . import core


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
    """Linksziehen dreht das Modell (``on_rotate(dx, dy)``), Mausrad zoomt, Doppelklick: alles zeigen."""

    def __init__(self) -> None:
        super().__init__(lockAspect=True, enableMenu=False)
        self.on_rotate: Callable[[float, float], None] = lambda dx, dy: None

    def mouseDragEvent(self, ev, axis=None):  # noqa: N802
        if ev.button() != QtCore.Qt.MouseButton.LeftButton:
            return super().mouseDragEvent(ev, axis)
        ev.accept()
        d = ev.pos() - ev.lastPos()
        self.on_rotate(d.x(), d.y())

    def mouseClickEvent(self, ev):  # noqa: N802
        if ev.double():
            ev.accept()
            self.autoRange()


class StructurePlot(pg.PlotWidget):
    """Kugel-Stab-Modell in Parallelprojektion: Atome nach Tiefe sortiert (vorne verdeckt hinten), Elementfarben."""

    def __init__(self) -> None:
        self.box = _RotateBox()
        super().__init__(viewBox=self.box)
        self.setBackground("w")
        for ax in ("left", "bottom"):
            self.getPlotItem().hideAxis(ax)
        self.s: core.Structure | None = None
        self.rot = np.eye(3)
        self.show_h = self.show_labels = self.show_cell = True
        self.bond_item = pg.PlotDataItem(pen=pg.mkPen("#8f8d88", width=3), connect="pairs")
        self.cell_item = pg.PlotDataItem(pen=pg.mkPen("#b8b6b0", width=1, style=QtCore.Qt.PenStyle.DashLine),
                                         connect="pairs")
        self.atom_item = pg.ScatterPlotItem(pxMode=False)
        for it in (self.cell_item, self.bond_item, self.atom_item):
            self.addItem(it)
        self._labels: list[pg.TextItem] = []
        self.box.on_rotate = self._rotate

    def set_structure(self, s: core.Structure | None) -> None:
        self.s = s
        if s is not None and len(s.xyz) > 2:  # Anfangsblick: größte Ausdehnung in der Bildebene
            x = s.xyz - s.xyz.mean(axis=0)
            w, v = np.linalg.eigh(x.T @ x)
            self.rot = v[:, ::-1].T
            if np.linalg.det(self.rot) < 0:
                self.rot[2] *= -1
        self.redraw()
        self.box.autoRange(padding=0.08)

    def _rotate(self, dx: float, dy: float) -> None:
        a, b = np.radians(dx * 0.5), np.radians(dy * 0.5)
        ry = np.array([[np.cos(a), 0, np.sin(a)], [0, 1, 0], [-np.sin(a), 0, np.cos(a)]])
        rx = np.array([[1, 0, 0], [0, np.cos(b), -np.sin(b)], [0, np.sin(b), np.cos(b)]])
        self.rot = rx @ ry @ self.rot
        self.redraw()

    def redraw(self) -> None:
        for t in self._labels:
            self.removeItem(t)
        self._labels = []
        s = self.s
        if s is None:
            for it in (self.atom_item, self.bond_item, self.cell_item):
                it.setData([], [])
            return
        keep = np.array([self.show_h or e != "H" for e in s.elements])
        centre = s.xyz[keep].mean(axis=0) if keep.any() else np.zeros(3)
        p = (s.xyz - centre) @ self.rot.T
        order = [i for i in np.argsort(p[:, 2]) if keep[i]]  # hinten zuerst
        self.atom_item.setData(
            x=p[order, 0], y=p[order, 1],
            size=[2 * (0.22 + 0.25 * core.COV.get(s.elements[i], 1.5)) for i in order],
            brush=[_shaded(core.COLOR.get(s.elements[i], "#e0a0c0")) for i in order],
            pen=[pg.mkPen("#4a4845" if s.asym[i] else "#9a9893", width=1) for i in order])
        seg = [p[k, :2] for i, j in s.bonds if keep[i] and keep[j] for k in (i, j)]
        seg = np.array(seg) if seg else np.zeros((0, 2))
        self.bond_item.setData(seg[:, 0], seg[:, 1]) if len(seg) else self.bond_item.setData([], [])
        if self.show_cell:
            corners = np.array(list(np.ndindex(2, 2, 2)), float)
            edges = [(a, b) for a in range(8) for b in range(a + 1, 8) if np.sum(corners[a] != corners[b]) == 1]
            q = (corners @ s.cell_m.T - centre) @ self.rot.T
            e = np.array([q[k, :2] for a, b in edges for k in (a, b)])
            self.cell_item.setData(e[:, 0], e[:, 1])
            for k, name in ((4, "a"), (2, "b"), (1, "c")):  # Ecken (1,0,0), (0,1,0), (0,0,1)
                t = pg.TextItem(name, color="#9a9893", anchor=(0.5, 0.5))
                t.setPos(*q[k, :2])
                self.addItem(t)
                self._labels.append(t)
        else:
            self.cell_item.setData([], [])
        if self.show_labels:
            font = QtGui.QFont(["Segoe UI Variable Text", "Segoe UI"])
            font.setPointSizeF(8)
            for i in order:
                if s.asym[i] and s.elements[i] != "H":
                    t = pg.TextItem(s.labels[i], color="#2f3437", anchor=(0, 1))
                    t.setFont(font)
                    r = 0.22 + 0.25 * core.COV.get(s.elements[i], 1.5)  # neben die Kugel, nicht darauf
                    t.setPos(p[i, 0] + 0.75 * r, p[i, 1] + 0.75 * r)
                    self.addItem(t)
                    self._labels.append(t)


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
                             "Inversionszentrum); ergänzte Atome sind heller umrandet und mit ' benannt")
        self.grow.setChecked(True)
        self.grow.toggled.connect(lambda _: self._build())
        self.show_h = QtWidgets.QCheckBox("Wasserstoff")
        self.show_labels = QtWidgets.QCheckBox("Beschriftung")
        self.show_cell = QtWidgets.QCheckBox("Elementarzelle")
        g = QtWidgets.QVBoxLayout()
        for w in (self.grow, self.show_h, self.show_labels, self.show_cell):
            if w is not self.grow:
                w.setChecked(True)
                w.toggled.connect(lambda _: self._options())
            g.addWidget(w)
        g.addWidget(ui.muted("Ziehen dreht, Mausrad zoomt, Doppelklick zeigt alles."))
        side = ui.inspector(
            ui.column(ui.button("Struktur öffnen …", self.open_dialog, "CIF aus SHELXL/Olex2 oder SHELX .res/.ins",
                                primary=True), self.name),
            ui.Section("Ansicht", g), ui.Section("Absatz", f))

        self.table = _table(["Größe", "Wert"])
        self.bond_table = _table(["Atom 1", "Atom 2", "d / Å"])
        self.angle_table = _table(["Atom 1", "Atom 2", "Atom 3", "Winkel / °"])
        self.info = ui.muted("")
        self.info.setWordWrap(True)
        self.text = ui.exp_text()
        self.tabs = QtWidgets.QTabWidget()
        self.tabs.setDocumentMode(True)
        self.tabs.setObjectName("bottomTabs")
        self.tabs.addTab(self.plot, "Struktur")
        self.tabs.addTab(self.table, "Kristalldaten")
        geo = QtWidgets.QSplitter()
        geo.addWidget(self.bond_table)
        geo.addWidget(self.angle_table)
        self.tabs.addTab(geo, "Bindungen && Winkel")
        main = ui.column(self.tabs, self.info, ui.exp_card(self.text, self.exp_line))
        split = QtWidgets.QSplitter()
        split.addWidget(main)
        split.addWidget(side)
        split.setStretchFactor(0, 1)
        split.setSizes([1000, 310])  # sonst bleibt rechts neben der festen Seitenleiste ein leerer Streifen
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(8, 6, 0, 0)
        lay.addWidget(split)

    def open_dialog(self) -> None:
        start = QtCore.QSettings("aprogram", "aprogram").value("last_dir", "")
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Struktur öffnen", start,
                                                     "Kristallstruktur (*.cif *.res *.ins);;Alle (*)")
        if f:
            self.open_path(Path(f))

    def open_path(self, path: Path) -> None:
        try:
            self.d, self.lps = core.read(path)
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, "Kristallstruktur", str(e))
            return
        self.path = path
        self.name.setText(f"<b>{path.name}</b><br>{core.formula(self.d) or 'ohne Summenformel'}")
        self._build()
        self.analyse()

    def _build(self) -> None:
        """Strukturmodell, Bild und Geometrietabellen neu aufbauen."""
        self.struct = core.structure(self.d, self.lps, self.grow.isChecked()) if self.d else None
        self.plot.set_structure(self.struct)
        bonds, angles = core.geometry(self.struct) if self.struct else ([], [])
        _fill(self.bond_table, [[a, b, f"{x:.3f}"] for a, b, x in bonds])
        _fill(self.angle_table, [[a, b, c, f"{x:.1f}"] for a, b, c, x in angles])

    def _options(self) -> None:
        self.plot.show_h, self.plot.show_labels, self.plot.show_cell = (
            w.isChecked() for w in (self.show_h, self.show_labels, self.show_cell))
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
        info = [x for x in (self.formula_check(), *core.checks(self.d)) if x]
        self.info.setText("; ".join(info) + ("." if info else ""))
        self.text.setText(self.exp_line())

    def exp_line(self) -> str:
        return core.paragraph(self.d, self.label.text().strip()) if self.d else ""

    def write_pdf(self, path: Path) -> None:
        import html

        ui.write_pdf(path, self.plot if self.struct else None, "".join([
            f"<h3>Experimentalteil</h3><p>{html.escape(self.exp_line())}</p>",
            f"<p>{html.escape(self.info.text())}</p>" if self.info.text() else "",
            "<h3>Kristalldaten</h3>" + ui.html_table(self.table) if self.table.rowCount() else "",
            "<h3>Bindungslängen (ohne H)</h3>" + ui.html_table(self.bond_table) if self.bond_table.rowCount() else "",
        ]), self.path.name if self.path else "Kristallstruktur")

    def state(self) -> dict:
        return {"path": str(self.path) if self.path else None, "label": self.label.text(),
                "grow": self.grow.isChecked(), "h": self.show_h.isChecked(), "labels": self.show_labels.isChecked(),
                "cell": self.show_cell.isChecked()}

    def restore(self, s: dict, path: Path | None) -> None:
        self.label.setText(s.get("label", ""))
        for w, k in ((self.grow, "grow"), (self.show_h, "h"), (self.show_labels, "labels"), (self.show_cell, "cell")):
            w.blockSignals(True)
            w.setChecked(s.get(k, True))
            w.blockSignals(False)
        self._options()
        if path:
            self.open_path(path)
        self.analyse()
