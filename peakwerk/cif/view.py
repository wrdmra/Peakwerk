"""CIF-Modul: Kristalldaten aus der Einkristallstrukturanalyse (CIF oder SHELX .res/.ins), drehbares
Strukturbild, Bindungslängen und -winkel, Absatz für den Experimentalteil, Formelabgleich."""

from __future__ import annotations

from ..i18n import tr, KeyComboBox

from pathlib import Path
from typing import Callable

import numpy as np
from PySide6 import QtCore, QtGui, QtWidgets

from .. import ui
from ..marks import marked
from ..ms import core as ms
from ..nmr.view import _fill, _table
from ..nmr import karplus
from . import checks, contacts, core, rings
from .compare_view import CompareView
from .map_view import MapView


from .structure_plot import (  # noqa: F401  (Re-Export, bisheriger Importort)
    NONMETALS, StructurePlot, _Label, _RotateBox, _SPOTS, _pretty, _radius, _shaded)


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
        self.label.setToolTip(tr("Bezeichnung der Verbindung im Absatz „Crystal data for …“"))
        self.label.editingFinished.connect(self.analyse)
        f = QtWidgets.QFormLayout()
        f.addRow("Verbindung", self.label)
        f.addRow(ui.button("Als PXRD-Referenz verwenden", lambda: self.path and self.to_pxrd(self.path),
                           "Pulverdiagramm aus Zelle, Raumgruppe und Atomlagen berechnen und im PXRD-Reiter "
                           "mit der Messung vergleichen (Phasenreinheit)"))
        self.plot = StructurePlot()
        self.grow = QtWidgets.QCheckBox("Moleküle vervollständigen")
        self.grow.setToolTip(tr("Über die Symmetrie fortgesetzte Molekülteile ergänzen (z. B. Molekül auf einem "
                             "Inversionszentrum). Bei periodischen Bindungsnetzen wird eine Zelle angezeigt."))
        self.grow.setChecked(False)  # wie Olex2: zuerst die asymmetrische Einheit
        self.grow.toggled.connect(lambda _: self._build())
        self.show_h = QtWidgets.QCheckBox("Wasserstoff")
        self.show_cell = QtWidgets.QCheckBox("Elementarzelle")
        self.show_peaks = QtWidgets.QCheckBox("Q-Peaks anzeigen")
        self.show_peaks.setVisible(False)
        self.show_peaks.toggled.connect(lambda _: (self._options(), self.plot.fit()))
        self.label_mode = KeyComboBox()
        self.label_mode.addItems(StructurePlot.LABEL_MODES)
        self.label_mode.setCurrentText("keine")  # wie Olex2; die Legende zeigt die Elemente
        self.label_mode.setToolTip(tr("„automatisch“: alle Nicht-H-Atome bis 30 Atome, darüber nur Heteroatome"))
        self.label_mode.currentTextChanged.connect(lambda _: self._options())
        self.minor = QtWidgets.QCheckBox("Fehlordnung: alle Lagen")
        self.minor.setToolTip(tr("Sonst nur die Hauptlage fehlgeordneter Gruppen (PART mit Besetzung > 0,5); "
                              "Bindungen nie zwischen verschiedenen Lagen"))
        self.minor.toggled.connect(lambda _: self._build())
        self.fragment = KeyComboBox()
        self.fragment.setToolTip(tr("Nur ein Molekül zeigen (z. B. bei mehreren unabhängigen Molekülen oder "
                                 "Lösungsmittel); die Tabellen gelten weiter für alle"))
        self.fragment.currentIndexChanged.connect(lambda _: (self._options(), self.plot.fit()))
        self._frags: list[list[int]] = []
        self.show_hb = QtWidgets.QCheckBox("Wasserstoffbrücken")
        self.show_hb.setToolTip(tr("D–H···A mit D, A = N, O, F, S, Cl, Br; D···A ≤ 3,2 Å, Winkel ≥ 120°; gestrichelt, "
                                "auch zu Nachbarmolekülen"))
        self.style = KeyComboBox()
        self.style.addItems(StructurePlot.STYLES)
        self.style.setToolTip(tr("Ellipsoide: thermische Auslenkung aus den Uij (30, 50, 70 oder 90 %), "
                              "isotrope Atome punktiert · Kugeln und Stäbe · Stäbe · Kalotten mit van-der-Waals-Radien"))
        self.style.currentTextChanged.connect(lambda _: self._options())
        self.show_poly = QtWidgets.QCheckBox("Polyeder um Metalle")
        self.show_poly.setToolTip(tr("Koordinationspolyeder: Hülle der gebundenen Nichtmetall-Nachbarn jedes Metalls "
                                  "(ab drei Nachbarn), durchscheinend in der Metallfarbe"))
        self.packing = QtWidgets.QCheckBox("Kristallpackung")
        self.packing.setToolTip(tr("Alle symmetrieäquivalenten Moleküle, deren Schwerpunkt in der Elementarzelle liegt"))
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
        # Kontakte, Ringe und Verfeinerungsliste haben eigene Reiter, hier nur, was es dort nicht gibt
        other = ui.column(
            ui.button("Zwei Verfeinerungen vergleichen …", self.refinement_dialog),
            ui.button("RMSD zu anderer Struktur …", self.rmsd_dialog,
                              "Zweite Struktur wählen, Atome nach Bezeichnung zuordnen, überlagern und Abstände zeigen"))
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
        self.filter_button = ui.button("Atomfilter …", self._filter_atoms)
        g.addWidget(self.filter_button)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(ui.button("Ebene A setzen", lambda: self._plane(False), "Mindestens drei Atome anklicken"))
        tools = QtWidgets.QVBoxLayout()
        row.addWidget(ui.button("Mit B vergleichen", lambda: self._plane(True), "Zweite Gruppe anklicken und Ebenenwinkel messen"))
        tools.addWidget(ui.muted("Klick auf 2–4 Atome: Abstand, Winkel, Torsion, ab 5: Ebene; Klick ins Leere: aufheben."))
        tools.addLayout(row)
        self.plane_hint = ui.muted("")
        tools.addWidget(self.plane_hint)
        tools.addWidget(ui.button("Messung merken", self.keep_measure,
                              "Die angezeigte Messung (Abstand, Winkel, Torsion, Ebene) in die Liste „Messungen“ "
                              "übernehmen; die Liste kommt in den PDF-Bericht"))
        self.bond_width = QtWidgets.QSpinBox(minimum=50, maximum=250, singleStep=10, value=100, suffix=" %")
        self.bond_width.valueChanged.connect(self._bond_width)
        self.png_scale = KeyComboBox()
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
        g.addWidget(ui.muted("Ziehen dreht, Mausrad zoomt, Doppelklick zeigt alles. Maus über einem Atom: Daten."))
        side = ui.inspector(
            ui.column(ui.button("Struktur öffnen …", self.open_dialog, "CIF aus SHELXL/Olex2 oder SHELX .res/.ins",
                                primary=True), self.name),
            ui.Section("Ansicht", g), ui.Section("Messen", tools, open_=False),
            ui.Section("Mit anderer Struktur vergleichen", other, open_=False),
            ui.Section("Abbildung", figure, open_=False), ui.Section("Absatz", f))

        self.table = _table(["Größe", "Wert"])
        self.bond_table = _table(["Atom 1", "Atom 2", "d / Å"])
        self.angle_table = _table(["Atom 1", "Atom 2", "Atom 3", "Winkel / °"])
        self.tors_table = _table(["Atom 1", "Atom 2", "Atom 3", "Atom 4", "Torsion / °", "³J (Karplus) / Hz"])
        self.tors_table.horizontalHeaderItem(5).setToolTip(
            f"³J = A·cos²φ + B·cosφ + C; A = {karplus.A:.2f} Hz, B = {karplus.B:.2f} Hz, C = {karplus.C:.2f} Hz")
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
        # zwölf Reiter: enger setzen; in schmalen Fenstern kürzen statt die letzten abzuschneiden
        self.tabs.setStyleSheet("QTabBar::tab { padding: 7px 6px; }")
        self.tabs.setUsesScrollButtons(False)
        self.tabs.setElideMode(QtCore.Qt.TextElideMode.ElideRight)
        self.tabs.addTab(self.plot, "Struktur")
        self.tabs.addTab(self.table, "Kristalldaten")
        self.tabs.addTab(self.quality_table, "Prüfung")
        geo = QtWidgets.QSplitter()
        geo.addWidget(self.bond_table)
        geo.addWidget(self.angle_table)
        self.tabs.addTab(geo, "Bindungen && Winkel")
        self.tabs.addTab(self.tors_table, "Torsionen")
        self.tabs.addTab(self.hb_table, "H-Brücken")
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
        self.tabs.addTab(self.ring_page, "Ringe, π–π")
        self.ring_list, self.contacts, self.plane_a = [], [], []
        self.neighbors = []
        self.network = KeyComboBox()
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
        self.peak_table.setToolTip(tr("Doppelklick markiert den Peak in der Struktur"))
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
            QtWidgets.QMessageBox.warning(self, tr("Kristallstruktur"), tr(str(e)))
            return
        if auto:
            self.show_poly.blockSignals(True)
            self.show_poly.setChecked(any(x[3] and x[1] not in NONMETALS for x in core._sites(self.lps)))
            self.show_poly.blockSignals(False)
            self.plot.show_poly = self.show_poly.isChecked()  # _build zeichnet gleich neu
        self.path = path
        if getattr(self, "_rmsd_dialog", None):  # Vergleich gehört zur alten Struktur
            self._rmsd_dialog.close()
        self.maps.reset()
        self.comparison.reset()
        peaks = core._loop(self.lps, "_peakwerk_peak_label")
        rows = list(zip(*(peaks.get("_peakwerk_peak_" + key, []) for key in ("label", "x", "y", "z", "height"))))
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
        self.filter_button.setText(tr("Atomfilter …"))
        _fill(self.measure_table, [])  # Messungen gehören zur alten Struktur
        self.name.setText(tr(f"<b>{ui.breakable(path.name)}</b><br>{core.formula(self.d) or 'ohne Summenformel'}"))
        self._build()

    def _bond_width(self, value):
        self.plot.bond_scale = value / 100
        self.plot.redraw()

    def _choose_bond(self):
        p = self.plot
        if len(p.selection) != 2 or not any(set(pair) == set(p.selection) for pair in p._bonds):
            QtWidgets.QMessageBox.information(self, tr("Bindung"), tr("Bitte zwei verbundene Atome auswählen."))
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
        keys = ["@" + s.name(i) for i in self.plot.selection]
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
        parts = [tr(f"Kristallpackung von {subject}.") if self.packing.isChecked() else tr(f"Kristallstruktur von {subject}.")]
        if self.packing.isChecked():
            parts.append(tr(f"Ausschnitt mit {' × '.join(map(str, p.counts))} Elementarzellen."))
        if p.ellipsoids:
            if p.s.aniso[p._vis].any():
                parts.append(tr(f"Die Auslenkungsellipsoide zeigen eine Aufenthaltswahrscheinlichkeit von {p.PROBABILITIES[p.style]} %."))
            if (~p.s.aniso[p._vis]).any():
                parts.append(tr("Isotrop verfeinerte Atome sind als Kugeln dargestellt."))
        else:
            parts.append(tr(f"Darstellung im Modell „{p.style}“."))
        if "H" in p.s.elements and not any(p.s.elements[i] == "H" for i in p._atoms):
            parts.append(tr("Wasserstoffatome sind ausgeblendet."))
        if p.fragment is not None or p.atom_filter:
            parts.append(tr("Die Ansicht zeigt eine Auswahl der Atome."))
        if p.hb_item.xData is not None and len(p.hb_item.xData):
            parts.append(tr("Blau gestrichelte Linien markieren mögliche Wasserstoffbrücken."))
        return " ".join(parts)

    def _show_caption(self):
        text = self.figure_caption()
        if not text:
            return
        box = QtWidgets.QMessageBox(self)
        box.setWindowTitle(tr("Bildunterschrift"))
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
                self.pack_info.setText(tr(f"{' × '.join(map(str, counts))} Zellen · {len(shown.labels)} Atome"))
            except ValueError as exc:
                self.pack_info.setText(tr(f"{exc} Eine Zelle angezeigt."))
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
        _fill(self.tors_table, self._torsion_rows())
        _fill(self.hb_table, [[f"{b.d}–{b.h}···{b.a}", f"{b.d_dh:.2f}", f"{b.d_ha:.2f}", f"{b.d_da:.3f}",
                               f"{b.angle:.0f}", b.sym or "x,y,z"] for b in self.hb])
        bonds, angles = core.geometry(self.struct) if self.struct else ([], [])
        self._geometry = bonds, angles
        self.analyse()
        brows, arows = core.geometry_text(self.struct, self.d, self.lps, self.plot.esd) if self.struct else ([], [])
        _fill(self.bond_table, [list(r) for r in brows])
        _fill(self.angle_table, [list(r) for r in arows])

    def _torsion_rows(self):
        s = self.struct
        if s is None:
            return []
        rows = [[a,b,c,d,f"{x:.1f}",""] for a,b,c,d,x in core.torsions(s)]
        # core.torsions enthält nur Schweratome. H–C–C–H separat aus dem Bindungsgerüst ergänzen.
        hydrogens = {i: [] for i,e in enumerate(s.elements) if e=="C"}
        for a,b in s.bonds:
            if a in hydrogens and s.elements[b]=="H":
                hydrogens[a].append(b)
            if b in hydrogens and s.elements[a]=="H":
                hydrogens[b].append(a)
        for b,c in s.bonds:
            if b not in hydrogens or c not in hydrogens or not (s.asym[b] or s.asym[c]):
                continue
            for a in hydrogens[b]:
                for d in hydrogens[c]:
                    if a==d or len({s.part[i] for i in (a,b,c,d) if s.part[i]})>1:
                        continue
                    angle = core.torsion(*s.xyz[[a,b,c,d]])
                    if np.isfinite(angle):
                        rows.append([*(s.labels[i] for i in (a,b,c,d)),f"{angle:.1f}",f"{karplus.karplus(angle):.2f}"])
        return rows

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
            self.plane_hint.setText(tr("Zuerst Ebene A setzen."))
            return
        if len(ids) < 3:
            self.plane_hint.setText(tr("Mindestens drei Atome auswählen."))
            return
        x = self.plot.s.xyz
        try:
            fit = rings.plane(x[ids])
        except ValueError as exc:
            self.plane_hint.setText(str(exc))
            return
        if not compare:
            self.plane_a = ids
            self.plane_hint.setText(tr(f"A = {self._names(ids)}. Jetzt Ebene B auswählen."))
            self.plot.selection, self.plot.focus, self.plot.detail = [], [], ""
            self.plot._draw_selection()
            return
        a = x[self.plane_a]
        angle = rings.angle(rings.plane(a), fit)
        self._focus(ids, [a, x[ids]], f"{angle:.2f}° · A {self._names(self.plane_a)} · B {self._names(ids)}")
        self.plane_hint.setText(tr(f"Ebenenwinkel {angle:.2f}°"))

    def _reset_visibility(self):
        self.fragment.setCurrentIndex(0)
        self.plane_hint.setText(f"A = {self._names(self.plane_a)}" if self.plane_a else "")
        self.plot.atom_filter = None
        self.filter_button.setText(tr("Atomfilter …"))
        self._options()

    def _comparison_file(self, title):
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, tr(title), str(self.path.parent if self.path else ""),
                                                     "Kristallstruktur (*.cif *.res *.ins);;Alle (*)")
        return Path(f) if f else None

    def refinement_dialog(self):
        first = self._comparison_file("Erste Verfeinerung")
        if first is None:
            return
        second = self._comparison_file("Zweite Verfeinerung")
        if second is None:
            return
        self.open_path(first)
        if self.path == first:
            self.rmsd_dialog(second, refinement=True)

    def rmsd_dialog(self, other: Path | None = None, refinement=False) -> None:
        from .superpose_dialog import StructureComparisonDialog
        if not self.d:
            QtWidgets.QMessageBox.information(self, tr("RMSD"), tr("Zuerst eine Struktur öffnen."))
            return
        other = other or self._comparison_file("Zweite Struktur")
        if other is None:
            return
        if getattr(self, '_rmsd_dialog', None):
            self._rmsd_dialog.close()
        try:
            self._rmsd_dialog = StructureComparisonDialog(self, other, refinement)
        except (OSError, ValueError, AttributeError) as e:
            QtWidgets.QMessageBox.warning(self, tr("RMSD"), tr(f"Vergleich nicht möglich: {e}"))
            return
        self._rmsd_dialog.show()

    def _filter_atoms(self):
        if self.plot.s is None:
            return
        dialog = QtWidgets.QDialog(self)
        dialog.setWindowTitle(tr("Atomfilter"))
        form = QtWidgets.QFormLayout(dialog)
        el = KeyComboBox()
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
            self.filter_button.setText(tr("Atomfilter aktiv …"))
            self._options()
        self.tabs.setCurrentWidget(self.plot)
        self.plot.fit()
        if not self.plot._vis.any():
            self.plane_hint.setText(tr("Keine sichtbaren Treffer. Atomfilter oder Ansicht ändern."))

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
        self.info.setText("; ".join(map(tr, info)) + ("." if info else ""))
        self.text.setText(self.exp_line())
        q = checks.report(self.d, self.lps, self.struct, *self._geometry)
        levels = (marked("OK", "ok"), marked("Prüfen", "warn"), marked("Auffällig", "bad"))
        _fill(self.quality_table, [[tr(name), value, f"{tr(levels[lv])} · {tr(hint)}"] for name, value, lv, hint in q])
        colours = (("#d5f5e3", "#1e5631", "gut"), ("#fdebd0", "#5a3a00", "prüfen"), ("#fadbd8", "#7b1d16", "auffällig"))
        for r, (*_x, lv, _h) in enumerate(q):
            bg, fg, word = colours[lv]
            it = self.quality_table.item(r, 1)
            it.setBackground(QtGui.QColor(bg))
            it.setForeground(QtGui.QColor(fg))
            it.setToolTip(tr(word))
        worst = max((lv for *_x, lv, _h in q), default=0)
        self.tabs.setTabText(self.tabs.indexOf(self.quality_table),
                             tr("Prüfung" + ("" if not q else (" !" if worst else " √"))))

    def exp_line(self) -> str:
        return core.paragraph(self.d, self.label.text().strip()) if self.d else ""

    def write_pdf(self, path: Path) -> None:
        import html

        ui.write_pdf(path, self.plot if self.struct else None, "".join([
            f"<p><i>{html.escape(self.figure_caption())}</i></p>",
            f"<h3>{tr('Experimentalteil')}</h3><p>{html.escape(self.exp_line())}</p>",
            f"<p>{html.escape(tr(self.info.text()))}</p>" if self.info.text() else "",
            f"<h3>{tr('Kristalldaten')}</h3>" + ui.html_table(self.table) if self.table.rowCount() else "",
            f"<h3>{tr('Lokale Plausibilitätsprüfung')}</h3><p>"
            + tr("Geometrie des angezeigten Modells. Besetzungen und Ellipsoide einschließlich Nebenlagen. "
                 "Kein offizieller checkCIF-Bericht.") + "</p>"
            + ui.html_table(self.quality_table) if self.quality_table.rowCount() else "",
            self.comparison.report(),
            f"<h3>{tr('Q-Peaks (Bruchkoordinaten)')}</h3>" + ui.html_table(self.peak_table) if self.peak_table.rowCount() else "",
            f"<h3>{tr('Bindungslängen (ohne H)')}</h3>" + ui.html_table(self.bond_table) if self.bond_table.rowCount() else "",
            f"<h3>{tr('Wasserstoffbrücken')}</h3>" + ui.html_table(self.hb_table) if self.hb_table.rowCount() else "",
            f"<h3>{tr('Geometrische Kontaktvorschläge')} ({html.escape(tr(self.pack_info.text() or 'Struktur ohne Packung'))})</h3>"
            + ui.html_table(self.neighbor_table, len(self.neighbors)) if self.neighbors else "",
            f"<h3>{tr('Ringe')}</h3>" + ui.html_table(self.ring_table) if self.ring_table.rowCount() else "",
            f"<h3>{tr('Mögliche π–π-Kontakte (Geometrie)')}</h3>" + ui.html_table(self.contact_table) if self.contact_table.rowCount() else "",
            f"<h3>{tr('Messungen')}</h3>" + ui.html_table(self.measure_table) if self.measure_table.rowCount() else "",
        ]), self.path.name if self.path else tr("Kristallstruktur"))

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
        loaded = path is not None and path == self.path  # Rückgängig: Datei ist gelesen, nur neu aufbauen
        if path:
            self.open_path(path, auto=False)
            if loaded:
                self._build()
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
            network = s.get("network")
            self.network.setCurrentIndex(network if type(network) is int and 0 < network < self.network.count() else 0)
            filt = s.get("atom_filter")
            if not (isinstance(filt, (list, tuple)) and len(filt) == 3 and isinstance(filt[0], str)
                    and all(isinstance(v, (int, float)) and 0 <= v <= limit for v, limit in zip(filt[1:], (1, 100)))):
                filt = None
            if filt or self.plot.atom_filter:
                self.plot.atom_filter = tuple(filt) if filt else None
                self.filter_button.setText(tr("Atomfilter aktiv …" if filt else "Atomfilter …"))
                self._options()
                self.plot.fit()
            try:
                rot = np.asarray(s.get("rotation"), float)
                if rot.shape == (3, 3) and np.allclose(rot @ rot.T, np.eye(3)) and np.linalg.det(rot) > 0:
                    self.plot.rot = rot
            except (TypeError, ValueError, OverflowError):
                pass
            self.plot.redraw()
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
