"""Schnitte durch die Fourier-Karte und optionaler externer SHELX-Lauf."""

from ..i18n import tr, KeyComboBox, translated_items
from pathlib import Path
import shutil
import tempfile

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets

from .. import ui
from . import core, maps


class MapView(QtWidgets.QWidget):
    def __init__(self, owner):
        super().__init__()
        self.owner = owner
        self.mode = KeyComboBox()
        self.mode.addItems(["Fo − Fc", "Fo"])
        self.axis = KeyComboBox()
        self.axis.addItems(["x konstant", "y konstant", "z konstant"])
        self.axis.setCurrentIndex(2)
        self.slider = QtWidgets.QSlider(QtCore.Qt.Orientation.Horizontal)
        self.position = QtWidgets.QLabel()
        self.status = QtWidgets.QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(QtCore.Qt.TextFormat.PlainText)
        self.plot = pg.PlotWidget(background="w")
        self.plot.setAspectLocked()
        for side in ("left", "bottom"):
            self.plot.getAxis(side).setTextPen("#34485f")
        self.image = pg.ImageItem(axisOrder="col-major")
        self.plot.addItem(self.image)
        colors = pg.ColorMap([0, .5, 1], ["#b21e48", "#ffffff", "#1256ab"])
        self.image.setLookupTable(colors.getLookupTable(nPts=257))
        self.contours = []
        for color in ("#1256ab", "#b21e48"):  # positiv blau, negativ rot wie die Farbkarte
            item = pg.IsocurveItem(pen=pg.mkPen(color, width=1.5), axisOrder="col-major")
            self.plot.addItem(item)
            self.contours.append(item)
        self.levels_sigma = []
        for tip in ("Positive Kontur in Vielfachen von σ (0 = aus)", "Negative Kontur in Vielfachen von σ (0 = aus)"):
            box = QtWidgets.QDoubleSpinBox(decimals=1, maximum=50, singleStep=.5, value=3, toolTip=tip)
            box.setPrefix("+" if not self.levels_sigma else "−")
            box.setSuffix(" σ")
            box.valueChanged.connect(lambda _: (self.draw(), self.update_surfaces()))
            self.levels_sigma.append(box)
        self.iso = QtWidgets.QCheckBox("Isoflächen im Modell")
        self.iso.setToolTip(tr("Dichte bei den Konturhöhen (±σ) als Fläche über den sichtbaren Strukturteil (2 Å Rand) in der Strukturansicht"))
        self.opacity = QtWidgets.QSlider(QtCore.Qt.Orientation.Horizontal, minimum=5, maximum=100, value=35,
                                         toolTip="Deckkraft der Isoflächen")
        self.opacity.setMaximumWidth(90)
        self.iso.toggled.connect(lambda _: self.update_surfaces())
        self.opacity.valueChanged.connect(lambda _: self.update_surfaces())
        self.q_item = pg.ScatterPlotItem(symbol="d", size=12, brush="#bf2875", pen="w")  # Q-Peaks der RES-Datei
        self.ext_item = pg.ScatterPlotItem(symbol="o", size=13, brush=None, pen=pg.mkPen("#1e8449", width=2))
        self.marker = pg.ScatterPlotItem(symbol="x", size=16, pen=pg.mkPen("#111111", width=2))
        for item in (self.q_item, self.ext_item, self.marker):
            self.plot.addItem(item)
        self.extrema = []
        self.extrema_table = QtWidgets.QTableWidget(0, 6)
        self.extrema_table.setHorizontalHeaderLabels(translated_items(["Kartenextremum", "x", "y", "z", "ρ / e Å⁻³", "ρ / σ"]))
        self.extrema_table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.extrema_table.setMaximumHeight(150)
        self.extrema_table.setToolTip(tr("Lokale Extrema der berechneten Karte (Kreise). Symmetrieäquivalente Stellen zählen einmal. Doppelklick zeigt die Stelle. "
                                      "Rauten sind Q-Peaks aus der RES-Datei."))
        self.extrema_table.cellDoubleClicked.connect(lambda row, _: self.show_point(*self.extrema[row][:2]))
        self.point = QtWidgets.QLabel()
        self.point.setWordWrap(True)
        self.point.setTextFormat(QtCore.Qt.TextFormat.PlainText)
        self.point.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        self.export = ui.button("CCP4 speichern …", self.save)
        self.picture = ui.button("Bild speichern …", self.export_image, "PNG mit Quelle, Phasen, Skalierung und Kartenart")
        self.external = ui.button("SHELX starten …", self.run_external, "SHELXT oder SHELXL mit Arbeitskopien starten")
        layout = QtWidgets.QVBoxLayout(self)
        top = QtWidgets.QHBoxLayout()
        for widget in (ui.button("HKL / FCF öffnen …", self.choose), self.mode, self.axis, QtWidgets.QLabel("Konturen"),
                       *self.levels_sigma):
            top.addWidget(widget)
        top.addStretch(1)
        layout.addLayout(top)
        second = QtWidgets.QHBoxLayout()  # zwei Zeilen: in einer war der Reiter breiter als 1280 px
        for widget in (self.iso, self.opacity, self.export, self.picture, self.external):
            second.addWidget(widget)
        second.addStretch(1)
        layout.addLayout(second)
        layout.addWidget(self.plot, 1)
        bottom = QtWidgets.QHBoxLayout()
        bottom.addWidget(self.slider, 1)
        bottom.addWidget(self.position)
        layout.addLayout(bottom)
        layout.addWidget(self.point)
        layout.addWidget(self.extrema_table)
        layout.addWidget(self.status)
        self.slider.valueChanged.connect(self.draw)
        self.plot.scene().sigMouseClicked.connect(self._clicked)
        self.plot.setToolTip(tr("Klick in die Karte: Koordinaten, Dichte und nächste Atome an dieser Stelle"))
        self.axis.currentIndexChanged.connect(self.plane)
        self.mode.currentIndexChanged.connect(self.calculate)
        self.reset()

    def reset(self):
        self.path = self.data = self.grid = self.marked = None
        self.image.clear()
        for item in self.contours:
            item.setData(None)
        for item in (self.marker, self.q_item, self.ext_item):
            item.clear()
        self.point.clear()
        self.extrema = []
        self.extrema_table.setRowCount(0)
        self.slider.setValue(0)
        self.position.clear()
        self.slider.setEnabled(False)
        for button in (self.export, self.picture):
            button.setEnabled(False)
        self.update_surfaces()
        self.status.setText(tr("Struktur öffnen und zugehörige Reflexe laden (HKLF 4 oder FCF LIST 4/6)."))

    def choose(self):
        if not self.owner.path:
            self.status.setText(tr("Zuerst die passende CIF-, RES- oder INS-Datei öffnen."))
            return
        path, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Reflexe öffnen", str(self.owner.path.parent),
                                                        "Reflexe (*.fcf *.hkl)")
        if path:
            self.load(Path(path))

    def load(self, path):
        self.reset()
        self.owner.tabs.setCurrentWidget(self)
        if not self.owner.path:
            self.status.setText(tr("Bitte zuerst die passende Kristallstruktur öffnen."))
            return
        try:
            self.data = maps.load(path, self.owner.d, self.owner.lps, self.owner.path.suffix.lower() != ".cif")
            self.path = path
            self.calculate()
        except (ValueError, RuntimeError, OSError, IndexError, OverflowError) as exc:
            self.status.setText(tr(f"{path.name} konnte nicht ausgewertet werden. {exc}"))

    def calculate(self):
        if self.data is None:
            return
        try:
            self.grid = self.data.grid(self.mode.currentIndex() == 0)
        except (ValueError, RuntimeError, MemoryError) as exc:
            self.reset()
            self.status.setText(tr(f"Keine Karte berechnet. {exc}"))
            return
        a = self.grid.array
        low, high = float(a.min()), float(a.max())
        limit = max(abs(low), abs(high), 1e-10)
        self.levels = (-limit, limit)
        self.status.setText(tr(f"{self.path.name} · {len(self.data.indices)} unabhängige Reflexe · {self.data.source}\n"
                            f"Minimum {low:.4g} · Maximum {high:.4g} · σ = {maps.sigma(self.grid):.4g} e/Å³ · "
                            "Rot negativ · Weiß null · Blau positiv"))
        self.extrema = maps.extrema(self.grid)
        sigma = maps.sigma(self.grid)
        self.extrema_table.setRowCount(len(self.extrema))
        for row, (name, f, rho) in enumerate(self.extrema):
            cells = (name, *(f"{x:.4f}" for x in f), f"{rho:.3f}", f"{rho / sigma:.1f}" if sigma else "–")
            for col, text in enumerate(cells):
                self.extrema_table.setItem(row, col, QtWidgets.QTableWidgetItem(text))
        for button in (self.export, self.picture):
            button.setEnabled(True)
        self.slider.setEnabled(True)
        self.plane()
        self._describe()
        self.update_surfaces()

    def plane(self):
        if self.grid is None:
            return
        axis = self.axis.currentIndex()
        self.slider.setRange(0, self.grid.array.shape[axis] - 1)
        x, y = [key for i, key in enumerate("xyz") if i != axis]
        self.plot.setLabel("bottom", tr(x + " (fraktionell)"))
        self.plot.setLabel("left", tr(y + " (fraktionell)"))
        self.draw()
        self.plot.setRange(xRange=(0, 1), yRange=(0, 1), padding=.02)

    def draw(self):
        if self.grid is None:
            return
        axis, n = self.axis.currentIndex(), self.slider.value()
        a = self.grid.array
        section = np.take(a, n, axis=axis)
        self.position.setText(tr(f"{'xyz'[axis]} = {n/a.shape[axis]:.4f}"))
        self.image.setImage(section, autoLevels=False, levels=self.levels)
        self.image.setRect(QtCore.QRectF(-.5/section.shape[0], -.5/section.shape[1], 1, 1))
        sigma = maps.sigma(self.grid)
        wrapped = np.pad(section, ((0, 1), (0, 1)), mode="wrap")  # periodisch: Linien reichen bis 1,0
        to_frac = QtGui.QTransform()
        to_frac.scale(1 / section.shape[0], 1 / section.shape[1])
        to_frac.translate(-.5, -.5)  # Isolinien liegen bei Index + ½
        for sign, item, box in zip((1, -1), self.contours, self.levels_sigma):
            item.setTransform(to_frac)
            item.setData(wrapped if box.value() and sigma else None, sign * box.value() * sigma)
        here = lambda f: maps.section_index(self.grid, f, axis) == n  # noqa: E731  Punkt liegt in diesem Schnitt
        inplane = lambda pts: np.array([[x[i] % 1.0 for i in range(3) if i != axis] for x in pts if here(x)]).reshape(-1, 2)  # noqa: E731
        for item, pts in ((self.q_item, self.owner.plot.peaks), (self.ext_item, [f for _, f, _ in self.extrema])):
            uv = inplane(pts)
            item.setData(uv[:, 0], uv[:, 1])
        if self.marked is not None and here(self.marked[1]):
            u, v = (self.marked[1][i] % 1.0 for i in range(3) if i != axis)
            self.marker.setData([u], [v])
        else:
            self.marker.clear()  # Stelle liegt nicht in diesem Schnitt

    def show_point(self, label, frac):
        """Schnitt durch den Bruchpunkt zeigen, Stelle markieren, Dichte und Nachbaratome nennen."""
        if self.grid is None:
            return False
        self.marked = (label, np.asarray(frac, float))
        self.owner.tabs.setCurrentWidget(self)
        self.slider.setValue(maps.section_index(self.grid, self.marked[1], self.axis.currentIndex()))
        self.draw()
        self._describe()
        return True

    def update_surfaces(self):
        """Isoflächen bei den eingestellten Konturhöhen an die Strukturansicht geben."""
        plot = getattr(self.owner, "plot", None)
        if plot is None:
            return
        plot.surfaces = []
        plot.surface_opacity = self.opacity.value() / 100
        sigma = maps.sigma(self.grid) if self.grid is not None else 0
        if self.iso.isChecked() and sigma and plot.s is not None:
            # Fläche über den sichtbaren Teil (Molekül oder Packung) plus 2 Å Rand, nicht nur über die Zelle 0…1
            shown = plot.s.xyz[plot._vis] if plot._vis.any() else plot.s.cell_m.T
            frac = np.linalg.solve(plot.s.cell_m, shown.T).T
            pad = 2 / np.linalg.norm(plot.s.cell_m, axis=0)
            for sign, box, color in zip((1, -1), self.levels_sigma, ("#1256ab", "#b21e48")):
                if box.value():
                    f, faces = maps.isosurface(self.grid, sign * box.value() * sigma,
                                                   frac.min(axis=0) - pad, frac.max(axis=0) + pad)
                    if len(faces):
                        plot.surfaces.append((f @ plot.s.cell_m.T, faces, color))
        plot._update()

    def caption(self):
        """Angaben, die zum exportierten Bild gehören."""
        axis, n = self.axis.currentIndex(), self.slider.value()
        plus, minus = (box.value() for box in self.levels_sigma)
        return (f"{self.owner.path.name if self.owner.path else ''} + {self.path.name} · {self.data.source} · "
                f"{self.mode.currentText()}-Karte · Schnitt {'xyz'[axis]} = {n / self.grid.array.shape[axis]:.4f} · "
                f"Konturen +{plus:g} σ / −{minus:g} σ, σ = {maps.sigma(self.grid):.4g} e/Å³ · "
                "Rauten: Q-Peaks der RES-Datei · Kreise: Extrema der berechneten Karte")

    def export_image(self):
        path, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Kartenschnitt speichern", str(self.path.with_suffix("")) + "-schnitt.png", "PNG (*.png)")
        if path and not self.save_image(path):
            QtWidgets.QMessageBox.warning(self, tr("Bild"), tr(f"{path} konnte nicht geschrieben werden."))

    def save_image(self, path):
        """PNG des Schnitts mit Bildunterschrift; die Angaben stehen zusätzlich als PNG-Text „Description“."""
        pix = self.plot.grab()
        text = self.caption()
        width = pix.width()
        flags = QtCore.Qt.TextFlag.TextWordWrap
        font = QtGui.QFont(self.font())
        box = QtGui.QFontMetrics(font).boundingRect(QtCore.QRect(0, 0, width - 20, 10000), flags, text)
        img = QtGui.QImage(width, pix.height() + box.height() + 20, QtGui.QImage.Format.Format_RGB32)
        img.fill(QtGui.QColor("white"))
        painter = QtGui.QPainter(img)
        painter.drawPixmap(0, 0, pix)
        painter.setFont(font)
        painter.setPen(QtGui.QColor("#222222"))
        painter.drawText(QtCore.QRect(10, pix.height() + 10, width - 20, box.height()), flags, text)
        painter.end()
        img.setText(tr("Description"), text)
        img.setText(tr("Software"), "Peakwerk")
        return img.save(str(path), "PNG")

    def _clicked(self, event):
        if self.grid is None or event.button() != QtCore.Qt.MouseButton.LeftButton:
            return
        p = self.plot.getViewBox().mapSceneToView(event.scenePos())
        self.pick(p.x(), p.y())

    def pick(self, u, v):
        """Stelle im aktuellen Schnitt wählen; ``u``, ``v`` sind die Bruchkoordinaten der beiden Bildachsen."""
        axis = self.axis.currentIndex()
        f = np.empty(3)
        f[axis] = self.slider.value() / self.grid.array.shape[axis]
        f[[i for i in range(3) if i != axis]] = u % 1.0, v % 1.0
        self.marked = ("Punkt", f)
        self.draw()
        self._describe()

    def _describe(self):
        if self.marked is None or self.grid is None:
            return
        label, f = self.marked
        near = maps.neighbours(f, self.owner.lps, core.to_cartesian(core.cell(self.owner.d)))
        self.point.setText(
            f"{label} · x {f[0]:.4f}  y {f[1]:.4f}  z {f[2]:.4f} · ρ = {maps.density(self.grid, f):.3f} e/Å³ "
            f"({self.mode.currentText()}, interpoliert) · "
            + ("Nächste Atome: " + ", ".join(f"{name} {r:.2f} Å" for name, r in near) if near
               else "Kein Atom näher als 3,5 Å"))

    def save(self):
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Volumen speichern",
            str(self.path.with_suffix("")) + ("-diff.ccp4" if self.mode.currentIndex() == 0 else "-fo.ccp4"),
            "CCP4-Karte (*.ccp4)")
        if path:
            try:
                maps.write_grid(self.grid, path)
            except (RuntimeError, OSError) as exc:
                QtWidgets.QMessageBox.warning(self, tr("Export"), tr(str(exc)))

    def run_external(self):
        source = self.owner.path
        if not source or source.suffix.lower() not in (".ins", ".res"):
            QtWidgets.QMessageBox.information(self, tr("SHELX"), tr("Zuerst eine INS- oder RES-Datei öffnen."))
            return
        hkl, _ = QtWidgets.QFileDialog.getOpenFileName(self, "HKL-Datei auswählen", str(source.parent), "HKL (*.hkl)")
        if not hkl:
            return
        exe, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Lokales SHELXT oder SHELXL auswählen", "",
                                                       "SHELX (shelxt.exe shelxl.exe)")
        if not exe:
            return
        try:
            folder = prepare_job(source, Path(hkl))
        except (OSError, ValueError) as exc:
            QtWidgets.QMessageBox.warning(self, tr("SHELX"), tr(str(exc)))
            return
        job = QtCore.QProcess(self)
        self.job = job
        job.setWorkingDirectory(str(folder))
        job.setProcessChannelMode(QtCore.QProcess.ProcessChannelMode.MergedChannels)
        job.setStandardOutputFile(str(folder / "lauf.log"))
        self.external.setEnabled(False)
        self.external.setText(tr("SHELX läuft …"))

        def done(ok):
            self.external.setEnabled(True)
            self.external.setText(tr("SHELX starten …"))
            job.deleteLater()
            self.offer_result(folder, ok)

        job.finished.connect(lambda code, status: done(code == 0 and status == QtCore.QProcess.ExitStatus.NormalExit))
        job.errorOccurred.connect(lambda error: done(False) if error == QtCore.QProcess.ProcessError.FailedToStart else None)
        job.start(exe, ["struktur"])

    def offer_result(self, folder, ok):
        """Ergebnis nur nach Rückfrage in den Verlauf übernehmen; fehlgeschlagene Läufe bleiben erkennbar."""
        path, error = job_result(folder, ok)
        text = (f"Lauf fehlgeschlagen: {error}." if error else f"Lauf beendet: {path.name}.") + \
            f"\nProtokoll und Ausgaben in\n{folder}\n\nIn den Verlauf der Läufe übernehmen?"
        answer = QtWidgets.QMessageBox.question(self, tr("SHELX"), tr(text))
        if answer == QtWidgets.QMessageBox.StandardButton.Yes:
            self.owner.comparison.add_result(path, error)


def job_result(folder, ok):
    """Auswertung eines externen Laufs: (Ergebnisdatei, Fehlertext; leer = auswertbar).
    Ohne RES-Datei steht die Eingabe für den Lauf, damit er im Verlauf als fehlgeschlagen sichtbar bleibt."""
    folder = Path(folder)
    res = sorted(folder.glob("struktur*.res"), key=lambda p: p.stat().st_mtime)
    errors = [line.strip(" *") for lst in sorted(folder.glob("struktur*.lst"))
              for line in lst.read_text(errors="replace").splitlines() if line.lstrip().startswith("**")]
    if errors:
        error = errors[-1]
    elif not ok:
        error = "Programm mit Fehler beendet"
    elif not res:
        error = "keine Ergebnisdatei (.res) erzeugt"
    else:
        error = ""
    return (res[-1] if res else folder / "struktur.ins"), error


def prepare_job(source, hkl):
    if any(line.lstrip().startswith(b"+") for line in source.read_bytes().splitlines()):
        raise ValueError("Für Arbeitskopien bitte eingebundene Dateien zuerst in die INS-Datei übernehmen.")
    folder = Path(tempfile.mkdtemp(prefix="SHELX-", dir=source.parent))
    shutil.copyfile(source, folder / "struktur.ins")
    shutil.copyfile(hkl, folder / "struktur.hkl")
    return folder
