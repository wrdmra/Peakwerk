"""Mehrsignal-DOSY als Reiter des vorhandenen Auswertedialogs."""
import csv
from pathlib import Path
import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore as C, QtWidgets as W
from .. import ui
from ..i18n import tr, translated_items
from . import dosy_map as dm


class DosyMapPanel(W.QWidget):
    HEADERS = ["δ (ppm)", "D (m²/s)", "± (m²/s)", "R²", "Modell", "Anteile", "I₀", "Status / Grund"]

    def __init__(self, parent=None):
        super().__init__(parent)
        self.source = None
        self.peaks = []
        self.selected = None
        self.path = None
        self.window = W.QDoubleSpinBox(decimals=3, minimum=.001, maximum=2., value=.05, suffix=" ppm")
        self.model = W.QComboBox()
        self.model.addItem(tr("Automatisch"), "auto")
        self.model.addItem(tr("Mono-exponentiell"), "mono")
        self.method = W.QComboBox()
        self.method.addItem(tr("Maximum"), "maximum")
        self.method.addItem(tr("Integral"), "integral")
        self.tolerance = W.QDoubleSpinBox(decimals=2, minimum=.01, maximum=1., value=.1)
        self.temp = W.QDoubleSpinBox(minimum=0, maximum=1000, decimals=2, specialValueText=tr("Nicht gesetzt"), suffix=" K")
        self.eta = W.QDoubleSpinBox(minimum=0, maximum=1000, decimals=3, specialValueText=tr("Nicht gesetzt"), suffix=" mPa·s")
        self.log = W.QCheckBox(tr("Logarithmische Intensität"))
        self.log.toggled.connect(self.show_decay)
        self.table = self._table(self.HEADERS)
        self.components = self._table(["D (m²/s)", "± (m²/s)", "Signale (ppm)", "Radius (Å)"])
        self.table.currentCellChanged.connect(self.show_decay)
        self.decay = pg.PlotWidget(background="w")
        self.decay.setLabel("bottom", "b / 10⁹ s m⁻²")
        self.decay.setLabel("left", tr("Intensität"))
        self.map = pg.PlotWidget(background="w")
        self.map.setLabel("bottom", "δ (ppm)")
        self.map.setLabel("left", "log₁₀ D (m²/s)")
        self.map.invertX(True)
        self.image = pg.ImageItem(axisOrder="row-major")
        self.image.setColorMap(pg.colormap.get("viridis"))
        self.map.addItem(self.image)
        self.markers = pg.ScatterPlotItem(symbol="o", size=9, pen=pg.mkPen("w"), brush=pg.mkBrush("#d34a26"))
        self.map.addItem(self.markers)
        self.status = W.QLabel()
        self.status.setWordWrap(True)
        controls = W.QHBoxLayout()
        for label, widget in (("Fenster",self.window),("Modell",self.model),("Signalintensität",self.method),("Relative Toleranz",self.tolerance),
                              ("Temperatur",self.temp),("Viskosität",self.eta)):
            controls.addWidget(W.QLabel(tr(label)))
            controls.addWidget(widget)
        controls.addWidget(ui.button("Berechnen", self.calculate, primary=True))
        buttons = W.QHBoxLayout()
        buttons.addWidget(ui.button("CSV exportieren …", self.save_csv))
        buttons.addWidget(ui.button("Tabelle kopieren", self.copy_table))
        buttons.addWidget(ui.button("Bild speichern …", self.export_image))
        buttons.addWidget(self.log)
        layout = W.QVBoxLayout(self)
        layout.addLayout(controls)
        split = W.QSplitter(C.Qt.Orientation.Horizontal)
        left = W.QSplitter(C.Qt.Orientation.Vertical)
        left.addWidget(self.table); left.addWidget(self.components)
        right = W.QSplitter(C.Qt.Orientation.Vertical)
        right.addWidget(self.decay); right.addWidget(self.map)
        split.addWidget(left); split.addWidget(right)
        layout.addWidget(split, 1)
        layout.addLayout(buttons)
        layout.addWidget(self.status)
        self.temp.valueChanged.connect(self.show_groups)
        self.eta.valueChanged.connect(self.show_groups)
        self.tolerance.valueChanged.connect(self.show_groups)

    @staticmethod
    def _table(labels):
        table = W.QTableWidget(0,len(labels))
        table.setHorizontalHeaderLabels(translated_items(labels))
        table.setSelectionBehavior(W.QAbstractItemView.SelectionBehavior.SelectRows)
        table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
        table.horizontalHeader().setStretchLastSection(True)
        return table

    def set_source(self, fn):
        self.source = fn

    def state(self):
        return {"window":self.window.value(),"model":self.model.currentData(),"method":self.method.currentData(),"tolerance":self.tolerance.value(),
                "temp":self.temp.value(),"eta":self.eta.value(),"log":self.log.isChecked(),"selected":self.selected}

    def restore(self, state):
        for key in ("window","tolerance","temp","eta"):
            if key in state:
                getattr(self,key).setValue(state[key])
        index = self.model.findData(state.get("model","auto"))
        if index >= 0:
            self.model.setCurrentIndex(index)
        index = self.method.findData(state.get("method", "maximum"))
        if index >= 0:
            self.method.setCurrentIndex(index)
        self.log.setChecked(state.get("log",False))
        self.selected = state.get("selected")

    def calculate(self):
        if self.source is None:
            return
        try:
            spec, peaks, delta, big = self.source()
            results = dm.fit_peaks(spec, peaks, delta=delta, big_delta=big, window_ppm=self.window.value(), model=self.model.currentData(), method=self.method.currentData())
            ppm, logd, z = dm.map_image(spec,delta,big)
        except (ValueError, OSError) as exc:
            self.clear()  # die Karte der vorigen Datei darf nicht als gültig stehen bleiben
            self.status.setText(tr(str(exc)))
            return
        self.path = getattr(spec, "path", None)
        selected = self.selected
        self.peaks = results
        self.table.setRowCount(len(results))
        for row,p in enumerate(results):
            strings = [f"{p.ppm:.4f}", ", ".join(f"{v:.4g}" for v in p.d), ", ".join(f"{v:.3g}" for v in p.sd),
                       f"{p.r2:.4f}" if np.isfinite(p.r2) else "—", p.model,
                       ", ".join(f"{v:.1%}" for v in p.fractions),f"{p.i0:.4g}", "OK" if p.ok else tr(p.reason)]
            self._fill(self.table,row,strings)
        if len(ppm)>1:
            # Die Bildmatrix läuft in aufsteigender ppm-Richtung; die Achse ist invertiert.
            dx = abs(ppm[1]-ppm[0]); dy = logd[1]-logd[0]
            self.image.setImage(z[:,::-1], autoLevels=True)
            self.image.setRect(C.QRectF(ppm[-1]-dx/2,logd[0]-dy/2,ppm[0]-ppm[-1]+dx,logd[-1]-logd[0]+dy))
            self.map.autoRange()
        self.show_groups()
        if results:
            index = min(range(len(results)),key=lambda i:abs(results[i].ppm-selected)) if selected is not None else 0
            self.table.selectRow(index)
            self.show_decay()
        else:
            self.decay.clear()
        self.status.setText(tr("Diffusionskarte: mono-exponentielle Spaltenanpassung, keine Auflösung überlappender Diffusionsanteile."))

    def clear(self):
        self.path, self.peaks = None, []
        self.table.setRowCount(0)
        self.components.setRowCount(0)
        self.decay.clear()
        self.image.clear()
        self.markers.clear()
        self.status.setText("")

    def check_source(self, current):
        """``current``: Pfad des jetzt gewählten Spektrums."""
        if self.path is not None and str(self.path) != current:
            self.clear()

    @staticmethod
    def _fill(table,row,values):
        for col,value in enumerate(values):
            table.setItem(row,col,W.QTableWidgetItem(str(value)))

    def show_groups(self,*_):
        groups = dm.group(self.peaks,self.tolerance.value())
        self.components.setRowCount(len(groups))
        points = []
        for row,g in enumerate(groups):
            radius = f"{dm.radius(g,self.temp.value(),self.eta.value()/1000)*1e10:.2f}" if self.temp.value() and self.eta.value() else "—"
            self._fill(self.components,row,[f"{g.d:.4g}",f"{g.sd:.3g}",", ".join(f"{p.ppm:.4f}" for p in g.peaks),radius])
            points.extend((p.ppm,np.log10(g.d)) for p in g.peaks)
        self.markers.setData(pos=np.asarray(points).reshape(-1,2))

    def show_decay(self,*_):
        row = self.table.currentRow()
        if not 0 <= row < len(self.peaks):
            return
        p = self.peaks[row]
        self.selected = p.ppm
        self.decay.clear()
        self.decay.setLogMode(y=self.log.isChecked())
        self.decay.plot(p.b/1e9,p.intensity,pen=None,symbol="o",symbolSize=6,symbolBrush="#2f6fb3")
        if p.d:
            b = np.linspace(p.b.min(),p.b.max(),200)
            self.decay.plot(b/1e9,p.predict(b),pen=pg.mkPen("#e67e22",width=2))

    def rows(self):
        return [[self.table.item(row,col).text() for col in range(self.table.columnCount())] for row in range(self.table.rowCount())]

    def save_csv(self,path=None):
        if not path or isinstance(path,bool):
            path,_ = W.QFileDialog.getSaveFileName(self,tr("CSV exportieren …"),"","CSV (*.csv)")
        if path:
            try:
                with open(path,"w",encoding="utf-8-sig",newline="") as out:
                    csv.writer(out,delimiter=";").writerows([translated_items(self.HEADERS),*self.rows()])
            except OSError as exc:
                self.status.setText(str(exc))

    def copy_table(self):
        W.QApplication.clipboard().setText("\n".join("\t".join(row) for row in [translated_items(self.HEADERS),*self.rows()]))

    def export_image(self,path=None):
        from pyqtgraph.exporters import ImageExporter, SVGExporter
        if not path or isinstance(path,bool):
            path,_=W.QFileDialog.getSaveFileName(self,tr("Bild speichern …"),"","PNG (*.png);;SVG (*.svg)")
        if path:
            if str(path).lower().endswith(".svg"):
                SVGExporter(self.map.getPlotItem()).export(str(path))
            else:
                exporter = ImageExporter(self.map.getPlotItem())
                exporter.parameters()["width"] = 2400
                exporter.export(str(Path(path).with_suffix(".png")))
