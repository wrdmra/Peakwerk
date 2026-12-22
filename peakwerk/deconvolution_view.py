"""Automatische Entfaltung auf bestehendem Peakfit-Dialog und Export."""
from __future__ import annotations

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets as W
from . import deconvolution, ui
from .i18n import tr
from .peakfit_view import PeakFitDialog, _pm


HEAD = ["Peak","x0","Höhe","FWHM","Fläche","Flächenanteil (%)","Status"]


class DeconvolutionDialog(PeakFitDialog):
    def __init__(self,owner,x,y,to_plot=None):
        self.owner=owner
        super().__init__(owner.plot,x,y,[],to_plot,parent=owner)
        self.setWindowTitle(tr("Bandenentfaltung"))
        self.info.setText(tr("Bandenzahl nach dem Kriterium; „Anpassen“ rechnet im eingestellten Bereich."))
        self.table.setColumnCount(len(HEAD))
        self.table.setHorizontalHeaderLabels([tr(k) for k in HEAD])
        self.nmin=W.QSpinBox(minimum=1,maximum=12,value=1)
        self.nmax=W.QSpinBox(minimum=1,maximum=12,value=8)
        self.criterion=W.QComboBox()
        self.criterion.addItems(["BIC","AIC"])
        lo,hi=self._range()
        self.lo=W.QDoubleSpinBox(decimals=5,minimum=-1e9,maximum=1e9,value=max(lo,float(np.min(x))))
        self.hi=W.QDoubleSpinBox(decimals=5,minimum=-1e9,maximum=1e9,value=min(hi,float(np.max(x))))
        form=W.QFormLayout()
        for label,widget in (("Bereich von",self.lo),("Bereich bis",self.hi),("Minimale Bandenzahl",self.nmin),
                             ("Maximale Bandenzahl",self.nmax),("Kriterium",self.criterion)):
            form.addRow(tr(label),widget)
        self.layout().insertLayout(1,form)
        self.ranking=W.QTableWidget(0,3)
        self.ranking.setHorizontalHeaderLabels(["n","BIC","ΔBIC"])
        self.ranking.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.ranking.cellClicked.connect(lambda row,_:self.select_model(row))
        self.layout().insertWidget(3,self.ranking)
        self.model_plot = pg.PlotWidget()
        self.layout().insertWidget(4, self.model_plot, 2)
        self.residual_plot = pg.PlotWidget()
        self.residual_plot.setLabel("left", tr("Residuum"))
        self.residual_plot.setXLink(self.model_plot)
        self.residual_curve = self.residual_plot.plot([], [], pen="#888888")
        self.layout().insertWidget(5, self.residual_plot, 1)
        self.resize(800, 900)
        self.selection=0
        cfg=owner.deconvolution_config
        if cfg:
            self.shape.setCurrentIndex(self.shape.findData(cfg["shape"]))
            self.baseline.setCurrentIndex(self.baseline.findData(cfg["baseline"]))
            self.lo.setValue(cfg["region"][0]);self.hi.setValue(cfg["region"][1])
            self.nmin.setValue(cfg["n_min"]);self.nmax.setValue(cfg["n_max"])
            self.criterion.setCurrentText(cfg["criterion"].upper())
            self.fit()
            if self.result:
                for i,c in enumerate(self.result.ranking):
                    if c.n==cfg.get("selected_n"):
                        self.select_model(i)
                        break

    def settings(self):
        return dict(shape=self.shape.currentData(),baseline=self.baseline.currentData(),n_min=self.nmin.value(),
                    n_max=self.nmax.value(),criterion=self.criterion.currentText().lower(),
                    region=[self.lo.value(),self.hi.value()])

    def fit(self):
        self._clear_items()
        self.result=None
        self.ranking.setRowCount(0)
        self.table.setRowCount(0)
        self.residual_curve.setData([],[])
        self.model_plot.clear()
        try:
            self.result=deconvolution.deconvolve(self.x,self.y,**self.settings())
        except ValueError as exc:
            self.info.setText(tr(str(exc)))
            return
        self.ranking.setHorizontalHeaderLabels(["n",self.criterion.currentText(),"Δ"+self.criterion.currentText()])
        self.ranking.setRowCount(len(self.result.ranking))
        best=self.result.ranking[0].score
        for i,c in enumerate(self.result.ranking):
            for j,text in enumerate((str(c.n),f"{c.score:.4f}",f"{c.score-best:.3f}")):
                self.ranking.setItem(i,j,W.QTableWidgetItem(text))
        self.select_model(0)

    def select_model(self,index):
        if self.result is None or not 0<=index<len(self.result.ranking):
            return
        c=self.result.ranking[index]
        if not c.fit.ok:
            self.info.setText(tr(c.fit.message or "Anpassung nicht erfolgreich."))
            self.ranking.selectRow(self.selection)
            return
        self.selection=index
        self.ranking.selectRow(index)
        self._clear_items()
        xs = self.result.x
        base = np.asarray(c.fit.baseline_curve)
        colors = ["#4488bb", "#d89040", "#55aa77", "#a067b8", "#bb6570"]
        self.model_plot.clear()
        self.model_plot.plot(xs, self.result.y, pen="#202020")
        self.model_plot.plot(xs, base, pen=pg.mkPen("#888888", style=QtCore.Qt.PenStyle.DashLine))
        for i,comp in enumerate(c.fit.components):
            lower=self.plot.plot(*self.axes(xs,self.to_plot(base)),pen=None)
            upper=self.plot.plot(*self.axes(xs,self.to_plot(base+comp)),pen=pg.mkPen(colors[i%len(colors)],width=1))
            color=QtGui.QColor(colors[i%len(colors)])
            color.setAlpha(70)
            fill=pg.FillBetweenItem(lower,upper,brush=pg.mkBrush(color))
            self.plot.addItem(fill)
            self.items.extend([fill,upper,lower])
            bottom = self.model_plot.plot(xs, base, pen=None)
            top = self.model_plot.plot(xs, base + comp, pen=pg.mkPen(colors[i%len(colors)]))
            self.model_plot.addItem(pg.FillBetweenItem(bottom, top, brush=pg.mkBrush(color)))
        self.model_plot.plot(xs, c.fit.curve, pen=pg.mkPen("#d62728", width=2))
        self._line(xs,self.to_plot(c.fit.curve),"#d62728",2)
        self.residual_curve.setData(xs,self.result.y-c.fit.curve)
        rows=[]
        for i,(p,e,f,fe,u) in enumerate(zip(c.fit.params,c.fit.errors,c.fractions,c.fraction_errors,c.unstable),1):
            rows.append([str(i)]+[_pm(p[k],e.get(k)) for k in ("x0","height","fwhm","area")]+[_pm(f,fe),tr("instabil") if u else ""])
        self._set_rows(rows)
        warnings=list(self.result.warnings)
        if any(c.unstable) and "Mindestens eine Bande ist instabil." not in warnings:
            warnings.append("Mindestens eine Bande ist instabil.")
        self.info.setText(f"R² = {c.fit.r2:.5f}"+" · "+" · ".join(tr(s) for s in warnings))
        def finite(value):
            return float(value) if np.isfinite(value) else None
        self.owner.deconvolution_config={**self.settings(),"selected_n":c.n,
                                         "ranking":[{"n":a.n,"score":finite(a.score)} for a in self.result.ranking],
                                         "bands":[dict(p,errors={k:finite(v) for k,v in e.items()},fraction=f,
                                                       fraction_error=finite(fe),unstable=u)
                                                  for p,e,f,fe,u in zip(c.fit.params,c.fit.errors,c.fractions,c.fraction_errors,c.unstable)]}

    def table_text(self):
        head=[self.table.horizontalHeaderItem(i).text() for i in range(self.table.columnCount())]
        return "\n".join(["\t".join(head)]+["\t".join(self.table.item(r,i).text() for i in range(self.table.columnCount()))
                                           for r in range(self.table.rowCount())])


def open_deconvolution(view,x,y,to_plot=None):
    if len(x)<10:
        W.QMessageBox.information(view,tr("Bandenentfaltung"),tr("Zuerst ein Spektrum laden."))
        return None
    old=getattr(view,"_deconvolution",None)
    if old:
        old._clear_items()
        old.reject()
    previous=getattr(view,"_peakfit",None)
    if previous:
        previous._clear_items()
    dlg=DeconvolutionDialog(view,x,y,to_plot)
    view._deconvolution=dlg
    dlg.show()
    return dlg
