"""Gemeinsamer Basislinien-Dialog und Zustandsverwaltung der Spektrenansichten."""
from __future__ import annotations

import copy
import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets as W
from . import baseline, ui
from .i18n import tr
from .undo import UndoStack


class BaselineMixin:
    def init_baseline(self):
        self.baseline_config = None
        self.deconvolution_config = None
        self._baseline_raw = None
        self.baseline_undo = getattr(self, "undo_stack", None) or UndoStack()
        if not hasattr(self, "undo_stack"):
            for key, command in (("Ctrl+Z",self.baseline_undo.undo),("Ctrl+Y",self.baseline_undo.redo)):
                QtGui.QShortcut(QtGui.QKeySequence(key),self,activated=command,
                                context=QtCore.Qt.ShortcutContext.WidgetWithChildrenShortcut)

    def reset_baseline(self):
        self.baseline_config = None
        self.deconvolution_config = None
        self._baseline_raw = None
        self.baseline_undo.clear()
        if dialog := getattr(self,'_baseline_dialog',None):
            dialog.reject()
            self._baseline_dialog=None
        if old:=getattr(self,"_deconvolution",None):
            old._clear_items()
            old.reject()
            self._deconvolution = None

    def baseline_input(self):
        x = self.tt if hasattr(self,"tt") else self.x
        y = self._baseline_raw if self._baseline_raw is not None else self.y
        return np.asarray(x,float), np.asarray(y,float)

    def baseline_changed(self):
        x,y=self.baseline_input()
        if len(x):
            self.y=baseline.subtract(x,y,**self.baseline_config)[0] if self.baseline_config else y.copy()
            self.curve.setData(x,self.y)
            self.analyse()

    def set_baseline(self, settings, record=True):
        x,y=self.baseline_input()
        if settings is not None:
            baseline.estimate(x,y,**settings)
        if self._baseline_raw is None and hasattr(self,"y"):
            self._baseline_raw=y.copy()
        old=copy.deepcopy(self.baseline_config)
        new=copy.deepcopy(settings)
        def apply(value):
            self.baseline_config=copy.deepcopy(value)
            if old_dialog := getattr(self,'_deconvolution',None):
                old_dialog._clear_items()
                old_dialog.reject()
                self._deconvolution=None
            self.deconvolution_config=None
            self.baseline_changed()
        apply(new)
        if record:
            self.baseline_undo.push(lambda:apply(new),lambda:apply(old),"Basislinie")

    def restore_baseline(self,state):
        settings=state.get("baseline_config")
        if settings is not None or self.baseline_config is not None:
            x,_=self.baseline_input()
            if len(x):
                self.set_baseline(settings,record=False)
        self.deconvolution_config=state.get("deconvolution")

    def baseline_buttons(self):
        row=W.QHBoxLayout()
        row.addWidget(ui.button(tr("Basislinie …"),self.open_baseline))
        row.addWidget(ui.button(tr("Rückgängig"),self.baseline_undo.undo))
        return row

    def open_baseline(self):
        x,y=self.baseline_input()
        if len(x)<10:
            W.QMessageBox.information(self,tr("Basislinie"),tr("Zuerst ein Spektrum laden."))
            return None
        self._baseline_dialog=BaselineDialog(self,x,y)
        self._baseline_dialog.show()
        return self._baseline_dialog

    def open_deconvolution(self):
        from .deconvolution_view import open_deconvolution
        x=self.tt if hasattr(self,"tt") else self.x
        y=self.yc if hasattr(self,"yc") else self.y
        return open_deconvolution(self,x,y)


class BaselineDialog(W.QDialog):
    def __init__(self,owner,x,y):
        super().__init__(owner)
        self.owner=owner
        self.x,self.y=np.asarray(x,float),np.asarray(y,float)
        self.setWindowTitle(tr("Basislinie"))
        self.resize(760,560)
        self.method=W.QComboBox()
        for label,key in (("arPLS","arpls"),("Polynom","poly"),("Ankerpunkte","anchors")):
            self.method.addItem(tr(label),key)
        self.lam=W.QDoubleSpinBox(minimum=1e-6,maximum=1e12,decimals=6,value=1e5)
        self.order=W.QSpinBox(minimum=0,maximum=12,value=3)
        self.ratio=W.QDoubleSpinBox(decimals=6,minimum=.000001,maximum=.999999,value=.001)
        self.max_iter=W.QSpinBox(minimum=1,maximum=1000,value=50)
        self.exclude=W.QPlainTextEdit()
        self.anchors=W.QPlainTextEdit()
        for widget in (self.exclude,self.anchors):
            widget.setMaximumHeight(65)
            widget.setPlaceholderText(tr("Ein Zahlenpaar pro Zeile, getrennt durch Leerzeichen"))
        form=W.QFormLayout()
        for label,widget in (("Verfahren",self.method),("Glättung λ",self.lam),("Polynomgrad",self.order),
                             ("Konvergenzschwelle",self.ratio),("Maximale Iterationen",self.max_iter),
                             ("Ausschlussbereiche",self.exclude),("Ankerpunkte (x y)",self.anchors)):
            form.addRow(tr(label),widget)
        self.plot=pg.PlotWidget()
        self.plot.plot(self.x,self.y,pen="#638ac4")
        self.base_curve=self.plot.plot([],[],pen=pg.mkPen("#db8030",width=2,style=QtCore.Qt.PenStyle.DashLine))
        self.info=W.QLabel()
        self.info.setWordWrap(True)
        lay=W.QVBoxLayout(self)
        lay.addLayout(form)
        lay.addWidget(self.plot,1)
        lay.addWidget(self.info)
        buttons=W.QHBoxLayout()
        for label,cmd in (("Vorschau",self.preview),("Übernehmen",self.apply),("Abbrechen",self.reject)):
            buttons.addWidget(ui.button(tr(label),cmd))
        lay.addLayout(buttons)
        settings=owner.baseline_config or {}
        self.method.setCurrentIndex(max(0,self.method.findData(settings.get("method","arpls"))))
        self.lam.setValue(settings.get("lam",1e5))
        self.order.setValue(settings.get("order",3))
        self.ratio.setValue(settings.get("ratio",.001))
        self.max_iter.setValue(settings.get("max_iter",50))
        for widget,key in ((self.exclude,"exclude"),(self.anchors,"anchors")):
            widget.setPlainText("\n".join(f"{a:g} {b:g}" for a,b in settings.get(key,[]) or []))

    @staticmethod
    def pairs(widget):
        rows=[]
        for line in widget.toPlainText().splitlines():
            if line.strip():
                parts=line.replace(",",".").split()
                if len(parts)!=2:
                    raise ValueError("Je Zeile zwei Zahlen erforderlich.")
                rows.append([float(v) for v in parts])
        return rows

    def settings(self):
        return dict(method=self.method.currentData(),lam=self.lam.value(),order=self.order.value(),
                    ratio=self.ratio.value(),max_iter=self.max_iter.value(),
                    anchors=self.pairs(self.anchors),exclude=self.pairs(self.exclude))

    def preview(self):
        try:
            values=baseline.estimate(self.x,self.y,**self.settings())
        except ValueError as exc:
            self.info.setText(tr(str(exc)))
            self.base_curve.setData([],[])
            return False
        self.base_curve.setData(self.x,values)
        self.info.setText("")
        return True

    def apply(self):
        if self.preview():
            self.owner.set_baseline(self.settings())
            self.accept()
