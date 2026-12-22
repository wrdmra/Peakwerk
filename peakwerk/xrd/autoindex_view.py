"""Auswahl von Pulverzellen; die Suche läuft in einem Hintergrundthread."""
import queue
import threading
from PySide6 import QtCore as C, QtWidgets as W
from .. import ui
from ..i18n import tr, translated_items
from . import core


class AutoIndexDialog(W.QDialog):
    def __init__(self, owner):
        super().__init__(owner)
        self.owner = owner
        self.setWindowTitle(tr("Zelle bestimmen …"))
        self.resize(960,510)
        self.systems = {}
        self.results = []
        self.running = False
        self._queue = queue.SimpleQueue()
        self._timer = C.QTimer(self,interval=30)
        self._timer.timeout.connect(self._poll)
        layout = W.QVBoxLayout(self)
        choices = W.QHBoxLayout()
        for key,text in (("cubic","kubisch"),("tetragonal","tetragonal"),("hexagonal","hexagonal"),("orthorhombic","orthorhombisch"),("monoclinic","monoklin")):
            box = W.QCheckBox(tr(text),checked=True)
            self.systems[key] = box
            choices.addWidget(box)
        self.tolerance = W.QDoubleSpinBox(decimals=3,minimum=.001,maximum=1,value=.05,suffix=" °")
        choices.addWidget(W.QLabel(tr("Toleranz")))
        choices.addWidget(self.tolerance)
        self.search_button = W.QPushButton(tr("Berechnen"))
        self.search_button.clicked.connect(self.calculate)
        choices.addWidget(self.search_button)
        layout.addLayout(choices)
        note = W.QLabel(tr("Bis zu 20 Reflexe; keine triklinen Zellen. Raumgruppen werden nicht bestimmt, kubische Zentrierungen nur vorgeschlagen."))
        note.setWordWrap(True)
        layout.addWidget(note)
        self.table = W.QTableWidget(0,10)
        self.table.setHorizontalHeaderLabels(translated_items(["System","a / Å","b / Å","c / Å","α, β, γ / °","V / Å³","M20","Indiziert","Nicht indiziert","Warnung"]))
        self.table.setSelectionBehavior(W.QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.horizontalHeader().setStretchLastSection(True)
        layout.addWidget(self.table)
        self.progress = W.QProgressBar()
        self.progress.setRange(0,0)
        self.progress.hide()
        layout.addWidget(self.progress)
        self.status = W.QLabel()
        self.status.setWordWrap(True)
        layout.addWidget(self.status)
        buttons = W.QDialogButtonBox(W.QDialogButtonBox.StandardButton.Close)
        self.take_button = buttons.addButton(tr("Übernehmen"),W.QDialogButtonBox.ButtonRole.AcceptRole)
        self.take_button.clicked.connect(self.accept_cell)
        self.take_button.setEnabled(False)
        buttons.rejected.connect(self.close)
        layout.addWidget(buttons)

    def _source(self):
        return tuple(r.two_theta for r in self.owner.refl),core.ANODES[self.owner.anode.currentText()]

    def calculate(self):
        if self.running:
            return
        systems = tuple(key for key,box in self.systems.items() if box.isChecked())
        if not systems:
            self.status.setText(tr("Mindestens ein Kristallsystem auswählen."))
            return
        tt, wavelength = self._source()
        if len(tt)<6:
            self.status.setText(tr("Mindestens sechs Reflexe erforderlich."))
            return
        self.snapshot = (tt,wavelength)
        tolerance = self.tolerance.value()
        self.results = []
        self.table.setRowCount(0)
        self.running = True
        self.take_button.setEnabled(False)
        self.search_button.setEnabled(False)
        self.progress.show()
        self.status.setText(tr("Zellsuche läuft …"))
        out = self._queue
        def work():
            try:
                from .autoindex import autoindex
                out.put((autoindex(tt,wavelength,systems=systems,tol_deg=tolerance),None))
            except Exception as exc:
                out.put(([],str(exc)))
        thread = threading.Thread(target=work,daemon=True)
        ui.when_finished(thread.is_alive)
        thread.start()
        self._timer.start()

    def _poll(self):
        try:
            results,error = self._queue.get_nowait()
        except queue.Empty:
            return
        self._timer.stop()
        self.running = False
        self.progress.hide()
        self.search_button.setEnabled(True)
        self.results = results
        if error:
            self.status.setText(tr(error))
            return
        if not results:
            self.status.setText(" · ".join(filter(None,(tr("Keine passende Zelle gefunden."),*map(tr,getattr(results,"warning","").split(" · "))))))
            return
        self.table.setRowCount(len(results))
        labels = {"cubic":"kubisch","tetragonal":"tetragonal","hexagonal":"hexagonal","orthorhombic":"orthorhombisch","monoclinic":"monoklin"}
        for row,r in enumerate(results):
            warning = " · ".join(tr(s) for s in r.warning.split(" · ") if s)
            if r.related_to is not None:
                warning = " · ".join(filter(None,(warning,tr("Volumenvielfaches/-teiler der besten Zelle"))))
            cells = [f"{tr(labels[r.system])} ({r.centering})",*(f"{v:.5f}" for v in r.cell[:3]),
                     ", ".join(f"{v:g}" for v in r.cell[3:]),f"{r.volume:.2f}",f"{r.m20:.2f}",str(r.n_indexed),str(r.n_unindexed),warning]
            for col,text in enumerate(cells):
                self.table.setItem(row,col,W.QTableWidgetItem(text))
        self.table.resizeColumnsToContents()
        self.table.selectRow(0)
        self.take_button.setEnabled(True)
        self.status.setText(" · ".join(filter(None,(tr("Mehrere Zellen können dasselbe Linienmuster erklären."),*map(tr,results.warning.split(" · "))))))

    def accept_cell(self):
        row = self.table.currentRow()
        if self.running or not 0<=row<len(self.results):
            return
        if self._source()!=self.snapshot:
            self.status.setText(tr("Messdaten oder Wellenlänge geändert. Bitte neu berechnen."))
            return
        result = self.results[row]
        try:
            self.owner.set_cell(result.cell,spacegroup=result.spacegroup)
        except ValueError as exc:
            self.status.setText(tr(str(exc)))
            return
        self.accept()
