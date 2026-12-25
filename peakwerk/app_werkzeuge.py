"""Hauptfenster: Werkzeuge, Dialoge und Stapelverarbeitung."""

from __future__ import annotations

from pathlib import Path
from PySide6 import QtCore, QtWidgets

from .i18n import tr
from . import display, i18n, series
from .app_basis import settings


class WerkzeugeMixin:
    """Methoden von ``MainWindow``; der Zustand liegt dort."""

    def display_dialog(self) -> None:
        """Farben, Linien und Beschriftungen der gerade gezeigten Methode; dauerhaft gespeichert."""
        v = self.tabs.currentWidget()
        method = display.method_of(v)
        if method not in display.NAMES:
            QtWidgets.QMessageBox.information(self, tr("Anzeige"), tr("Für diese Seite gibt es keine Anzeigeeinstellungen. "
                                              "Das Kristallbild hat eigene Schalter in der Seitenleiste."))
            return
        dialog = display.DisplayDialog(method, self)
        if dialog.exec():
            display.apply(v)
        dialog.deleteLater()

    def compare_candidates(self) -> None:
        from .candidate_view import CandidateDialog

        dialog = CandidateDialog(self)
        dialog.exec()
        dialog.deleteLater()

    def _set_language(self, on: bool) -> None:
        settings().setValue("language", "en" if on else "de")
        QtWidgets.QMessageBox.information(self, tr("Language / Sprache"), tr("Gilt nach dem Neustart. / Takes effect after restart."))

    def _calculator(self) -> None:
        from .calcdialog import CalcDialog

        self._calc_dialog = CalcDialog(self)
        self._calc_dialog.show()

    def _tool(self, name: str) -> None:
        from . import tabledialog

        dialog = self._tool_dialogs.get(name)
        if dialog is None:
            dialog = getattr(tabledialog, name)(self)
            dialog.restore(self.tool_states.get(name, {}))
            if name == "dosy_dialog":
                def source():
                    from .nmr import dosy
                    rows, delta, big = self.views[0].dosy_rows()
                    shift = dosy.correction(self.views[0].ds.spec.path)["shift"]
                    return rows, {"percent": False, "delta": delta*1000, "big": big*1000, "shift": shift*1000}, ["g (T/m)", "I"]
                dialog.set_source(source, "Aus Spektrum übernehmen",
                                  key=lambda: self.views[0].ds.spec.path if self.views[0].ds else None)
                dialog.map_panel.set_source(self.views[0].dosy_map_source)
            elif name == "calibration_dialog":
                def source():
                    uv = self.views[3]
                    if not uv.calibration_points:
                        raise ValueError("Keine UV-Kalibrierpunkte vorhanden.")
                    return uv.calibration_points, {}, [f"c ({uv.calibration_unit})", f"A ({uv.calibration_nm or 'λ'} nm)"]
                dialog.set_source(source, key=lambda: self.views[3].calibration_points)
                if self.views[3].calibration_points and not len(dialog.values()):
                    dialog.import_measurements()
            elif name == "arrhenius_dialog":
                dialog.set_source(lambda: (series.arrhenius_rows(self.series), {"kelvin": True}, ["T (K)", "k (1/s)", "u(k) (1/s)"]),
                                  key=lambda: series.arrhenius_rows(self.series))
                if self.series.get("samples") and not len(dialog.values()):
                    dialog.import_measurements()
            self._tool_dialogs[name] = dialog
            dialog.finished.connect(lambda _, n=name, d=dialog: self.tool_states.update({n: d.state()}))
            i18n.translate_tree(dialog)
        self._tool_dialog = dialog
        if hasattr(dialog, "check_source"):  # die Reaktionsverfolgung hat keine einzelne Quelldatei
            dialog.check_source()
        dialog.show()
        dialog.raise_()

    def table_tool_state(self) -> dict:
        return self.tool_states | {name: dialog.state() for name, dialog in self._tool_dialogs.items()}

    def restore_table_tools(self, state: dict) -> None:
        for dialog in self._tool_dialogs.values():
            dialog.close()
            dialog.deleteLater()
        self._tool_dialogs.clear()
        self.tool_states = dict(state)

    def _lookup(self, kind: str) -> None:
        from .lookup_view import LookupDialog

        self._lookup_dialog = LookupDialog(self, kind)
        i18n.translate_tree(self._lookup_dialog)
        self._lookup_dialog.show()

    def series_dialog(self):
        """Nicht modal: Proben lassen sich in den Reitern nachbearbeiten, während die Liste offen bleibt."""
        from .series_view import SeriesDialog

        self._series = SeriesDialog(self)
        self._undo_keys(self._series, "series")
        self._series.show()
        return self._series

    def data_package(self):
        from . import datenpaket_view

        return datenpaket_view.open_dialog(self)

    def fragment_dialog(self) -> None:
        from .fragmente_view import FragmentDialog

        dialog = FragmentDialog(self)  # nicht modal: der Sprung zum Signal bleibt sichtbar
        dialog.setAttribute(QtCore.Qt.WidgetAttribute.WA_DeleteOnClose)
        dialog.show()

    def substance_search(self) -> None:
        from .nmr import suche_view

        suche_view.open_dialog(self)  # nicht modal: die Treffer liegen über dem Spektrum

    def crosscheck(self) -> None:
        QtWidgets.QMessageBox.information(self, tr("Probe gesamt prüfen"), self.crosscheck_text())

    def batch(self, folder: Path | None = None, out: Path | None = None) -> int:
        """Alle 1D-Experimente eines Datenordners auswerten und als CSV speichern; gibt die Zeilenzahl zurück."""
        from .nmr import batch
        folder = folder or QtWidgets.QFileDialog.getExistingDirectory(self, "Datenordner mit NMR-Proben",
                                                                      settings().value("last_dir", ""))
        if not folder:
            return 0
        bar = QtWidgets.QProgressDialog("Werte aus …", "Abbrechen", 0, 1, self)
        bar.setWindowModality(QtCore.Qt.WindowModality.WindowModal)

        def step(i: int, n: int) -> bool:
            bar.setMaximum(n)
            bar.setValue(i)
            QtWidgets.QApplication.processEvents()
            return not bar.wasCanceled()

        rows = list(batch.evaluate(Path(folder), step))
        bar.close()
        if not rows:
            QtWidgets.QMessageBox.information(self, tr("Stapelauswertung"), tr(f"In {folder} wurde kein 1D-Experiment gefunden."))
            return 0
        while True:  # Datei in Excel offen = gesperrt: die minutenlang berechneten Zeilen nicht wegwerfen
            if out is None:
                f, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Ergebnis speichern",
                                                             str(Path(settings().value("last_dir", "")) / "auswertung.csv"),
                                                             "CSV für Excel (*.csv)")
                if not f:
                    return 0
                out = Path(f if f.lower().endswith(".csv") else f + ".csv")
            try:
                batch.write_csv(rows, out)
                break
            except OSError as e:
                QtWidgets.QMessageBox.warning(self, tr("Stapelauswertung"), tr(f"{out} lässt sich nicht schreiben ({e}).\n"
                                              "Ist die Datei noch in Excel offen? Schließen oder anderen Namen wählen."))
                out = None
        self.statusBar().showMessage(tr(f"{len(rows)} Experimente ausgewertet: {out}"), 8000)
        return len(rows)
