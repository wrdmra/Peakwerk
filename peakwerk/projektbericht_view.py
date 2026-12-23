"""Auswahldialog und Erstellen des Projektberichts (Roadmap Y7)."""
from __future__ import annotations

import tempfile
from pathlib import Path

import pyqtgraph as pg
from PySide6 import QtCore, QtWidgets as W

from . import abbildung, abbildung_view, projektbericht, series, uebersicht, ui
from .i18n import tr

KEY = QtCore.Qt.ItemDataRole.UserRole


def _listing(layout, title: str, entries: list[tuple[str, str]], checked) -> W.QListWidget:
    """Liste mit Haken; ``entries``: (Schlüssel, Beschriftung)."""
    column = W.QVBoxLayout()
    label = W.QLabel(title)
    listing = W.QListWidget()
    label.setBuddy(listing)
    listing.setAccessibleName(title)
    for key, text in entries:
        item = W.QListWidgetItem(text, listing)
        item.setData(KEY, key)
        item.setCheckState(QtCore.Qt.CheckState.Checked if key in checked else QtCore.Qt.CheckState.Unchecked)
    column.addWidget(label)
    column.addWidget(listing, 1)
    buttons = W.QHBoxLayout()
    for text, state in (("Alle", QtCore.Qt.CheckState.Checked), ("Keine", QtCore.Qt.CheckState.Unchecked)):
        buttons.addWidget(ui.button(tr(text), lambda _=False, s=state: [
            listing.item(i).setCheckState(s) for i in range(listing.count())]))
    buttons.addStretch()
    column.addLayout(buttons)
    layout.addLayout(column, 1)
    return listing


def checked(listing) -> list[str]:
    return [listing.item(i).data(KEY) for i in range(listing.count())
            if listing.item(i).checkState() == QtCore.Qt.CheckState.Checked]


class ReportDialog(W.QDialog):
    def __init__(self, parent, ser: dict, keys: list[str], order: list[str], picked: list[str]) -> None:
        """``keys``: Spalten der Übersicht; ``order``: Proben wie angezeigt; ``picked``: davon vorausgewählt."""
        super().__init__(parent, windowTitle=tr("Projektbericht (Word)"))
        self.ser = ser
        self.resize(900, 560)
        lay = W.QVBoxLayout(self)
        lists = W.QHBoxLayout()
        names = [n for n, _ in uebersicht.probes(ser)]
        order = order + [n for n in names if n not in order]  # weggefilterte bleiben wählbar
        self.probes = _listing(lists, tr("Proben"), [(n, n) for n in order], set(picked))
        cols = uebersicht.columns(ser)
        self.columns = _listing(lists, tr("Spalten der Tabelle"), [(k, tr(v)) for k, v in cols], set(keys))
        have = [m for m in series.METHODS if m not in projektbericht.NO_CURVE
                and any(s["files"].get(m) for s in ser["samples"])]
        self.methods = _listing(lists, tr("Abbildungen je Methode"), [(m, tr(series.LABELS[m])) for m in have],
                                set(have))
        lay.addLayout(lists, 1)
        row = W.QFormLayout()
        self.style = W.QComboBox()
        self.style.addItem(tr("zuletzt benutzt"), "")
        for name, data in abbildung_view.stile().items():
            self.style.addItem(name, data)
        row.addRow(tr("Abbildungsstil"), self.style)
        lay.addLayout(row)
        self.appendix = W.QCheckBox(tr("Anhang mit Herkunft der Zahlen und Einstellungen"), checked=True)
        self.paths = W.QCheckBox(tr("Ordnerpfade der Dateien mitschreiben (enthalten oft den Benutzernamen)"))
        lay.addWidget(self.appendix)
        lay.addWidget(self.paths)
        buttons = W.QDialogButtonBox(W.QDialogButtonBox.StandardButton.Cancel)
        buttons.addButton(tr("Bericht speichern …"), W.QDialogButtonBox.ButtonRole.AcceptRole).setDefault(True)
        buttons.accepted.connect(self.choose_file)
        buttons.rejected.connect(self.reject)
        lay.addWidget(buttons)

    def stil(self) -> abbildung.Stil:
        data = self.style.currentData() or ui.settings().value("abbildung/letzter", "")
        return abbildung_view.stil_aus(data) or abbildung.Stil()

    def choose_file(self) -> None:
        if not checked(self.probes):
            W.QMessageBox.information(self, self.windowTitle(), tr("Mindestens eine Probe wählen."))
            return
        start = ui.settings().value("export_dir", "") or ui.settings().value("last_dir", "")
        name = tr("Projektbericht") + ".docx"
        path, _ = W.QFileDialog.getSaveFileName(self, tr("Bericht speichern"),
                                                str(Path(start) / name) if start else name, "Word (*.docx)")
        if not path:
            return
        if not path.lower().endswith(".docx"):
            path += ".docx"
            # der Speicherdialog hat nach diesem Namen nicht gefragt
            if Path(path).exists() and W.QMessageBox.question(
                    self, self.windowTitle(), tr(f"{Path(path).name} ersetzen?")) != W.QMessageBox.StandardButton.Yes:
                return
        if self.create(Path(path)):
            self.accept()

    def create(self, path: Path) -> bool:
        """Abbildungen zeichnen und schreiben; False bei Abbruch oder Fehler (dann bleibt ``path``, wie es war)."""
        names, methods = checked(self.probes), checked(self.methods)
        jobs = projektbericht.figure_jobs(self.ser, names, methods)
        progress = W.QProgressDialog(tr("Bericht wird erstellt …"), tr("Abbrechen"), 0, len(jobs) + 1, self)
        progress.setWindowModality(QtCore.Qt.WindowModality.WindowModal)
        progress.setMinimumDuration(1000)
        stil = self.stil()
        plot = pg.PlotWidget()
        plot.setBackground("w")
        try:
            with tempfile.TemporaryDirectory() as tmp:
                figures = {}
                # shortcut: im Oberflächen-Thread, Abbrechen greift zwischen zwei Abbildungen; eigener Faden fürs
                # Lesen erst, wenn eine einzelne Messung spürbar blockiert
                for i, (s, m) in enumerate(jobs):
                    progress.setLabelText(f"{s['name']} · {tr(series.LABELS[m])}")
                    progress.setValue(i)
                    W.QApplication.processEvents()
                    if progress.wasCanceled():
                        return False
                    png = Path(tmp) / f"abbildung{i + 1}.png"
                    try:
                        png.write_bytes(projektbericht.figure(
                            plot, stil, m, s["files"][m], series.template_for(self.ser, s)[m],
                            s.get("results", {}).get(m)))
                        figures[s["name"], m] = (png, stil.breite, stil.hoehe)
                    except (Exception, SystemExit) as e:  # defekte Messung: der Bericht nennt sie
                        figures[s["name"], m] = ("Datei nicht gefunden" if not Path(s["files"][m]).exists()
                                                 else str(e) or type(e).__name__)
                progress.setValue(len(jobs))
                W.QApplication.processEvents()
                if progress.wasCanceled():
                    return False
                projektbericht.save(path, projektbericht.content(
                    self.ser, names, checked(self.columns), figures, self.appendix.isChecked(), self.paths.isChecked()))
        except PermissionError:
            W.QMessageBox.warning(self, self.windowTitle(), tr(
                f"{path.name} konnte nicht ersetzt werden. Ist die Datei in Word geöffnet oder schreibgeschützt? "
                "Die bisherige Datei ist unverändert."))
            return False
        except (OSError, ValueError) as e:
            W.QMessageBox.warning(self, self.windowTitle(), tr(f"Nicht gespeichert: {e}"))
            return False
        finally:
            progress.close()
            progress.deleteLater()
            plot.deleteLater()
        ui.settings().setValue("export_dir", str(path.parent))
        return True
