"""Hauptfenster: Abbildungs- und PDF-Export."""

from __future__ import annotations

from pathlib import Path
from PySide6 import QtWidgets

from .i18n import tr
from .ir.view import IrView
from .ms.view import MsView
from .uv.view import UvView
from .chrom.view import ChromView
from .thermal.view import ThermalView
from .xrd.view import XrdView
from .pl.view import PlView
from .cv.view import CvView
from .decay.view import DecayView
from .epr.view import EprView
from .raman.view import RamanView
from .cd.view import CdView
from .cif.view import CifView
from .dls.view import DlsView
from .mol.view import MolView
from .nmr.view import NmrView
from .app_basis import settings


class ExportMixin:
    """Methoden von ``MainWindow``; der Zustand liegt dort."""

    # ------------------------------------------------------------ Bild

    def export_image(self) -> None:
        v = self.tabs.currentWidget()
        if isinstance(v, MolView):
            return self._export_molecule(v)
        if not hasattr(v, "plot"):
            QtWidgets.QMessageBox.information(self, tr("Exportieren"), tr("Diese Ansicht hat kein Spektrum."))
            return
        if not isinstance(v, CifView):
            from .abbildung_view import exportieren

            if isinstance(v, NmrView) and v.center.currentIndex() == 1:
                item = v.panel2d.center.ci
            else:
                item = v.plot.getPlotItem()
            f = exportieren(self, item, self.tabs.tabText(self.tabs.currentIndex()))
        else:  # Kristall: wie auf dem Bildschirm, mit Namen und Legende
            f, selected = QtWidgets.QFileDialog.getSaveFileName(self, "Kristallbild exportieren", settings().value("last_dir", ""),
                                                                "PNG (*.png);;SVG (*.svg);;PDF (*.pdf)")
            if not f:
                return
            if not f.lower().endswith((".png", ".svg", ".pdf")):
                f += ".pdf" if selected.startswith("PDF") else ".svg" if selected.startswith("SVG") else ".png"
                if Path(f).exists() and QtWidgets.QMessageBox.question(self, tr("Ersetzen"), tr(f"{f} ersetzen?")) != QtWidgets.QMessageBox.StandardButton.Yes:
                    return
            try:
                v.plot.export(f, int(v.png_scale.currentText()[0]), v.transparent.isChecked())
            except (OSError, ValueError) as exc:
                QtWidgets.QMessageBox.warning(self, tr("Kristallbild"), tr(str(exc)))
                return
        if not f:
            return
        self.statusBar().showMessage(tr(f"Exportiert: {f}"), 5000)

    def _export_molecule(self, v: MolView) -> None:
        if v.molecule is None:
            QtWidgets.QMessageBox.information(self, tr("Exportieren"), tr("Zuerst ein Molekül anzeigen."))
            return
        f, selected = QtWidgets.QFileDialog.getSaveFileName(self, tr("Strukturbild exportieren"), settings().value("last_dir", ""),
                                                            "PNG (*.png);;SVG (*.svg)")
        if not f:
            return
        if not f.lower().endswith((".png", ".svg")):
            f += ".svg" if selected.startswith("SVG") else ".png"
        if not v.save_image(Path(f)):
            QtWidgets.QMessageBox.warning(self, tr("Exportieren"), tr("Speichern fehlgeschlagen: {0}").replace("{0}", f))
            return
        self.statusBar().showMessage(tr(f"Exportiert: {f}"), 5000)

    def reporthead_dialog(self):
        from .reporthead_view import ReportHeadDialog
        ReportHeadDialog(self).exec()

    def export_pdf(self) -> None:
        v = self.tabs.currentWidget()
        if not ((isinstance(v, NmrView) and v.ds) or (isinstance(v, IrView) and v.path)
                or (isinstance(v, MsView) and (v.path or v.formula.text().strip())) or (isinstance(v, (UvView, ChromView, ThermalView, XrdView, PlView, CvView, DecayView, EprView, RamanView, CdView, CifView, DlsView)) and v.path)):
            QtWidgets.QMessageBox.information(self, tr("Bericht"), tr("Zuerst ein 1D-NMR-, IR-, UV/Vis- oder Massenspektrum, Chromatogramm, TGA/DSC, Diffraktogramm, CV, eine Abklingkurve, ein EPR-, Raman-, CD-Spektrum, eine CIF oder DLS-Messung auswählen "
                                              "(MS: oder eine Formel eintragen)."))
            return
        f, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Bericht als PDF", settings().value("last_dir", ""),
                                                     "PDF (*.pdf)")
        if not f:
            return
        f = f if f.lower().endswith(".pdf") else f + ".pdf"
        v.write_pdf(Path(f))
        self.statusBar().showMessage(tr(f"Bericht gespeichert: {f}"), 5000)
