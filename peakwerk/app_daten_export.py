"""Hauptfenster: Datenexport nach JCAMP, Excel und Text."""

from __future__ import annotations

from pathlib import Path
from PySide6 import QtCore, QtWidgets

from .i18n import tr
from . import ui
from .nmr import core
from .nmr.view import NmrView
from .app_basis import settings


class DatenExportMixin:
    """Methoden von ``MainWindow``; der Zustand liegt dort."""

    def export_jcamp(self) -> None:
        v = self.tabs.currentWidget()
        ds = v.ds if isinstance(v, NmrView) else None
        if ds is None:
            QtWidgets.QMessageBox.information(self, tr("JCAMP-DX"), tr("Zuerst ein 1D-NMR-Spektrum auswählen."))
            return
        f, _ = QtWidgets.QFileDialog.getSaveFileName(self, "JCAMP-DX exportieren", settings().value("last_dir", ""),
                                                     "JCAMP-DX (*.jdx *.dx)")
        if not f:
            return
        f = f if f.lower().endswith((".jdx", ".dx")) else f + ".jdx"
        core.write_jcamp(ds.spec, Path(f))
        self.statusBar().showMessage(tr(f"Exportiert: {f}"), 5000)

    # Methode → (Datentyp, x-Einheit, y-Einheit) für JCAMP-DX
    _XY_EXPORT = {"IrView": ("INFRARED SPECTRUM", "1/CM", "ARBITRARY UNITS"),
                  "RamanView": ("RAMAN SPECTRUM", "1/CM", "ARBITRARY UNITS"),
                  "UvView": ("UV/VIS SPECTRUM", "NANOMETERS", "ABSORBANCE"),
                  "XrdView": ("X-RAY DIFFRACTION", "2THETA (DEGREES)", "COUNTS")}

    def _export_source(self, v):
        """(Quellpfad, Formatliste) der aktiven Ansicht oder None. Format = (Filtertext, Endung, Schreibfunktion(Pfad))."""
        from . import exporters as ex  # erst beim Export laden

        name = type(v).__name__
        if name in self._XY_EXPORT:
            if getattr(v, "path", None) is None:
                return None
            if name == "IrView":  # shortcut: IR-View hat keine x/y-Attribute; _load() liefert normierte Absorbanz, keine Messwerte – bei Bedarf Rohwerte in IrView halten
                d = v._load()
                if d is None:
                    return None
                x, y = d[0], d[1]
            else:
                x, y = (v.tt, v.y) if name == "XrdView" else (v.x, v.y)
            dt, xu, yu = self._XY_EXPORT[name]
            return v.path, [("JCAMP-DX (*.jdx *.dx)", ".jdx",
                             lambda p: ex.write_jcamp_xy(p, x, y, v.path.stem, dt, xu, yu))]
        if name == "MsView":
            if getattr(v, "path", None) is None or getattr(v, "x", None) is None:
                return None
            return v.path, [
                ("JCAMP-DX Peaktabelle (*.jdx *.dx)", ".jdx", lambda p: ex.write_jcamp_ms(p, v.x, v.y, v.path.stem)),
                ("mzML (*.mzML)", ".mzML", lambda p: ex.write_mzml(p, v.x, v.y, v.path.stem))]
        if name == "NmrView":
            ds = v.ds
            if ds is None:
                return None
            return ds.spec.path, [
                ("JCAMP-DX (*.jdx *.dx)", ".jdx", lambda p: core.write_jcamp(ds.spec, p)),
                ("nmrML (*.nmrML)", ".nmrML", lambda p: ex.write_nmrml(p, ds.spec))]
        return None

    def export_excel(self) -> None:
        """Menü „Tabellen und Kurven als Excel …“: was der aktive Reiter zeigt, als .xlsx."""
        v = self.tabs.currentWidget()
        sheets = ui.tab_sheets(v)
        if not sheets:
            QtWidgets.QMessageBox.information(self, tr("Exportieren"), tr("Diese Ansicht hat noch keine Tabellen oder Kurven."))
            return
        ui.save_xlsx(self, sheets, f"{self.tabs.tabText(self.tabs.currentIndex())}.xlsx".replace("/", "-"))

    def export_as(self) -> None:
        """Menü „Exportieren als …“: Daten der aktiven Methode als JCAMP-DX/nmrML/mzML schreiben (nie in den Messdatenordner)."""
        v = self.tabs.currentWidget()
        src = self._export_source(v)
        if src is None:
            QtWidgets.QMessageBox.information(self, tr("Exportieren"), tr("Für diese Ansicht gibt es keinen Austauschformat-Export "
                                              "oder es ist noch nichts geladen."))
            return
        path, formats = src
        start = settings().value("export_dir", "") or QtCore.QStandardPaths.writableLocation(
            QtCore.QStandardPaths.StandardLocation.DocumentsLocation)
        f, chosen = QtWidgets.QFileDialog.getSaveFileName(self, "Exportieren als", start, ";;".join(t for t, _, _ in formats))
        if not f:
            return
        fmt = next((x for x in formats if x[0] == chosen), None) or next(
            (x for x in formats if Path(f).suffix.lower() == x[1].lower()), formats[0])
        out = Path(f)
        if out.suffix.lower() not in (".jdx", ".dx", ".nmrml", ".mzml"):
            out = out.with_name(out.name + fmt[1])
        src_dir = Path(path).resolve()
        src_dir = src_dir if src_dir.is_dir() else src_dir.parent
        if out.resolve().parent == src_dir or src_dir in out.resolve().parents:
            QtWidgets.QMessageBox.warning(self, tr("Exportieren"), tr("Nicht in den Messdatenordner schreiben – bitte anderen Ordner wählen."))
            return
        try:
            fmt[2](out)
        except (OSError, ValueError) as e:
            QtWidgets.QMessageBox.warning(self, tr("Exportieren"), f"{out.name}: {tr(str(e))}")
            return
        settings().setValue("export_dir", str(out.parent))
        self.statusBar().showMessage(tr(f"Exportiert: {out}"), 5000)
