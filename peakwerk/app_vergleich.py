"""Hauptfenster: Vergleich von Messungen und Proben."""

from __future__ import annotations

from pathlib import Path
from PySide6 import QtWidgets

from .i18n import tr
from . import i18n
from .app_basis import settings


class VergleichMixin:
    """Methoden von ``MainWindow``; der Zustand liegt dort."""

    # ------------------------------------------------------------ Proben vergleichen

    def _comparable(self, paths: list[Path]) -> dict[str, list[Path]]:
        from . import vergleich_view

        groups: dict[str, list[Path]] = {}
        for p in (p.resolve() for p in paths):
            if m := vergleich_view.classify(self, p):
                groups.setdefault(m, []).append(p)
        return groups

    def _ask_compare(self, groups: dict[str, list[Path]]) -> str | None:
        from .vergleich import METHODS

        box = QtWidgets.QMessageBox(self)
        box.setWindowTitle(tr("Mehrere Proben"))
        found = ", ".join(f"{tr(METHODS[m])} ({len(ps)})" for m, ps in groups.items())
        box.setText(tr("Mehrere Dateien derselben Methode: {a}. Vergleichen oder einzeln öffnen?").format(a=found))
        role = QtWidgets.QMessageBox.ButtonRole
        compare = box.addButton(tr("Vergleichen"), role.AcceptRole)
        single = box.addButton(tr("Einzeln öffnen"), role.ActionRole)
        box.addButton(tr("Abbrechen"), role.RejectRole)
        box.setDefaultButton(compare)
        box.exec()
        return "compare" if box.clickedButton() is compare else "single" if box.clickedButton() is single else None

    def _compare_window(self):
        if self._vergleich_dialog is None:
            from .vergleich_view import CompareDialog

            self._vergleich_dialog = CompareDialog(self)
            self._undo_keys(self._vergleich_dialog, "vergleich")
        return self._vergleich_dialog

    def series_map(self) -> None:
        if self._karte_dialog is None:
            from .karte_view import MapDialog

            self._karte_dialog = MapDialog(self)
            i18n.translate_tree(self._karte_dialog)
            self._undo_keys(self._karte_dialog, "karte")
        self._karte_dialog.show()
        self._karte_dialog.raise_()

    def compare(self, method: str, paths: list[Path], only: list[str] | None = None) -> None:
        dlg = self._compare_window()
        dlg.add(method, paths, only)
        for p in paths:
            self._remember(p)
        self._temp_note(paths)
        dlg.show()
        dlg.raise_()

    def compare_samples(self) -> None:
        """Menü: vorhandenen Vergleich zeigen, sonst Dateien wählen."""
        if not self.vergleich:
            files, _ = QtWidgets.QFileDialog.getOpenFileNames(self, tr("Proben vergleichen"),
                                                              settings().value("last_dir", ""))
            if not files:
                return
            groups = self._comparable([Path(f) for f in files])
            if not groups:
                QtWidgets.QMessageBox.information(self, tr("Proben vergleichen"),
                                                  tr("Keine vergleichbare Datei sicher erkannt."))
                return
            for method, ps in groups.items():
                self.compare(method, ps)
            return
        dlg = self._compare_window()
        dlg.show()
        dlg.raise_()

    def nanoparticle_sheet(self) -> None:
        if self._blatt_dialog is None:
            from .blatt_view import SheetDialog

            self._blatt_dialog = SheetDialog(self)
            i18n.translate_tree(self._blatt_dialog)
            self._undo_keys(self._blatt_dialog, "blatt")
        self._blatt_dialog.show()
        self._blatt_dialog.raise_()
