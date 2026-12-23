"""Hauptfenster: Laden, Speichern, Projektexport und Wiederherstellung."""

from __future__ import annotations

import json
from pathlib import Path
from PySide6 import QtCore, QtWidgets

from .i18n import tr
from . import __version__, session
from .app_basis import SESSION, settings


class ProjektMixin:
    """Methoden von ``MainWindow``; der Zustand liegt dort."""

    # ------------------------------------------------------------ Auswertung speichern/laden

    def load_dialog(self) -> None:
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Auswertung öffnen", settings().value("last_dir", ""),
                                                     f"Auswertung (*{SESSION})")
        if f:
            self.load(Path(f))

    def open_example(self) -> None:
        """Mitgelieferte echte Messungen (Herkunft und Lizenzen: ``beispiel/QUELLE.md``, ``LIZENZEN.txt``)."""
        if self.load(Path(__file__).parent / "beispiel" / "Beispiel.aprog", example=True):
            if not self._sources_button:
                # Verweis statt Knopf: ein Knopf macht die Statuszeile und damit das Fenster höher
                self._sources_button = QtWidgets.QLabel(f'<a href="#">{tr("Quellen und Lizenzen")}</a>')
                self._sources_button.setToolTip(tr("Herkunft der Messungen im Beispielprojekt"))
                self._sources_button.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.LinksAccessibleByMouse
                                                             | QtCore.Qt.TextInteractionFlag.LinksAccessibleByKeyboard)
                self._sources_button.linkActivated.connect(lambda _: self._show_sources())
                self.statusBar().addPermanentWidget(self._sources_button)
            self._sources_button.show()
            self.statusBar().showMessage(tr("Beispielprojekt: unabhängige Messungen verschiedener Substanzen. "
                                            "Zum Behalten unter eigenem Namen speichern."), 15000)

    def _show_sources(self) -> None:
        folder = Path(__file__).parent / "beispiel"
        box = QtWidgets.QDialog(self)
        box.setWindowTitle(tr("Quellen und Lizenzen"))
        text = QtWidgets.QPlainTextEdit("\n\n".join((folder / n).read_text(encoding="utf-8")
                                                    for n in ("QUELLE.md", "LIZENZEN.txt")))
        text.setReadOnly(True)
        QtWidgets.QVBoxLayout(box).addWidget(text)
        box.resize(720, 520)
        box.show()

    def load(self, p: Path, *, recovery=False, example=False) -> bool:
        if not self._confirm_changes("Vor dem Öffnen speichern?"):
            return False
        choices = self._reassign(session.external_references(p), "liegt außerhalb der Projektkopie (ältere Version).",
                                 "ohne diese Datei öffnen")
        if choices is None:
            return False
        self._leave_start()
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        if self._vergleich_dialog:  # zeigt die bisherige Sitzung
            self._vergleich_dialog.close()
            self._vergleich_dialog.deleteLater()
            self._vergleich_dialog = None
        if self._blatt_dialog:
            self._blatt_dialog.close()
            self._blatt_dialog.deleteLater()
            self._blatt_dialog = None
        if self._karte_dialog:
            self._karte_dialog.close()
            self._karte_dialog.deleteLater()
            self._karte_dialog = None
        try:
            errors = session.load(self, p, *choices)
        except Exception as e:
            QtWidgets.QMessageBox.warning(self, tr("Auswertung nicht geöffnet"), tr(str(e)))
            return False
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        if self.vergleich:
            self._compare_window().show()
        if self.karte.get("files"):
            self.series_map()
        self.history.rebase()  # Öffnen ist kein Rückgängig-Schritt
        self._clear_backup()
        self.session_path = None if errors or recovery or example else p  # nie in den Beispielordner speichern
        if self._sources_button:
            self._sources_button.hide()
        self._saved = None if recovery else self._state()
        if not (recovery or example):
            self._remember(p)
        title = "Wiederhergestellt – bitte speichern" if recovery else p.name
        self.setWindowTitle(tr(f"Peakwerk {__version__} – {title}"))
        if errors:
            QtWidgets.QMessageBox.warning(self, tr("Nicht alles geladen"), tr("\n".join(errors)))
        return not errors

    def save(self) -> bool:
        if not self.session_path:
            return self.save_as()
        return self._save_to(self.session_path)

    def _save_to(self, path: Path) -> bool:
        if self._backup is not None and path.resolve() == self._backup.resolve():
            QtWidgets.QMessageBox.warning(self, tr("Speichern"), tr("Bitte außerhalb der automatischen Sicherung speichern."))
            return False
        if any(session.temporary(st[k]) for st, k in session._sources(session.to_dict(self, path.parent))):
            answer = self._ask_temp()
            if answer is None:
                return False
            if answer == "copy":
                return self._save_with_data(path)
        try:
            session.save(self, path)
        except (OSError, ValueError, TypeError) as e:
            QtWidgets.QMessageBox.warning(self, tr("Speichern fehlgeschlagen"), tr(str(e)))
            return False
        self.session_path = path
        self.setWindowTitle(tr(f"Peakwerk {__version__} – {path.name}"))
        self._saved = self._state()
        self._clear_backup()
        self.statusBar().showMessage(tr(f"Gespeichert: {self.session_path}"), 5000)
        return True

    def _ask_temp(self) -> str | None:
        box = QtWidgets.QMessageBox(self)
        box.setWindowTitle(tr("Messdateien liegen im Temp-Ordner"))
        box.setText(tr("Einige Messdateien wurden direkt aus einem Archiv geöffnet und verschwinden, wenn es geschlossen "
                       "wird. Dann findet die gespeicherte Auswertung sie nicht mehr.\n\nMessdateien in einen "
                       "Projektordner neben der Auswertung kopieren?"))
        role = QtWidgets.QMessageBox.ButtonRole
        copy_ = box.addButton(tr("Kopieren und speichern"), role.AcceptRole)
        keep = box.addButton(tr("Nur speichern"), role.DestructiveRole)
        box.addButton(tr("Abbrechen"), role.RejectRole)
        box.exec()
        return "copy" if box.clickedButton() is copy_ else "keep" if box.clickedButton() is keep else None

    def _save_with_data(self, path: Path) -> bool:
        """Projektkopie (``session.export_project``) in einen neuen Ordner neben ``path`` und von dort weiterarbeiten."""
        folder, i = path.with_suffix(""), 2
        while folder.exists():
            folder, i = path.with_name(f"{path.stem} {i}"), i + 1
        try:
            target = session.export_project(self, folder)
            target = target.rename(folder / path.name)
        except (OSError, ValueError, TypeError) as e:
            QtWidgets.QMessageBox.warning(self, tr("Speichern fehlgeschlagen"), tr(str(e)))
            return False
        self._saved = self._state()  # steht in der Kopie: beim Laden nicht nachfragen
        ok = self.load(target)
        self.statusBar().showMessage(tr(f"Gespeichert: {target}"), 10000)
        return ok

    def save_as(self) -> bool:
        start = str(self.session_path or Path(settings().value("last_dir", "")) / f"auswertung{SESSION}")
        f, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Auswertung speichern", start, f"Auswertung (*{SESSION})")
        if not f:
            return False
        return self._save_to(Path(f).with_suffix(SESSION))

    def _reassign(self, paths, problem: str, drop: str):
        """Je Pfad fragen: neu zuordnen oder weglassen. ``None`` bei Abbruch, sonst (weglassen, ersetzen)."""
        box = QtWidgets.QMessageBox
        exclude, replace = [], {}
        for p in paths:
            answer = box.question(self, "Quelle prüfen", f"{p}\n{problem}\n\nJa: neu zuordnen · Nein: {drop}",
                                  box.StandardButton.Yes | box.StandardButton.No | box.StandardButton.Cancel)
            if answer == box.StandardButton.Cancel:
                return None
            if answer == box.StandardButton.No:
                exclude.append(p)
                continue
            new = (QtWidgets.QFileDialog.getOpenFileName(self, "Ersatz wählen", str(Path(p).parent))[0] if Path(p).suffix
                   else QtWidgets.QFileDialog.getExistingDirectory(self, "Ersatz-Experiment wählen", str(Path(p).parent)))
            if not new:
                return None
            replace[p] = new
        return exclude, replace

    def export_project(self) -> None:
        name, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Neuer Projektordner – kopiert vollständige Bruker-Experimente", "Projekt")
        if not name:
            return
        count, size, missing = session.project_overview(self)
        box = QtWidgets.QMessageBox
        choices = self._reassign(missing, "wurde nicht gefunden.", "aus der Kopie ausschließen")
        if choices is None:
            return
        exclude, replace = choices
        count += len(replace)
        text = f"{count} Messdateien oder -ordner, zusammen etwa {size / 1e6:.1f} MB, werden kopiert."
        if exclude:
            text += f"\n\nAusgeschlossen ({len(exclude)}):\n" + "\n".join(exclude)
        if box.question(self, "Projekt kopieren", text, box.StandardButton.Ok | box.StandardButton.Cancel) != box.StandardButton.Ok:
            return
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        try:
            target = session.export_project(self, Path(name), exclude, replace)
        except (OSError, ValueError, TypeError) as exc:
            QtWidgets.QMessageBox.warning(self, tr("Projekt konnte nicht kopiert werden"), tr(str(exc)))
        else:
            self.statusBar().showMessage(tr(f"Projektkopie gespeichert: {target}"), 10000)
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()

    def _state(self) -> dict:
        """Inhalt aller Reiter wie in der .aprog-Datei, ohne Ablageort und gewählten Reiter (die ändern nichts)."""
        d = json.loads(json.dumps(session.to_dict(self, Path())))
        for k in ("base", "tab", "current"):
            d.pop(k, None)
        return d

    def changed(self) -> bool:
        """Seit dem letzten Laden oder Speichern etwas geändert, in irgendeinem Reiter?"""
        return self._state() != self._saved

    def _confirm_changes(self, question: str) -> bool:
        if not self.changed():
            return True
        buttons = QtWidgets.QMessageBox.StandardButton
        b = QtWidgets.QMessageBox.question(self, tr("Auswertung speichern?"),
                                          tr(f"Die Auswertung wurde geändert. {question}"),
                                          buttons.Save | buttons.Discard | buttons.Cancel)
        return b == buttons.Discard or (b == buttons.Save and self.save())

    def start_recovery(self, folder: Path, *, offer: bool) -> None:
        """Nur im echten Programm starten. Jedes Fenster besitzt seine eigene Sicherung."""
        self._backup_dir = folder
        self._timer = QtCore.QTimer(self)
        self._timer.timeout.connect(self._autosave)
        if not offer:
            self._timer.start(60_000)
            return
        buttons = QtWidgets.QMessageBox.StandardButton
        for path in sorted(folder.glob("*.aprog"), reverse=True):
            lock = QtCore.QLockFile(str(path) + ".lock")
            lock.setStaleLockTime(0)
            if not lock.tryLock(0):
                continue
            try:
                if not path.exists():
                    continue
                stamp = QtCore.QFileInfo(str(path)).lastModified().toString("dd.MM.yyyy HH:mm")
                answer = QtWidgets.QMessageBox.question(
                    self, tr("Auswertung wiederherstellen"),
                    tr(f"Ungespeicherte Auswertung vom {stamp} wiederherstellen?\n"
                    "Verwerfen löscht diese Sicherung. Abbrechen behält sie für den nächsten Start."),
                    buttons.Yes | buttons.Discard | buttons.Cancel, buttons.Yes)
                if answer == buttons.Cancel:
                    break
                if answer == buttons.Discard:
                    path.unlink(missing_ok=True)
                    continue
                if self.load(path, recovery=True):
                    self._backup, self._backup_lock = path, lock
                    self._backup_state = self._state()
                break
            except OSError as exc:
                QtWidgets.QMessageBox.warning(self, tr("Sicherung"), tr(str(exc)))
            finally:
                if self._backup_lock is not lock:
                    lock.unlock()
        self._timer.start(60_000)

    def _autosave(self) -> None:
        if QtWidgets.QApplication.activeModalWidget() or QtWidgets.QApplication.overrideCursor():
            return
        try:
            state = self._state()
            if state == self._saved:
                self._clear_backup()
                return
            if state == self._backup_state and self._backup.is_file():
                return
            if self._backup is None:
                self._backup_dir.mkdir(parents=True, exist_ok=True)
                stamp = QtCore.QDateTime.currentDateTimeUtc().toString("yyyyMMdd-HHmmss")
                path = self._backup_dir / f"{stamp}-{QtCore.QUuid.createUuid().toString()}.aprog"
                lock = QtCore.QLockFile(str(path) + ".lock")
                lock.setStaleLockTime(0)
                if not lock.tryLock(0):
                    raise OSError(f"Sicherung gesperrt: {path}")
                self._backup, self._backup_lock = path, lock
            session.save(self, self._backup)
            self._backup_state = state
            self.statusBar().showMessage(tr("Lokale Sicherung aktualisiert"), 3000)
        except (OSError, ValueError, TypeError) as exc:
            self.statusBar().showMessage(tr(f"Automatische Sicherung fehlgeschlagen: {exc}"))

    def _clear_backup(self) -> None:
        if self._backup is None:
            return
        try:
            self._backup.unlink(missing_ok=True)
        except OSError as exc:
            self.statusBar().showMessage(tr(f"Sicherung konnte nicht entfernt werden: {exc}"))
        finally:
            self._backup_lock.unlock()
            self._backup = self._backup_lock = self._backup_state = None
