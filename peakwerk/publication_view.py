"""Vorschau und Auswahl für das Publikationspaket."""

from .i18n import tr
from pathlib import Path

from PySide6 import QtCore as C, QtWidgets as W

from . import publication, publication_export


class PublicationDialog(W.QDialog):
    def __init__(self, window):
        super().__init__(window, windowTitle="Publikation und Supporting Information")
        self.resize(990, 720)
        self.window = window
        self.sections = publication.collect(window)
        saved = window.publication
        layout = W.QVBoxLayout(self)
        top = W.QHBoxLayout()
        self.title = W.QLineEdit(str(saved.get("title", window.sample_name())))
        self.language = W.QComboBox()
        self.language.addItems(["English", "Deutsch"])
        self.language.setCurrentText(str(saved.get("language", "English")))
        self.profile = W.QComboBox()
        self.profile.addItems(["ACS", "RSC", "Wiley"])
        self.profile.setCurrentText(str(saved.get("profile", "ACS")))
        for label, field in (("Titel", self.title), ("Sprache", self.language), ("Stilvorlage", self.profile)):
            top.addWidget(W.QLabel(label))
            top.addWidget(field, int(field is self.title))
        layout.addLayout(top)
        layout.addWidget(W.QLabel("Nur Daten derselben Probe auswählen. Freitext und Messbeschriftungen bleiben in der Originalsprache."))
        split = W.QSplitter()
        self.listing = W.QListWidget()
        self.listing.setAccessibleName("Messungen für den Export")
        for s in self.sections:
            item = W.QListWidgetItem(f"{s.label}   ·   {s.source}", self.listing)
            item.setCheckState(C.Qt.CheckState.Checked)
            item.setToolTip(tr(s.warning or s.text or s.label))
        split.addWidget(self.listing)
        panel = W.QWidget()
        right = W.QVBoxLayout(panel)
        right.setContentsMargins(10, 0, 0, 0)
        right.addWidget(W.QLabel("Durchführung"))
        self.procedure = W.QPlainTextEdit(placeholderText="Eigene Versuchsbeschreibung in der gewünschten Sprache eingeben …")
        self.procedure.setPlainText(str(saved.get("procedure", "")))
        right.addWidget(self.procedure, 1)
        right.addWidget(W.QLabel("Vorschau des Experimentalteils"))
        self.preview = W.QPlainTextEdit(readOnly=True)
        right.addWidget(self.preview, 2)
        split.addWidget(panel)
        split.setSizes([305, 650])
        layout.addWidget(split, 4)
        layout.addWidget(W.QLabel("Prüfhinweise · werden nicht veröffentlicht"))
        self.warnings = W.QPlainTextEdit(readOnly=True)
        layout.addWidget(self.warnings, 1)
        layout.addWidget(W.QLabel("Die Stilvorlagen sind an Zeitschriften angelehnt. Vor Einreichung die Autorenvorgaben prüfen."))
        footer = W.QDialogButtonBox(W.QDialogButtonBox.StandardButton.Close)
        footer.button(W.QDialogButtonBox.StandardButton.Close).setText(tr("Schließen"))
        footer.rejected.connect(self.reject)
        self.copy = footer.addButton("Text kopieren", W.QDialogButtonBox.ButtonRole.ActionRole)
        self.copy.clicked.connect(lambda: W.QApplication.clipboard().setText(self.preview.toPlainText()))
        self.write = footer.addButton("Word, PDF und LaTeX exportieren …", W.QDialogButtonBox.ButtonRole.ActionRole)
        self.write.clicked.connect(self.choose_folder)
        layout.addWidget(footer)
        self.listing.itemChanged.connect(self.refresh)
        for signal in (self.procedure.textChanged, self.title.textChanged, self.language.currentTextChanged,
                       self.profile.currentTextChanged):
            signal.connect(self.settings_changed)
        self.refresh()

    def settings_changed(self):
        self.window.publication = dict(title=self.title.text(), procedure=self.procedure.toPlainText(),
                                       language=self.language.currentText(), profile=self.profile.currentText())
        self.refresh()

    def refresh(self):
        selected = [s for i, s in enumerate(self.sections)
                    if self.listing.item(i).checkState() == C.Qt.CheckState.Checked]
        procedure = self.procedure.toPlainText()
        self.content = publication.contents(selected, self.title.text(), procedure,
                                            self.language.currentText(), self.profile.currentText())
        title, front, figures = self.content
        notes = publication.check(self.window, selected, procedure)
        if not title:
            notes.insert(0, "Titel fehlt.")
        if not front and not figures:
            notes.insert(0, "Keine exportierbaren Daten ausgewählt.")
        self.warnings.setPlainText("\n".join(notes) or "Keine Lücken in der Grundprüfung.")
        self.preview.setPlainText("\n\n".join(body for _, body in front))
        self.write.setEnabled(bool(title and (front or figures)))
        self.copy.setEnabled(bool(front))

    def choose_folder(self):
        target, _ = W.QFileDialog.getSaveFileName(self, "Neuer Ordner für alle Publikationsdateien", "Supporting-Information")
        if not target:
            return
        W.QApplication.setOverrideCursor(C.Qt.CursorShape.WaitCursor)
        try:
            folder = publication_export.export(Path(target), self.content, self.language.currentText())
        except (OSError, ValueError, RuntimeError) as exc:
            W.QMessageBox.warning(self, tr("Export fehlgeschlagen"), tr(str(exc)))
            return
        finally:
            W.QApplication.restoreOverrideCursor()
        W.QMessageBox.information(self, tr("Publikationspaket gespeichert"), tr(str(folder)))
