"""Dialog und gemeinsames Zeichnen des Berichtskopfs in PDF-Berichten."""
from PySide6 import QtCore as C, QtGui as G, QtWidgets as W
from . import reporthead as r
from .i18n import tr


class ReportHeadDialog(W.QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle(tr("Berichtskopf …"))
        layout = W.QVBoxLayout(self)
        form = W.QFormLayout()
        layout.addLayout(form)
        self.names = W.QComboBox()
        self.names.setEditable(True)
        form.addRow(tr("Vorlage"), self.names)
        self.fields = {}
        for key, label in (("organisation", "Organisation"), ("group", "Gruppe"), ("address", "Adresse"),
                           ("operator", "Bearbeiter"), ("project", "Projekt"), ("logo_path", "Logo"),
                           ("footer_text", "Fußzeile"), ("show_date", "Datum anzeigen"),
                           ("show_page_numbers", "Seitenzahlen anzeigen")):
            if key.startswith("show_"):
                widget = W.QCheckBox()
                widget.toggled.connect(self.update_preview)
            elif key == "address":
                widget = W.QPlainTextEdit()
                widget.setMaximumHeight(80)
                widget.textChanged.connect(self.update_preview)
            else:
                widget = W.QLineEdit()
                widget.textChanged.connect(self.update_preview)
            self.fields[key] = widget
            if key == "logo_path":
                row = W.QHBoxLayout()
                row.addWidget(widget)
                button = W.QPushButton(tr("Logo wählen …"))
                button.clicked.connect(self.choose_logo)
                row.addWidget(button)
                form.addRow(tr(label), row)
            else:
                form.addRow(tr(label), widget)
        self.preview = W.QPlainTextEdit()
        self.preview.setReadOnly(True)
        layout.addWidget(W.QLabel(tr("Vorschau")))
        layout.addWidget(self.preview)
        self.status = W.QLabel()
        layout.addWidget(self.status)
        buttons = W.QHBoxLayout()
        for label, fn in (("Speichern", self.save), ("Löschen", self.delete), ("Aktivieren", self.activate),
                          ("Deaktivieren", self.deactivate), ("Schließen", self.accept)):
            button = W.QPushButton(tr(label))
            button.clicked.connect(fn)
            buttons.addWidget(button)
        layout.addLayout(buttons)
        self.names.currentIndexChanged.connect(self.load)
        self.refresh(r.active_name())
        self.resize(620, 560)

    def refresh(self, name):
        self.names.blockSignals(True)
        self.names.clear()
        self.names.addItems(r.load_all())
        if name:
            self.names.setCurrentText(name)
        self.names.blockSignals(False)
        self.status.setText(tr("Aktive Vorlage") + ": " + (r.active_name() or "—"))
        self.load()

    def load(self):
        head = r.load_all().get(self.names.currentText(), r.ReportHead())
        for key, widget in self.fields.items():
            value = getattr(head, key)
            if isinstance(widget, W.QCheckBox):
                widget.setChecked(value)
            elif isinstance(widget, W.QPlainTextEdit):
                widget.setPlainText(value)
            else:
                widget.setText(value or "")
        self.update_preview()

    def head(self):
        return r.ReportHead(**{key: widget.isChecked() if isinstance(widget, W.QCheckBox)
                              else widget.toPlainText() if isinstance(widget, W.QPlainTextEdit)
                              else widget.text() for key, widget in self.fields.items()})

    def update_preview(self):
        if not hasattr(self, "preview"):
            return
        head = self.head()
        _, warning = r.logo(head)
        self.preview.setPlainText("\n".join([*r.lines(head), r.footer(head, 1, 1), warning]).strip())

    def choose_logo(self):
        path, _ = W.QFileDialog.getOpenFileName(self, tr("Logo wählen …"), "", "PNG/JPG (*.png *.jpg *.jpeg)")
        if path:
            self.fields["logo_path"].setText(path)

    def save(self):
        name = self.names.currentText().strip()
        if name:
            try:
                r.save(name, self.head())
            except OSError as exc:
                W.QMessageBox.warning(self, tr("Berichtskopf …"), str(exc))
                return False
            self.refresh(name)
            return True
        return False

    def delete(self):
        try:
            r.delete(self.names.currentText())
        except OSError as exc:
            W.QMessageBox.warning(self, tr("Berichtskopf …"), str(exc))
            return
        self.refresh(r.active_name())

    def activate(self):
        if self.save():
            self.switch_active(self.names.currentText())

    def deactivate(self):
        self.switch_active(None)

    def switch_active(self, name):
        try:
            r.set_active(name)
        except OSError as exc:
            W.QMessageBox.warning(self, tr("Berichtskopf …"), str(exc))
            return
        self.refresh(r.active_name())


class PdfHead:
    def __init__(self, head, width, height):
        self.head = head
        self.width = width
        self.height = height
        self.header = self.document("\n".join(r.lines(head)))
        self.image, _ = r.logo(head)
        self.logo_image = G.QImage.fromData(self.image.data) if self.image else G.QImage()
        self.logo_image = self.logo_image.scaled(int(width), 147, C.Qt.AspectRatioMode.KeepAspectRatio,
                                                C.Qt.TransformationMode.SmoothTransformation) if self.image else self.logo_image
        self.top = int(self.header.size().height() + 10) if r.lines(head) else 0
        if self.image:
            self.top += self.logo_image.height() + 6
        self.bottom = int(self.document(r.footer(head, 999, 999)).size().height() + 10) if r.footer(head, 1, 1) else 0
        # shortcut: sehr lange Köpfe werden begrenzt, bei Bedarf mehrseitige Kopfgestaltung nachrüsten
        self.top = min(self.top, height // 3)
        self.bottom = min(self.bottom, height // 4)

    def document(self, text):
        doc = G.QTextDocument()
        font = G.QFont("Arial")
        font.setPixelSize(18)
        doc.setDefaultFont(font)
        doc.setDefaultStyleSheet("body {color: black}")
        doc.setPlainText(text)
        doc.setTextWidth(self.width)
        return doc

    def draw(self, painter, page, pages):
        if self.top:
            painter.save()
            painter.setClipRect(C.QRectF(0, 0, self.width, self.top))
            if self.image:
                painter.drawImage(0, 0, self.logo_image)
                painter.translate(0, self.logo_image.height() + 6)
            self.header.drawContents(painter)
            painter.restore()
        if self.bottom:
            painter.save()
            painter.translate(0, self.height - self.bottom)
            self.document(r.footer(self.head, page, pages)).drawContents(painter, C.QRectF(0, 0, self.width, self.bottom))
            painter.restore()
