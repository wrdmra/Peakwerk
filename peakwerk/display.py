"""Anzeigeeinstellungen je Analysemethode: dauerhaft gespeichert (QSettings), im Menü „Anzeige …“ änderbar."""
import pyqtgraph as pg
from PySide6 import QtGui, QtWidgets

from . import ui

# Für alle Methoden: (Schlüssel, Beschriftung, Vorgabe). Farbe: str "#rrggbb", Zahl: float, Schalter: bool
COMMON = (("line", "Farbe der Messkurve", "#1254b1"), ("width", "Linienbreite", 1.3),
          ("grid", "Gitterlinien", False), ("labels", "Werte und Beschriftungen im Diagramm", True))
EXTRA = {
    "nmr": (("peaks", "Peakwerte oben", True), ("mults", "Multipletts (δ, Typ) über den Signalen", True),
            ("groups", "Gruppennamen auch im ganzen Spektrum", True),
            ("int_values", "Integralklammern mit Werten", True), ("int_curves", "Integralkurven über den Signalen", True),
            ("peak_color", "Farbe der Peakwerte", "#9f2f2d"), ("int_color", "Farbe der Integrale", "#346538")),
}
NAMES = {"nmr": "NMR", "ir": "IR", "ms": "MS", "uv": "UV/Vis", "chrom": "Chromatografie", "thermal": "TGA/DSC",
         "xrd": "PXRD", "pl": "PL", "cv": "CV", "decay": "Abklingkurven", "epr": "EPR", "raman": "Raman",
         "cd": "CD", "dls": "DLS"}


def options(method: str) -> tuple:
    return COMMON + EXTRA.get(method, ())


def get(method: str) -> dict:
    """Gespeicherte Werte mit Vorgaben; ungültige Einträge (z. B. von Hand geändert) fallen auf die Vorgabe zurück."""
    s = ui.settings()
    out = {}
    for key, _label, default in options(method):
        value = s.value(f"anzeige/{method}/{key}", default, type(default))
        if isinstance(default, str) and not QtGui.QColor(value).isValid():
            value = default
        if isinstance(default, float) and not 0.3 <= value <= 6:
            value = default
        out[key] = value
    return out


def save(method: str, values: dict) -> None:
    s = ui.settings()
    for key, _label, _default in options(method):
        s.setValue(f"anzeige/{method}/{key}", values[key])


def method_of(view) -> str:
    """Methodenkürzel aus dem Modul der Ansicht, z. B. peakwerk.ir.view → ir."""
    return type(view).__module__.split(".")[1]


def apply(view) -> None:
    """Allgemeine Einstellungen auf eine Ansicht anwenden. Die Ansicht kann ``apply_display`` für Eigenes haben."""
    values = get(method_of(view))
    curve = getattr(view, "cycle_curve", None) or getattr(view, "curve", None)  # CV: der gewählte Zyklus
    if isinstance(curve, pg.PlotDataItem):
        pen = pg.mkPen(values["line"], width=values["width"])
        if curve.opts.get("pen") is None:  # nur Punkte (Abklingkurven): Punktfarbe statt Linie
            curve.setSymbolBrush(values["line"])
        else:
            curve.setPen(pen)
    plot = getattr(view, "plot", None)
    if isinstance(plot, pg.PlotWidget):
        plot.showGrid(x=values["grid"], y=values["grid"], alpha=0.25)
        _labels(plot, values["labels"])
    if hasattr(view, "apply_display"):
        view.apply_display(values)


def _labels(plot: pg.PlotWidget, show: bool) -> None:
    """Texte im Diagramm ein- oder ausblenden, auch solche, die später beim Neuzeichnen hinzukommen.
    shortcut: Führungslinien zu den Werten bleiben stehen, sie sind keine TextItems; bei Bedarf je Ansicht."""
    item = plot.getPlotItem()
    item.display_labels = show
    for owner in (plot, item):  # PlotWidget bindet addItem beim Erzeugen fest: beide Wege abfangen
        if "_display_add" not in owner.__dict__:
            owner._display_add = owner.addItem

            def add(it, *args, _orig=owner._display_add, **kwargs):
                if isinstance(it, pg.TextItem) and not item.display_labels:
                    it.setVisible(False)
                return _orig(it, *args, **kwargs)

            owner.addItem = add
    for it in item.items:
        if isinstance(it, pg.TextItem):
            it.setVisible(show)


class DisplayDialog(QtWidgets.QDialog):
    """Einstellungen einer Methode; Übernehmen speichert sie dauerhaft und zeichnet neu."""

    def __init__(self, method: str, parent=None) -> None:
        super().__init__(parent)
        self.method = method
        self.setWindowTitle(f"Anzeige – {NAMES.get(method, method)}")
        self.fields = {}
        form = QtWidgets.QFormLayout(self)
        form.addRow(ui.muted("Gilt für alle Spektren dieser Methode und bleibt nach dem Neustart erhalten."))
        for key, label, default in options(method):
            if isinstance(default, bool):
                field = QtWidgets.QCheckBox(label)
                form.addRow(field)
            elif isinstance(default, float):
                field = QtWidgets.QDoubleSpinBox(minimum=0.3, maximum=6, singleStep=0.1, decimals=1, suffix=" px")
                form.addRow(label, field)
            else:
                field = QtWidgets.QPushButton()
                field.clicked.connect(lambda _=False, f=field: self._pick(f))
                form.addRow(label, field)
            self.fields[key] = field
        self._show(get(method))
        buttons = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok
                                             | QtWidgets.QDialogButtonBox.StandardButton.Cancel
                                             | QtWidgets.QDialogButtonBox.StandardButton.RestoreDefaults)
        for button, label in ((QtWidgets.QDialogButtonBox.StandardButton.Ok, "Übernehmen"),
                              (QtWidgets.QDialogButtonBox.StandardButton.Cancel, "Abbrechen"),
                              (QtWidgets.QDialogButtonBox.StandardButton.RestoreDefaults, "Standardwerte")):
            buttons.button(button).setText(label)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        buttons.button(QtWidgets.QDialogButtonBox.StandardButton.RestoreDefaults).clicked.connect(
            lambda: self._show({k: d for k, _l, d in options(method)}))
        form.addRow(buttons)

    def _show(self, values: dict) -> None:
        for key, field in self.fields.items():
            v = values[key]
            if isinstance(field, QtWidgets.QCheckBox):
                field.setChecked(v)
            elif isinstance(field, QtWidgets.QDoubleSpinBox):
                field.setValue(v)
            else:
                field.setText(v)
                field.setStyleSheet(f"background: {v}; color: {'white' if QtGui.QColor(v).lightness() < 140 else 'black'}")

    def _pick(self, field) -> None:
        color = QtWidgets.QColorDialog.getColor(QtGui.QColor(field.text()), self, "Farbe wählen")
        if color.isValid():
            self._show({**self.values(), next(k for k, f in self.fields.items() if f is field): color.name()})

    def values(self) -> dict:
        out = {}
        for key, field in self.fields.items():
            if isinstance(field, QtWidgets.QCheckBox):
                out[key] = field.isChecked()
            elif isinstance(field, QtWidgets.QDoubleSpinBox):
                out[key] = round(field.value(), 1)
            else:
                out[key] = field.text()
        return out

    def accept(self) -> None:
        save(self.method, self.values())
        super().accept()
