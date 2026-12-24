"""Einheitliches, helles Erscheinungsbild: warme Grautöne, 1-px-Linien, Farbe nur für Bedeutung.
Unabhängig vom Windows-Dunkelmodus, damit Bedienfelder und der weiße Spektrenplot zusammenpassen."""

import tempfile
from pathlib import Path

from PySide6 import QtGui, QtWidgets

TEXT, MUTED, LINE, CANVAS, SURFACE = "#2f3437", "#787774", "#eaeaea", "#f7f6f3", "#ffffff"
ACCENT_BG, ACCENT = "#e1f3fe", "#1f6c9f"
FIELD = "#dedcd7"  # Rahmen der Eingabefelder, etwas kräftiger als Trennlinien

SHEET = f"""
QWidget {{ color: {TEXT}; font-family: "Segoe UI Variable Text", "Segoe UI"; font-size: 10pt; }}
QMainWindow, QDialog {{ background: {CANVAS}; }}
QToolTip {{ background: {TEXT}; color: #ffffff; border: none; border-radius: 4px; padding: 5px 8px; }}

QMenu {{ background: {SURFACE}; border: 1px solid {LINE}; border-radius: 8px; padding: 6px; }}
QMenu::item {{ padding: 6px 28px 6px 12px; border-radius: 5px; }}
QMenu::item:selected {{ background: #f1f0ec; color: #111111; }}
QMenu::item:disabled {{ color: #b4b3ae; }}
QMenu::separator {{ height: 1px; background: {LINE}; margin: 5px 8px; }}
QStatusBar {{ background: {SURFACE}; color: {MUTED}; border-top: 1px solid {LINE}; font-size: 9pt; }}
QStatusBar::item {{ border: none; }}

QWidget#sidebar {{ background: {CANVAS}; border-right: 1px solid {LINE}; }}
QLabel#brand {{ font-size: 13pt; font-weight: 600; padding: 2px 8px 10px 8px; color: #111111; }}
QListWidget#nav {{ background: transparent; border: none; outline: none; }}
QListWidget#nav::item {{ padding: 0 8px; border-radius: 6px; color: {TEXT}; }}
QListWidget#nav::item:hover {{ background: #efeee9; }}
QListWidget#nav::item:selected {{ background: #e8e7e2; color: #111111; font-weight: 600; }}
QToolButton#sideToggle {{ border: none; border-radius: 6px; padding: 4px; background: transparent; }}
QToolButton#sideToggle:hover {{ background: #efeee9; }}
QWidget#main {{ background: {SURFACE}; }}
QWidget#header {{ background: {SURFACE}; border-bottom: 1px solid {LINE}; }}
QLabel#pageTitle {{ font-size: 15pt; font-weight: 600; color: #111111; }}
QToolButton#menuButton {{ border: 1px solid {FIELD}; border-radius: 6px; padding: 6px 12px; background: {SURFACE}; }}
QToolButton#menuButton:hover {{ background: #f4f3ef; }}
QToolButton#menuButton::menu-indicator {{ image: none; width: 0; }}

QTabWidget::pane {{ border: none; background: {SURFACE}; top: -1px; }}
QTabBar {{ qproperty-drawBase: 0; }}
QTabBar::tab {{ background: transparent; color: {MUTED}; padding: 7px 10px; border: none;
                border-bottom: 2px solid transparent; }}
QTabBar::tab:selected {{ color: #111111; border-bottom: 2px solid {ACCENT}; }}
QTabBar::tab:hover {{ color: {TEXT}; }}

QPushButton {{ background: {SURFACE}; border: 1px solid {FIELD}; border-radius: 6px; padding: 6px 14px;
               min-height: 18px; }}
QPushButton:hover {{ background: #f4f3ef; border-color: #cfcdc7; }}
QPushButton:pressed {{ background: #ebeae5; }}
QPushButton:disabled {{ color: #b4b3ae; border-color: {LINE}; }}
QPushButton[primary="true"] {{ background: #111111; color: #ffffff; border-color: #111111; font-weight: 600; }}
QPushButton[primary="true"]:hover {{ background: #333333; border-color: #333333; }}

QLineEdit, QSpinBox, QDoubleSpinBox, QComboBox, QPlainTextEdit, QTextEdit {{
    background: {SURFACE}; border: 1px solid {FIELD}; border-radius: 6px; padding: 5px 8px; min-height: 18px;
    selection-background-color: {ACCENT_BG}; selection-color: #111111; }}
QLineEdit:hover, QSpinBox:hover, QDoubleSpinBox:hover, QComboBox:hover {{ border-color: #cfcdc7; }}
QLineEdit:focus, QSpinBox:focus, QDoubleSpinBox:focus, QComboBox:focus, QPlainTextEdit:focus, QTextEdit:focus {{
    border: 1px solid {ACCENT}; }}
QLineEdit:read-only {{ background: #fbfbfa; }}
QAbstractSpinBox::up-button, QAbstractSpinBox::down-button {{ width: 18px; border: none; background: transparent; }}
QAbstractSpinBox::up-arrow {{ image: url("{{up}}"); width: 8px; height: 5px; }}
QAbstractSpinBox::down-arrow, QComboBox::down-arrow {{ image: url("{{down}}"); width: 8px; height: 5px; }}
QComboBox::drop-down {{ width: 22px; border: none; }}
QComboBox QAbstractItemView {{ background: {SURFACE}; border: 1px solid {LINE}; border-radius: 6px; padding: 4px;
    selection-background-color: #f1f0ec; selection-color: {TEXT}; outline: none; }}

QCheckBox {{ spacing: 8px; }}
QCheckBox::indicator {{ width: 16px; height: 16px; border: 1px solid #c9c7c1; border-radius: 4px;
    background: {SURFACE}; }}
QCheckBox::indicator:hover {{ border-color: {ACCENT}; }}
QCheckBox::indicator:checked {{ background: {ACCENT}; border-color: {ACCENT}; image: url("{{check}}"); }}
QRadioButton::indicator {{ width: 15px; height: 15px; }}

QListWidget, QTableWidget, QTableView, QTreeView {{ background: {SURFACE}; border: 1px solid {LINE};
    border-radius: 8px; gridline-color: #f2f1ee; alternate-background-color: #fbfbfa; outline: none; }}
QListWidget::item {{ padding: 6px 8px; border-radius: 5px; }}
QListWidget::item:hover {{ background: #f5f4f1; }}
QListWidget::item:selected, QTableView::item:selected {{ background: {ACCENT_BG}; color: {ACCENT}; }}
QTableView::item {{ padding: 2px 6px; }}
QHeaderView {{ background: transparent; }}
QHeaderView::section {{ background: #fbfbfa; color: {MUTED}; border: none; border-bottom: 1px solid {LINE};
    padding: 6px 8px; font-weight: 600; font-size: 9pt; }}
QTableCornerButton::section {{ background: #fbfbfa; border: none; }}

QToolBar {{ background: transparent; border: none; spacing: 4px; padding: 2px 0; }}
QToolBar::separator {{ background: {LINE}; width: 1px; margin: 4px 4px; }}
QToolBar QToolButton {{ padding: 4px 7px; }}
QToolButton {{ border: 1px solid transparent; border-radius: 6px; padding: 4px 8px; }}
QToolButton:hover {{ background: #f1f0ec; }}
QToolButton:checked {{ background: #111111; color: #ffffff; }}

QGraphicsView {{ border: 1px solid {LINE}; border-radius: 8px; background: {SURFACE}; }}
QSplitter::handle {{ background: transparent; border-radius: 3px; }}
QSplitter::handle:hover {{ background: #ecebe7; }}
QSplitter::handle:horizontal {{ width: 8px; image: url("{{grip_v}}"); }}
QSplitter::handle:vertical {{ height: 8px; image: url("{{grip_h}}"); }}
QScrollBar:vertical {{ background: transparent; width: 10px; margin: 2px; }}
QScrollBar::handle:vertical {{ background: #dcdad5; border-radius: 3px; min-height: 28px; }}
QScrollBar::handle:vertical:hover {{ background: #c4c2bc; }}
QScrollBar:horizontal {{ background: transparent; height: 10px; margin: 2px; }}
QScrollBar::handle:horizontal {{ background: #dcdad5; border-radius: 3px; min-width: 28px; }}
QScrollBar::handle:horizontal:hover {{ background: #c4c2bc; }}
QScrollBar::add-line, QScrollBar::sub-line, QScrollBar::add-page, QScrollBar::sub-page {{ width: 0; height: 0;
    background: transparent; }}

QPushButton[ghost="true"] {{ background: transparent; border: none; color: {MUTED}; padding: 4px 8px; }}
QPushButton[ghost="true"]:hover {{ background: #f1f0ec; color: #111111; }}
QFrame#expCard {{ background: #fbfbfa; border: 1px solid {LINE}; border-radius: 8px; }}
QLabel#cardTitle, QLabel#metricLabel {{ color: {MUTED}; font-size: 8pt; font-weight: 600; letter-spacing: 0.5px; }}
QLabel#expText {{ color: #111111; font-size: 10pt; }}
QFrame#metric {{ background: {SURFACE}; border: 1px solid {LINE}; border-radius: 8px; }}
QLabel#metricValue {{ font-size: 12pt; font-weight: 600; color: #111111; }}
QLabel#notice {{ background: #fbf3db; color: #956400; border-radius: 6px; padding: 6px 10px; }}
QLabel#muted {{ color: {MUTED}; }}
QLabel#paneTitle {{ font-size: 12pt; font-weight: 600; color: #111111; }}
QLabel#infoCard {{ background: #fbfbfa; border: 1px solid {LINE}; border-radius: 8px; padding: 10px 12px; }}
QFrame#dropHint {{ border: 1.5px dashed #d2d0ca; border-radius: 12px; background: #fbfbfa; }}
QLabel#dropTitle {{ font-size: 12pt; font-weight: 600; color: {TEXT}; }}
QScrollArea#inspectorArea, QWidget#inspector {{ background: {SURFACE}; border: none; }}
QScrollArea#inspectorArea {{ border-left: 1px solid {LINE}; }}
QToolButton#sectionHead {{ border: none; border-bottom: 1px solid {LINE}; border-radius: 0; padding: 11px 0 9px 0;
    font-weight: 600; background: transparent; color: #111111; }}
QToolButton#sectionHead:hover {{ color: {ACCENT}; background: transparent; }}
QToolButton#sectionHead:checked {{ background: transparent; color: #111111; }}
QTabWidget#bottomTabs::pane {{ border: none; border-top: 1px solid {LINE}; background: {SURFACE}; }}
"""


def _arrows() -> tuple[str, ...]:
    """Pfeile für Zahlenfelder und Auswahllisten, Häkchen und Teilungsgriffe als kleine SVG-Dateien (Qt-Stylesheets
    brauchen Dateien): up, down, check, grip_h, grip_v."""
    d = Path(tempfile.gettempdir()) / "peakwerk_style"
    d.mkdir(exist_ok=True)
    out = []
    for name, pts in (("up", "0,5 4,0 8,5"), ("down", "0,0 4,5 8,0")):
        f = d / f"{name}.svg"
        f.write_text(f'<svg xmlns="http://www.w3.org/2000/svg" width="8" height="5"><polygon points="{pts}" '
                     f'fill="{MUTED}"/></svg>', encoding="utf-8")
        out.append(f.as_posix())
    f = d / "check.svg"
    f.write_text('<svg xmlns="http://www.w3.org/2000/svg" width="16" height="16"><path d="M4 8.2l2.6 2.6L12 5.4" '
                 'fill="none" stroke="#ffffff" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"/></svg>',
                 encoding="utf-8")
    out.append(f.as_posix())
    # Griffe der Teilungen (Spektrum/Tabellen ziehbar): kurzer Strich in der Mitte, sonst sieht man sie nicht
    for name, (w, h) in (("grip_h", (32, 4)), ("grip_v", (4, 32))):
        f = d / f"{name}.svg"
        f.write_text(f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}"><rect width="{w}" '
                     f'height="{h}" rx="2" fill="#cfcdc7"/></svg>', encoding="utf-8")
        out.append(f.as_posix())
    return tuple(out)


def apply(app: QtWidgets.QApplication) -> None:
    app.setStyle("Fusion")  # Windows-11-Stil folgt dem Dunkelmodus und ignoriert Teile des Stylesheets
    app.setFont(QtGui.QFont(["Segoe UI Variable Text", "Segoe UI"], 10))
    pal = QtGui.QPalette()
    for role, c in ((QtGui.QPalette.ColorRole.Window, CANVAS), (QtGui.QPalette.ColorRole.Base, SURFACE),
                    (QtGui.QPalette.ColorRole.AlternateBase, "#fbfbfa"), (QtGui.QPalette.ColorRole.Text, TEXT),
                    (QtGui.QPalette.ColorRole.WindowText, TEXT), (QtGui.QPalette.ColorRole.Button, SURFACE),
                    (QtGui.QPalette.ColorRole.ButtonText, TEXT), (QtGui.QPalette.ColorRole.Highlight, ACCENT_BG),
                    (QtGui.QPalette.ColorRole.HighlightedText, "#111111"),
                    (QtGui.QPalette.ColorRole.PlaceholderText, "#a5a4a0")):
        pal.setColor(role, QtGui.QColor(c))
    app.setPalette(pal)


def sheet(app: QtWidgets.QApplication, window: QtWidgets.QWidget) -> None:
    """Stylesheet erst nach dem Aufbau des Fensters setzen: davor wendet Qt es bei jedem Einhängen eines Elements
    neu an (~3 s beim Start). Was vorher mit dem ungestylten Fenster gemessen wurde, wird neu gemessen: leere
    Tabellen (fette Überschriften) und die Wunschgröße der Scrollbereiche (rechte Spalte)."""
    sheet_ = SHEET
    for key, path in zip(("up", "down", "check", "grip_h", "grip_v"), _arrows()):
        sheet_ = sheet_.replace("{" + key + "}", path)
    # Gut 60 000 Ereignisse beim Umstellen; der Filter des Fensters (Python) kostete dabei ein Viertel der Startzeit
    app.removeEventFilter(window)
    # Inhalte vorher herausnehmen, sonst stylt Qt sie beim Herausnehmen und beim Einsetzen noch einmal
    areas = [(a, a.takeWidget()) for a in window.findChildren(QtWidgets.QScrollArea, "inspectorArea")]
    app.setStyleSheet(sheet_)
    for root in (window, *(content for _, content in areas)):
        for t in root.findChildren(QtWidgets.QTableWidget):
            if not t.rowCount():
                t.resizeColumnsToContents()
    for a, content in areas:
        a.setWidget(content)  # QScrollArea merkt sich die Größe des Inhalts beim Einsetzen
    app.installEventFilter(window)
