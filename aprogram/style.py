"""Einheitliches, helles Erscheinungsbild: warme Grautöne, 1-px-Linien, Farbe nur für Bedeutung.
Unabhängig vom Windows-Dunkelmodus, damit Bedienfelder und der weiße Spektrenplot zusammenpassen."""

import tempfile
from pathlib import Path

from PySide6 import QtGui, QtWidgets

TEXT, MUTED, LINE, CANVAS, SURFACE = "#2f3437", "#787774", "#e6e5e1", "#f7f6f3", "#ffffff"
ACCENT_BG, ACCENT = "#e1f3fe", "#1f6c9f"

SHEET = f"""
QWidget {{ color: {TEXT}; font-family: "Segoe UI Variable Text", "Segoe UI"; font-size: 9pt; }}
QMainWindow, QDialog {{ background: {CANVAS}; }}
QToolTip {{ background: {TEXT}; color: #ffffff; border: none; padding: 4px 6px; }}

QMenuBar {{ background: {CANVAS}; }}
QMenuBar::item {{ padding: 4px 10px; background: transparent; }}
QMenuBar::item:selected {{ background: #ecebe7; border-radius: 4px; }}
QMenu {{ background: {SURFACE}; border: 1px solid {LINE}; padding: 4px; }}
QMenu::item {{ padding: 5px 24px 5px 12px; border-radius: 4px; }}
QMenu::item:selected {{ background: #f1f0ec; }}
QStatusBar {{ background: {CANVAS}; color: {MUTED}; }}

QTabWidget::pane {{ border: 1px solid {LINE}; background: {SURFACE}; border-radius: 6px; top: -1px; }}
QTabBar {{ qproperty-drawBase: 0; }}
QTabBar::tab {{ background: transparent; color: {MUTED}; padding: 6px 9px; border: none;
                border-bottom: 2px solid transparent; }}
QTabBar::tab:selected {{ color: #111111; border-bottom: 2px solid {TEXT}; }}
QTabBar::tab:hover {{ color: {TEXT}; }}

QPushButton {{ background: {SURFACE}; border: 1px solid #dcdbd6; border-radius: 6px; padding: 5px 12px; }}
QPushButton:hover {{ background: #f1f0ec; }}
QPushButton:pressed {{ background: #e9e8e4; }}
QPushButton[primary="true"] {{ background: {TEXT}; color: #ffffff; border-color: {TEXT}; }}
QPushButton[primary="true"]:hover {{ background: #454b4f; }}

QLineEdit, QSpinBox, QDoubleSpinBox, QComboBox, QPlainTextEdit, QTextEdit {{
    background: {SURFACE}; border: 1px solid #dcdbd6; border-radius: 5px; padding: 3px 6px;
    selection-background-color: {ACCENT_BG}; selection-color: #111111; }}
QLineEdit:focus, QSpinBox:focus, QDoubleSpinBox:focus, QComboBox:focus, QPlainTextEdit:focus, QTextEdit:focus {{
    border-color: #8fb3cc; }}
QAbstractSpinBox::up-button, QAbstractSpinBox::down-button {{ width: 16px; border: none; background: transparent; }}
QAbstractSpinBox::up-arrow {{ image: url("{{up}}"); width: 8px; height: 5px; }}
QAbstractSpinBox::down-arrow, QComboBox::down-arrow {{ image: url("{{down}}"); width: 8px; height: 5px; }}
QComboBox::drop-down {{ width: 20px; border: none; }}
QComboBox QAbstractItemView {{ background: {SURFACE}; border: 1px solid {LINE}; selection-background-color: #f1f0ec;
    selection-color: {TEXT}; }}

QListWidget, QTableWidget, QTableView {{ background: {SURFACE}; border: 1px solid {LINE}; border-radius: 6px;
    gridline-color: #f0efeb; alternate-background-color: #fbfbfa; }}
QListWidget::item {{ padding: 5px 6px; border-radius: 4px; }}
QListWidget::item:hover {{ background: #f5f4f1; }}
QListWidget::item:selected, QTableView::item:selected {{ background: {ACCENT_BG}; color: {ACCENT}; }}
QHeaderView::section {{ background: #fbfbfa; color: {MUTED}; border: none; border-bottom: 1px solid {LINE};
    padding: 4px 6px; }}

QToolBar {{ background: transparent; border: none; spacing: 2px; padding: 2px 0; }}
QToolBar::separator {{ background: {LINE}; width: 1px; margin: 4px 6px; }}
QToolButton {{ border: 1px solid transparent; border-radius: 5px; padding: 4px 8px; }}
QToolButton:hover {{ background: #ecebe7; }}
QToolButton:checked {{ background: {TEXT}; color: #ffffff; }}

QGraphicsView {{ border: 1px solid {LINE}; border-radius: 6px; background: {SURFACE}; }}
QSplitter::handle {{ background: {CANVAS}; }}
QScrollBar:vertical {{ background: transparent; width: 10px; margin: 0; }}
QScrollBar::handle:vertical {{ background: #d6d5d0; border-radius: 4px; min-height: 24px; }}
QScrollBar:horizontal {{ background: transparent; height: 10px; margin: 0; }}
QScrollBar::handle:horizontal {{ background: #d6d5d0; border-radius: 4px; min-width: 24px; }}
QScrollBar::add-line, QScrollBar::sub-line {{ width: 0; height: 0; }}
QCheckBox {{ spacing: 6px; }}

QLabel#muted {{ color: {MUTED}; }}
QLabel#paneTitle {{ font-size: 11pt; font-weight: 600; }}
QLabel#infoCard {{ background: #fbfbfa; border: 1px solid {LINE}; border-radius: 6px; padding: 8px 10px; }}
QFrame#dropHint {{ border: 2px dashed #d2d0ca; border-radius: 10px; background: #fbfbfa; }}
QLabel#dropTitle {{ font-size: 11pt; font-weight: 600; color: {TEXT}; }}
QScrollArea#inspectorArea, QWidget#inspector {{ background: {SURFACE}; border: none; }}
QScrollArea#inspectorArea {{ border-left: 1px solid {LINE}; }}
QToolButton#sectionHead {{ border: none; border-bottom: 1px solid {LINE}; border-radius: 0; padding: 9px 0 7px 0;
    font-weight: 600; background: transparent; color: {TEXT}; }}
QToolButton#sectionHead:hover {{ color: #111111; background: transparent; }}
QToolButton#sectionHead:checked {{ background: transparent; color: {TEXT}; }}
QTabWidget#bottomTabs::pane {{ border: none; border-top: 1px solid {LINE}; background: {CANVAS}; }}
"""


def _arrows() -> tuple[str, str]:
    """Pfeile für Zahlenfelder und Auswahllisten als kleine SVG-Dateien (Qt-Stylesheets brauchen Dateien)."""
    d = Path(tempfile.gettempdir()) / "aprogram_style"
    d.mkdir(exist_ok=True)
    out = []
    for name, pts in (("up", "0,5 4,0 8,5"), ("down", "0,0 4,5 8,0")):
        f = d / f"{name}.svg"
        f.write_text(f'<svg xmlns="http://www.w3.org/2000/svg" width="8" height="5"><polygon points="{pts}" '
                     f'fill="{MUTED}"/></svg>', encoding="utf-8")
        out.append(f.as_posix())
    return out[0], out[1]


def apply(app: QtWidgets.QApplication) -> None:
    app.setStyle("Fusion")  # Windows-11-Stil folgt dem Dunkelmodus und ignoriert Teile des Stylesheets
    app.setFont(QtGui.QFont(["Segoe UI Variable Text", "Segoe UI"], 9))
    pal = QtGui.QPalette()
    for role, c in ((QtGui.QPalette.ColorRole.Window, CANVAS), (QtGui.QPalette.ColorRole.Base, SURFACE),
                    (QtGui.QPalette.ColorRole.AlternateBase, "#fbfbfa"), (QtGui.QPalette.ColorRole.Text, TEXT),
                    (QtGui.QPalette.ColorRole.WindowText, TEXT), (QtGui.QPalette.ColorRole.Button, SURFACE),
                    (QtGui.QPalette.ColorRole.ButtonText, TEXT), (QtGui.QPalette.ColorRole.Highlight, ACCENT_BG),
                    (QtGui.QPalette.ColorRole.HighlightedText, "#111111"),
                    (QtGui.QPalette.ColorRole.PlaceholderText, "#a5a4a0")):
        pal.setColor(role, QtGui.QColor(c))
    app.setPalette(pal)
    up, down = _arrows()
    app.setStyleSheet(SHEET.replace("{up}", up).replace("{down}", down))
