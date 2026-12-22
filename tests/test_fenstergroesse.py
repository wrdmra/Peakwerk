"""Das Hauptfenster passt mit den Windows-Schriften auf 1280×760 (Titelzeile abgezogen)."""

import os
import subprocess
import sys

import pytest

# Eigener Prozess: unter „offscreen“ (übrige Tests) stimmen die Schriftmaße nicht.
SKRIPT = """
import sys
from PySide6.QtCore import QSettings, Qt
QSettings.setDefaultFormat(QSettings.Format.IniFormat)
QSettings.setPath(QSettings.Format.IniFormat, QSettings.Scope.UserScope, sys.argv[1])
from PySide6 import QtWidgets
app = QtWidgets.QApplication([])
from peakwerk import app as main, style
style.apply(app)
w = main.MainWindow()
style.sheet(app, w)
w.setAttribute(Qt.WidgetAttribute.WA_DontShowOnScreen)
w.show()
w.open_example()
app.processEvents()
m = w.minimumSizeHint()
print(m.width(), m.height())
"""


@pytest.mark.slow
@pytest.mark.skipif(sys.platform != "win32", reason="Maße mit Windows-Schriften")
def test_mindestgroesse(tmp_path):
    env = {k: v for k, v in os.environ.items() if k != "QT_QPA_PLATFORM"}
    out = subprocess.run([sys.executable, "-c", SKRIPT, str(tmp_path)], env=env, capture_output=True, text=True,
                         timeout=120, check=True).stdout.split()
    breite, hoehe = int(out[-2]), int(out[-1])
    assert breite <= 1280 and hoehe <= 730
