from PySide6 import QtCore

# Bibliotheken und eingefügte IR-Daten landen im Test in Qts Testordner, nicht im echten Benutzerdatenordner
QtCore.QStandardPaths.setTestModeEnabled(True)
