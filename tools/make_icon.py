"""Erzeugt peakwerk/icon.png und tools/icon.ico (Spektrum mit drei Peaks). Einmalig ausführen."""
import os
import sys

from PySide6 import QtCore, QtGui

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
app = QtGui.QGuiApplication(sys.argv)
root = os.path.join(os.path.dirname(__file__), "..")
img = QtGui.QImage(256, 256, QtGui.QImage.Format.Format_ARGB32)
img.fill(QtCore.Qt.GlobalColor.transparent)
p = QtGui.QPainter(img)
p.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing)
p.setBrush(QtGui.QColor("#1f4e9c"))
p.setPen(QtCore.Qt.PenStyle.NoPen)
p.drawRoundedRect(8, 8, 240, 240, 48, 48)
path = QtGui.QPainterPath()
pts = []
for i in range(201):
    x = i / 200
    y = sum(h / (1 + ((x - c) / w) ** 2) for c, h, w in ((0.25, 0.55, 0.018), (0.3, 0.55, 0.018), (0.6, 0.85, 0.02),
                                                         (0.8, 0.35, 0.02)))
    pts.append(QtCore.QPointF(32 + 192 * x, 200 - 150 * y))
path.moveTo(pts[0])
for q in pts[1:]:
    path.lineTo(q)
p.setPen(QtGui.QPen(QtGui.QColor("white"), 10))
p.setBrush(QtCore.Qt.BrushStyle.NoBrush)
p.drawPath(path)
p.end()
img.save(os.path.join(root, "peakwerk", "icon.png"))
img.save(os.path.join(root, "tools", "icon.ico"))
print("Icon geschrieben")
