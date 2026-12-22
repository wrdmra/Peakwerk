"""Beschriftung in festen Zeilen (wie MestReNova) und Zoom wie TopSpin."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pathlib import Path  # noqa: E402

import pyqtgraph as pg  # noqa: E402
from PySide6 import QtCore, QtWidgets  # noqa: E402

from peakwerk.app import MainWindow  # noqa: E402
from peakwerk.plot import spread  # noqa: E402

DATA = Path(__file__).parent / "data"


def test_spread():
    assert spread([0, 50], 10) == [0, 50]
    assert spread([0, 1, 2], 10) == [-9, 1, 11]  # um den Mittelwert zentriert
    out = spread([0, 5, 100, 104, 108], 10)
    assert all(b - a >= 10 - 1e-9 for a, b in zip(out, out[1:]))


def test_nmr_rows_and_zoom():
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.resize(1400, 900)
    w.show()
    w.views[0].open_path(DATA)
    v = w.views[0]
    v.list.setCurrentRow(1)  # 1H
    v._auto()
    v._auto_integrals()
    v._pick()
    v.vb.autoRange()
    app.processEvents()
    texts = [t for t in v._ann if isinstance(t, pg.TextItem)]
    red = [t for t in texts if t.color.name() == "#9f2f2d"]
    green = [t for t in texts if t.color.name() == "#346538"]
    # Peak-Werte und Integralwerte stehen je in einer Zeile, ohne Überlappung
    assert red and len({round(t.pos().y(), 6) for t in red}) == 1
    assert len(green) == len(v.ds.integrals) and len({round(t.pos().y(), 6) for t in green}) == 1
    px = abs(v.vb.viewPixelSize()[0])
    xs = sorted(t.pos().x() for t in red)
    assert all(b - a >= 12 * px * 0.999 for a, b in zip(xs, xs[1:]))
    # keine grünen Integralkurven und keine Balken über die ganze Höhe
    assert not [o for o in v._overlay if isinstance(o, pg.LinearRegionItem)]
    # Integralwerte unter der Basislinie, Peak-Werte über dem höchsten Signal
    (_, _), (y0, y1) = v.vb.viewRange()
    assert all(t.pos().y() < 0 for t in green) and all(t.pos().y() > v.ds.spec.real.max() for t in red)
    # Zoom nur in x: die Höhe passt sich dem sichtbaren Bereich an
    v.vb.setXRange(0.7, 1.1, padding=0)
    v._fit_y()
    (_, _), (z0, z1) = v.vb.viewRange()
    sl = v.ds.spec.window(0.7, 1.1)
    assert z1 > v.ds.spec.real[sl].max() and z1 - z0 < 3 * v.ds.spec.real[sl].max()
    # Mausrad: Intensität um die Basislinie, y = 0 bleibt an derselben Stelle
    before = (0 - z0) / (z1 - z0)

    class Wheel:  # nur, was wheelEvent liest
        def modifiers(self):
            return QtCore.Qt.KeyboardModifier.NoModifier

        def delta(self):
            return 120

        def accept(self):
            pass

    v.vb.wheelEvent(Wheel())
    (_, _), (a, b) = v.vb.viewRange()
    assert b < z1 and abs((0 - a) / (b - a) - before) < 1e-6
    # Esc-Modus: zurück zum Zoom
    v._set_mode("integral")
    assert v.vb.mode == "integral"
    v._set_mode("zoom")
    assert v.vb.mode == "zoom" and [a.data() for a in v.modes.actions() if a.isChecked()] == ["zoom"]


def test_drop_folder_on_spectrum():
    """Bruker-Ordner auf das Spektrum ziehen öffnet ihn (die Grafikansicht fängt Ablagen sonst ab)."""
    from PySide6 import QtGui

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.show()
    v = w.views[0]
    assert v.list_stack.currentIndex() == 0  # leer: Ablagefläche
    mime = QtCore.QMimeData()
    mime.setUrls([QtCore.QUrl.fromLocalFile(str(DATA / "ibuprofen_1h"))])
    target = v.plot.viewport()
    pos = QtCore.QPointF(target.rect().center())
    for cls in (QtGui.QDragEnterEvent, QtGui.QDropEvent):
        if cls is QtGui.QDragEnterEvent:
            ev = cls(pos.toPoint(), QtCore.Qt.DropAction.CopyAction, mime, QtCore.Qt.MouseButton.LeftButton,
                     QtCore.Qt.KeyboardModifier.NoModifier)
        else:
            ev = cls(pos, QtCore.Qt.DropAction.CopyAction, mime, QtCore.Qt.MouseButton.LeftButton,
                     QtCore.Qt.KeyboardModifier.NoModifier)
        app.sendEvent(target, ev)
        assert ev.isAccepted()
    assert len(v.sets) == 1 and v.ds is not None and v.list_stack.currentIndex() == 1


def _drop(app, target, path):
    from PySide6 import QtGui

    mime = QtCore.QMimeData()
    mime.setUrls([QtCore.QUrl.fromLocalFile(str(path))])
    pos = QtCore.QPointF(target.rect().center())
    enter = QtGui.QDragEnterEvent(pos.toPoint(), QtCore.Qt.DropAction.CopyAction, mime,
                                  QtCore.Qt.MouseButton.LeftButton, QtCore.Qt.KeyboardModifier.NoModifier)
    drop = QtGui.QDropEvent(pos, QtCore.Qt.DropAction.CopyAction, mime, QtCore.Qt.MouseButton.LeftButton,
                            QtCore.Qt.KeyboardModifier.NoModifier)
    for ev in (enter, drop):
        app.sendEvent(target, ev)
        assert ev.isAccepted()


# Gerätedateien, im NMR-Reiter abgelegt, landen am Inhalt erkannt im richtigen Reiter (nicht im offenen)
DEVICE_FILES = [("ms/tiny.pwiz.1.1.mzML", "MsView"), ("ms/test.mgf", "MsView"), ("ms/ethylbenzene_ei.jdx", "MsView"),
                ("ir/aceton.jdx", "IrView"), ("cv/gamry_cv.dta", "CvView"),
                ("xrd/XRD-918-16_10.xrdml", "XrdView"), ("xrd/23-012-AG_2thomegascan_long.brml", "XrdView"),
                ("xrd/TwoTheta_scan_powder.rasx", "XrdView"), ("epr/130406SB_CaWO4_Er_CW_5K_20.DTA", "EprView"),
                ("epr/130406SB_CaWO4_Er_CW_5K_20.DSC", "EprView"), ("epr/CuSO4_001.spc", "EprView")]


def test_drop_device_files_open_in_matching_tab(monkeypatch):
    from peakwerk import ui

    asked = []  # Dateien mit mehreren Messungen fragen nach; hier: die erste öffnen
    monkeypatch.setattr(ui, "choose_measurement",
                        lambda view, path, entries, *a, **k: asked.append(path.name) or entries[0][0])
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.show()
    for rel, cls in DEVICE_FILES:
        w.tabs.setCurrentWidget(w.views[0])
        _drop(app, w.views[0].plot.viewport(), DATA / rel)
        v = w.tabs.currentWidget()
        assert type(v).__name__ == cls, rel
        assert v.path == (DATA / rel).resolve(), rel
        if rel.endswith(".mgf"):  # wie viele Messungen übergangen sind, steht in der Infokarte
            assert "nicht ausgewertet" in v.name.text()
    assert asked == ["test.mgf"]


def test_drop_jeol_file_from_other_tab_opens_nmr():
    """JEOL-FID im MS-Reiter abgelegt: am Inhalt erkannt, geht in den NMR-Reiter."""
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.show()
    ms = w.views[2]
    w.tabs.setCurrentWidget(ms)
    _drop(app, ms.plot.viewport(), DATA / "nmr" / "epicatechin_1h.jdf")
    assert w.tabs.currentWidget() is w.views[0] and w.views[0].ds is not None


def test_signal_table_shows_assignment():
    """Ein Klick „Automatisch auswerten“: Signaltabelle mit Fragment, Strukturumgebung und Gruppe je Signal."""
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.views[0].open_path(DATA)
    v = w.views[0]
    v.list.setCurrentRow(1)  # 1H
    v.smiles.setText("CC(C)Cc1ccc(cc1)C(C)C(=O)O")
    v.evaluate()
    t = v.sig_table
    assert t.rowCount() == len(v.ds.mults) >= 6 and v.ds.integrals
    col = {t.horizontalHeaderItem(c).text(): c for c in range(t.columnCount())}
    frag = [t.item(r, col["Fragment"]).text() for r in range(t.rowCount())]
    env = [t.item(r, col["Strukturumgebung"]).text() for r in range(t.rowCount())]
    assert "Isobutyl" in frag and "CH3-CH" in frag
    assert all(e and e != "—" for e in env)
    assert t.item(0, col["Strukturumgebung"]).foreground().color().name() == "#1e8449"  # passt: grün
    # Auswahl markiert das Signal im Spektrum
    t.selectRow(2)
    app.processEvents()
    assert v.ds.frag_hl == [2]
    # 13C: nur δ, Struktur, Literatur, Gruppe
    v.list.setCurrentRow(0)
    v.evaluate()
    assert t.rowCount() == len(v.ds.peaks) and t.isColumnHidden(col["H"]) and not t.isColumnHidden(col["Strukturumgebung"])


def test_auto_all_fills_groups_and_inspector_keeps_width():
    """„Ganze Probe auswerten“ füllt auch die typischen Gruppen; aufklappende Abschnitte (qNMR) verbreitern die
    rechte Spalte nicht."""
    from peakwerk import ui

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.resize(1400, 900)
    w.show()
    w.views[0].open_path(DATA)
    v = w.views[0]
    v.list.setCurrentRow(1)
    before = v.right_1d.width()
    v.auto_all()
    v.list.setCurrentRow(1)
    t = v.sig_table
    col = {t.horizontalHeaderItem(c).text(): c for c in range(t.columnCount())}
    assert any(t.item(r, col["typische Gruppe"]).text() for r in range(t.rowCount()))
    for s in v.right_1d.findChildren(ui.Section):
        s.head.setChecked(True)
    app.processEvents()
    assert v.right_1d.width() == before == 310


def test_calibrate_one_integral_sets_all():
    """Ein Integral auf eine H-Zahl setzen: H-Spalte, Integraltabelle und Spektrum folgen alle derselben Einheit."""
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.views[0].open_path(DATA)
    v = w.views[0]
    v.list.setCurrentRow(1)
    v.evaluate()
    ds = v.ds
    assert len(ds.integrals) == len(ds.mults)  # gleiche Bereiche
    k = next(i for i, m in enumerate(ds.mults) if abs(m.center - 0.90) < 0.05)  # Isobutyl-CH3, 6H
    v._calibrate(ds.mults[k].integral, 12)  # absichtlich verdoppelt
    assert ds.mults[k].nh == 12
    assert [round(m.nh) for m in ds.mults] == [round(float(v._int_text(r[2]))) for r in ds.integrals]
    assert round(next(m for m in ds.mults if abs(m.center - 1.50) < 0.05).nh) == 6
    # Klick im Modus Integral öffnet den Dialog für genau dieses Integral
    from unittest import mock
    v._set_mode("integral")
    with mock.patch.object(QtWidgets.QInputDialog, "getDouble", return_value=(6.0, True)):
        v._click(ds.mults[k].center)
    assert ds.mults[k].nh == 6 and round(next(m for m in ds.mults if abs(m.center - 1.50) < 0.05).nh) == 3
    app.processEvents()


def test_calibration_survives_reevaluation(tmp_path):
    """Eine Kalibrierung von Hand bleibt beim erneuten „Automatisch auswerten“ und im gespeicherten Stand."""
    from peakwerk import session

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.views[0].open_path(DATA)
    v = w.views[0]
    v.list.setCurrentRow(1)
    v.evaluate()
    k = next(i for i, m in enumerate(v.ds.mults) if abs(m.center - 0.90) < 0.05)
    v._calibrate(v.ds.mults[k].integral, 12)  # absichtlich verdoppelt
    v.evaluate()
    assert round(next(m for m in v.ds.mults if abs(m.center - 0.90) < 0.05).nh) == 12
    assert round(float(v._int_text(v.ds.integrals[0][2]))) == 4  # Aromaten-d folgen: 4 statt 2
    f = tmp_path / "a.aprog"
    session.save(w, f)
    assert '"calibrated"' in f.read_text(encoding="utf-8")
    app.processEvents()


LANGER_NAME = "Ibuprofen_HRMS_ESI_positiv_2026-12-17_Messung_Nr_0042_final"


def test_langer_dateiname_sprengt_seitenleiste_nicht(tmp_path):
    """Ein langer Dateiname ohne Leerzeichen darf die rechte Spalte nie breiter machen (MS-Reiter und alle Infokarten)."""
    from peakwerk import ui

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.resize(1400, 900)
    w.show()
    # echte Datei im MS-Reiter
    ms = next(v for v in w.views if type(v).__name__ == "MsView")
    area = ms.findChild(QtWidgets.QScrollArea, "inspectorArea")
    breite = []
    for name in ("x.csv", LANGER_NAME + ".csv"):
        f = tmp_path / name
        f.write_text("mz,intensity\n" + "\n".join(f"{100 + i},{(i * 7) % 100}" for i in range(200)) + "\n")
        ms.open_path(f)
        app.processEvents()
        breite.append(area.widget().minimumSizeHint().width())
    assert ms.name.text().count("\u200b") > 0
    # gegen den kurzen Namen: ob die Leiste an sich passt, hängt offscreen von der Ersatzschrift ab
    assert breite[1] <= max(breite[0], area.viewport().width())
    # alle Reiter: der lange Name darf die Mindestbreite nicht über die mit kurzem Namen heben
    # (PL und CIF sind unabhängig vom Namen schon breiter als die Spalte)
    for v in w.views:
        for area in v.findChildren(QtWidgets.QScrollArea, "inspectorArea"):
            cards = area.widget().findChildren(QtWidgets.QLabel, "infoCard")
            for text in ("x.csv", LANGER_NAME + ".csv"):
                for card in cards:
                    card.setText(f"<b>{ui.breakable(text)}</b><br>1 Punkte")
                app.processEvents()
                if text == "x.csv":
                    kurz = area.widget().minimumSizeHint().width()
            assert area.widget().minimumSizeHint().width() <= max(kurz, area.viewport().width()), type(v).__name__
