"""Wechsel zwischen 1H und 13C: der sichtbare Bereich muss das ganze neue Spektrum zeigen (Fehler im Video vom 18.12.2026:
clipToView ließ autoRange nur den alten Ausschnitt sehen, das 13C-Spektrum erschien leer)."""
import os
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from PySide6 import QtWidgets

from peakwerk.nmr.view import NmrView

DATA = Path(__file__).parent / "data"


def test_wechsel_1h_13c_zeigt_ganzes_spektrum():
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = NmrView()
    v.open_path(DATA / "ibuprofen_1h")
    v.open_path(DATA / "ibuprofen_13c")
    rows = {s.spec.nucleus: i for i, s in enumerate(v.sets) if hasattr(s, "spec")}
    assert {"1H", "13C"} <= set(rows)
    for _ in range(2):
        for nuc in ("1H", "13C", "1H", "13C"):
            v.list.setCurrentRow(rows[nuc])
            app.processEvents()
            ppm = v.ds.spec.ppm
            x0, x1 = sorted(v.vb.viewRange()[0])
            assert x0 <= float(ppm.min()) + 0.1 * (ppm.max() - ppm.min())
            assert x1 >= float(ppm.max()) - 0.1 * (ppm.max() - ppm.min())


def test_zoom_laesst_kurve_sichtbar():
    """pyqtgraph-clipToView setzt aufsteigendes x voraus, die ppm-Achse fällt: nach dem Zoomen blieben 2 Punkte (Video 17:14)."""
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = NmrView()
    v.open_path(DATA / "ibuprofen_1h")
    app.processEvents()
    for lo, hi in ((6.4, 8.8), (0.0, 2.0), (-0.5, 10.5)):
        v.vb.setXRange(lo, hi, padding=0)
        v._fit_y()
        app.processEvents()
        x, y = v.curve.getData()
        assert ((x >= lo) & (x <= hi)).sum() > 50


def test_differenz_wird_nicht_aus_fid_ersetzt(monkeypatch):
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    seen = []
    monkeypatch.setattr(QtWidgets.QMessageBox, "information", lambda *a: seen.append(a[2]))
    v = NmrView()
    v.open_path(DATA / "ibuprofen_1h")
    v.open_path(DATA / "ibuprofen_1h")
    v.list.setCurrentRow(0)
    v.list.item(1).setSelected(True)
    v._difference()
    diff = v.ds
    v._reprocess()
    assert seen and v.ds is diff and diff.spec.derived


def test_wechsel_leert_sn_und_gescheitertes_laden_behaelt_auswahl(monkeypatch):
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    monkeypatch.setattr(QtWidgets.QMessageBox, "warning", lambda *a: None)
    v = NmrView()
    v.open_path(DATA / "ibuprofen_1h")
    v._sino()
    assert v.snr.text()
    v.open_path(DATA / "ibuprofen_13c")
    v.list.setCurrentRow(1)
    assert not v.snr.text() and v.ph0_slider.value() == (round(v.ph0.value() * 10) if abs(v.ph0.value()) <= 180 else 0)

    def kaputt(*a, **k):
        raise ValueError("kaputt")

    monkeypatch.setattr("peakwerk.nmr.core.load", kaputt)
    v.open_path(DATA / "ibuprofen_1h")
    assert v.list.currentRow() == 1 and v.ds is v.sets[1]


def test_kalibrierung_bleibt_nach_loeschen_und_negative_ppm_springt_richtig():
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = NmrView()
    v.open_path(DATA / "ibuprofen_1h")
    v._auto()
    v._auto_integrals()
    v._calibrate(v.ds.integrals[0][2], 8)
    zweite = v.int_table.item(1, 2).text()
    v.int_table.selectRow(0)
    v._remove(v.int_table, v.ds.integrals)
    assert v.int_table.item(0, 2).text() == zweite

    v.peak_table.setRowCount(1)
    v.peak_table.setItem(0, 0, QtWidgets.QTableWidgetItem("-1.5000"))
    v._zoom_row(v.peak_table, 0, 0)
    assert abs(sum(v.vb.viewRange()[0]) / 2 + 1.5) < 0.05
