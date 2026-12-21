"""R1: „Aus FID neu verarbeiten“ behält die Auswertung (mit Rückgängig); H-Spalte folgt der Phase ohne Kalibrierung."""
import os
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from PySide6 import QtWidgets

from peakwerk.nmr import core
from peakwerk.nmr.view import NmrView

DATA = Path(__file__).parent / "data"


def _view():
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = NmrView()
    v.open_path(DATA / "ibuprofen_1h")
    v._auto()
    v._auto_integrals()
    return v


def test_neu_verarbeiten_behaelt_auswertung_und_ist_rueckgaengig():
    v = _view()
    ds = v.ds
    v._shift(0.004)  # Referenzierung
    ds.peaks = [core.Peak(7.2, 1.0)]  # von Hand gesetzt
    v._calibrate(ds.integrals[0][2], 4.0)
    ranges = [(r[0], r[1]) for r in ds.integrals]
    mults = [(m.lo, m.hi, m.nh) for m in ds.mults]
    old_spec, old_first, ppm0 = ds.spec, ds.integrals[0][2], float(ds.spec.ppm[0])
    v.lb.setValue(1.0)
    v._reprocess()
    assert v.ds is ds and ds.spec.from_fid and ds.spec is not old_spec
    assert [(r[0], r[1]) for r in ds.integrals] == ranges and [(m.lo, m.hi) for m in ds.mults] == [m[:2] for m in mults]
    assert abs(float(ds.spec.ppm[0]) - ppm0) < 1e-3  # FID- und pdata-Achse stimmen, die Verschiebung bleibt
    assert [p.ppm for p in ds.peaks] == [7.2]
    for r in ds.integrals:
        assert r[2] == core.signal_integral(ds.spec, r[0], r[1])
    assert ds.calibrated and abs(ds.integrals[0][2] / ds.int_ref - 4.0) < 1e-6  # kalibriertes Signal bleibt 4 H
    for m, (_, _, nh) in zip(ds.mults, mults):
        assert abs(m.nh - nh) < 0.15 * nh + 0.1  # andere Verarbeitung, gleiche Probe
    new_spec = ds.spec
    v._undo()
    assert ds.spec is old_spec and ds.integrals[0][2] == old_first and [m.nh for m in ds.mults] == [m[2] for m in mults]
    v._redo()
    assert ds.spec is new_spec


def test_neu_verarbeiten_ohne_fid_aendert_nichts(monkeypatch):
    v = _view()
    ds, seen = v.ds, []
    spec, ints, stack = ds.spec, [list(r) for r in ds.integrals], len(v.undo_stack._done)
    monkeypatch.setattr(QtWidgets.QMessageBox, "warning", lambda *a: seen.append(a[2]))

    def kaputt(*a, **k):
        raise FileNotFoundError("keine fid")

    monkeypatch.setattr(core, "load", kaputt)
    v._reprocess()
    assert seen and ds.spec is spec and ds.integrals == ints and len(v.undo_stack._done) == stack


def test_h_spalte_folgt_der_phase_ohne_kalibrierung():
    v = _view()
    ds = v.ds
    assert not ds.calibrated
    nh = [m.nh for m in ds.mults]
    total, ph0 = sum(nh), v.ph0.value()
    v.ph0.setValue(ph0 + 25)
    new = [m.nh for m in ds.mults]
    assert new != nh and abs(sum(new) - total) < 1e-6  # Gesamtzahl bleibt, Verteilung folgt den Integralen
    assert v.sig_table.item(0, 3).text() == f"{new[0]:.2f}"
    for step in range(20, -1, -5):  # zurück in Schritten wie am Regler: keine Drift
        v.ph0.setValue(ph0 + step)
    assert all(abs(a - b) < 0.02 for a, b in zip([m.nh for m in ds.mults], nh))
