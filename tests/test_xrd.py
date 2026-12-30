from pathlib import Path

import numpy as np
import pytest

from peakwerk.xrd import core

TT = np.arange(5, 80, 0.02)


def _pattern(peaks, fwhm=0.2, bg=50.0, seed=0):
    y = bg + 200 * np.exp(-TT / 15)  # amorpher Buckel/Untergrund bei kleinen Winkeln
    s = fwhm / 2.3548
    for x, h in peaks:
        y = y + h * np.exp(-0.5 * ((TT - x) / s) ** 2)
    return y + np.random.default_rng(seed).normal(0, 2, len(TT))


def test_bragg_und_scherrer():
    assert core.d_spacing(28.443, core.ANODES["Cu Kα"]) == pytest.approx(3.1355, abs=1e-3)  # Si (111)
    # β = 0,2° bei 2θ = 30°: 0,9·1,5406 Å / (0,003491 · cos 15°) = 41,1 nm
    assert core.scherrer(30, 0.2, 1.540598) == pytest.approx(41.1, abs=0.2)
    assert core.scherrer(30, 0.05, 1.540598, instrument_deg=0.08) is None


def test_reflexe_und_vergleich():
    ref_peaks = [(12.0, 1000), (24.1, 450), (30.5, 200), (45.2, 120)]
    y = _pattern(ref_peaks + [(18.0, 150)])  # gemessene Probe: 18° ist eine Fremdphase
    r = core.reflexes(TT, y)
    pos = [round(x.two_theta, 1) for x in r]
    assert pos == [12.0, 18.0, 24.1, 30.5, 45.2]
    assert r[0].rel == pytest.approx(100) and r[2].rel == pytest.approx(45, abs=2)
    assert r[0].fwhm == pytest.approx(0.2, abs=0.02) and r[0].size_nm == pytest.approx(40, abs=5)
    ref = core.reflexes(TT, _pattern(ref_peaks + [(50.0, 300)], seed=1))  # Referenz hat 50° zusätzlich
    m, extra = core.compare(r, ref)
    assert [x.found is not None for x in m] == [True, True, True, True, False]
    assert [round(e.two_theta) for e in extra] == [18]
    assert core.exp_line(r, n=3) == "PXRD (Cu Kα): 2θ = 12.00 (100), 24.10 (45), 30.50 (20)°"


def test_reiter_referenz_sitzung(tmp_path):
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtWidgets

    from peakwerk import session
    from peakwerk.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    ref_peaks = [(12.0, 1000), (24.1, 450), (30.5, 200)]
    (tmp_path / "probe.xy").write_text("\n".join(f"{a} {b}" for a, b in zip(TT, _pattern(ref_peaks + [(18.0, 150)]))))
    (tmp_path / "ref.csv").write_text("2theta;I\n" + "\n".join(f"{a};{b}" for a, b in zip(TT, _pattern(ref_peaks, seed=3))))
    w = MainWindow()
    w.open_path(tmp_path / "probe.xy")  # .xy → PXRD-Reiter
    v = w.views[6]
    assert w.tabs.currentWidget() is v and len(v.refl) == 4
    v.set_reference(tmp_path / "ref.csv")
    assert "Referenz gefunden: 3/3" in v.metrics.text() and "Fremdphase?): 18.00°" in v.summary.text()
    assert [v.table.item(r, 5).text() for r in range(4)] == ["✓", "neu", "✓", "✓"]
    assert w.characterisation_text().endswith(v.exp_line() + ".")
    v.write_pdf(tmp_path / "x.pdf")
    session.save(w, tmp_path / "s.aprog")
    w2 = MainWindow()
    assert session.load(w2, tmp_path / "s.aprog") == []
    assert w2.views[6].state() == v.state() and w2.views[6].summary.text() == v.summary.text()


def test_schulter_ohne_breite_und_kristallitgroesse():
    """Kα2 auf der Flanke von Kα1: früher FWHM 0,0073° (halbe Schrittweite) → 1115 nm."""
    tt, y = core.load(Path(__file__).parent / "data" / "xrd" / "XRD-918-16_10.xrdml")
    refl = {round(r.two_theta, 2): r for r in core.reflexes(tt, y)}
    assert refl[26.68].fwhm == 0 and refl[26.68].size_nm is None
    assert abs(refl[26.62].fwhm - 0.077) < 0.002
    assert all(r.fwhm == 0 or r.fwhm > 0.07 for r in refl.values())
    assert max(r.size_nm for r in refl.values() if r.size_nm) < 120
