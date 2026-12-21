import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pathlib import Path

import numpy as np
import pytest

from peakwerk.ms import core, lcms

DATA = Path(__file__).parent / "data" / "ms"


def _mzxml(path, scans):
    """Selbstgebautes mzXML: scans = Liste von (Zeit s, Stufe, Vorläufer oder None, [(mz, int), ...])."""
    import base64
    out = ['<?xml version="1.0"?><mzXML><msRun>']
    for i, (t, lvl, pre, peaks) in enumerate(scans):
        raw = base64.b64encode(np.array(peaks, ">f4").tobytes()).decode()
        out.append(f'<scan num="{i}" msLevel="{lvl}" polarity="+" retentionTime="PT{t}S">'
                   + (f"<precursorMz>{pre}</precursorMz>" if pre else "")
                   + f'<peaks precision="32" byteOrder="network" pairOrder="m/z-int">{raw}</peaks></scan>')
    path.write_text("".join(out) + "</msRun></mzXML>")
    return path


@pytest.fixture
def lc_file(tmp_path):
    # 200.0 eluiert bei 10 s, 300.0 bei 20 s; 100.0 ist konstanter Untergrund
    scans = [(t, 1, None, [(100.0, 50.0), (200.0, 1000.0 * (abs(t - 10) < 1)), (300.0, 800.0 * (abs(t - 20) < 1))])
             for t in range(0, 31, 2)]
    scans.insert(3, (5.5, 2, 250.0, [(55.0, 10.0), (77.0, 30.0)]))
    return _mzxml(tmp_path / "lc.mzXML", scans)


def test_eic_und_spektrum_am_peak(lc_file):
    r = lcms.read_run(lc_file)
    assert r.is_lc and len(r.ms1()) == 16
    t, y = r.eic(200.0, 10)
    assert t[np.argmax(y)] == 10
    assert r.eic(300.0, 10)[0][np.argmax(r.eic(300.0, 10)[1])] == 20
    tt, tic = r.tic()
    assert tic.max() > 1000 and r.bpc()[1].max() == 1000
    x, yy = r.spectrum(19, 21)
    assert x[np.argmax(yy)] == pytest.approx(300.0)
    x, yy = r.spectrum(9, 11, bg=(0, 4))  # Untergrund (100.0) fällt weg
    assert 100.0 not in np.round(x, 1) and x[np.argmax(yy)] == pytest.approx(200.0)


def test_ms2_liste_und_direkteinspritzung(lc_file):
    r = lcms.read_run(lc_file)
    assert r.ms2_list() == [(3, 5.5, 250.0)]
    assert r.scan(3)[0].tolist() == pytest.approx([55.0, 77.0])
    x, y = r.spectrum()  # ohne Bereich = wie read_spectrum
    x2, y2 = core.read_spectrum(lc_file)
    assert np.allclose(x, x2) and np.allclose(y, y2)


def test_mzml_echt():
    r = lcms.read_run(DATA / "tiny.pwiz.1.1.mzML")
    assert r.rt.tolist() == pytest.approx([353.43, 359.43, 42.05])  # Minuten und Sekunden
    assert [round(p, 2) for _, _, p in r.ms2_list()] == [445.34]
    assert r.majority_polarity() == 1
    x, y = r.spectrum()
    assert np.allclose(x, core.read_spectrum(DATA / "tiny.pwiz.1.1.mzML")[0])


def test_eic_vorschlag():
    f = core.parse_formula("C13H18O2")
    assert lcms.eic_masses(f) == pytest.approx([core.mz(f, "[M+H]+"), core.mz(f, "[M+Na]+")])
    assert lcms.eic_masses(f, False) == pytest.approx([core.mz(f, "[M-H]-")])


@pytest.mark.slow
def test_gui_laden_bereich_sitzung(lc_file):
    from PySide6 import QtWidgets
    from peakwerk.ms.view import MsView
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = MsView()
    v.open_path(lc_file)
    assert v.chrom.isVisibleTo(v) and v.results.isTabVisible(3)
    v.region.setRegion((19, 21))
    v._range_changed()
    assert v.x[np.argmax(v.y)] == pytest.approx(300.0)
    v.formula.setText("C2H6O")
    v.eic_from_formula()
    assert len(v.eic_curves) == 2
    s = v.state()
    w = MsView()
    w.restore(s, lc_file)
    assert w.region.getRegion() == pytest.approx((19, 21)) and w.eic_text.text() == v.eic_text.text()
    w.restore({"formula": "C2H6O"}, None)  # alte Sitzung ohne "lc"


def test_defektes_mzxml_und_leere_scans(tmp_path):
    p = tmp_path / "kaputt.mzXML"
    p.write_text("<mzXML><msRun><scan msLevel='1'")
    for read in (lcms.read_run, core.read_spectrum):
        with pytest.raises(ValueError):
            read(p)
    empty = np.zeros(0)
    r = lcms.Run(np.array([0.0, 1.0]), np.array([1, 1]), np.array([1, 1]), np.full(2, np.nan),
                 [np.array([100.0]), empty], [np.array([5.0]), empty])
    assert list(r.spectrum(0, 0, bg=(1, 1))[0]) == [100.0]


def test_ansicht_nullspektrum_und_gemessenes_mz(tmp_path):
    from PySide6 import QtWidgets

    from peakwerk.ms.view import MsView
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = MsView()
    for name, text in (("a.csv", "100;1\n200;9\n"), ("b.csv", "300;9\n400;1\n")):
        (tmp_path / name).write_text(text, encoding="utf-8-sig")
        v.open_path(tmp_path / name)
    assert v.found.text() == "300.0000" and len(v.x) == 2 and app
    v._show_spectrum(np.zeros(0), np.zeros(0))  # leerer Scan stürzt nicht ab
