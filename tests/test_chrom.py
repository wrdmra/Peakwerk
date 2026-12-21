import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

from peakwerk.chrom import core  # noqa: E402

T = np.arange(0, 15, 0.005)  # min, 0,3 s Abstand


def _g(t0, area, sigma=0.03):
    """Gauß-Peak mit Fläche ``area`` (Signal·min)."""
    return area / (sigma * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((T - t0) / sigma) ** 2)


def _chrom(seed=0):
    rng = np.random.default_rng(seed)
    y = _g(1.0, 5.0) + _g(5.32, 98.0) + _g(5.55, 1.0) + _g(9.8, 1.0) + 0.5 * T  # Lösungsmittelpeak, Drift
    return y + rng.normal(0, 0.05, len(T))


@pytest.mark.parametrize("fraction", [50, 90, 98])
def test_area_recovery(fraction):
    errors = []
    for seed in range(11, 16):
        y = _g(4, fraction) + _g(8, 100 - fraction) + 0.5 * T
        y += np.random.default_rng(seed).normal(0, 0.05, len(T))
        peaks = core.find(T, y)
        assert len(peaks) == 2
        errors.append(peaks[0].pct - fraction)
    print(f"Chrom {fraction}% max |Δ| = {max(map(abs, errors)):.4f} Prozentpunkte")
    assert all(abs(e) <= 0.4 for e in errors)


def test_peaks_and_purity():
    y = _chrom()
    peaks = core.find(T, y, t_from=1.5)  # Totzeit/Lösungsmittel auslassen
    assert [round(p.rt, 2) for p in peaks] == [5.32, 5.55, 9.8]
    main = core.main_peak(peaks)
    assert main.pct == pytest.approx(98.0, abs=0.4)  # Nachbar bei 5.55 per Lotfällung getrennt
    assert peaks[2].pct == pytest.approx(1.0, abs=0.15)
    assert core.exp_line(peaks, "HPLC", "254 nm", "C18, MeCN/H2O 60:40") == \
        f"HPLC (C18, MeCN/H2O 60:40, 254 nm): tR = 5.32 min, purity {main.pct:.1f}% (area)"
    assert len(core.find(T, y)) == 4  # ohne Zeitfenster auch der Lösungsmittelpeak


def test_seconds_and_noise(tmp_path):
    f = tmp_path / "c.csv"
    y = _chrom(1)
    f.write_text("s;mAU\n" + "\n".join(f"{a * 60:.2f};{b:.4f}".replace(".", ",") for a, b in zip(T, y)))
    t, y2 = core.load(f)
    assert t.max() == pytest.approx(T.max(), abs=0.01)
    assert core.noise(y2) == pytest.approx(0.05, rel=0.15)


def test_view_session_pdf(tmp_path):
    from PySide6 import QtWidgets

    from peakwerk import session
    from peakwerk.app import MainWindow
    from peakwerk.chrom.view import ChromView

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    v = w.views[4]
    assert isinstance(v, ChromView)
    f = tmp_path / "c.csv"
    f.write_text("min,mAU\n" + "\n".join(f"{a},{b}" for a, b in zip(T, _chrom())))
    w.tabs.setCurrentWidget(v)
    w.open_path(f)  # CSV im HPLC/GC-Reiter → Chromatogramm
    assert v.path == f and w.views[1].path is None and len(v.peaks) == 4
    v.t_from.setValue(1.5)
    v.detector.setText("254 nm")
    v._line()
    assert len(v.peaks) == 3 and v.exp_line().startswith("HPLC (254 nm): tR = 5.32 min, purity 98.")
    assert "HPLC (254 nm)" in w.characterisation_text()
    assert v.table_text().count("\n") == 3
    v.write_pdf(tmp_path / "c.pdf")
    assert (tmp_path / "c.pdf").read_bytes().startswith(b"%PDF-")
    s = tmp_path / "a.aprog"
    session.save(w, s)
    w2 = MainWindow()
    assert session.load(w2, s) == []
    assert w2.views[4].exp_line() == v.exp_line()


def test_enantiomere_ee_und_aufloesung():
    from peakwerk.chrom import core as cc

    t = np.arange(0, 20, 0.005)
    y = 100 * np.exp(-0.5 * ((t - 12.3) / 0.1) ** 2) + 2.5 * np.exp(-0.5 * ((t - 14.1) / 0.1) ** 2)
    y = y + np.random.default_rng(0).normal(0, 0.01, len(t))
    pk = cc.find(t, y)
    ee, a, b, rs = cc.enantiomers(pk)
    assert ee == pytest.approx(100 * 97.5 / 102.5, abs=0.3) and a.rt == pytest.approx(12.3, abs=0.01)
    assert rs > 1.5
    line = cc.exp_line(pk, "HPLC", "220 nm", "Chiralpak AD-H, hexane/iPrOH 90:10", chiral=True)
    assert line.startswith("HPLC (Chiralpak AD-H, hexane/iPrOH 90:10, 220 nm): tR (major) = 12.30 min, tR (minor) = 14.1")
    assert line.endswith(" min, 95% ee")
    assert cc.enantiomers(pk[:1]) is None


@pytest.mark.parametrize("head, scale", [("Time (s)\tSignal", 60), ("Time [min]\tSignal", 1), ("RT sec,Signal", 60),
                                         ("Zeit [min];Signal", 1), ("Time\tSignal", 1)])
def test_load_zeiteinheit_aus_kopf(tmp_path, head, scale):
    sep = ";" if ";" in head else "," if "," in head else "\t"
    t_min = np.linspace(0, 10, 50)  # Ende 10 min = 600 s: ohne Kopf käme „min“ (Rückfall), mit „s“ wird geteilt
    f = tmp_path / "c.txt"
    f.write_text(head + "\n" + "\n".join(f"{x * scale if scale != 1 else x:.4f}{sep}{x:.3f}" for x in t_min))
    t, _ = core.load(f)
    assert t.max() == pytest.approx(10, rel=1e-3)


def test_load_rueckfall_sekunden_ohne_kopf(tmp_path):
    f = tmp_path / "c.txt"
    f.write_text("\n".join(f"{x}\t{x}" for x in np.linspace(0, 600, 30)))
    assert core.load(f)[0].max() == pytest.approx(10)


def test_nan_zelle_verschluckt_nicht_alle_peaks(tmp_path):
    x = np.linspace(0, 10, 1000)
    y = np.exp(-((x - 5) / 0.1) ** 2)
    y[10] = np.nan
    p = tmp_path / "c.csv"
    p.write_text("\n".join(f"{a};{b}" for a, b in zip(x, y)))
    assert len(core.find(*core.load(p))) == 1
