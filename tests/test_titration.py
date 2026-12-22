"""Titration 1:1: Kern gegen Massenwirkungsgesetz, Handrechnung und Simulationen; Dialog."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pytest

from peakwerk import titration as ti

# (K / M⁻¹, [H]0 / M, höchstes [G]0 / M): K·[H]0 = 0,2 bis 2
CASES = [(10, 0.02, 0.4), (1e2, 5e-3, 0.05), (1e3, 1e-3, 1e-2), (1e4, 2e-4, 1.5e-3), (1e5, 2e-5, 1.5e-4),
         (1e6, 2e-6, 1.5e-5)]


def bisect_hg(k, h, g):
    """[HG] allein aus K = [HG]/([H][G]), ohne die quadratische Formel."""
    lo, hi = 0.0, min(h, g)
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if mid < k * (h - mid) * (g - mid) else (lo, mid)
    return lo


def titration(k, h0, gmax, n=15):
    h, g = np.full(n, h0), np.linspace(0, gmax, n)
    return h, g, np.array([bisect_hg(k, a, b) for a, b in zip(h, g)])


@pytest.mark.parametrize("k", [1e-2, 10, 1e4, 1e8, 1e12])
def test_quadratische_loesung_stabil(k):
    for h, g in ((1e-3, 1e-6), (1e-3, 1e-3), (1e-6, 1e-2)):
        assert ti.complex_conc(k, h, g) == pytest.approx(bisect_hg(k, h, g), rel=1e-9)


def test_verduennung_handrechnung():
    h, g = ti.dilution([0, 50], 500, 1e-3, 1e-2)
    assert h == pytest.approx([1e-3, 1e-3 * 10 / 11]) and g == pytest.approx([0, 1e-2 / 11])
    assert ti.dilution([50], 500, 1e-3, 1e-2, constant_host=True)[0] == pytest.approx([1e-3])
    with pytest.raises(ValueError):
        ti.dilution([-1], 500, 1e-3, 1e-2)


def test_runs_test_handrechnung():
    # ++++----: 2 Läufe, 2 von C(8,4) = 70 Anordnungen
    assert ti.runs_p([1, 1, 1, 1, -1, -1, -1, -1]) == pytest.approx(2 / 70)
    assert ti.runs_p([1, -1, 1, -1]) == pytest.approx(1.0)


@pytest.mark.parametrize("k,h0,gmax", CASES)
def test_nmr_ueberdeckung_und_verzerrung(k, h0, gmax):
    h, g, hg = titration(k, h0, gmax)
    y = np.array([7.0 + 0.5 * hg / h, 3.0 - 0.2 * hg / h])
    rng = np.random.default_rng(1)
    runs = [ti.analyse(h, g, y + rng.normal(0, 0.002, y.shape)) for _ in range(60)]
    cover = np.mean([r.log_k_lo <= np.log10(k) <= r.log_k_hi for r in runs])
    assert cover >= 0.88  # 95 % bei 60 Läufen: Standardabweichung 2,8 %
    assert abs(np.mean([r.log_k for r in runs]) - np.log10(k)) < 0.005
    assert runs[0].coef[0] == pytest.approx([7.0, 0.5, 7.5], abs=0.01)


def test_uv_mit_gastabsorption_und_verduennung():
    v = np.linspace(0, 200, 16)
    h, g = ti.dilution(v, 2000, 5e-5, 1e-3)
    hg = np.array([bisect_hg(2e4, a, b) for a, b in zip(h, g)])
    y = [5000 * (h - hg) + 12000 * hg + 800 * (g - hg), 9000 * (h - hg) + 2000 * hg + 100 * (g - hg)]
    r = ti.analyse(h, g, y, "optisch", guest_signal=True, temperature=298.15)
    assert r.k == pytest.approx(2e4, rel=1e-5)
    assert r.coef == pytest.approx(np.array([[5000, 12000, 800], [9000, 2000, 100]]), rel=1e-4)
    assert r.dg() == pytest.approx(-8.314462618 * 298.15 * np.log(2e4) / 1000, rel=1e-5)


def test_stoechiometrisch_nur_untergrenze():
    h, g, hg = titration(1e8, 1e-2, 2e-2)
    y = 7 + 0.5 * hg / h + np.random.default_rng(2).normal(0, 0.003, len(h))
    r = ti.analyse(h, g, y)
    assert r.log_k_hi == np.inf and r.log_k_lo < 8
    assert any("Untergrenze" in t for t, _ in r.warnings)


def test_zu_schwach_warnt():
    h, g, hg = titration(5, 1e-3, 2e-2)  # höchste Sättigung ~9 %
    y = 7 + 0.5 * hg / h + np.random.default_rng(3).normal(0, 0.001, len(h))
    r = ti.analyse(h, g, y)
    assert any("Höchste Sättigung" in t for t, _ in r.warnings)


def test_1_zu_2_faellt_in_den_residuen_auf():
    h, g = np.full(20, 1e-3), np.linspace(0, 1e-2, 20)
    k1, k2 = 1e4, 1e3
    frac = []
    for h0, g0 in zip(h, g):  # freies G aus der Massenbilanz durch Bisektion
        lo, hi = 0.0, g0
        for _ in range(200):
            x = (lo + hi) / 2
            q = 1 + k1 * x + k1 * k2 * x * x
            lo, hi = (lo, x) if x + h0 * (k1 * x + 2 * k1 * k2 * x * x) / q > g0 else (x, hi)
        frac.append((k1 * lo / q, k1 * k2 * lo * lo / q))
    f1, f2 = np.array(frac).T
    y = 7 + 0.6 * f1 + 0.1 * f2 + np.random.default_rng(4).normal(0, 0.001, 20)
    assert any("1:1" in t for t, _ in ti.analyse(h, g, y).warnings)


@pytest.mark.parametrize("h,g,y,text", [
    ([1e-3] * 3, [0, 1e-3, 2e-3], [1, 2, 3], "Zu wenige"),
    ([1e-3] * 5, [0, 1e-3, 2e-3, 3e-3, -1], [1, 2, 3, 4, 5], "negativ"),
    ([0] * 5, [0, 1e-3, 2e-3, 3e-3, 4e-3], [1, 2, 3, 4, 5], "größer als 0"),
    ([1e-3] * 5, [0, 1e-3, 2e-3, 3e-3, 4e-3], [1, 1, 1, 1, 1], "ändern sich nicht"),
    ([1e-3] * 5, [0, 1e-3, 2e-3, 3e-3, 4e-3], [1, np.nan, 2, 3, 4], "Zahlen"),
])
def test_eingaben(h, g, y, text):
    with pytest.raises(ValueError, match=text):
        ti.analyse(h, g, y)


# ----------------------------------------------------------------- Dialog
def _app():
    from PySide6 import QtWidgets

    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


def test_dialog_einfuegen_uebernahme_sitzung(tmp_path):
    app = _app()
    from peakwerk.app import MainWindow
    from peakwerk.nmr import core
    from peakwerk.nmr.view import Dataset

    win = MainWindow()
    win._tool("titration_dialog")
    d = win._tool_dialogs["titration_dialog"]
    h, g, hg = titration(500, 2e-3, 2e-2, n=10)
    # [H]0 und [G]0 in mM, zwei Signale; die Signalzahl ergibt sich aus der Zwischenablage
    app.clipboard().setText("H\tG\ta\tb\n" + "\n".join(
        f"2\t{1000 * b:.6f}\t{7 + 0.5 * c / a:.8f}\t{3 - 0.2 * c / a:.8f}" for a, b, c in zip(h, g, hg)))
    d.paste()
    assert d.signals.value() == 2
    d.species.setChecked(True)
    d.calculate()
    assert d.result.k == pytest.approx(500, rel=1e-4), d.status.text()
    assert "K_a = 500 M⁻¹" in d.text.toPlainText()
    d.copy_result()
    assert "K_a" in app.clipboard().text()
    d.write_csv(tmp_path / "t.csv")
    assert "[H]0 / M;[G]0 / M" in (tmp_path / "t.csv").read_text(encoding="utf-8-sig")

    state = win.table_tool_state()["titration_dialog"]
    win.restore_table_tools({"titration_dialog": state})
    win._tool("titration_dialog")
    d = win._tool_dialogs["titration_dialog"]
    assert d.result.k == pytest.approx(500, rel=1e-4) and d.species.isChecked()

    # NMR-Übernahme: Dublett um 7,3 ppm → Mitte
    nmr = win.views[0]
    ppm = np.linspace(10, 0, 10001)
    for i, shift in enumerate((7.30, 7.40)):
        y = sum(np.exp(-(((ppm - shift - off) / 0.004) ** 2)) for off in (-0.004, 0.004))
        spec = core.Spectrum(path=tmp_path / str(i), complex_data=y + 0j, ppm=ppm, nucleus="1H", mhz=400,
                             solvent=None, pulprog="zg30", title="", from_fid=False)
        nmr.sets.append(Dataset(spec))
        nmr.list.addItem(str(i))
    nmr.ds = nmr.sets[0]
    d.set_rows([])
    d.where.setText("-0,5-9")
    d.import_spectra()  # negatives Fensterende und Dezimalkomma
    assert float(d.rows()[0][3]) == pytest.approx(7.30, abs=2e-3), d.status.text()
    d.where.setText("7.0-7.7")
    d.import_spectra()
    rows = [r for r in d.rows() if any(r)]
    assert d.signals.value() == 1, d.status.text()
    assert [float(r[3]) for r in rows] == pytest.approx([7.30, 7.40], abs=2e-3)

    # UV/Vis: Einzelpunkt je Aufruf
    uv = win.views[3]
    uv.x, uv.y = np.array([300.0, 400.0]), np.array([0.2, 0.4])
    uv.path = tmp_path / "a.csv"
    d.kind.setCurrentIndex(1)
    d.set_rows([["2", "0"], ["2", "1"]])
    d.where.setText("350; 400")
    d.import_spectra()
    d.import_spectra()
    assert d.rows()[1][3:5] == ["0.3", "0.4"], d.status.text()

    # Volumina statt Konzentrationen; unvollständige Eingabe meldet statt abzustürzen
    d.input.setCurrentIndex(1)
    d.set_rows([["", "", "0", "0.1"], ["", "", "50", "0.2"]])
    d.signals.setValue(1)
    d.calculate()
    assert d.result is None and "Startvolumen" in d.status.text()
