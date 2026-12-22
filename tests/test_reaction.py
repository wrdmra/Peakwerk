"""Reaktionsverfolgung: Kern gegen unabhängig erzeugte Daten, NIST-Referenz und Lehrbuchwerte; Dialog."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from pathlib import Path

import numpy as np
import pytest

from peakwerk import reaction as rx

T = np.linspace(0, 40, 12)
C0 = 0.5  # mol/L


def law(order, k, t=T, c0=C0):
    """[A](t) aus den integrierten Gesetzen, unabhängig vom Kern hingeschrieben."""
    if order == 0:
        return np.maximum(c0 - k * t, 0)
    if order == 1:
        return c0 * np.exp(-k * t)
    return 1 / (1 / c0 + k * t)


K = {0: 0.01, 1: 0.06, 2: 0.2}  # 80 bis 90 % Umsatz bei t = 40
HALF = {0: C0 / (2 * K[0]), 1: np.log(2) / K[1], 2: 1 / (K[2] * C0)}


@pytest.mark.parametrize("order", [0, 1, 2])
def test_ohne_rauschen_exakt_mit_einheiten(order):
    a = law(order, K[order])
    direct = rx.fit_order(T, a, order, yinf=0, conc_scale=1.0)
    conv = rx.fit_order(T, 1 - a / C0, order, yinf=1, conc_scale=C0)
    for f in (direct, conv):
        assert f.k == pytest.approx(K[order], rel=1e-4)
        assert f.half_life == pytest.approx(HALF[order], rel=1e-4)
    rel = rx.fit_order(T, 1 - a / C0, order, yinf=1)  # ohne c0: k/[A]0 bzw. k·[A]0
    assert rel.k == pytest.approx({0: K[0] / C0, 1: K[1], 2: K[2] * C0}[order], rel=1e-4)


@pytest.mark.parametrize("order", [0, 1, 2])
def test_ueberdeckung_95_prozent(order):
    a, hit, hit_half, n = law(order, K[order]), 0, 0, 150
    for seed in range(n):
        y = a + np.random.default_rng(seed).normal(0, 0.01 * C0, len(T))
        f = rx.fit_order(T, y, order, yinf=0, conc_scale=1.0)
        hit += f.k_ci[0] <= K[order] <= f.k_ci[1]
        hit_half += f.half_life_ci[0] <= HALF[order] <= f.half_life_ci[1]
    assert 0.90 <= hit / n <= 0.99 and 0.90 <= hit_half / n <= 0.99


@pytest.mark.parametrize("order", [0, 1, 2])
def test_richtige_ordnung_bei_hohem_umsatz(order):
    y = law(order, K[order]) + np.random.default_rng(1).normal(0, 0.002, len(T))
    res = rx.analyse(T, y, yinf=0, conc_scale=1.0)
    assert res.best() == order and not res.low_conversion


def test_hinweis_bei_geringem_umsatz():
    t = np.linspace(0, 5, 8)  # 1. Ordnung: 26 % Umsatz
    y = law(1, 0.06, t) + np.random.default_rng(2).normal(0, 0.001, len(t))
    res = rx.analyse(t, y, yinf=0, conc_scale=1.0)
    assert res.low_conversion and res.converted < 0.35


def test_nist_boxbod():
    """NIST StRD „BoxBOD“ (Box/Hunter/Hunter 1978): y = b1·(1 − exp(−b2·x)), zertifizierte Werte und Fehler."""
    f = rx.fit_order([1, 2, 3, 5, 7, 10], [109, 149, 149, 191, 213, 224], 1, y0=0.0)
    assert f.k == pytest.approx(0.54723748542, rel=1e-5)
    assert f.k_se == pytest.approx(0.10455993237, rel=1e-3)
    assert f.yinf == pytest.approx(213.80940889, rel=1e-5)
    assert f.yinf_se == pytest.approx(12.354515176, rel=1e-3)
    assert f.rss == pytest.approx(1168.0088766, rel=1e-6)


def test_lehrbuch_n2o5():
    """N2O5-Zerfall in flüssigem Brom (Atkins, Übungsdaten; aus dem Gedächtnis zitiert): 1. Ordnung, k ≈ 2,1e-3 s⁻¹."""
    res = rx.analyse([0, 200, 400, 600, 1000], [0.110, 0.073, 0.048, 0.032, 0.014], yinf=0, conc_scale=1.0)
    assert res.best() == 1
    assert res.fits[1].k == pytest.approx(2.1e-3, rel=0.03)


def test_integrale():
    # E: 3 H, P: 2 H → 3,0/3 = 1 Teil Edukt, 2,0/2 = 1 Teil Produkt
    assert rx.conversion([3.0, 1.5], [2.0, 3.0], 3, 2) == pytest.approx([0.5, 0.75])
    assert rx.against_standard([6.0], [18.0], 3, 9) == pytest.approx([1.0])
    with pytest.raises(ValueError):
        rx.conversion([0], [0], 1, 1)
    with pytest.raises(ValueError):
        rx.against_standard([1], [0], 1, 1)


@pytest.mark.parametrize("t,y,msg", [
    ([0, 1, 2], [1, .5, .2], "Zu wenige"),
    ([0, 2, 1, 3], [1, .5, .4, .2], "streng ansteigen"),
    ([0, 1, 1, 3], [1, .5, .4, .2], "streng ansteigen"),
    ([0, 1, 2, 3], [1, 1, 1, 1], "konstant"),
    ([0, 1, 2, 3], [1, np.nan, .4, .2], "Zahlen"),
    ([-1, 1, 2, 3], [1, .5, .4, .2], "negativ"),
])
def test_meldungen(t, y, msg):
    with pytest.raises(ValueError, match=msg):
        rx.analyse(t, y, yinf=0)


def _exp(folder: Path, date: int, start: str | None = None) -> Path:
    folder.mkdir(parents=True)
    (folder / "acqus").write_text(f"##$DATE= {date}\n##$TE= 303.15\n")
    if start:
        (folder / "audita.txt").write_text(f"\tstarted at {start},\n")
    return folder


def test_messzeiten(tmp_path):
    # Werte wie in einem TopSpin-Datensatz: DATE 1436424740 = 2015-07-09 08:52:20 +0200, Start 68 s davor
    a = _exp(tmp_path / "1", 1436424740, "2015-07-09 08:51:12.000 +0200")
    b = _exp(tmp_path / "2", 1436425340)
    t, mid = rx.acquisition_times([a])
    assert mid and t[0] == pytest.approx(1436424740 - 34)
    t, mid = rx.acquisition_times([a, b])  # nur ein audita.txt: für alle das Ende
    assert not mid and t[1] - t[0] == 600
    with pytest.raises(ValueError, match="Messzeit fehlt"):
        rx.acquisition_times([tmp_path])


def _app():
    from PySide6 import QtWidgets

    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


def test_dialog_einfuegen_rechnen_csv_sitzung(tmp_path):
    app = _app()
    from peakwerk.reaction_view import ReactionDialog

    d = ReactionDialog()
    d.mode.setCurrentIndex(rx.DIREKT)
    text = "t\tA\n" + "\n".join(f"{t:g}\t{a:.6f}".replace(".", ",") for t, a in zip(T, law(1, 0.06)))
    app.clipboard().setText(text)
    d.paste()
    d.value_unit.setCurrentText("mol/L")
    d.calculate()
    assert d.result.fits[1].k == pytest.approx(0.06, rel=1e-3)
    assert "0.06" in d.text.toPlainText() and "min⁻¹" in d.text.toPlainText()
    d.write_csv(tmp_path / "r.csv")
    assert "Residuum" in (tmp_path / "r.csv").read_text(encoding="utf-8-sig")
    other = ReactionDialog()
    other.restore(d.state())
    assert other.result.fits[1].k == pytest.approx(d.result.fits[1].k)
    d.set_rows([["0", "1"], ["1", ""]])
    d.calculate()
    assert d.result is None and "Zeile 2" in d.status.text()


def test_nmr_uebernahme_und_arrhenius(tmp_path):
    _app()
    from peakwerk.app import MainWindow
    from peakwerk.nmr import core
    from peakwerk.nmr.view import Dataset

    win = MainWindow()
    nmr = win.views[0]
    ppm = np.linspace(10, 0, 1001)
    for i, minutes in enumerate((20, 0, 10, 40, 30)):  # unsortiert geladen
        x = 1 - np.exp(-0.05 * minutes)
        y = np.zeros_like(ppm)
        y[np.argmin(abs(ppm - 7))] = 300 * (1 - x)  # Edukt, 3 H
        y[np.argmin(abs(ppm - 2))] = 200 * x  # Produkt, 2 H
        spec = core.Spectrum(path=_exp(tmp_path / str(i), 1_700_000_000 + minutes * 60), complex_data=y + 0j, ppm=ppm,
                             nucleus="1H", mhz=400, solvent=None, pulprog="zg30", title="", from_fid=False)
        nmr.sets.append(Dataset(spec, integrals=[[6.5, 7.5, 0.0], [1.5, 2.5, 0.0]]))
        nmr.list.addItem(str(i))
    nmr.ds = nmr.sets[0]
    win._tool("reaction_dialog")
    d = win._tool_dialogs["reaction_dialog"]
    d.nh[0].setValue(3)
    d.nh[1].setValue(2)
    d.import_nmr()
    d.calculate()
    assert d.result.fits[1].k == pytest.approx(0.05, rel=1e-4)
    assert d.temperature.value() == pytest.approx(303.15)
    d.order.setCurrentIndex(1)  # 0. Ordnung
    d.hand_over()
    assert "arrhenius_dialog" not in win._tool_dialogs and "s⁻¹" in d.status.text()
    d.order.setCurrentIndex(0)
    d.hand_over()
    rows = win._tool_dialogs["arrhenius_dialog"].values()
    assert rows[-1][:2] == pytest.approx([303.15, 0.05 / 60], rel=1e-4)  # dritte Spalte: u(k), freiwillig
    state = win.table_tool_state()["reaction_dialog"]
    win.restore_table_tools({"reaction_dialog": state})
    win._tool("reaction_dialog")
    assert win._tool_dialogs["reaction_dialog"].result.fits[1].k == pytest.approx(0.05, rel=1e-4)


def test_nullte_ordnung_ohne_erreichtes_plateau():
    y = law(0, K[0]) + np.random.default_rng(3).normal(0, 0.002, len(T))  # endet bei 20 % Rest
    res = rx.analyse(T, y)  # Plateau frei
    assert 0 not in res.fits and "Plateau" in res.errors[0]


def test_nullte_ordnung_freies_plateau_wenn_erreicht():
    t = np.linspace(0, 80, 17)  # k = 0.01: ab t = 50 ist das Edukt verbraucht
    y = law(0, K[0], t) + np.random.default_rng(4).normal(0, 0.002, len(t))
    f = rx.fit_order(t, y, 0, conc_scale=1.0)
    assert f.k == pytest.approx(K[0], rel=0.02) and abs(f.yinf) < 0.005
