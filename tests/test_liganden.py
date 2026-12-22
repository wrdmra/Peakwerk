import math

import numpy as np
import pytest

from peakwerk import liganden, partikel

X = np.linspace(4.5, 6.2, 1700)


def lor(x0, w, area):
    return area * (w / 2) / math.pi / ((X - x0) ** 2 + (w / 2) ** 2)


def spectrum(f, wide=0.08, shift=0.08, snr=200, seed=1):
    y = lor(5.34, 0.012, 1 - f) + lor(5.34 + shift, wide, f)
    return y + np.random.default_rng(seed).normal(0, y.max() / snr, X.size)


@pytest.mark.parametrize("f", [0.3, 0.7])
def test_anteil_aus_ueberlagerten_linien(f):
    r = liganden.split(X, spectrum(f), 4.8, 5.9)
    assert r.ok, r.reason
    assert abs(r.f - f) <= 2 * r.u
    assert r.u < 0.04
    assert r.lo <= r.f <= r.hi


def test_nur_eine_linie_ergibt_nichts():
    for wide in (0.012, 0.08):
        y = lor(5.34, wide, 1) + np.random.default_rng(2).normal(0, 0.05, X.size)
        r = liganden.split(X, y, 4.8, 5.9)
        assert not r.ok and r.reason


def test_krumme_basislinie_verbreitert_die_unsicherheit():
    y = spectrum(0.6, wide=0.06)
    flat = liganden.split(X, y, 4.8, 5.9)
    bent = liganden.split(X, y + 0.05 * y.max() * ((X - 5.35) / 0.55) ** 2, 4.8, 5.9)
    assert bent.u > 3 * flat.u
    assert abs(bent.f - 0.6) <= 2 * bent.u


def test_diffusion_beider_anteile_und_hinweis():
    delta, big = 0.004, 0.1
    g = np.linspace(0.02, 0.4, 8)
    from peakwerk.nmr import dosy

    b = dosy.b_value(g, delta, big)
    rows = [lor(5.34, 0.012, 0.5) * math.exp(-8e-10 * q) + lor(5.42, 0.08, 0.5) * math.exp(-1e-10 * q) for q in b]
    r = liganden.split(X, rows[0], 4.8, 5.9)
    broad, free = liganden.diffusion(r, X[::-1], [y[::-1] for y in rows], g, delta, big)
    assert broad[0] == pytest.approx(1e-10, rel=0.03) and free[0] == pytest.approx(8e-10, rel=0.03)
    assert "stützt" in liganden.dosy_note(broad, free)
    assert "nicht belegt" in liganden.dosy_note(free, free)
    assert "nur ein Hinweis" in liganden.dosy_note(None, None)


def test_belegung_handrechnung():
    # c_L = 10 mmol/L · (4,0/2)/(9,0/9) = 20 mmol/L; N = 0,75 · 20000 µmol/L / 100 µmol/L = 150;
    # A = π·(4 nm)² = 50,265 nm²; σ = 150/50,265 = 2,984 nm⁻²
    c = liganden.coverage(4.0, 2, 9.0, 9, 10.0, 0.75, 4.0, c_particle=100.0, ud=0.2)
    assert c.c_ligand == pytest.approx(20.0)
    assert c.n == pytest.approx(150.0)
    assert c.sigma == pytest.approx(2.984, abs=1e-3)
    assert c.u_n == 0
    assert c.u_sigma == pytest.approx(c.sigma * 2 * 0.2 / 4.0)  # σ ∝ d⁻²


def test_durchmesser_korreliert():
    kw = dict(rho=5.81, ud=0.2)
    mass = liganden.coverage(4.0, 2, 9.0, 9, 10.0, 1.0, 4.0, mass_conc=10.0, **kw)
    # c = 10 g/L / (5,81e-21 g/nm³ · π/6 · 64 nm³ · N_A) = 85,29 µmol/L
    assert mass.c_particle == pytest.approx(85.29, rel=1e-3)
    assert mass.m == 1 and mass.u_sigma / mass.sigma == pytest.approx(0.05)
    assert mass.u_n / mass.n == pytest.approx(0.15)
    yu = liganden.coverage(4.0, 2, 9.0, 9, 10.0, 1.0, 4.0, c_particle=100.0, p=-2.65, **kw)
    assert yu.u_sigma / yu.sigma == pytest.approx(0.65 * 0.05)  # σ ∝ d^(b−2)
    # TGA ∝ ρ·d, NMR aus der Masse ebenfalls: d kürzt sich im Verhältnis weg
    z, u = liganden.compare_tga(mass, mass.sigma, 0.02, 4.0, 0.2, 5.81, 0.1)
    assert z == 0 and u == pytest.approx(0.02)


def test_geometrie_wie_tga():
    d_tem = np.array([3.0, 4.0, 5.0])
    d, ud, _, curve = partikel.core_diameter({}, d_tem, 3.3)
    assert d == pytest.approx(partikel.sauter(d_tem)) and not curve
    assert ud == pytest.approx(1 / math.sqrt(3))
    assert partikel.core_diameter({}, np.array([]), 3.3)[::3] == (3.3, True)


def test_blatt_zeilen_und_veraltet():
    nmr = dict(i_l=4.0, h_l=2, i_s=9.0, h_s=9, c_s=10.0, from_fit=True, f=0.75, u_f=0.05, u_i=3, u_cs=1,
               c_source="hand", c_value=100.0, u_c=10, note="x")
    state = {"nmr": nmr, "tga": {"d": 4.0, "u_d": 0.2}}
    rows = partikel.rows({}, {}, state)
    assert [r[1].split(" ")[0].replace(",", ".") for r in rows] == ["75", "150", "3.0"], [r[1] for r in rows]
    assert "kugelförmige" in rows[2][2]
    assert all(r[1] == partikel.NONE and "Veraltet" in r[2] for r in partikel.rows({}, {}, {**state, "nmr_stale": True}))
    failed = partikel.rows({}, {}, {**state, "nmr": {**nmr, "f": None, "reason": "Signale nicht trennbar"}})
    assert all(r[1] == partikel.NONE for r in failed)


def test_dialog_uebernimmt_und_erkennt_veraltetes(tmp_path):
    from pathlib import Path

    from PySide6 import QtWidgets

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk import liganden_view, session
    from peakwerk.app import MainWindow
    from peakwerk.nmr import core
    from peakwerk.nmr.view import Dataset

    y = spectrum(0.4)
    ppm = X[::-1].copy()
    spec = core.Spectrum(Path(tmp_path / "s"), y[::-1].astype(complex), ppm, "1H", 400.0, "CDCl3", "zg", "", False,
                         derived=True)
    win = MainWindow()
    view = win.views[0]
    view.add(Dataset(spec, integrals=[(4.8, 5.9, 2.0), (4.5, 4.7, 1.0)]))
    view.list.setCurrentRow(0)
    view.vb.setXRange(4.8, 5.9, padding=0)
    dlg = liganden_view.show(win)
    dlg.decompose()
    assert dlg.result.ok, dlg.result.reason
    assert not dlg.take()  # ohne Konzentrationen keine Werte
    dlg.c_s.setValue(10)
    dlg.c_value.setValue(100)
    win.blatt["tga"] = {"d": 4.0}
    view.add(Dataset(spec, integrals=[(4.8, 5.9, 2.0), (4.5, 4.7, 1.0)]))
    view.list.setCurrentRow(1)
    assert not dlg.take() and "neu zerlegen" in dlg.text.text()  # Anteil und Integrale aus verschiedenen Spektren
    view.list.setCurrentRow(0)
    assert dlg.take()
    n = win.blatt["nmr"]
    assert not liganden_view.is_stale(win, n)
    sheet = win._blatt_dialog
    cells = [r[1] for r in sheet.rows() if "NMR" in r[0]]
    assert len(cells) == 3 and partikel.NONE not in cells
    spec.real = spec.real * 1.0
    spec.real[spec.window(5.3, 5.4)] *= 1.2
    assert liganden_view.is_stale(win, n)
    sheet.refresh()
    assert all(r[1] == partikel.NONE for r in sheet.rows() if "NMR" in r[0])
    win.blatt = {}
    win.hide()


def test_veroeffentlichte_beispiele_geometrie_und_dosy():
    """Ligand Exchange and Binding at the Surface of PbS QDs, ACS Nano 2025, doi 10.1021/acsnano.5c03943
    (PMC12333426): 158 Oleat je Teilchen, d = 3,6 nm (Diffusometrie), 3,9 nm⁻²; D gebunden 1,3 ± 0,1, frei
    7,1 ± 0,2 (10⁻¹⁰ m²/s). Kroupa et al., Nat. Commun. 2017, 8, 15257: ~100 je Teilchen, 3,2 nm, 3,1 nm⁻².
    Integrale sind in beiden nicht angegeben, geprüft werden daher nur Geometrie und DOSY-Aussage."""
    for n, d, sigma in ((158, 3.6, 3.9), (100, 3.2, 3.1)):
        c = liganden.coverage(n, 1, 1, 1, 0.15, 1.0, d, c_particle=150.0)  # c_Ligand = n · c_Teilchen
        assert c.n == pytest.approx(n)
        assert c.sigma == pytest.approx(sigma, abs=0.05)
    assert "stützt" in liganden.dosy_note((1.3e-10, 0.1e-10), (7.1e-10, 0.2e-10))
