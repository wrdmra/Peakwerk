"""W5: Referenz abziehen, Streuuntergrund, innerer Filter, Raman-Lage; Rechnung und Oberfläche mit künstlichen
Spektren bekannter Anteile."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pytest

from peakwerk import verrechnen as v
from peakwerk.pl import core as plc

X = np.arange(250.0, 801.0, 1.0)


def gauss(x, mu, s, h):
    return h * np.exp(-0.5 * ((x - mu) / s) ** 2)


def scatter(x, n=3.2, a=0.2, b=0.0):
    return a * (x / 600.0) ** -n + b


def test_faktor_und_abzug_mit_rauschen():
    rng = np.random.default_rng(1)
    ref = gauss(X, 280, 20, 1.0) + 0.05
    y = gauss(X, 450, 30, 0.8) + 0.62 * ref + rng.normal(0, 0.002, X.size)
    k, se = v.suggest_factor(X, y, X, ref, (260.0, 320.0))
    assert k == pytest.approx(0.62, abs=4 * se) and 0 < se < 0.001
    _, d, info = v.apply(X, y, {"sub": {"k": 0.62}}, (X, ref))
    assert np.std(d - gauss(X, 450, 30, 0.8)) == pytest.approx(0.002, rel=0.2)
    assert info["cut"] is False and info["negative"][0] > 0  # Rauschen um null wird gemeldet


def test_teilueberlappung_ohne_extrapolation_und_eingaben_unveraendert():
    ref_x = np.arange(300.0, 500.5, 0.7)
    ref = gauss(ref_x, 400, 40, 1.0)
    y = 0.5 * gauss(X, 400, 40, 1.0)
    before = y.copy()
    x, d, info = v.apply(X, y, {"sub": {"k": 0.5}}, (ref_x[::-1], ref[::-1]))
    assert x.min() >= 300 and x.max() <= ref_x.max() and info["cut"]
    assert np.abs(d).max() < 1e-3 and np.array_equal(y, before)
    with pytest.raises(ValueError):
        v.apply(X, y, {"sub": {"k": 1.0}}, (X + 1000, X))
    with pytest.raises(ValueError):
        v.apply(X, y, {"sub": {"k": 1.0}}, None)
    with pytest.raises(ValueError):
        v.suggest_factor(X, y, ref_x, ref, (600.0, 700.0))


def test_saettigung_gekennzeichnet():
    y = gauss(X, 300, 15, 3.6) + 0.1
    _, _, info = v.apply(X, y, {"sub": {"k": 1.0, "flag_saturation": True}}, (X, 0.1 * np.ones_like(X)))
    (lo, hi), = info["saturated"]
    assert 280 < lo < 300 < hi < 320


@pytest.mark.parametrize("n,offset,b", [(4.0, False, 0.0), (2.3, False, 0.0), (1.1, True, 0.03)])
def test_streuuntergrund_findet_n_mit_rauschen(n, offset, b):
    rng = np.random.default_rng(2)
    y = gauss(X, 350, 20, 0.7) + scatter(X, n, 0.2, b) + rng.normal(0, 0.001, X.size)
    fit = v.fit_scatter(X, y, 500, 800, offset)
    if n < 4:
        assert fit["n"] == pytest.approx(n, abs=max(4 * fit["sn"], 0.02))
        assert not fit["warnings"]
    else:
        assert fit["n"] == pytest.approx(4.0, abs=0.05)
    x, d, info = v.apply(X, y, {"scatter": {"lo": 500, "hi": 800, "offset": offset}})
    assert np.abs(d[x > 500]).max() < 0.01
    assert d[np.argmin(np.abs(x - 350))] == pytest.approx(0.7, abs=0.02)


def test_streuung_gegenbeispiele():
    with pytest.raises(ValueError):  # zu wenige Punkte
        v.fit_scatter(X, scatter(X), 500, 505)
    with pytest.raises(ValueError):  # steigt nach lang: keine Streuung
        v.fit_scatter(X, -scatter(X), 500, 800)
    assert "short" in v.fit_scatter(X, scatter(X), 600, 700)["warnings"]
    steep = v.fit_scatter(X, scatter(X, n=6.0), 500, 800)
    assert steep["n"] == 4.0 and "bound" in steep["warnings"] and steep["sn"] is None
    band = v.fit_scatter(X, scatter(X) + gauss(X, 600, 20, 0.3), 450, 800)
    assert "fit" in band["warnings"]


def test_innerer_filter_gegen_formel():
    em = gauss(X, 500, 30, 100.0)[150:]
    x = X[150:]
    ax = np.arange(200.0, 901.0, 2.0)
    ay = gauss(ax, 350, 30, 0.3) + gauss(ax, 500, 20, 0.1)
    out, info = v.inner_filter(x, em, ax, ay, 350.0)
    i = np.argmin(np.abs(x - 500))
    assert out[i] / em[i] == pytest.approx(10 ** ((0.3 + 0.1) / 2), rel=1e-3)
    assert info["a_ex"] == pytest.approx(0.3, rel=1e-3) and not info["over"]
    half, _ = v.inner_filter(x, em, ax, 2 * ay, 350.0, d=2.0)  # 2-cm-Messung auf 1 cm
    assert np.allclose(half, out)
    assert v.inner_filter(x, em, ax, 4 * ay, 350.0)[1]["over"]
    for bad in ((ax[ax < 600], ay[ax < 600], 350.0), (ax, ay, 0.0), (ax, ay, 190.0)):
        with pytest.raises(ValueError):
            v.inner_filter(x, em, *bad)


def test_quantenausbeute_ohne_doppelkorrektur():
    """Modell der Küvettenmitte: F ∝ Φ·A·10^(−A/2); nach der Korrektur F ∝ Φ·A, Ergebnis unabhängig von A."""
    for a in (0.02, 0.2, 0.5):
        f_corr = 0.5 * a * np.log(10) * 1000
        a_ref, f_ref = 1e-4, 0.8 * (1 - 10 ** -1e-4) * 1000
        assert plc.quantum_yield(f_corr, a, 1.4, f_ref, a_ref, 1.4, 0.8, corrected=True) == pytest.approx(0.5, rel=1e-6)


def test_raman_lage():
    assert v.raman_position(350.0, 3400.0) == pytest.approx(397.3, abs=0.1)
    water, = v.solvent_raman(350.0, "H2O")
    assert water[0] < 397.3 < water[1]
    assert len(v.solvent_raman(350.0, "MeCN")) == 2
    assert not v.solvent_raman(0.0, "H2O") and not v.solvent_raman(350.0, "unbekannt")


# ------------------------------------------------------------ Oberfläche


def app():
    from PySide6 import QtWidgets

    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


def csv(path, x, y, head="Wellenlänge (nm),Abs"):
    path.write_text(head + "\n" + "\n".join(f"{a:g},{b:.6f}" for a, b in zip(x, y)), encoding="utf-8")
    return path


def test_uv_rezept_basislinie_rueckgaengig_sitzung(tmp_path):
    app()
    from peakwerk.uv.view import UvView

    ref = gauss(X, 280, 20, 0.6) + 0.02
    probe = gauss(X, 450, 30, 0.5) + 0.5 * ref
    p, r = csv(tmp_path / "probe.csv", X, probe), csv(tmp_path / "leer.csv", X, ref)
    content = p.read_bytes()
    view = UvView()
    view.open_path(p)
    calc = {"sub": {"k": 0.5, "window": None, "spectrum": ""}}
    base = {"method": "poly", "order": 1, "anchors": [], "exclude": [[400, 500]]}
    view.set_calc(calc, r)
    view.set_baseline(base)
    after = view.y.copy()
    other = UvView()  # umgekehrte Reihenfolge: dasselbe Ergebnis (Referenz immer vor Basislinie)
    other.open_path(p)
    other.set_baseline(base)
    other.set_calc(calc, r)
    assert np.allclose(other.y, after, atol=1e-5)
    view.baseline_undo.undo()  # Basislinie
    view.baseline_undo.undo()  # Verrechnung
    assert view.calc is None and np.allclose(view.y, probe, atol=1e-5)
    view.baseline_undo.redo()
    assert np.allclose(view.y, probe - 0.5 * ref, atol=1e-5)
    assert p.read_bytes() == content
    state = view.state()
    again = UvView()
    again.restore(state, p, r)
    assert np.allclose(again.y, view.y) and again.blank == r
    assert any("leer.csv" in line for line in again.calc_lines())
    missing = UvView()
    missing.restore(state, p, None)
    r.unlink()
    missing.recompute()
    assert np.allclose(missing.y, probe, atol=1e-5) and "NICHT" in missing.calc_lines()[0]
    assert missing.state()["calc"] and missing.state()["blank"] == str(r)  # Rezept geht nicht verloren
    old = {k: s for k, s in state.items() if k not in ("calc", "blank")}
    plain = UvView()
    plain.restore(old, p)
    assert plain.calc is None and np.allclose(plain.y, probe, atol=1e-5) and not plain.calc_hint.text()
    view.open_path(p)
    assert view.calc is None


def test_fluoreszenz_innerer_filter_sitzung(tmp_path):
    app()
    from peakwerk.pl.view import PlView

    x = np.arange(380.0, 701.0, 1.0)
    em = gauss(x, 500, 30, 1000.0)
    ax = np.arange(250.0, 801.0, 1.0)
    ay = gauss(ax, 360, 30, 0.2)
    p = csv(tmp_path / "em.csv", x, em, "Wellenlänge (nm),Intensität")
    view = PlView()
    view.absorption = lambda: (ax, ay)
    view.absorption_info = lambda: ("uv.csv", 1.0, False)
    view.open_path(p)
    view.lam_ex.setValue(360)
    view.set_calc({"ife": view.ife_recipe()})
    assert view.y.max() == pytest.approx(1000 * 10 ** 0.1, rel=1e-3)
    assert view.exp_line().endswith("(inner-filter corrected)")
    view.lam_ex.setValue(400)  # A(λex) folgt der Anregung
    assert view.y.max() < 1000 * 10 ** 0.05
    state = view.state()
    again = PlView()  # ohne UV-Reiter: die gespeicherte Absorption gilt
    again.restore(state, p)
    assert np.allclose(again.y, view.y)
    view.absorption_info = lambda: ("uv.csv", 1.0, True)  # Reflexion ist keine Absorption
    view.absorption = lambda: None
    with pytest.raises(ValueError):
        view.ife_recipe()


def test_raman_abzug_und_dialog(tmp_path):
    app()
    from peakwerk.raman.view import RamanView

    nu = np.arange(200.0, 2001.0, 2.0)
    ref = gauss(nu, 800, 10, 100.0)
    p = csv(tmp_path / "p.csv", nu, gauss(nu, 1500, 10, 50.0) + 0.7 * ref, "Raman shift (cm-1),Intensity")
    r = csv(tmp_path / "r.csv", nu, ref, "Raman shift (cm-1),Intensity")
    view = RamanView()
    view.use_base.setChecked(False)
    view.open_path(p)
    dialog = view.open_calc()
    dialog.sub.setChecked(True)
    dialog._set_file(r)
    dialog.wlo.setValue(750)
    dialog.whi.setValue(850)
    dialog.suggest()
    assert dialog.k.value() == pytest.approx(0.7, abs=1e-3)
    dialog.apply()
    assert abs(float(np.interp(800, view.x, view.y))) < 0.1
    state = view.state()
    again = RamanView()
    again.restore(state, p, r)
    assert np.allclose(again.y, view.y) and again.calc["sub"]["window"] == [750.0, 850.0]


def test_uv_dialog_streuung_zeigt_vorher_nachher(tmp_path):
    app()
    from peakwerk.uv.view import UvView

    p = csv(tmp_path / "s.csv", X, gauss(X, 420, 25, 0.6) + scatter(X, 3.0, 0.15))
    view = UvView()
    view.open_path(p)
    dialog = view.open_calc()
    dialog.scatter.setChecked(True)
    dialog.slo.setValue(550)
    dialog.shi.setValue(800)
    text = dialog.info.text()
    assert "λmax" in text and "Bandkante" in text and "n = 3.00" in text
    dialog.apply()
    assert view.calc["scatter"]["lo"] == 550 and view.bands[-1].nm == pytest.approx(420, abs=1.5)


def test_sitzungspfade_enthalten_die_referenz():
    from peakwerk.session import _sources

    data = {"nmr": [], "uv": {"path": "a.csv", "blank": "b.csv"}, "raman": {"path": None, "blank": "c.csv"}}
    assert sorted(st[k] for st, k in _sources(data)) == ["a.csv", "b.csv", "c.csv"]


def test_streuung_warnt_wenn_versatz_n_verschiebt():
    y = scatter(X, 4.0, 0.02, 0.1) + np.random.default_rng(3).normal(0, 0.002, X.size)  # wahr: Versatz 0,1
    fit = v.fit_scatter(X, y, 600, 800)
    assert "model" in fit["warnings"] and abs(fit["n_other"] - fit["n"]) > 0.3  # n ± sn allein wäre zu genau
