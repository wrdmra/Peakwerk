"""DOSY: Vorgabe für ``peakwerk.nmr.dosy`` (Tests zuerst)."""
import numpy as np
import pytest

from peakwerk.nmr import dosy

G = np.linspace(0.05, 0.5, 12)
DELTA, BIG = 2e-3, 0.1


def test_b_wert():
    b = dosy.b_value(G, DELTA, BIG)
    assert b[0] == pytest.approx((dosy.GAMMA_H * 0.05 * DELTA) ** 2 * (BIG - DELTA / 3))
    assert np.all(np.diff(b) > 0)


def test_fit_findet_d():
    b = dosy.b_value(G, DELTA, BIG)
    i = 5.0 * np.exp(-1.0e-9 * b)
    f = dosy.fit_diffusion(G, i, DELTA, BIG)
    assert f.d == pytest.approx(1.0e-9, rel=1e-9) and f.i0 == pytest.approx(5.0)
    assert f.r2 == pytest.approx(1.0) and f.sd < 1e-15


def test_fit_mit_rauschen_hat_fehler():
    b = dosy.b_value(G, DELTA, BIG)
    i = 5.0 * np.exp(-1.0e-9 * b) * (1 + np.random.default_rng(2).normal(scale=0.02, size=len(G)))
    f = dosy.fit_diffusion(G, i, DELTA, BIG)
    assert f.d == pytest.approx(1.0e-9, rel=0.1) and f.sd > 0 and f.r2 < 1.0


def test_nichtpositive_punkte_werden_ausgelassen():
    b = dosy.b_value(G, DELTA, BIG)
    i = 5.0 * np.exp(-1.0e-9 * b)
    i[-1] = 0.0
    i[-2] = -1.0
    assert dosy.fit_diffusion(G, i, DELTA, BIG).d == pytest.approx(1.0e-9, rel=1e-9)


def test_stokes_einstein():
    assert dosy.stokes_einstein_radius(1.0e-9) == pytest.approx(2.45e-10, rel=0.01)  # Wasser, 25 °C
    assert dosy.stokes_einstein_radius(2.0e-9) < dosy.stokes_einstein_radius(1.0e-9)


def test_fehlerfaelle():
    with pytest.raises(ValueError):
        dosy.fit_diffusion(G[:2], [1.0, 0.9], DELTA, BIG)
    with pytest.raises(ValueError):
        dosy.fit_diffusion(G, np.ones(5), DELTA, BIG)
    with pytest.raises(ValueError):
        dosy.fit_diffusion([0.1, 0.1, 0.1, 0.1], [1, 0.9, 0.8, 0.7], DELTA, BIG)
    with pytest.raises(ValueError):
        dosy.stokes_einstein_radius(0.0)
    with pytest.raises(ValueError):
        dosy.stokes_einstein_radius(1e-9, temperature=-1)


def test_formintegral_und_delta_aus_stejskal_tanner():
    """Gegen direkte numerische Integration von b/(γ²g²δ²s²) = ∫F² dt für bipolare Paare mit Pause."""
    n = 20000
    for values in (np.ones(n), np.sin(np.pi * (np.arange(n) + 0.5) / n)):
        integral = dosy.form_integral(values)
        assert integral == pytest.approx(1 / 6 if values[0] == 1 else 1 / 8, rel=1e-6)
        f = np.cumsum(values) / values.sum()
        delta, gap, big, dt = 0.004, 0.0005, 0.05, 0.004 / 2 / n
        half = f[:: 1] / 2
        lobe = np.concatenate((half, np.full(round(gap / dt), 0.5), 0.5 + half))
        total = np.sum(lobe**2) * dt + (big - lobe.size * dt) + np.sum((1 - lobe) ** 2) * dt
        assert total == pytest.approx(big - (0.25 + integral / 2) * delta - gap / 2, rel=1e-5)


def _experiment(tmp_path, pulprog, shape="SINE.100"):
    gp = tmp_path / "lists" / "gp"
    gp.mkdir(parents=True)
    y = np.sin(np.pi * (np.arange(100) + 0.5) / 100)
    (gp / "SINE.100").write_text("##TITLE= x\n##XYDATA= (X++(Y..Y))\n" + "\n".join(map(str, y)) + "\n##END=\n")
    d, p = [0.0] * 32, [0.0] * 32
    d[16], d[20], p[2], p[30] = 0.0002, 0.1, 20.0, 2000.0
    names = [""] * 6 + [shape]
    arrays = lambda values: f"(0..{len(values) - 1})\n" + " ".join(values)
    (tmp_path / "acqus").write_text(
        f"##TITLE= x\n##$D= {arrays(list(map(str, d)))}\n##$GPNAM= {arrays([f'<{n}>' for n in names])}\n"
        f"##$P= {arrays(list(map(str, p)))}\n##$PULPROG= <{pulprog}>\n##END=\n")
    (tmp_path / "difflist").write_text("1\n10\n20\n")
    (tmp_path / "acqu2s").write_text("##END=\n")
    (tmp_path / "ser").write_bytes(b"")
    return tmp_path


def test_korrektur_bipolar_sinus(tmp_path):
    info = dosy.correction(_experiment(tmp_path, "ledbpgp2s"))
    assert info["delta"] == pytest.approx(0.004) and info["gap"] == pytest.approx(0.00022)
    # Sinus bipolar: Δ − 5δ/16 − τ/2
    assert info["shift"] == pytest.approx((1 / 3 - 5 / 16) * 0.004 - 0.00011, abs=1e-7)


def test_korrektur_monopolar_und_unbekannt(tmp_path):
    info = dosy.correction(_experiment(tmp_path / "a", "stegp1s"))
    assert info["shift"] == pytest.approx((1 / 3 - 1 / 4) * 0.002, abs=1e-7)
    info = dosy.correction(_experiment(tmp_path / "b", "dstebpgp3s"))
    assert not info["known"] and info["shift"] == 0


def test_dialog_ohne_haken_wie_bisher():
    from peakwerk import tabledialog

    g = np.linspace(0.02, 0.4, 8)
    rows = np.column_stack((g, np.exp(-5e-10 * dosy.b_value(g, 0.004, 0.1))))
    p = dict(percent=False, gmax=0.5, delta=4.0, big=100.0, temp=298.15, eta=0.89)
    old = tabledialog._dosy(rows, p)[1]["x"]
    off = tabledialog._dosy(rows, p | {"shift": -0.5, "apply": False})[1]["x"]
    on = tabledialog._dosy(rows, p | {"shift": -0.5, "apply": True})[1]["x"]
    assert np.allclose(old, off) and np.all(on < off)
