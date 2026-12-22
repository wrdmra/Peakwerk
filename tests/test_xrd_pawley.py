"""Pawley-Anpassung an simulierten Mustern (eigener Generator, Lagen unabhängig aus d-Formeln berechnet)."""
import numpy as np
import pytest

from peakwerk.xrd import core, pawley

LAM1, LAM2 = 1.540598, 1.544426


def simulate(q_list, seed, zero=0.03, width=0.09, eta=0.4, tt=None):
    """Muster mit Kα-Dublett, Untergrund und Poisson-Rauschen; ``q_list``: 1/d² je Reflex, Intensität zufällig."""
    rng = np.random.default_rng(seed)
    tt = np.linspace(5, 80, 4000) if tt is None else tt
    y = 60 + 40 * np.exp(-tt / 30)
    inten = np.random.default_rng(1).uniform(50, 1500, len(q_list))  # Intensitäten über Seeds gleich
    for q, i in zip(sorted(q_list), inten):
        for lam, rel in ((LAM1, 1.0), (LAM2, 0.5)):
            s = lam / 2 * np.sqrt(q)
            if s >= 1:
                continue
            x0 = 2 * np.degrees(np.arcsin(s)) + zero
            t = ((tt - x0) / width) ** 2
            y += rel * i * (eta / (1 + 4 * t) + (1 - eta) * np.exp(-4 * np.log(2) * t))
    return tt, rng.poisson(y).astype(float)


def q_cubic(a):
    """Flächenzentriert (hkl alle gerade oder alle ungerade)."""
    return sorted({(h * h + k * k + l * l) / a ** 2 for h in range(12) for k in range(h + 1) for l in range(k + 1)
                   if h and h % 2 == k % 2 == l % 2 and (h * h + k * k + l * l) / a ** 2 < 0.70})


def q_hex(a, c):
    return sorted({round(4 / 3 * (h * h + h * k + k * k) / a ** 2 + l * l / c ** 2, 10)
                   for h in range(9) for k in range(h + 1) for l in range(12)
                   if (h, k, l) != (0, 0, 0) and 4 / 3 * (h * h + h * k + k * k) / a ** 2 + l * l / c ** 2 < 0.70})


def q_mono(a, b, c, beta):
    sb, cb = np.sin(np.radians(beta)), np.cos(np.radians(beta))
    out = []
    for h in range(-8, 9):
        for k in range(0, 8):
            for l in range(0, 8):
                if (h, k, l) == (0, 0, 0) or (l == 0 and h <= 0 and k == 0) or (l == 0 and h < 0):
                    continue
                q = (h * h / a ** 2 + l * l / c ** 2 - 2 * h * l * cb / (a * c)) / sb ** 2 + k * k / b ** 2
                if q < 0.40:
                    out.append(q)
    return out


CASES = {
    "kubisch": (lambda: q_cubic(5.4312), "F 2 3", (5.45, 5.45, 5.45, 90, 90, 90), {0: 5.4312}),
    "hexagonal": (lambda: q_hex(3.2498, 5.2066), "P 6", (3.26, 3.26, 5.19, 90, 90, 120), {0: 3.2498, 2: 5.2066}),
    "monoklin": (lambda: q_mono(7.10, 9.20, 5.40, 104.5), "P 1 2 1", (7.12, 9.18, 5.42, 90, 104.3, 90),
                 {0: 7.10, 1: 9.20, 2: 5.40, 4: 104.5}),
}


@pytest.mark.parametrize("name", list(CASES))
def test_zelle_innerhalb_der_unsicherheit(name):
    q, sg, start, truth = CASES[name]
    for seed in (2, 3, 4):
        tt, y = simulate(q(), seed)
        r = pawley.refine(tt, y, start, sg, LAM1, lam2=LAM2)
        for i, value in truth.items():
            assert abs(r.cell[i] - value) < max(3 * r.cell_esd[i], 0), (seed, i, r.cell[i], r.cell_esd[i])
            assert 0 < r.cell_esd[i] < (0.002 if i < 3 else 0.05)
        assert r.gof == pytest.approx(1, abs=0.15) and r.rexp
        assert abs(r.shift - 0.03) < 4 * r.shift_esd + 0.005
        assert r.seconds < 20


def test_orthorhombisch_laufzeit_und_volumen():
    a, b, c = 7.35, 9.10, 11.20
    q = [h * h / a ** 2 + k * k / b ** 2 + l * l / c ** 2 for h in range(8) for k in range(10) for l in range(12)
         if (h, k, l) != (0, 0, 0) and h * h / a ** 2 + k * k / b ** 2 + l * l / c ** 2 < 0.70]
    tt, y = simulate(q, 5)
    r = pawley.refine(tt, y, (7.37, 9.08, 11.23, 90, 90, 90), "P 2 2 2", LAM1, lam2=LAM2)
    assert r.seconds < 20
    assert abs(r.volume - a * b * c) < 3 * r.volume_esd
    for i, v in enumerate((a, b, c)):
        assert abs(r.cell[i] - v) < 3 * r.cell_esd[i]


def test_abbruch_und_eingaben():
    tt, y = simulate(q_cubic(5.4312), 2)
    with pytest.raises(pawley.Cancelled):
        pawley.refine(tt, y, (5.43,) * 3 + (90,) * 3, "F 2 3", LAM1, cancel=lambda: True)
    with pytest.raises(ValueError, match="Raumgruppe"):
        pawley.refine(tt, y, (5.43,) * 3 + (90,) * 3, "X 9", LAM1)
    with pytest.raises(ValueError):
        pawley.refine(tt, np.full_like(tt, np.nan), (5.43,) * 3 + (90,) * 3, "P 2 3", LAM1)
    with pytest.raises(ValueError):
        pawley.refine(tt, y, (0, 1, 1, 90, 90, 90), "P 2 3", LAM1)


def test_werte_mit_unsicherheit_gerundet():
    assert pawley.with_esd(5.431234, 0.00021) == "5.43123 ± 0.00021"
    assert pawley.with_esd(104.512, 0.0123) == "104.512 ± 0.012"


def test_reflexliste_beruecksichtigt_ausloeschungen():
    import gemmi

    hkl = pawley.reflections((5.431,) * 3 + (90,) * 3, gemmi.find_spacegroup_by_name("F d -3 m"), LAM1, 10, 60)
    # (222) ist nach der Raumgruppe erlaubt und fehlt bei Diamant/Si nur durch die spezielle Atomlage
    assert {tuple(sorted(int(abs(x)) for x in h)) for h in hkl} == {(1, 1, 1), (0, 2, 2), (1, 1, 3), (2, 2, 2)}


def test_profil_laeuft_am_fensterrand_stetig_aus():
    """Harter Schnitt machte einzelne Unsicherheiten bis zu 100-fach zu klein (hexagonal, je nach Rauschen)."""
    edge = pawley._profile(np.array([-pawley.CUT, 0.0, pawley.CUT]) * 0.1, 0.0, 0.1, 1.0)
    assert np.allclose(edge[[0, 2]], 0, atol=1e-12) and edge[1] > 6
