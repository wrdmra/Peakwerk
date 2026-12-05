from pathlib import Path

import numpy as np

from aprogram.nmr import core2d

DATA = Path(__file__).parent / "data"
# Ibuprofen-COSY: erwartete Kopplungspartner (beide Seiten der Diagonale)
COSY = {(7.22, 7.10), (3.71, 1.50), (2.45, 1.85), (1.85, 0.90)}


def _pairs(peaks):
    return {tuple(sorted((round(p.f2, 1), round(p.f1, 1)), reverse=True)) for p in peaks}


def _has(pairs, a, b):
    return any(abs(x - a) <= 0.1 and abs(y - b) <= 0.1 for x, y in pairs)


def test_cosy_pdata_and_ser_agree():
    for from_ser in (False, True):
        s = core2d.load(DATA / "ibuprofen_cosy", from_ser=from_ser)
        assert s.kind == "COSY" and not s.signed
        assert s.f1[0] > s.f1[-1] and abs(s.f1[0] - 7.88) < 0.01  # Zeile 0 = höchste ppm, wie TopSpin
        pairs = _pairs(core2d.pick_peaks(s, 0.02 * s.data.max()))
        for a, b in COSY:
            assert _has(pairs, a, b), (from_ser, a, b, pairs)


def test_edited_hsqc_signs():
    s = core2d.load(DATA / "psp_hsqc")
    assert s.kind == "HSQC" and s.nuc1 == "13C" and s.signed
    pk = core2d.pick_peaks(s, max(8 * s.noise(), 0.01 * np.abs(s.data).max()))
    # O-CH2 bei 4.5/62 ppm ist negativ, aromatisches CH bei 7.85/130.7 positiv
    assert any(abs(p.f2 - 4.5) < 0.1 and abs(p.f1 - 62.5) < 1.5 and p.height < 0 for p in pk)
    assert any(abs(p.f2 - 7.85) < 0.05 and abs(p.f1 - 130.7) < 1 and p.height > 0 for p in pk)


def test_experiment_type_names():
    assert core2d.experiment_type("inv4gplplrndqf", "13C", "1H") == "HMBC"
    assert core2d.experiment_type("inv4gpqf", "13C", "1H") == "HSQC"
    assert core2d.experiment_type("hsqcedetgpsisp2.3", "13C", "1H") == "HSQC"


def test_symmetrize_cosy():
    s = core2d.load(DATA / "ibuprofen_cosy")
    s.data = s.data.copy()
    i, j = int(np.argmin(np.abs(s.f1 - 5.5))), int(np.argmin(np.abs(s.f2 - 3.0)))
    s.data[i, j] = s.data.max()  # einseitiges Artefakt: kein Partner bei F2 5.5 / F1 3.0
    y = core2d.symmetrize(s)
    assert y.sym and y.data.shape == (len(s.f2), len(s.f2)) and np.array_equal(y.data, y.data.T)
    pairs = _pairs(core2d.pick_peaks(y, 0.02 * y.data.max()))
    for a, b in COSY:
        assert _has(pairs, a, b), (a, b, pairs)
    assert not _has(pairs, 5.5, 3.0)
    import pytest
    with pytest.raises(ValueError):
        core2d.symmetrize(core2d.load(DATA / "psp_hsqc"))


def test_projections():
    s = core2d.load(DATA / "psp_hsqc")  # editiert: CH2 negativ
    pos, neg, absmax, total = (core2d.projection(s, 0, m) for m in (2, 3, 1, 4))
    assert pos.min() >= 0 and neg.min() >= 0 and np.allclose(absmax, np.maximum(pos, neg))
    j = int(np.argmin(np.abs(s.f2 - 4.5)))  # O-CH2: im negativen Kanal stärker
    assert neg[j] > pos[j] and len(core2d.projection(s, 1, 4)) == len(s.f1) and total.min() < 0


def test_volumes():
    from pathlib import Path as P
    f = np.linspace(10, 0, 200)
    g = lambda a, b, h: h * np.exp(-((f[:, None] - a) ** 2 + (f[None, :] - b) ** 2) / (2 * 0.15 ** 2))
    d = g(7, 3, 2.0) + g(3, 7, 1.0) + g(5, 8, -1.0)  # Volumen 2 : 1, dazu ein negativer Peak
    s = core2d.Spectrum2D(P("x"), d, f, f.copy(), "1H", "1H", 500.0, None, "noesy", "NOESY", False)
    s.data = s.data + np.random.default_rng(0).normal(0, 1e-3, d.shape)
    pk = core2d.pick_peaks(s, 0.05)
    core2d.volumes(s, pk, 0.05)
    v = {(round(p.f2), round(p.f1)): p.volume for p in pk}
    # Konturgrenze schneidet den Rand ab: erfasst wird der Anteil 1 − Schwelle/Höhe (97.5 % bzw. 95 %)
    assert abs(v[(3, 7)] / v[(7, 3)] - 2 * 0.975 / 0.95) < 0.01 and v[(8, 5)] < 0
    y = core2d.symmetrize(core2d.load(DATA / "ibuprofen_cosy"))
    level = 0.02 * y.data.max()
    pk = core2d.pick_peaks(y, level)
    core2d.volumes(y, pk, level)
    for p in pk:  # Spiegelpeak hat dasselbe Volumen
        q = min(pk, key=lambda q: abs(q.f2 - p.f1) + abs(q.f1 - p.f2))
        if abs(q.f2 - p.f1) + abs(q.f1 - p.f2) < 0.02:
            assert abs(q.volume - p.volume) < 0.02 * abs(p.volume)


def test_box_integral():
    from pathlib import Path as P
    f = np.linspace(10, 0, 201)  # 0.05 ppm Raster
    d = 3.0 * np.exp(-((f[:, None] - 6) ** 2 + (f[None, :] - 4) ** 2) / (2 * 0.2 ** 2))
    s = core2d.Spectrum2D(P("x"), d, f, f.copy(), "1H", "1H", 500.0, None, "noesy", "NOESY", False)
    full = 3.0 * 2 * np.pi * 0.2 ** 2 / 0.05 ** 2  # analytisches Volumen in Punkten
    assert abs(core2d.box_integral(s, 5, 3, 7, 5) / full - 1) < 1e-3  # Reihenfolge der Grenzen egal
    assert core2d.box_integral(s, 9, 8, 9, 8) < 1e-6 * full and core2d.box_integral(s, 20, 30, 1, 2) == 0.0
