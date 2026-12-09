"""Rechenkerne des NMR-Spektrums aus rust/nmrspec-rs gegen die Python-Fassungen in core.py (ADR-011)."""

from pathlib import Path

import numpy as np
import pytest
from scipy.signal import find_peaks as scipy_find_peaks

from aprogram.nmr import core

DATA = Path(__file__).parent / "data"
ONE_D = sorted(p.parent for p in DATA.glob("*/acqus") if not (p.parent / "acqu2s").is_file())
KERNELS = ["_noise", "_detrended_std", "_quiet_window", "_fwhm", "_runs"]

pytestmark = pytest.mark.skipif(not hasattr(core, "_noise_py"), reason="nmrspec_rs nicht gebaut oder abgeschaltet")


def _python(monkeypatch):
    for k in KERNELS:
        monkeypatch.setattr(core, k, getattr(core, f"{k}_py"))
    monkeypatch.setattr(core, "find_peaks", core._find_peaks_py)


def _synthetic() -> np.ndarray:
    """Lorentzlinien mit Rauschen, flachem Gipfel, negativem Signal und Linie am Rand."""
    rng = np.random.default_rng(1)
    x = np.arange(4096.0)
    y = rng.normal(0, 1, x.size)
    for c, h, w in ((500, 200, 3), (1200, -150, 4), (2000, 80, 2), (4094, 300, 2), (3000, 40, 30)):
        y += h / (1 + ((x - c) / w) ** 2)
    y[2600:2604] = 120.0  # Plateau
    return y


@pytest.fixture(scope="module", params=[(e, fid) for e in ONE_D for fid in (False, True)],
                ids=lambda p: f"{p[0].name}-{'fid' if p[1] else 'pdata'}")
def spec(request):
    return core.load(request.param[0], from_fid=request.param[1])


def test_kerne_wie_python(spec):
    for y in (spec.real, _synthetic()):
        ppm = np.linspace(10, 0, len(y))
        assert core._noise(y) == pytest.approx(core._noise_py(y), rel=1e-12)
        top = int(np.argmax(y))
        assert core._quiet_window(y, top) == core._quiet_window_py(y, top)
        for seg in (y[:2], y[100:400], y[-1000:]):
            # zwei Punkte: Rest exakt 0, numpys lstsq lässt Rundungsreste stehen → relativ zur Signalhöhe
            assert core._detrended_std(seg) == pytest.approx(core._detrended_std_py(seg), rel=1e-9,
                                                             abs=1e-12 * np.max(np.abs(seg)))
        noise = core._noise_py(y)
        for sign in (1, -1):
            thr = 8 * noise
            idx = core.find_peaks(sign * y, thr, thr / 2)[0]
            assert np.array_equal(idx, scipy_find_peaks(sign * y, height=thr, prominence=thr / 2)[0])
        for i in [*idx, 0, len(y) - 1, len(y) // 2]:
            a, b = core._fwhm(y, ppm, i, 500.0), core._fwhm_py(y, ppm, i, 500.0)
            assert (np.isnan(a) and np.isnan(b)) or a == pytest.approx(b, rel=1e-12)
        for gap in (1, 7, 50):
            assert core._runs(y, 5 * noise, gap) == core._runs_py(y, 5 * noise, gap)
    assert core._runs(np.zeros(10), 1.0, 3) == []


def test_auswertung_wie_python(spec, monkeypatch):
    sn = core.sino(spec, -1, 12)
    peaks = core.pick_peaks(spec, psign=2)
    mults = core.auto_analyse(spec) if spec.nucleus == "1H" else []
    _python(monkeypatch)
    spec._noise = (None, 0.0)
    assert core.sino(spec, -1, 12) == pytest.approx(sn, rel=1e-9)
    assert core.pick_peaks(spec, psign=2) == peaks
    if mults:
        ref = core.auto_analyse(spec)
        assert [(m.lo, m.hi, m.kind, m.nh) for m in mults] == [(m.lo, m.hi, m.kind, m.nh) for m in ref]
