"""Kalibriergerade: Vorgabe für ``peakwerk.uv.calibration`` (Tests zuerst)."""
import numpy as np
import pytest

from peakwerk.uv.calibration import calibrate, concentration

C = np.array([0.0, 1.0, 2.0, 4.0, 8.0])


def test_perfekte_gerade():
    cal = calibrate(C, 0.05 * C + 0.01)
    assert cal.slope == pytest.approx(0.05) and cal.intercept == pytest.approx(0.01)
    assert cal.r2 == pytest.approx(1.0) and cal.s_y == pytest.approx(0.0, abs=1e-12)
    assert cal.lod == pytest.approx(0.0, abs=1e-9) and cal.n == 5


def test_mit_streuung():
    y = 0.05 * C + 0.01 + np.array([0.002, -0.001, 0.0015, -0.002, 0.001])
    cal = calibrate(C, y)
    s, i = np.polyfit(C, y, 1)
    sy = np.sqrt(np.sum((y - (s * C + i)) ** 2) / 3)
    assert cal.slope == pytest.approx(s) and cal.s_y == pytest.approx(sy)
    assert cal.lod == pytest.approx(3.3 * sy / s) and cal.loq == pytest.approx(10 * sy / s)
    assert 0.99 < cal.r2 < 1.0


def test_konzentration_ist_umkehrung():
    cal = calibrate(C, 0.05 * C + 0.01)
    assert concentration(cal, 0.01 + 0.05 * 3.0) == pytest.approx(3.0)
    assert np.allclose(concentration(cal, 0.01 + 0.05 * C), C)


def test_fehlerfaelle():
    with pytest.raises(ValueError):
        calibrate(C[:2], [0.1, 0.2])
    with pytest.raises(ValueError):
        calibrate(C, np.ones(4))
    with pytest.raises(ValueError):
        calibrate([1, 1, 1], [0.1, 0.2, 0.3])
    with pytest.raises(ValueError):
        calibrate(C, np.full(5, 0.3))  # Steigung 0
