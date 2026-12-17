import zipfile
from pathlib import Path

import numpy as np
import pytest

from peakwerk.xrd import core

D = Path(__file__).parent / "data" / "xrd"


def test_xrdml():
    tt, y, info = core.read(D / "XRD-918-16_10.xrdml")
    assert len(tt) == 5027 and tt[0] == pytest.approx(4.00656514) and tt[-1] == pytest.approx(69.99936587)
    assert info == {"wavelength": 1.540598, "anode": "Cu Kα"}
    r = max(core.reflexes(tt, y, min_rel=20), key=lambda x: x.rel)
    assert r.two_theta == pytest.approx(26.62, abs=0.05) and r.d == pytest.approx(3.346, abs=0.01)  # Quarz (101)
    assert y[0] == pytest.approx(1305 / 39.27)  # Impulse pro Sekunde


def test_brml():
    tt, y, info = core.read(D / "23-012-AG_2thomegascan_long.brml")
    assert len(tt) == 2001 and tt[0] == 44.0 and tt[-1] == 48.0
    assert y[0] == pytest.approx(3.0) and tt[np.argmax(y)] == pytest.approx(45.82, abs=0.05)
    assert info["anode"] == "Cu Kα"


def test_rasx():
    tt, y, info = core.read(D / "TwoTheta_scan_powder.rasx")
    assert len(tt) == 2726 and tt[0] == 10.0 and tt[-1] == pytest.approx(119.0)
    assert y[0] == pytest.approx(170.55354) and info["wavelength"] == pytest.approx(1.540593)
    assert tt[np.argmax(y)] == pytest.approx(32.7, abs=0.1)


def test_ras_synthetisch(tmp_path):
    f = tmp_path / "a.ras"
    f.write_text('*RAS_HEADER_START\n*HW_XG_WAVE_LENGTH_ALPHA1 "1.5406"\n*RAS_HEADER_END\n*RAS_INT_START\n'
                 "10.0 5.0 1\n10.5 7.5 1\n11.0 6.0 1\n*RAS_INT_END\n")
    tt, y, info = core.read(f)
    assert list(tt) == [10.0, 10.5, 11.0] and list(y) == [5.0, 7.5, 6.0] and info["anode"] == "Cu Kα"
    assert core.sniff(f)


def test_raw_wird_klar_abgelehnt(tmp_path):
    f = tmp_path / "a.raw"
    f.write_bytes(b"RAW4.00\0" + bytes(100))
    with pytest.raises(ValueError, match="Version 4"):
        core.load(f)
    f.write_bytes(b"RAW1.01" + bytes(100))
    with pytest.raises(ValueError, match="Ältere"):
        core.load(f)
    assert not core.sniff(f)


def test_defekte_dateien(tmp_path):
    for name in ("a.xrdml", "a.brml", "a.rasx", "a.ras"):
        f = tmp_path / name
        f.write_bytes(b"kaputt")
        with pytest.raises(ValueError):
            core.load(f)
        assert not core.sniff(f)


def test_sniff():
    for n in ("XRD-918-16_10.xrdml", "23-012-AG_2thomegascan_long.brml", "TwoTheta_scan_powder.rasx"):
        assert core.sniff(D / n)


def test_sniff_negativ(tmp_path):
    csv = tmp_path / "a.csv"
    csv.write_text("10,5\n11,6\n")
    assert not core.sniff(csv)
    z = tmp_path / "x.brml"  # Zip ohne RawData0.xml
    with zipfile.ZipFile(z, "w") as zf:
        zf.writestr("a.txt", "x")
    assert not core.sniff(z) and not core.sniff(tmp_path / "gibtsnicht.xrdml")
    x = tmp_path / "b.xrdml"
    x.write_text("<foo/>")
    assert not core.sniff(x)
