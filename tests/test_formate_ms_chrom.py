import base64
import gzip
import os
import zlib
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402
from scipy.io import netcdf_file  # noqa: E402

from peakwerk.chrom import core as chrom  # noqa: E402
from peakwerk.ms import core as ms  # noqa: E402

DATA = Path(__file__).parent / "data" / "ms"


def _aia_ms(path, scans):
    """AIA-MS (E2077) synthetisch: scans = Liste von (mz, int)."""
    mz = np.concatenate([s[0] for s in scans]).astype("f8")
    it = np.concatenate([s[1] for s in scans]).astype("f8")
    idx = np.cumsum([0] + [len(s[0]) for s in scans[:-1]]).astype("i4")
    nc = netcdf_file(path, "w")
    nc.createDimension("point_number", len(mz))
    nc.createDimension("scan_number", len(scans))
    for name, dt, dim, val in [("mass_values", "f8", "point_number", mz), ("intensity_values", "f8", "point_number", it),
                               ("scan_index", "i4", "scan_number", idx)]:
        nc.createVariable(name, dt, (dim,))[:] = val
    nc.close()


def _aia_chrom(path, unit=b"Seconds", delay=12.0, step=0.5, n=600, t0=150.0):
    t = delay + step * np.arange(n)
    nc = netcdf_file(path, "w")
    nc.retention_unit = unit
    nc.createDimension("point_number", n)
    nc.createDimension("one", 1)
    nc.createVariable("ordinate_values", "f8", ("point_number",))[:] = 1000 * np.exp(-0.5 * ((t - t0) / 3) ** 2) + 5
    nc.createVariable("actual_delay_time", "f8", ("one",))[:] = [delay]
    nc.createVariable("actual_sampling_interval", "f8", ("one",))[:] = [step]
    nc.close()


# ------------------------------------------------------------------ MS

def test_mzml_echt():
    x, y = ms.read_spectrum(DATA / "tiny.pwiz.1.1.mzML")  # zwei identische MS1-Spektren, MS2 und leeres ignoriert
    assert x.tolist() == pytest.approx(list(range(15)))
    assert y.tolist() == pytest.approx(list(range(15, 0, -1)))
    assert ms.sniff(DATA / "tiny.pwiz.1.1.mzML")


def test_mzml_gz_zlib_float32(tmp_path):
    def arr(a, acc, comp):
        raw = np.asarray(a, dtype="<f4").tobytes()
        raw = zlib.compress(raw) if comp else raw
        return (f'<binaryDataArray><cvParam accession="MS:1000521"/><cvParam accession="{"MS:1000574" if comp else "MS:1000576"}"/>'
                f'<cvParam accession="{acc}"/><binary>{base64.b64encode(raw).decode()}</binary></binaryDataArray>')

    xml = ('<mzML xmlns="http://psi.hupo.org/ms/mzml"><run><spectrumList>'
           f'<spectrum><cvParam accession="MS:1000511" value="1"/><binaryDataArrayList>{arr([100.0, 200.0], "MS:1000514", 1)}'
           f'{arr([10, 20], "MS:1000515", 1)}</binaryDataArrayList></spectrum></spectrumList></run></mzML>')
    f = tmp_path / "a.mzML.gz"
    f.write_bytes(gzip.compress(xml.encode()))
    x, y = ms.read_spectrum(f)
    assert x.tolist() == pytest.approx([100.0, 200.0]) and y.tolist() == pytest.approx([10, 20])
    assert ms.sniff(f)
    bad = tmp_path / "b.mzML"
    bad.write_text("<mzML><run>")
    with pytest.raises(ValueError):
        ms.read_spectrum(bad)


def test_mgf_echt():
    with pytest.warns(UserWarning, match="nur das erste"):
        x, y = ms.read_spectrum(DATA / "test.mgf")
    assert len(x) == 6 and x[0] == 846.60 and y[3] == 291 and x[-1] == 1895.50
    assert ms.sniff(DATA / "test.mgf")


def test_jcamp_ms_echt():
    x, y = ms.read_spectrum(DATA / "ethylbenzene_ei.jdx")
    assert len(x) == 37 and x[0] == 15 and x[-1] == 107
    assert x[np.argmax(y)] == 91 and y.max() == 9999
    assert ms.sniff(DATA / "ethylbenzene_ei.jdx")


def test_aia_ms_mittelt_scans(tmp_path):
    f = tmp_path / "ms.cdf"
    _aia_ms(f, [(np.array([50.0, 100.0]), np.array([10.0, 20.0])), (np.array([100.0]), np.array([40.0]))])
    x, y = ms.read_spectrum(f)
    assert x.tolist() == pytest.approx([50, 100]) and y.tolist() == pytest.approx([5, 30])
    assert ms.sniff(f) and not chrom.sniff(f)


def test_ms_sniff_negativ(tmp_path):
    csv = tmp_path / "a.csv"
    csv.write_text("100.0;5\n200.0;7\n")
    assert not ms.sniff(csv)
    for name, body in [("ir.jdx", "##TITLE=x\n##JCAMP-DX=5.0\n##DATA TYPE=INFRARED SPECTRUM\n"),
                       ("nmr.dx", "##TITLE=x\n##DATA TYPE=NMR SPECTRUM\n"), ("kaputt.mzML", "keine xml"),
                       ("x.mgf", "100 5\n"), ("fehlt.cdf", "CDF")]:
        f = tmp_path / name
        f.write_text(body)
        assert not ms.sniff(f)
    assert not ms.sniff(tmp_path / "gibtsnicht.mzML")
    with pytest.raises(ValueError):
        ms.read_spectrum(tmp_path / "ir.jdx")


# ------------------------------------------------------------------ Chromatographie

@pytest.mark.parametrize("unit,rt", [(b"Seconds", 150 / 60), (b"Minutes", 150.0)])
def test_aia_chrom(tmp_path, unit, rt):
    f = tmp_path / "gc.cdf"
    _aia_chrom(f, unit=unit)
    t, y = chrom.load(f)
    assert len(t) == 600
    if unit == b"Seconds":
        assert t[0] == pytest.approx(12 / 60) and t[1] - t[0] == pytest.approx(0.5 / 60)
    else:
        assert t[0] == pytest.approx(12.0) and t[1] - t[0] == pytest.approx(0.5)
    assert t[np.argmax(y)] == pytest.approx(rt, abs=0.01)
    assert chrom.sniff(f) and not ms.sniff(f)
    peaks = chrom.find(t, y)
    assert len(peaks) == 1 and peaks[0].rt == pytest.approx(rt, abs=0.01)


def test_chrom_sniff_und_fehler(tmp_path):
    csv = tmp_path / "a.csv"
    csv.write_text("0;1\n1;2\n")
    assert not chrom.sniff(csv)
    jdx = tmp_path / "a.jdx"
    jdx.write_text("##TITLE=x\n##DATA TYPE=INFRARED SPECTRUM\n")
    assert not chrom.sniff(jdx)
    hdf = tmp_path / "n4.cdf"
    hdf.write_bytes(b"\x89HDF\r\n\x1a\n" + b"ordinate_values" + bytes(100))
    assert not chrom.sniff(hdf)
    with pytest.raises(ValueError, match="netCDF-4"):
        chrom.load(hdf)
    with pytest.raises(ValueError, match="netCDF-4"):
        ms.read_spectrum(hdf)
    bad = tmp_path / "bad.cdf"
    bad.write_bytes(b"CDF\x01" + b"\xff" * 20)
    with pytest.raises(ValueError):
        chrom.load(bad)
    msfile = tmp_path / "ms.cdf"
    _aia_ms(msfile, [(np.array([1.0, 2.0]), np.array([1.0, 2.0]))])
    with pytest.raises(ValueError):
        chrom.load(msfile)
