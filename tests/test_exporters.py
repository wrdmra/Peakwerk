import base64
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pytest

from peakwerk import exporters
from peakwerk.ir.core import read_jcamp as ir_read
from peakwerk.ms.core import read_jcamp_ms, read_mzml


def test_jcamp_xy_gleichmaessig_rundlauf(tmp_path):
    x = np.linspace(4000, 400, 301)  # absteigend wie bei IR
    y = np.sin(x / 300) * 1e-3 + 0.5
    p = tmp_path / "a.jdx"
    exporters.write_jcamp_xy(p, x, y, "Probe", "INFRARED SPECTRUM", "1/CM", "ABSORBANCE", {"origin_note": "Test"})
    txt = p.read_text()
    assert "##XYDATA=(X++(Y..Y))" in txt and "##NPOINTS=301" in txt and "##DATA TYPE=INFRARED SPECTRUM" in txt
    xr, yr, trans, xu = ir_read(p)
    o = np.argsort(x)
    assert np.allclose(xr, x[o], atol=1e-4) and np.allclose(yr, y[o], rtol=1e-7, atol=1e-8)
    assert not trans and xu == "1/CM"


def test_jcamp_xy_ungleichmaessig_wird_xypoints(tmp_path):
    x = np.array([10.0, 10.5, 12.0, 20.0, 21.0])
    y = np.array([1.0, -2.5, 3e-4, 0.0, 7.0])
    p = tmp_path / "b.jdx"
    exporters.write_jcamp_xy(p, x, y, "Röntgen", "X-RAY DIFFRACTION", "2THETA", "COUNTS")
    assert "##XYPOINTS=(XY..XY)" in p.read_text()
    xr, yr, *_ = ir_read(p)
    assert np.allclose(xr, x) and np.allclose(yr, y)


def test_jcamp_xy_fehler(tmp_path):
    with pytest.raises(ValueError):
        exporters.write_jcamp_xy(tmp_path / "c.jdx", [1, 2], [1], "t", "UV", "NM", "A")
    with pytest.raises(ValueError):
        exporters.write_jcamp_xy(tmp_path / "c.jdx", [1, 2], [1, np.nan], "t", "UV", "NM", "A")
    assert not (tmp_path / "c.jdx").exists()


def test_jcamp_ms_rundlauf(tmp_path):
    mz = np.array([41.0391, 77.0391, 105.0335, 182.0732])
    inten = np.array([12.5, 40.0, 100.0, 3.25])
    p = tmp_path / "ms.jdx"
    exporters.write_jcamp_ms(p, mz, inten, "Benzophenon")
    xr, yr = read_jcamp_ms(p)
    assert np.allclose(xr, mz, atol=1e-6) and np.allclose(yr, inten)


def test_mzml_rundlauf_und_wohlgeformt(tmp_path):
    mz = np.array([300.1234567, 100.5, 250.25, 150.0])
    inten = np.array([5.0, 1e6, 42.5, 7.0])
    p = tmp_path / "s.mzML"
    exporters.write_mzml(p, mz, inten, "Test")
    root = ET.parse(p).getroot()
    assert root.tag.endswith("mzML")
    assert len(list(root.iter("{http://psi.hupo.org/ms/mzml}spectrum"))) == 1
    xr, yr = read_mzml(p)
    o = np.argsort(mz)
    assert np.allclose(xr, mz[o], rtol=1e-6) and np.allclose(yr, inten[o])


def _spec():
    from peakwerk.nmr.core import Spectrum
    ppm = np.linspace(12.0, -2.0, 512)
    fid = np.exp(-((ppm - 7.26) ** 2) / 0.01) + 0.4 * np.exp(-((ppm - 1.0) ** 2) / 0.01)
    return Spectrum(path=Path("probe/1"), complex_data=fid.astype(complex), ppm=ppm, nucleus="1H", mhz=400.13,
                    solvent="CDCl3", pulprog="zg30", title="Probe <1> & Co", from_fid=False)


def test_nmrml_wohlgeformt_und_daten(tmp_path):
    spec = _spec()
    p = tmp_path / "s.nmrML"
    exporters.write_nmrml(p, spec)
    root = ET.parse(p).getroot()  # Sonderzeichen im Titel müssen maskiert sein
    ns = "{http://nmrml.org/schema}"
    arr = root.find(f".//{ns}spectrumDataArray")
    y = np.frombuffer(base64.b64decode(arr.text), "<f8")
    assert np.array_equal(y, spec.real) and int(arr.get("encodedLength")) == len(arr.text)
    ax = root.find(f".//{ns}xAxis")
    assert float(ax.get("startValue")) == pytest.approx(12.0) and float(ax.get("endValue")) == pytest.approx(-2.0)
    assert float(root.find(f".//{ns}irradiationFrequency").get("value")) == pytest.approx(400.13)
    assert float(root.find(f".//{ns}spectralWidth").get("value")) == pytest.approx(14 * 400.13)
    assert root.find(f".//{ns}acquisitionNucleus").get("name") == "1H"
    assert root.find(f".//{ns}userParam[@name='Titel']").get("value") == "Probe <1> & Co"
