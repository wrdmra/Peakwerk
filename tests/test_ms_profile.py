"""Profil-Scans zentroidieren und MS-Numpress lesen (mzML, mzXML)."""

import base64
import struct
import zlib

import numpy as np

from peakwerk.ms import core, lcms


# ---- Numpress-Kodierer (nach der veröffentlichten Beschreibung, nur für den Test)
def _enc_int(x: int) -> list[int]:
    x &= 0xFFFFFFFF
    top = x & 0xF0000000
    if top == 0:
        l = next((i for i in range(8) if x & (0xF0000000 >> (4 * i))), 8)
        return [l] + [(x >> (4 * (i - l))) & 15 for i in range(l, 8)]
    if top == 0xF0000000:
        l = next((i for i in range(8) if (x & (0xF0000000 >> (4 * i))) != (0xF0000000 >> (4 * i))), 7)
        return [l | 8] + [(x >> (4 * (i - l))) & 15 for i in range(l, 8)]
    return [0] + [(x >> (4 * i)) & 15 for i in range(8)]


def _pack(ints) -> bytes:
    nib = [n for i in ints for n in _enc_int(int(i))]
    if len(nib) % 2:
        nib.append(8)
    return bytes((nib[i] << 4) | nib[i + 1] for i in range(0, len(nib), 2))


def enc_linear(v, fp: float) -> bytes:
    ints = [int(round(x * fp)) for x in v]
    out = struct.pack("<d", fp) + struct.pack("<i", ints[0]) + struct.pack("<i", ints[1])
    res = [ints[i] - (ints[i - 1] + (ints[i - 1] - ints[i - 2])) for i in range(2, len(ints))]
    return out + _pack(res)


def enc_slof(v, fp: float) -> bytes:
    return struct.pack("<d", fp) + np.round(np.log(np.asarray(v) + 1) * fp).astype("<u2").tobytes()


def test_numpress_rundlauf():
    mz = np.sort(np.random.default_rng(1).uniform(100, 900, 300))
    d = core.numpress_decode("linear", enc_linear(mz, 1e6))
    assert np.max(np.abs(d - mz)) < 1e-6
    # negative und große Sprünge der Vorhersage
    z = np.array([5.0, 1.0, 3000.0, -2.0, 7.5, 7.5])
    assert np.allclose(core.numpress_decode("linear", enc_linear(z, 1000.0)), z, atol=1e-3)
    counts = [0, 1, 7, 15, 16, 255, 123456, 2**31 - 1]
    assert core.numpress_decode("pic", _pack(counts)).tolist() == counts
    y = np.array([0.0, 1.0, 55.5, 1e4, 3.2e6])
    assert np.allclose(core.numpress_decode("slof", enc_slof(y, 1000.0)), y, rtol=2e-3, atol=1e-3)


def _gauss_scan(centers, step=0.002, sigma=0.01):
    x = np.arange(100.0, 700.0, step)
    y = sum(h * np.exp(-0.5 * ((x - c) / sigma) ** 2) for c, h in centers)
    return x, y


def test_zentroid_schwerpunkt_ppm():
    centers = [(150.1234, 1000.0), (300.4567, 5000.0), (612.9876, 800.0)]
    x, y = _gauss_scan(centers)
    y = np.where(y < 1e-3, 0.0, y)
    mz, it = core.centroid_profile(x, y)
    assert len(mz) == 3
    for (c, h), m, i in zip(centers, mz, it):
        assert abs(m - c) / c < 1e-6
        assert abs(i - h) / h < 0.05


def _mzml(path, spectra, extra_cv, enc):
    """spectra: Liste (t_min, mz, int); enc(mz) -> (bytes, cv-Liste) je Array."""
    sp = []
    for k, (t, mz, it) in enumerate(spectra):
        arrs = ""
        for name, v in (("MS:1000514", mz), ("MS:1000515", it)):
            raw, cv = enc(v, name)
            arrs += (f'<binaryDataArray><cvParam accession="{name}" name="a"/>' + "".join(
                f'<cvParam accession="{c}" name="c"/>' for c in cv)
                + f"<binary>{base64.b64encode(raw).decode()}</binary></binaryDataArray>")
        sp.append(f'<spectrum index="{k}" id="s{k}"><cvParam accession="MS:1000511" name="ms level" value="1"/>'
                  f'{extra_cv}<scanList><scan><cvParam accession="MS:1000016" name="t" value="{t}" '
                  f'unitAccession="UO:0000031"/></scan></scanList><binaryDataArrayList>{arrs}'
                  f"</binaryDataArrayList></spectrum>")
    path.write_text('<?xml version="1.0"?><mzML><run><spectrumList>' + "".join(sp) + "</spectrumList></run></mzML>",
                    encoding="utf-8")


def test_mzml_profil_und_numpress(tmp_path):
    x, y = _gauss_scan([(250.25, 1000.0), (400.5, 400.0)], step=0.004)
    sel = y > 1e-3 * y.max()  # nur die Peak-Flanken speichern (kleinere Datei)
    xs, ys = x[sel], y[sel]

    def f64(v, name):
        return np.asarray(v, "<f8").tobytes(), ["MS:1000523"]

    def lin_slof(v, name):  # m/z linear, Intensität slof, beides mit zlib
        if name == "MS:1000514":
            return zlib.compress(enc_linear(v, 5e6)), ["MS:1002312", "MS:1000574"]
        return enc_slof(v, 2000.0), ["MS:1002314"]

    p = tmp_path / "prof.mzML"
    _mzml(p, [(0.1, xs, ys), (0.2, xs, ys)], '<cvParam accession="MS:1000128" name="profile spectrum"/>', f64)
    r = lcms.read_mzml_run(p)
    assert [len(m) for m in r.mz] == [2, 2]
    assert abs(r.mz[0][0] - 250.25) / 250.25 < 1e-6
    x2, _ = core.read_mzml(p)
    assert len(x2) == 2

    q = tmp_path / "numpress.mzML"
    _mzml(q, [(0.1, xs, ys)], '<cvParam accession="MS:1000128" name="profile spectrum"/>', lin_slof)
    r = lcms.read_mzml_run(q)
    assert len(r.mz[0]) == 2 and abs(r.mz[0][1] - 400.5) / 400.5 < 1e-6
    assert abs(r.inten[0][0] - 1000.0) / 1000.0 < 0.03
    x3, y3 = core.read_mzml(q)
    assert len(x3) == 2


def test_zentroid_unveraendert(tmp_path):
    mz, it = np.array([100.0, 200.0, 300.0]), np.array([5.0, 9.0, 2.0])
    p = tmp_path / "c.mzML"
    _mzml(p, [(0.1, mz, it), (0.2, mz, it)], '<cvParam accession="MS:1000127" name="centroid spectrum"/>',
          lambda v, n: (np.asarray(v, "<f8").tobytes(), ["MS:1000523"]))
    r = lcms.read_mzml_run(p)
    assert np.allclose(r.mz[0], mz) and np.allclose(r.inten[0], it)
