"""Bruker-Leser aus rust/bruker-rs gegen nmrglue (ADR-007), mit den echten Daten aus tests/data."""

from pathlib import Path

import nmrglue as ng
import numpy as np
import pytest

from aprogram.nmr import bruker, core, core2d, relax

from test_relax import make_t1_series

DATA = Path(__file__).parent / "data"
EXPS = sorted(p.parent for p in DATA.glob("*/acqus"))
ONE_D = [p for p in EXPS if not (p / "acqu2s").is_file()]
TWO_D = [p for p in EXPS if (p / "acqu2s").is_file()]
SER = [p for p in TWO_D if (p / "ser").is_file()]

pytestmark = pytest.mark.skipif(bruker._rs is None, reason="bruker_rs nicht gebaut")


def _close(a: np.ndarray, b: np.ndarray, rel: float = 1e-9) -> None:
    """Gleich bis auf Rundung der FFT: Abweichung relativ zum größten Betrag."""
    assert a.shape == b.shape and a.dtype == b.dtype
    assert np.max(np.abs(a - b)) <= rel * max(np.max(np.abs(b)), 1e-300)


@pytest.mark.parametrize("f", sorted(p for e in EXPS for p in [*e.glob("acqu*s"), *e.glob("pdata/1/proc*s")]),
                         ids=lambda f: f"{f.parent.name}/{f.name}")
def test_parameter_wie_nmrglue(f):
    assert bruker.read_jcamp(f) == ng.bruker.read_jcamp(str(f))


@pytest.mark.parametrize("exp", ONE_D, ids=lambda p: p.name)
def test_fid_wie_nmrglue(exp):
    dic, data = bruker.read(exp)
    ref_dic, ref = ng.bruker.read(str(exp))
    assert np.array_equal(data, ref) and data.dtype == ref.dtype
    for k in ("acqus", "procs"):
        assert dic[k] == ref_dic[k]
    _close(bruker.remove_digital_filter(dic, data), ng.bruker.remove_digital_filter(ref_dic, ref))
    _close(bruker.fft(data), ng.proc_base.fft(ref))
    udic = ng.bruker.guess_udic(ref_dic, ref)
    assert np.allclose(bruker.ppm_scale(dic, len(data)), ng.fileiobase.uc_from_udic(udic).ppm_scale(), rtol=0,
                       atol=1e-12)


@pytest.mark.parametrize("exp", ONE_D, ids=lambda p: p.name)
@pytest.mark.parametrize("both", [False, True])
def test_pdata_wie_nmrglue(exp, both):
    dic, data = bruker.read_pdata(exp / "pdata" / "1", all_components=both)
    ref_dic, ref = ng.bruker.read_pdata(str(exp / "pdata" / "1"), all_components=both)
    assert dic["procs"] == ref_dic["procs"] and dic["acqus"] == ref_dic["acqus"]
    for a, b in zip(data if both else [data], ref if both else [ref]):
        assert np.array_equal(a, b) and a.dtype == b.dtype


@pytest.mark.parametrize("exp", ONE_D, ids=lambda p: p.name)
@pytest.mark.parametrize("from_fid", [False, True])
def test_load_wie_nmrglue(exp, from_fid, monkeypatch):
    s = core.load(exp, from_fid=from_fid)
    monkeypatch.setattr(bruker, "_rs", None)
    r = core.load(exp, from_fid=from_fid)
    _close(s.complex_data, r.complex_data)
    assert np.allclose(s.ppm, r.ppm, rtol=0, atol=1e-12)
    assert (s.mhz, s.nucleus, s.solvent, s.pulprog, s.title) == (r.mhz, r.nucleus, r.solvent, r.pulprog, r.title)
    assert abs(s.ph0 - r.ph0) < 1e-6 and abs(s.ph1 - r.ph1) < 1e-6


@pytest.mark.parametrize("exp", SER, ids=lambda p: p.name)
def test_ser_wie_nmrglue(exp):
    dic, data = bruker.read(exp)
    ref_dic, ref = ng.bruker.read(str(exp))
    assert np.array_equal(data, ref) and data.shape == ref.shape and data.dtype == ref.dtype
    for k in ("acqus", "acqu2s", "procs", "proc2s"):
        assert dic[k] == ref_dic[k]
    _close(bruker.remove_digital_filter(dic, data), ng.bruker.remove_digital_filter(ref_dic, ref))
    _close(bruker.fft(data), ng.proc_base.fft(ref))
    assert np.array_equal(bruker.sp(data, off=0.5, end=1.0, pow=2), ng.proc_base.sp(ref, off=0.5, end=1.0, pow=2))
    udic = ng.bruker.guess_udic(ref_dic, ref)
    for dim, indirect in ((0, True), (1, False)):
        assert np.allclose(bruker.ppm_scale(dic, ref.shape[dim], indirect=indirect),
                           ng.fileiobase.uc_from_udic(udic, dim).ppm_scale(), rtol=0, atol=1e-12)


@pytest.mark.parametrize("exp", TWO_D, ids=lambda p: p.name)
@pytest.mark.parametrize("both", [False, True])
def test_2rr_wie_nmrglue(exp, both):
    dic, data = bruker.read_pdata(exp / "pdata" / "1", all_components=both)
    ref_dic, ref = ng.bruker.read_pdata(str(exp / "pdata" / "1"), all_components=both)
    assert dic["procs"] == ref_dic["procs"] and dic["proc2s"] == ref_dic["proc2s"]
    for a, b in zip(data if isinstance(ref, list) else [data], ref if isinstance(ref, list) else [ref]):
        assert np.array_equal(a, b) and a.shape == b.shape and a.dtype == b.dtype


def test_untermatrix_wie_nmrglue():
    flat = np.random.default_rng(0).integers(-1000, 1000, 64 * 48).astype(float)
    assert np.array_equal(bruker._rs.reorder_submatrix(flat, (64, 48), (16, 12)),
                          ng.bruker.reorder_submatrix(flat, (64, 48), (16, 12)))


@pytest.mark.parametrize("exp", TWO_D, ids=lambda p: p.name)
@pytest.mark.parametrize("from_ser", [False, True])
def test_load_2d_wie_nmrglue(exp, from_ser, monkeypatch):
    if from_ser and not (exp / "ser").is_file():
        pytest.skip("keine ser-Datei")
    s = core2d.load(exp, from_ser=from_ser)
    monkeypatch.setattr(bruker, "_rs", None)
    r = core2d.load(exp, from_ser=from_ser)
    _close(s.data, r.data)
    assert np.allclose(s.f1, r.f1, rtol=0, atol=1e-12) and np.allclose(s.f2, r.f2, rtol=0, atol=1e-12)
    assert (s.mhz2, s.kind, s.nuc1, s.nuc2) == (r.mhz2, r.kind, r.nuc1, r.nuc2)


@pytest.mark.parametrize("t2", [False, True])
def test_t1_serie_wie_nmrglue(tmp_path, t2, monkeypatch):
    exp = make_t1_series(tmp_path, t2=t2)
    dic, data = bruker.read(exp)
    ref_dic, ref = ng.bruker.read(str(exp))
    assert np.array_equal(data, ref) and data.shape == ref.shape
    s = relax.load(exp)
    monkeypatch.setattr(bruker, "_rs", None)
    r = relax.load(exp)
    _close(s.series, r.series)
    assert np.allclose(s.ppm, r.ppm, rtol=0, atol=1e-12)
    assert abs(s.ph0 - r.ph0) < 1e-6 and abs(s.ph1 - r.ph1) < 1e-6
