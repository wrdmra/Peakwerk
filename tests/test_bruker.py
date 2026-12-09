"""Bruker-Leser aus rust/bruker-rs gegen nmrglue (ADR-007), mit den echten Daten aus tests/data."""

from pathlib import Path

import nmrglue as ng
import numpy as np
import pytest

from aprogram.nmr import bruker, core

DATA = Path(__file__).parent / "data"
EXPS = sorted(p.parent for p in DATA.glob("*/acqus"))
ONE_D = [p for p in EXPS if not (p / "acqu2s").is_file()]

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
