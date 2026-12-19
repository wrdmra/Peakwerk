"""Synthetische DOSY-Mischung; feste Gradienten und Seed."""
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pytest
from peakwerk.nmr import dosy, dosy_map as dm

DELTA, BIG = .002, .1


def mixture(overlap=False):
    rng = np.random.default_rng(42)
    ppm = np.linspace(8, 0, 801)
    gradients = np.linspace(0, .49, 32)[rng.permutation(32)]
    b = dosy.b_value(gradients, DELTA, BIG)
    signals = [(7, 8e-10), (6, 8e-10), (3, 2e-10), (2, 2e-10)]
    data = rng.normal(0, .00015, (len(b), len(ppm)))
    for pos, d in signals:
        data += np.exp(-b[:, None]*d)*np.exp(-((ppm[None, :] - pos)/.018)**2)
    if overlap:
        for d in (8e-10, 2e-10):
            data += .7*np.exp(-b[:, None]*d)*np.exp(-((ppm[None, :] - 4)/.018)**2)
    return SimpleNamespace(ppm=ppm, series=data, delays=gradients, phased=lambda row: row), signals


def test_groups_and_overlap():
    spec, signals = mixture(True)
    raw = spec.series.copy()
    peaks = dm.fit_peaks(spec, [p for p, _ in signals]+[4], delta=DELTA, big_delta=BIG)
    assert np.array_equal(spec.series, raw)
    assert all(p.ok for p in peaks)
    assert all(p.model == 'mono' for p in peaks[:4])
    assert peaks[-1].model == 'bi'
    assert sorted(peaks[-1].d) == pytest.approx([2e-10, 8e-10], rel=.1)
    groups = dm.group(peaks)
    assert len(groups) == 2
    assert sorted(g.d for g in groups) == pytest.approx([2e-10, 8e-10], rel=.03)
    assert all(len(g.peaks)==3 for g in groups)
    assert 1e-10 < dm.radius(groups[0],298,.001) < 2e-9
    assert all(p.model == 'mono' for p in dm.fit_peaks(spec, [4], delta=DELTA,big_delta=BIG,model='mono'))


def test_bad_and_map():
    spec, sig = mixture()
    spec.series[:, 400] += .0001
    b = dosy.b_value(spec.delays, DELTA, BIG)
    spec.series[:, 300] += 20*np.exp(-b*1e-13)
    peaks = dm.fit_peaks(spec,[4,5],delta=DELTA,big_delta=BIG,window_ppm=.001)
    assert not peaks[0].ok
    assert not peaks[1].ok and peaks[1].d[0] < 1e-12
    ppm, grid, z = dm.map_image(spec,DELTA,BIG)
    assert z.shape == (len(grid), len(ppm))
    for pos,d in (sig[1],sig[-1]):
        i = np.argmin(abs(ppm-pos))
        assert abs(grid[z[:,i].argmax()] - np.log10(d)) <= abs(grid[1]-grid[0])
    spec.series[0,0] = np.nan
    with pytest.raises(ValueError):
        dm.map_image(spec,DELTA,BIG)
    spec.series = spec.series[:3]; spec.delays = spec.delays[:3]
    with pytest.raises(ValueError):
        dm.fit_peaks(spec,None,delta=DELTA,big_delta=BIG)


def test_real_dosy():
    folders = [p.parent for p in (Path(__file__).parent/'data').rglob('difflist') if dosy.is_dosy(p.parent)]
    if not folders:
        pytest.skip('Keine echte DOSY-Messung in tests/data')
    spec = dosy.load(folders[0]); _,delta,big = dosy.parameters(folders[0])
    assert dm.fit_peaks(spec,None,delta=delta,big_delta=big)
