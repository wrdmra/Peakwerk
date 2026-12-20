from pathlib import Path
import numpy as np
import pytest
from peakwerk.xrd.autoindex import autoindex

CU=1.5406
CASES=[('cubic',(5.64,5.64,5.64),'F'),('cubic',(4.2,4.2,4.2),'I'),
       ('tetragonal',(4.,4.,6.5),'P'),('hexagonal',(3.2,3.2,5.2),'P'),
       ('orthorhombic',(4.1,5.7,7.3),'P')]


def pattern(system,axes,centering='P',noise=.01):
    h,k,l=np.indices((12,12,12)).reshape(3,-1)
    mask=(h+k+l)>0
    if centering=='F': mask &= (h%2==k%2)&(k%2==l%2)
    elif centering=='I': mask &= (h+k+l)%2==0
    a,b,c=axes
    q=(h*h+k*k+h*k)*4/(3*a*a)+l*l/(c*c) if system=='hexagonal' else h*h/(a*a)+k*k/(b*b)+l*l/(c*c)
    q=np.unique(np.round(q[mask],10)); q=q[CU**2*q/4<.98][:20]
    tt=np.degrees(2*np.arcsin(CU*np.sqrt(q)/2))
    return tt+np.random.default_rng(42).normal(0,noise,len(tt))


@pytest.mark.parametrize('system,axes,centering',CASES)
def test_cells(system,axes,centering):
    tt=pattern(system,axes,centering)
    results=autoindex(tt,CU,systems=(system,))
    assert results
    r=results[0]
    assert sorted(r.cell[:3])==pytest.approx(sorted(axes),rel=.005)
    assert r.volume==pytest.approx(np.prod(axes)*(.8660254 if system=='hexagonal' else 1),rel=.015)
    assert r.m20>20 and r.n_unindexed<=2
    assert r.n_indexed+r.n_unindexed==len(tt)


def test_foreign_line_and_noise():
    tt=pattern('cubic',(5.64,)*3,'F')
    results=autoindex(np.r_[tt,18.33],CU,systems=('cubic',))
    assert results[0].cell[0]==pytest.approx(5.64,rel=.005)
    assert results[0].n_unindexed>=1 and results[0].m20>20
    with pytest.raises(ValueError): autoindex([15,20,30,40],CU)
    random=np.sort(np.random.default_rng(12).uniform(10,110,20))
    results=autoindex(random,CU,systems=('cubic','tetragonal'))
    assert not results or results[0].warning


def test_real_powder():
    # Die Gerätebeispiele enthalten kein dokumentiertes vollständiges Zellmodell derselben Probe.
    source=Path(__file__).parent/'data/xrd/QUELLE.md'
    assert source.is_file()
    pytest.skip('Keine PXRD-Testdatei mit zugehöriger vollständig bekannter Zelle vorhanden')


def test_default_systems_and_timeout():
    tt=pattern('cubic',(4.2,)*3,'I')
    r=autoindex(tt,CU)
    assert r[0].centering=='I' and r[0].cell[0]==pytest.approx(4.2,rel=.005)
    assert [x.m20 for x in r]==sorted((x.m20 for x in r),reverse=True)
    assert len(r)>1
    tt=pattern('orthorhombic',(4.1,5.7,7.3))
    r=autoindex(tt,CU,systems=('orthorhombic',),time_limit=0)
    assert 'abgebrochen' in r.warning


def test_cell_at_range_boundary():
    tt=pattern('cubic',(30.,)*3,'P',noise=0)
    results=autoindex(tt,CU,systems=('cubic',))
    assert results and results[0].cell[0]==pytest.approx(30,rel=.005)
