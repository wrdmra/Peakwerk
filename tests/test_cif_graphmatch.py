"""Graphzuordnung: synthetische Symmetrien und Teilgerüste."""
from pathlib import Path
from time import perf_counter
from types import SimpleNamespace
import numpy as np
import pytest
from peakwerk.cif import graphmatch as gm, superpose as sp


def graph(n, edges):
    g=[set() for _ in range(n)]
    for i,j in edges:
        g[i].add(j); g[j].add(i)
    return g


def permutation(e,g,x,y):
    rng=np.random.default_rng(42)
    q,_=np.linalg.qr(rng.normal(size=(3,3)))
    if np.linalg.det(q)<0: q[:,0]*=-1
    order=rng.permutation(len(e)); inverse=np.argsort(order)
    return [e[i] for i in order],[{int(inverse[j]) for j in g[i]} for i in order],(y@q.T+np.array([4,3,-2]))[order]


def rmsd(result,x,y):
    i,j=zip(*result.pairs)
    return sp.kabsch(x[list(i)],y[list(j)]).rmsd


def phenyl():
    a=np.arange(6)*np.pi/3
    ring=np.c_[1.4*np.cos(a),1.4*np.sin(a),np.zeros(6)]
    f=np.arange(3)*2*np.pi/3
    xyz=np.vstack((ring,[2.9,0,0],np.c_[np.full(3,3.4),1.2*np.cos(f),1.2*np.sin(f)],[-2.8,0,0]))
    elements=['C']*7+['F']*3+['O']
    g=graph(len(elements),[(i,(i+1)%6) for i in range(6)]+[(0,6),(6,7),(6,8),(6,9),(3,10)])
    return elements,g,xyz


def test_phenyl_cf3():
    e,g,x=phenyl(); y=x.copy(); y[:6,1:]*=-1
    eb,gb,y=permutation(e,g,x,y)
    r=gm.match(e,g,eb,gb,x,y)
    assert r.exact and r.ambiguous and r.n_automorphic_choices>1
    assert rmsd(r,x,y)<1e-6
    y+=np.random.default_rng(7).normal(scale=.02,size=y.shape)
    r=gm.match(e,g,eb,gb,x,y)
    assert r.exact and rmsd(r,x,y)<.05
    assert g==phenyl()[1]


def test_tert_butyl_and_lexicographic():
    a=np.arange(3)*2*np.pi/3
    x=np.vstack(([-1.5,0,0],[0,0,0],np.c_[np.full(3,.5),1.4*np.cos(a),1.4*np.sin(a)],[-2.2,1.1,.3]))
    e=['C','C','C','C','C','O']; g=graph(6,[(0,1),(1,2),(1,3),(1,4),(0,5)])
    y=x.copy(); y[2:5]=x[[3,4,2]]
    naive=sp.kabsch(x,y).rmsd
    r=gm.match(e,g,e,g,x,y)
    assert r.exact and rmsd(r,x,y)<naive*.01
    lex=gm.match(e,g,e,g)
    assert lex.ambiguous and lex.pairs==[(i,i) for i in range(6)]


def test_partial_and_timeout():
    e,g,x=phenyl(); eb=e+['N']; gb=[set(n) for n in g]+[{2}]; gb[2].add(len(e))
    r=gm.match(e,g,eb,gb,x,np.vstack((x,[0,3,0])))
    assert not r.exact and len(r.pairs)==len(e) and r.n_unmatched_a==0 and r.n_unmatched_b==1
    assert gm.match(['C'],[set()],['O'],[set()]).pairs==[]
    grid=graph(36,[(i,i+1) for i in range(36) if i%6!=5]+[(i,i+6) for i in range(30)])
    start=perf_counter(); r=gm.match(['C']*36,grid,['C']*36,grid,time_limit=0.)
    assert r.timed_out and perf_counter()-start<1
    with pytest.raises(ValueError): gm.match([],[],['C'],[set()])
    with pytest.raises(ValueError): gm.match(['C'],[],['C'],[set()])


def test_real_cif():
    from peakwerk.cif import core
    from peakwerk.cif.superpose_dialog import asym
    data=Path(__file__).parent/'data/cif'
    a=asym(*core.read(data/'sucrose.cif'))
    b=asym(*core.read(data/'benzol.res'))
    result=sp.compare(a,b,by='graph')
    assert np.isfinite(result.rmsd) and len(result.pairs)<=min(len(a.elements),len(b.elements))
