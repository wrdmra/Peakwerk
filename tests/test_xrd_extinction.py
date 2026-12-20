import pytest
from peakwerk.xrd.indexing import assign_hkl
from peakwerk.xrd.lattice import two_theta

CU=1.5406


def calc(hkl,cell):
    return two_theta(*hkl,*cell[:3],CU,*cell[3:])


def test_fcc_bcc():
    cell=(4.05,4.05,4.05,90,90,90)
    fcc=[(1,1,1),(2,0,0),(2,2,0),(3,1,1),(2,2,2)]
    f=assign_hkl([calc(h,cell) for h in fcc],cell,CU,spacegroup='F m -3 m')
    assert [r.hkl for r in f]==fcc
    assert assign_hkl([calc((1,0,0),cell),calc((1,1,0),cell)],cell,CU,spacegroup='225')==[None,None]
    assert assign_hkl([calc((1,0,0),cell)],cell,CU)[0].hkl==(1,0,0)
    bcc=[(1,1,0),(2,0,0),(2,1,1)]
    assert [r.hkl for r in assign_hkl([calc(h,cell) for h in bcc],cell,CU,spacegroup='I m -3 m')]==bcc


def test_monoclinic_and_invalid():
    cell=(4.3,6.7,8.2,90,105,90)
    assert assign_hkl([calc((0,1,0),cell)],cell,CU,tol_deg=.001,spacegroup='P 21/c')==[None]
    assert assign_hkl([calc((0,2,0),cell)],cell,CU,tol_deg=.001,spacegroup='P 21/c')[0].hkl==(0,2,0)
    with pytest.raises(ValueError):
        assign_hkl([],cell,CU,spacegroup='unbekannt')
