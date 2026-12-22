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


# Publizierte monokline Zellen (a, b, c / Å, β / °) und ihre Auslöschungen; Linienlagen daraus simuliert.
MONOCLINIC = {
    # ZrO2 (Baddeleyit), P21/c: Fukui & Fujimoto, Acta Cryst. B 75 (2019), COD 2108450
    "ZrO2": ((5.1473, 5.20878, 5.31657, 99.2056), "P21/c"),
    # Paracetamol Form I, P21/n: Bouhmaida et al., Acta Cryst. B 65 (2009) 363, COD 2104364
    "Paracetamol": ((7.0915, 9.2149, 11.6015, 97.865), "P21/n"),
    # Aspirin Form I, P21/c: Varughese et al., Chem. Sci. 2 (2011) 2236, COD 1515581
    "Aspirin": ((12.1016, 6.4721, 11.3344, 111.593), "P21/c"),
    # CuO (Tenorit), C2/c: Volanti et al., CrystEngComm 12 (2010) 1696, COD 7212242
    "CuO": ((4.6837, 3.4226, 5.1288, 99.54), "C2/c"),
    # Diopsid, C2/c: Thompson & Downs, Am. Mineral. 93 (2008) 177, COD 1000007
    "Diopsid": ((9.7397, 8.9174, 5.2503, 105.866), "C2/c"),
    # Gips, C2/c (nicht reduzierte Aufstellung): Henry et al., J. Appl. Cryst. 42 (2009) 1176, COD 2300258
    "Gips": ((6.28689, 15.2131, 6.52996, 127.43), "C2/c"),
}


def monoclinic_pattern(cell, group, foreign):
    a, b, c, beta = cell
    s, co = np.sin(np.radians(beta)), np.cos(np.radians(beta))
    h, k, l = (x.ravel() for x in np.meshgrid(np.arange(-8, 9), np.arange(9), np.arange(12), indexing="ij"))
    mask = ((h != 0) | (k != 0) | (l != 0)) & ((l > 0) | (h >= 0))
    mask &= ~((h == 0) & (l == 0) & (k % 2 == 1))
    if group == "C2/c":
        mask &= ((h + k) % 2 == 0) & ~((k == 0) & (l % 2 == 1))
    else:
        mask &= ~((k == 0) & (((l if group == "P21/c" else h + l) % 2) == 1))
    q = np.sort(((h / (a * s))**2 + (k / b)**2 + (l / (c * s))**2 - 2 * h * l * co / (a * c * s * s))[mask])
    tt = []
    for t in np.degrees(2 * np.arcsin(np.clip(CU * np.sqrt(q) / 2, 0, 1))):
        if not tt or t - tt[-1] > .03:  # nicht auflösbare Linien zusammenfassen
            tt.append(t)
    rng = np.random.default_rng(1)
    tt = np.array(tt[:20]) + rng.choice([-1, 1], 20) * rng.uniform(.01, .02, 20)  # Messfehler 0,01–0,02° 2θ
    return np.sort(np.r_[tt, rng.uniform(tt[0] + .5, tt[-1], foreign)])[:20]


@pytest.mark.parametrize("name", MONOCLINIC)
def test_monoclinic(name):
    cell, group = MONOCLINIC[name]
    results = autoindex(monoclinic_pattern(cell, group, 1), CU)
    volume = cell[0] * cell[1] * cell[2] * np.sin(np.radians(cell[3]))
    assert any(r.system == "monoclinic" and r.volume == pytest.approx(volume, rel=.01)
               and r.cell[1] == pytest.approx(cell[1], rel=.006) and r.cell[4] >= 90 for r in results[:3])


def test_monoclinic_skipped_for_clear_higher_symmetry():
    results = autoindex(pattern("cubic", (5.64,) * 3, "F"), CU)
    assert results[0].system == "cubic" and all(r.system != "monoclinic" for r in results)
    assert "Monoklin nicht gesucht" in results.warning
