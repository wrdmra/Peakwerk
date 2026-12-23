"""Y8a: ¹H-Aufspaltung höherer Ordnung per Spinsimulation statt Regel erster Ordnung."""

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from peakwerk import chem
from peakwerk.nmr import core, hoeher, spinsys, structure

DATA = Path(__file__).parent / "data"
ZIMTSAEURE = "OC(=O)/C=C/c1c(Cl)c(Cl)c(Cl)c(Cl)c1Cl"  # zwei Vinyl-H, sonst nichts an C
MHZ = 400.0


def spektrum(lines, mhz=MHZ, lw=1.0):
    """Lorentz-Linien (Hz, Fläche) mit etwas Rauschen (fester Startwert)."""
    ppm = np.arange(max(f for f, _ in lines) / mhz + 0.3, min(f for f, _ in lines) / mhz - 0.3, -0.15 / mhz)
    y = sum(w * (lw / 2) / np.pi / ((ppm * mhz - f) ** 2 + (lw / 2) ** 2) for f, w in lines)
    y += 0.003 * y.max() * np.random.default_rng(1).standard_normal(len(y))
    return SimpleNamespace(ppm=ppm, real=y, mhz=mhz, solvent=None)


def ab(dnu, j=15.9, mitte=6.6):
    """AB analytisch: Linien bei ν̄ ± (C ± J)/2 mit C = √(Δν² + J²), außen 1 − J/C, innen 1 + J/C."""
    c, m = np.hypot(dnu, j), mitte * MHZ
    return [(m + s * (c + j) / 2, 1 - j / c) for s in (1, -1)] + [(m + s * (c - j) / 2, 1 + j / c) for s in (1, -1)]


def mult(lines, mhz=MHZ, kind="d"):
    a, b = min(f for f, _ in lines) / mhz - 3 / mhz, max(f for f, _ in lines) / mhz + 3 / mhz
    return core.Multiplet(a, b, (a + b) / 2, kind, [], 1.0)


def urteile(smiles, mults, spec, later=None):
    """Zuordnung der Multipletts der Reihe nach zu den nicht austauschbaren Umgebungen (δ absteigend)."""
    hoeher._CACHE.clear()
    mol = chem.parse_smiles(smiles)
    envs = chem.environments(mol, "1H")
    free = iter(mults)
    pairs = [(e.atoms, None if e.exchangeable else next(free, None)) for e in envs]
    return list(set(hoeher.judge(mol, pairs, spec, later).values()))


def test_ab_analytisch_gleich_spinsys():
    nu, J = np.array([12.0, -12.0]), np.array([[0, 15.9], [15.9, 0]])
    got = spinsys.lines(nu, J)
    want = sorted((f - 6.6 * MHZ, w / 2) for f, w in ab(24.0))
    assert np.allclose(np.array(got)[:, 0], [f for f, _ in want])
    assert np.allclose(np.array(got)[:, 1], [w for _, w in want])


@pytest.mark.parametrize("dnu", [10, 25, 80])
def test_ab_passt(dnu):
    lines = ab(dnu)
    spec = spektrum(lines)
    hi, lo = sorted(lines, reverse=True)[:2], sorted(lines)[:2]
    v, = urteile(ZIMTSAEURE, [mult(hi), mult(lo)], spec)
    assert v.kind == "passt" and "trans 16 → " in v.text and "2 Spins" in v.text


def test_zwei_singuletts_sind_kein_ab():
    lines = [(2652.5, 1.0), (2627.5, 1.0)]
    v, = urteile(ZIMTSAEURE, [mult(lines[:1]), mult(lines[1:])], spektrum(lines))
    assert v.kind == "weicht"


def test_abx_aromat_bei_60_mhz():
    """1,2,4-trisubstituiert, Kopplungen bewusst neben den Regelwerten."""
    mhz = 60.0
    nu = np.array([7.36, 7.14, 6.96]) * mhz
    J = np.zeros((3, 3))
    J[0, 1], J[1, 2], J[0, 2] = 2.5, 8.7, 0.3
    lines = [(f, w) for f, w in spinsys.lines(nu, J + J.T)]
    spec = spektrum(lines, mhz, 0.6)
    teile = [[x for x in lines if abs(x[0] - n) < 6.4] for n in nu]
    mults = [mult(t, mhz) for t in teile]
    v, = urteile("Oc1ccc(Cl)cc1Cl", mults, spec)
    assert v.kind == "passt" and "3 Spins" in v.text


def test_aabb_ibuprofen_gemessen():
    spec = core.load(DATA / "ibuprofen_1h")
    mults = core.auto_analyse(spec)
    res = structure.match_h(chem.parse_smiles("CC(C)Cc1ccc(cc1)C(C)C(=O)O"), mults, spec)
    arom = [r for r in res.rows if r.env.label.startswith("ArCH")]
    assert len(arom) == 2 and all("4 Spins" in r.info and not r.unjudged and not r.note for r in arom)


def test_ueber_acht_spins_nicht_beurteilt():
    mol = chem.parse_smiles("CCCCCCCCCCCC")  # mittlere CH2 liegen fast gleich
    envs = chem.environments(mol, "1H")
    m = core.Multiplet(1.2, 1.35, 1.27, "m", [], 1.0)
    spec = spektrum([(1.27 * MHZ, 1.0)])
    got = hoeher.judge(mol, [(e.atoms, m if i == 0 else None) for i, e in enumerate(envs)], spec)
    assert got and {v.kind for v in got.values()} == {"offen"}
    assert "gekoppelte H" in next(iter(got.values())).text


def test_hintergrund_und_zwischenspeicher():
    lines = ab(25)
    spec = spektrum(lines)
    mults = [mult(sorted(lines, reverse=True)[:2]), mult(sorted(lines)[:2])]
    v, = urteile(ZIMTSAEURE, mults, spec, later=False)
    assert v.kind == "offen" and "nicht simuliert" in v.text
    jobs = []
    mol = chem.parse_smiles(ZIMTSAEURE)
    envs = chem.environments(mol, "1H")
    free = iter(mults)
    pairs = [(e.atoms, None if e.exchangeable else next(free, None)) for e in envs]
    for _ in range(2):  # zweiter Aufruf während der Rechnung startet keine zweite
        assert {v.kind for v in hoeher.judge(mol, pairs, spec, jobs.append).values()} == {"offen"}
    assert len(jobs) == 1
    jobs[0]()
    assert {v.kind for v in hoeher.judge(mol, pairs, spec, False).values()} == {"passt"}


def test_ohne_spektrum_bleibt_die_alte_regel():
    mol = chem.parse_smiles(ZIMTSAEURE)
    m = core.Multiplet(6.55, 6.65, 6.6, "s", [], 1.0, 1.0)
    row = next(r for r in structure.match_h(mol, [m]).rows if r.ppm is not None)
    assert "statt 1 Nachbar-H" in row.note and not row.info
