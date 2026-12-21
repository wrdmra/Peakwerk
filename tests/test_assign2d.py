from pathlib import Path

from peakwerk.nmr import assign2d, core, core2d

DATA = Path(__file__).parent / "data"


def test_assign_ibuprofen_1h_13c_cosy():
    h1, c13 = core.load(DATA / "ibuprofen_1h"), core.load(DATA / "ibuprofen_13c")
    for s in (h1, c13):
        core.reference_to_solvent(s)
    r = assign2d.assign(h1, c13, cosy=core2d.load(DATA / "ibuprofen_cosy"))
    by = {round(p.ppm, 2): p for p in r.protons}
    partners = lambda x: {round(r.protons[i].ppm, 2) for i in by[x].cosy}  # noqa: E731
    assert 1.50 in partners(3.71) and {2.45, 0.90} <= partners(1.85)
    assert len(r.carbons) == 10 and not any(abs(c.ppm - 77.16) < 1 for c in r.carbons)  # CDCl3 ausgelassen


def test_misfit():
    assert assign2d._misfit("CH2", 2) == 0 and assign2d._misfit("CH2", 1) == 1 and assign2d._misfit("CH3", 1) == 2


def test_dept_ausrichtung_aendert_offenes_spektrum_nicht():
    c13 = core.load(DATA / "ibuprofen_13c")
    dept = core.load(DATA / "ibuprofen_13c")
    dept.shift_reference(0.0, 0.2)
    before = float(dept.ppm[0])
    assign2d.assign(None, c13, dept135=dept)
    assert float(dept.ppm[0]) == before
