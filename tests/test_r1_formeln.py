"""R1: kleine Moleküle dürfen nicht an den Verhältnisregeln (Kind & Fiehn) scheitern."""
import pytest

from peakwerk.ms import core as ms


@pytest.mark.parametrize("formula, elements", [("CH4", "C"), ("CH4N2O", "CNO"), ("CH2O2", "CO"), ("C2H2O4", "CO"),
                                               ("CCl4", "CCl"), ("CHCl3", "CCl")])
def test_kleine_molekuele_werden_gefunden(formula, elements):
    n = ms.parse_formula(formula)
    found = ms.mz(n, "[M]+")
    assert ms.hill(n) in [c.text for c in ms.search(found, "[M]+", 5, elements)]


def test_keine_trefferflut_bei_m_300():
    n = ms.parse_formula("C15H24O6")  # 300,157 Da
    hits = [c.text for c in ms.search(ms.mz(n, "[M]+"), "[M]+", 5, "CHNO", max_n=1000)]
    # C16H20N4O2 (300,1586) liegt 4,4 ppm neben C15H24O6 (300,1573); ohne Verhältnisregeln kämen N-reiche dazu
    assert hits == ["C15H24O6", "C16H20N4O2"]
