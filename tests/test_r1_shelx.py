"""R1: codierte U-Werte (SHELXL: 10·m + p) und gleiche Atomnamen in mehreren RESI-Blöcken."""
import numpy as np
import pytest

from peakwerk.cif import core

HEAD = ("TITL x in P1\nCELL 0.71073 10 10 10 90 90 90\nZERR 1 0 0 0 0 0 0\nLATT -1\nSFAC C\nUNIT 6\n"
        "FVAR 0.5 0.04\n")


def test_u_werte_fest_und_an_freie_variable_gekoppelt():
    text = HEAD + ("C1 1 0.1 0.1 0.1 11.0 10.05\n"      # fest 0,05
                   "C2 1 0.3 0.3 0.3 11.0 21.0\n"       # FVAR(2) · 1,0 = 0,04
                   "C3 1 0.5 0.5 0.5 11.0 -20.05\n"     # 0,05 · (1 − FVAR(2)) = 0,048
                   "C4 1 0.7 0.7 0.7 11.0 10.03 10.06 10.09 10.01 0.0 0.0\nEND\n")
    _, (_, at, an) = core.shelx(text)
    assert [float(v) for v in at["_atom_site_u_iso_or_equiv"]] == pytest.approx([0.05, 0.04, 0.048, 0.06])
    assert [float(an[f"_atom_site_aniso_u_{ij}"][0]) for ij in ("11", "22", "33", "23")] == \
        pytest.approx([0.03, 0.06, 0.09, 0.01])


def test_gleiche_namen_in_resi_bloecken_bleiben_eindeutig():
    text = HEAD + ("RESI 1 ALA\nC1 1 0.1 0.1 0.1 11.0 0.02\nC2 1 0.25 0.1 0.1 11.0 0.02\n"
                   "RESI ALA 2\nC1 1 0.6 0.6 0.6 11.0 0.02\nC2 1 0.75 0.6 0.6 11.0 0.02 0.02 0.02 0.0 0.0 0.0\n"
                   "RESI 0\nC1 1 0.4 0.4 0.4 11.0 0.02\nEND\n")
    d, lps = core.shelx(text)
    assert lps[1]["_atom_site_label"] == ["C1_1", "C2_1", "C1_2", "C2_2", "C1"]
    assert lps[2]["_atom_site_aniso_label"] == ["C2_2"]
    s = core.structure(d, lps, grow=False)
    bonds, _ = core.geometry(s)
    assert sorted(d_ for *_, d_ in bonds) == pytest.approx([1.5, 1.5])  # nur innerhalb der Reste, je 0,15·10 Å
    names = [{s.labels[i] for i in b[:2]} if isinstance(b[0], (int, np.integer)) else set(b[:2]) for b in bonds]
    assert sorted(map(sorted, names)) == [["C1_1", "C2_1"], ["C1_2", "C2_2"]]
