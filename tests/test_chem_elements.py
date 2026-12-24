"""2.5.0: mehr Elemente, Isotope, Ladungen und Salze im SMILES-Parser (peakwerk/chem.py).

Summenformeln wurden aus dem SMILES von Hand ausgezählt, die Massen aus den Einzelwerten (häufigstes Isotop je
Element) addiert; sie stammen nicht aus dem Code unter Test."""
import pytest

from peakwerk import candidates, chem, elemente
from peakwerk.ms import core as ms

# Einzelmassen (u): H 1.00782503, D 2.01410178, 13C 13.00335484, N 14.00307400, O 15.99491462, Si 27.97692653,
# Cl 34.96885268, Se(80) 79.9165218, Sn(120) 119.90220163
H, D, N, O, SI, CL, SE, SN = 1.00782503, 2.01410178, 14.003074, 15.99491462, 27.97692653, 34.96885268, 79.9165218, 119.90220163


def mono(smiles):
    return ms.mass(ms.parse_formula(chem.formula(chem.parse_smiles(smiles))))


def test_diselenid():
    smi = "CCN([C@@H](C)C1=CC=CC=C1[Se][Se]C2=C([C@@H2]N(CC)CC)C=CC=C2)CC"
    # Ausgezählt: C = 12 Ringkohlenstoffe + 11 aliphatische (Ethyl 2, CH 1, CH3 1, CH2 1, zwei Ethyl 4, Ethyl 2) = 23;
    # H = 8 Aryl + 5 + 1 + 3 + 2 + 10 + 5 = 34; N2; Se2. (Die Roadmap nannte C24H36N2Se2: das passt nicht zum SMILES.)
    mol = candidates.parse_candidate(smi)
    assert chem.formula(mol) == "C23H34N2Se2"
    assert mol.nuclei == ["77Se"] and any("77Se" in h for h in mol.hints)
    assert any("Stereo" in h for h in mol.hints)  # [C@@H2] ist kein Stereozentrum: Hinweis statt Fehler
    assert mono(smi) == pytest.approx(23 * 12 + 34 * H + 2 * N + 2 * SE, abs=1e-4)  # 498.1052
    assert chem.dbe(mol) == 8  # zwei Benzolringe


def test_tms_ether_und_stannan():
    assert chem.formula(chem.parse_smiles("C[Si](C)(C)OCc1ccccc1")) == "C10H16OSi"
    assert mono("C[Si](C)(C)OCc1ccccc1") == pytest.approx(120 + 16 * H + O + SI, abs=1e-4)  # 180.0970
    assert chem.formula(chem.parse_smiles("CCCC[Sn](CCCC)(CCCC)c1ccccc1")) == "C18H32Sn"
    assert mono("CCCC[Sn](CCCC)(CCCC)c1ccccc1") == pytest.approx(216 + 32 * H + SN, abs=1e-4)  # 368.1526
    assert chem.parse_smiles("CCCC[Sn](CCCC)(CCCC)c1ccccc1").nuclei == ["119Sn"]


def test_salze():
    m = candidates.parse_candidate("C[NH3+].[Cl-]")
    assert chem.formula(m) == "CH6ClN" and chem.formula_main(m) == "CH6N"
    assert mono("C[NH3+].[Cl-]") == pytest.approx(12 + 6 * H + CL + N, abs=1e-4)  # 67.0189
    assert any("Cl−" in h for h in m.hints) and not any("Nettoladung" in h for h in m.hints)
    t = candidates.parse_candidate("CC[NH+](CC)CC.[Cl-]")  # Triethylammoniumchlorid
    assert chem.formula(t) == "C6H16ClN" and len(t.atoms) == 7  # Hauptteil: Triethylammonium
    assert mono("CC[NH+](CC)CC.[Cl-]") == pytest.approx(72 + 16 * H + CL + N, abs=1e-4)  # 137.0971
    assert sum(e.n for e in chem.environments(t, "1H")) == 16  # 15 CH plus N–H
    assert chem.dbe(t) == 0  # Ladung zählt: Et3NH+ wie das neutrale Amin
    assert chem.formula(chem.parse_smiles("[Na+].[Cl-]")) == "ClNa"
    assert any("Nettoladung" in h for h in chem.parse_smiles("C[NH3+]").hints)  # ohne Gegenion: Hinweis, kein Fehler


def test_deuteriert():
    m = chem.parse_smiles("[2H]C([2H])([2H])OC")  # CD3OCH3
    assert chem.formula(m) == "C2H3D3O" and chem.visible_h(m, False) == 3  # D ist im 1H-Spektrum unsichtbar
    assert sum(e.n for e in chem.environments(m, "1H")) == 3
    assert mono("[2H]C([2H])([2H])OC") == pytest.approx(24 + 3 * H + 3 * D + O, abs=1e-4)  # 49.0607
    c = chem.parse_smiles("[2H]C(Cl)(Cl)Cl")  # CDCl3
    assert chem.formula(c) == "CDCl3" and chem.visible_h(c, False) == 0 and chem.environments(c, "1H") == []
    assert mono("[2H]C(Cl)(Cl)Cl") == pytest.approx(12 + D + 3 * CL, abs=1e-4)  # 118.9207
    k = chem.parse_smiles("[13CH4]")
    assert chem.formula(k) == "[13C]H4" and mono("[13CH4]") == pytest.approx(13.0033548 + 4 * H, abs=1e-5)
    with pytest.raises(ValueError):
        chem.parse_smiles("[3H]C")  # Tritium nicht unterstützt


def test_tosylat_bleibt():
    mol = candidates.parse_candidate("C[C@@H]1CC[C@@H](C(C)C)[C@H](OS(=O)(c2ccc(C)cc2)=O)C1")
    assert chem.formula(mol) == "C17H26O3S" and mol.hints == []


def test_elemente_und_klammern():
    assert chem.formula(chem.parse_smiles("c1cc[se]c1")) == "C4H4Se"  # Selenophen, aromatisches [se]
    assert chem.formula(chem.parse_smiles("C[Ge](C)(C)C")) == "C4H12Ge"
    assert chem.formula(chem.parse_smiles("C[As](C)C")) == "C3H9As"
    assert chem.formula(chem.parse_smiles("[Na]")) == "Na" and chem.parse_smiles("[Zn]").atoms[0].h == 0  # keine H bei Metallen
    assert chem.formula(chem.parse_smiles("O=[N+]([O-])c1ccccc1")) == "C6H5NO2" and chem.dbe(
        chem.parse_smiles("O=[N+]([O-])c1ccccc1")) == 5
    with pytest.raises(ValueError, match="nicht unterstützt"):
        chem.parse_smiles("[Xx]")
    with pytest.raises(ValueError):
        candidates.parse_candidate("C(C)(C)(C)(C)C")  # fünfwertiges C bleibt ein Fehler


def test_verschiebungen_neue_elemente():
    def rng(smi, nuc, label):
        return next((e.lo, e.hi) for e in chem.environments(chem.parse_smiles(smi), nuc) if e.label.startswith(label))

    assert rng("C[Si](C)(C)C", "1H", "CH3 an Si") == (-0.1, 0.3)  # SiMe4 0 ppm
    assert rng("C[Si](C)(C)C", "13C", "CH3 an Si") == (-5, 5)
    assert rng("CC[Se]c1ccccc1", "1H", "CH2 an") == (2.5, 3.1)  # Se–CH2
    assert rng("C[Sn](C)(C)c1ccccc1", "1H", "CH3 an Sn") == (0.0, 0.6)
    assert rng("C[Sn](C)(C)c1ccccc1", "13C", "CH3 an Sn") == (-12, 0)
    # Element ohne Tabelle: breiter Bereich, als unsicher gekennzeichnet, keine Ausnahme
    lo, hi = rng("C[As](C)C", "1H", "CH3 an As")
    assert hi - lo > 5
    assert all("(unsicher)" in e.label for e in chem.environments(chem.parse_smiles("C[Mg]Br"), "13C"))


def test_ms_formeln_mit_isotopen():
    assert ms.parse_formula("C2H3D3O") == {"C": 2, "H": 3, "D": 3, "O": 1}
    assert ms.hill(ms.parse_formula("CD Cl3")) == "CDCl3" and ms.hill(ms.parse_formula("[13C]H4")) == "[13C]H4"
    # Isotopenmuster Se2: Linien von 74Se bis 82Se, größter Peak bei 80Se/80Se bzw. gemischt
    pat = ms.isotope_pattern(ms.parse_formula("C23H34N2Se2"))
    assert pat[0][0] < ms.mass(ms.parse_formula("C23H34N2Se2")) < pat[-1][0]
    assert ms.average_mass(ms.parse_formula("C18H32Sn")) == pytest.approx(18 * 12.011 + 32 * 1.00794 + 118.71, abs=0.05)


@pytest.mark.parametrize("el", elemente.SYMBOLS)
def test_jedes_element(el):
    """Silber fehlte: jedes Element muss als SMILES, Formel, Masse, Isotopenmuster und Umgebung durchlaufen."""
    if el == "H":
        return
    mol = candidates.parse_candidate(f"CC(=O)O[{el}]")
    f = ms.parse_formula(chem.formula(mol))
    assert f[el] == {"C": 3, "O": 3}.get(el, 1)
    assert sum(p for _, p in ms.ISOTOPES[el]) == pytest.approx(1, abs=3e-3)
    assert ms.ISOTOPES[el][0][1] == max(p for _, p in ms.ISOTOPES[el])  # erstes = häufigstes
    assert max(ms.isotope_pattern({el: 1}), key=lambda t: t[1])[0] == pytest.approx(ms.MONO[el], abs=0.01)
    assert -1 <= ms.dbe(f) == chem.dbe(mol) or el in chem._VALENCE or el in ("Mg", "Fe", "Cu", "Zn", "Pd")
    assert chem.environments(mol, "13C") and chem.environments(mol, "1H")


def test_molmassen_neuer_elemente():
    """Standard-Atommassen (IUPAC, gerundet)."""
    for el, m in {"Ag": 107.868, "Au": 196.967, "Pt": 195.084, "Hg": 200.592, "Ni": 58.693, "Co": 58.933, "Mn": 54.938,
                  "Cr": 51.996, "Ti": 47.867, "Al": 26.982, "Ru": 101.07, "Rh": 102.906, "Ir": 192.217, "W": 183.84,
                  "Mo": 95.95, "Zr": 91.224, "Cd": 112.414, "Gd": 157.25, "U": 238.029, "Bi": 208.980}.items():
        assert ms.average_mass({el: 1}) == pytest.approx(m, abs=0.03), el
    assert mono("[107Ag]Cl") == pytest.approx(106.90509 + CL, abs=1e-3)


def test_silberkomplexe():
    def c_am_metall(smi):
        mol = candidates.parse_candidate(smi)
        return next((e.lo, e.hi) for e in chem.environments(mol, "13C") if any(chem.am_metall(mol, i) for i in e.atoms))

    lo, hi = c_am_metall("Cc1cc(C)cc(C)c1N1C=CN(c2c(C)cc(C)cc2C)C1=[Ag]Cl")  # IMesAgCl, Carben-C um 185 ppm
    assert lo < 185 < hi
    mol = chem.parse_smiles("CNC->[Ag+]")
    assert chem.formula(mol) == "C2H7AgN" and mol.nuclei == ["109Ag"]  # koordinative Bindung kostet kein H
    assert chem.formula(chem.parse_smiles("C1C[NH2]->[Pt](Cl)(Cl)<-[NH2]1")) == "C2H8Cl2N2Pt"
    assert chem.formula(chem.parse_smiles("Cl[Pt@SP1](Cl)([NH3])[NH3]")) == "Cl2H6N2Pt"
    candidates.parse_candidate("O=C=[Ni](=C=O)(=C=O)=C=O")
    candidates.parse_candidate("[OH2][Ag]")  # Wasser am Metall ist keine unzulässige Bindungszahl
    m = chem.parse_smiles("[Ag+].O=C([O-])C(F)(F)F")
    assert chem.formula(m) == "C2AgF3O2" and not any("Nettoladung" in h for h in m.hints)


def test_netz_am_metall():
    """Das Netz kennt keine Metalle: am Metall gilt die Bereichsmitte mit großer Unsicherheit, sonst weiter das Netz."""
    from peakwerk.nmr import c13net

    rows = c13net.predict(chem.parse_smiles("CN1C=CN(C)C1=[Ag]Cl"))
    assert [r["source"] for r in rows].count("Bereichsmitte") == 1
    carben = next(r for r in rows if r["source"] == "Bereichsmitte")
    assert abs(carben["shift"] - 182) < carben["sd"]
    assert all(r["source"] == c13net.SOURCE for r in c13net.predict(chem.parse_smiles("c1ccn(->[Ag+])cc1")))
