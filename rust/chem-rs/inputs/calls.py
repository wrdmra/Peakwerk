# Zusätzliche Aufrufe für die Aufzeichnung von chem.py (nicht Teil der Projekttests)
from aprogram import chem

SMILES = ["CC(C)Cc1ccc(cc1)C(C)C(=O)O", "CCO", "CC(=O)O", "c1ccccc1", "c1ccncc1", "c1cc[nH]c1", "CC#N", "C#CC", "CC=O",
          "CC(C)=O", "CCOC(=O)C", "c1ccccc1O", "CN", "CNC", "C[N+](=O)[O-]", "OC(=O)c1ccccc1", "CC(=O)Nc1ccc(O)cc1",
          "C1CCCCC1", "C1CO1", "COc1ccccc1", "CC(=O)Cl", "FC(F)(F)C(=O)O", "BrCCCl", "ICI", "P(=O)(O)(O)O", "B(O)(O)O",
          "CS(=O)(=O)O", "CSC", "C=CC=C", "C/C=C/C", "CC.O", "c1ccc2ccccc2c1", "O=C=O", "NC(=O)N", "[NH4+]", "[CH3]C",
          "C[C@@H](N)C(=O)O", "OCC(O)CO", "1CC1", "C%12CC%12", "C=1CC1", "N#Cc1ccccc1", "CC(C)(C)O", "O", "C",
          "S", "ClC(Cl)(Cl)Cl", "c1ccsc1", "c1ccoc1", "CC(=O)OC(C)=O", "CCCCCCCCCCCCCCCC(=O)O", "OC1C(O)C(O)C(O)C(O)C1O"]


def test_aufrufe():
    for s in SMILES:
        m = chem.parse_smiles(s)
        chem.formula(m)
        chem.dbe(m)
        for el in ("C", "H", "N", "O", "Cl", "X"):
            chem.count(m, el)
        chem.visible_h(m, True)
        chem.visible_h(m, False)
        chem.environments(m, "1H")
        chem.environments(m, "13C")
    for bad in ["", "[2H]C", "C(C", "C)C", "Xx", "[Se]", "C1CC", "c1cc"]:
        try:
            chem.parse_smiles(bad)
        except (ValueError, IndexError):
            pass
