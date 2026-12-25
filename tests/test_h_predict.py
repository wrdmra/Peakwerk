"""¹H-Vorhersage: publizierte Lagen in CDCl3, Schale 0, =CH2, OH/NH."""
import pytest

from peakwerk import chem
from peakwerk.mol import check, spectra
from peakwerk.mol import core
from peakwerk.nmr import hose, increments, simulate

# (SMILES, {Atomindex: δ in CDCl3}). Lösungsmittel/Reagenzien: Fulmer et al., Organometallics 2010, 29, 2176;
# Anisol, Anilin, Styrol, Acetophenon, Nitrobenzol, Methylacetat, Benzaldehyd, Acetaldehyd: übliche Literaturwerte (SDBS).
PUBLISHED = [
    ("CCO", {0: [1.25], 1: [3.72]}),
    ("CO", {0: [3.49]}),
    ("ClCCl", {1: [5.30]}),
    ("ClCCCl", {1: [3.73], 2: [3.73]}),
    ("Cc1ccccc1", {0: [2.36], 2: [7.17], 3: [7.25], 4: [7.17]}),
    ("C1CCOC1", {0: [1.85], 4: [3.76]}),
    ("CCOC(C)=O", {0: [1.26], 1: [4.12], 4: [2.05]}),
    ("CCOCC", {0: [1.21], 1: [3.48]}),
    ("CC(C)O", {0: [1.22], 1: [4.04]}),
    ("CC#N", {0: [2.10]}),
    ("c1ccncc1", {0: [7.68], 1: [7.29], 2: [8.62]}),
    ("Nc1ccccc1", {2: [6.68], 3: [7.14], 4: [6.75]}),
    ("COc1ccccc1", {0: [3.80], 3: [6.90], 4: [7.28], 5: [6.94]}),
    ("CC(C)=O", {0: [2.17]}),
    ("CCC(C)=O", {0: [1.06], 1: [2.46], 3: [2.14]}),
    ("C1CCCCC1", {0: [1.43]}),
    ("C1COCCO1", {0: [3.71]}),
    ("CC(C)(C)O", {0: [1.28]}),
    ("COC(C)(C)C", {0: [3.22], 3: [1.19]}),
    ("COCCOC", {0: [3.40], 2: [3.55]}),
    ("C[N+](=O)[O-]", {0: [4.33]}),
    ("CCN(CC)CC", {0: [1.03], 1: [2.53]}),
    ("CN(C)C=O", {3: [8.02]}),  # N-CH3 siehe test_dmf_grenze
    ("CS(C)=O", {0: [2.62]}),
    ("OCCO", {1: [3.76]}),
    ("CCCCC", {0: [0.88], 1: [1.27]}),
    ("CC(=O)O", {0: [2.10]}),
    ("c1ccccc1", {0: [7.36]}),
    ("COC(C)=O", {0: [3.67], 3: [2.06]}),
    ("CC=O", {0: [2.20], 1: [9.80]}),
    ("C=Cc1ccccc1", {0: [5.25, 5.75], 1: [6.72], 3: [7.41], 4: [7.32], 5: [7.25]}),
    ("CC(=O)c1ccccc1", {0: [2.60], 4: [7.96], 5: [7.46], 6: [7.56]}),
    ("O=[N+]([O-])c1ccccc1", {4: [8.23], 5: [7.55], 6: [7.70]}),
]


def _deltas(smiles):
    out = {}
    for e in simulate.environments(chem.parse_smiles(smiles), 400.0):
        for a in e.atoms:
            out.setdefault(a, []).append(e.delta)
    return out


def test_publizierte_lagen():
    bad, n = [], 0
    for smiles, values in PUBLISHED:
        got = _deltas(smiles)
        for atom, refs in values.items():
            preds = sorted(got[atom])
            assert len(preds) >= len(refs), (smiles, atom)
            for i, ref in enumerate(refs):
                n += 1
                d = preds[i] if len(refs) > 1 else min(preds, key=lambda x: abs(x - ref))
                if abs(d - ref) > 0.5:
                    bad.append((smiles, atom, ref, round(d, 2)))
    assert n >= 45
    assert not bad, bad


@pytest.mark.xfail(strict=True, reason="Netzkopf: DMF N-CH3 2,38 statt 2,96 ppm (Tabelle allein 2,57; docs/VALIDIERUNG.md)")
def test_dmf_grenze():
    assert _deltas("CN(C)C=O")[0][0] == pytest.approx(2.96, abs=0.5)


@pytest.mark.xfail(strict=True, reason="Shoolery ist bei drei Halogenen am selben C nicht additiv (7,82 statt 7,26)")
def test_chloroform_grenze():
    assert _deltas("ClC(Cl)Cl")[1][0] == pytest.approx(7.26, abs=0.5)


def test_einzelwert_und_zwei_werte(monkeypatch):
    mol = chem.parse_smiles("CCCl")
    k = hose.keys(mol, 0)
    est = increments.estimate(mol, 0)
    # zwei Werte, einer abseits: genommen wird der dem Vorwert nähere
    monkeypatch.setattr(hose, "table_h", lambda: {k[1]: [est + 0.5, 0.5, 2]})
    assert hose.predict_h(mol)[0]["shift"] == pytest.approx(est)
    # Einzelwert weit neben einer gut belegten Schale wird begrenzt
    monkeypatch.setattr(hose, "table_h", lambda: {k[1]: [est, 0.2, 100], k[2]: [est - 2.0, 0.0, 1]})
    assert est - 0.3 <= hose.predict_h(mol)[0]["shift"] < est


def test_schale_null_nie():
    """Nur das Atom selbst (Schale 0) liefert nie den Wert: ohne Tabelle und Regel keine Vorhersage."""
    for smiles in ("CO", "CCO", "ClCCl"):
        assert all(p["sphere"] != 0 for p in hose.predict_h(chem.parse_smiles(smiles)))
    mol = chem.parse_smiles("C#C")
    assert hose.predict_h(mol)[0]["sphere"] != 0


def test_inkremente():
    est = lambda s, i: increments.estimate(chem.parse_smiles(s), i)  # noqa: E731
    assert est("CCO", 1) == pytest.approx(0.23 + 0.47 + 2.56)  # Shoolery
    assert est("CO", 0) == pytest.approx(3.39)
    assert est("COc1ccccc1", 3) == pytest.approx(7.26 - 0.48)  # ortho zu OCH3
    assert est("c1ccncc1", 0) is None


def test_endstaendiges_ch2():
    envs = [e for e in simulate.environments(chem.parse_smiles("C=Cc1ccccc1"), 400.0) if e.atoms == (0,)]
    assert [e.n for e in envs] == [1, 1]
    trans, cis = envs  # δ absteigend: trans zum H des CH liegt bei Styrol höher
    assert [round(j) for _, j in trans.groups] == [17, 2] and [round(j) for _, j in cis.groups] == [10, 2]
    ch = next(e for e in simulate.environments(chem.parse_smiles("C=Cc1ccccc1"), 400.0) if e.atoms == (1,))
    assert sorted(j for _, j in ch.groups) == [10.0, 17.0]
    # Isobuten: beide H gleich, ein Singulett mit 2 H
    iso = [e for e in simulate.environments(chem.parse_smiles("C=C(C)C"), 400.0) if 0 in e.atoms]
    assert [(e.n, e.text) for e in iso] == [(2, "s")]
    # 1,1-disubstituiert mit zwei verschiedenen Resten: zwei Dubletts (geminal)
    two = [e for e in simulate.environments(chem.parse_smiles("C=C(C)c1ccccc1"), 400.0) if e.atoms == (0,)]
    assert len(two) == 2 and all([n for n, _ in e.groups] == [1] for e in two)


def test_ortho_nicht_heruntergezogen():
    got = _deltas("C=CC(C)c1ccccc1")
    assert got[5][0] == pytest.approx(7.2, abs=0.15) and got[9][0] == pytest.approx(7.2, abs=0.15)


def test_oh_gekennzeichnet():
    sigs = spectra.predict_1h(core.resolve("CCO")[0])
    oh = next(s for s in sigs if s.source == simulate.BREIT)
    assert oh.sd is None
    ch2 = next(s for s in sigs if s.n == 2)
    assert ch2.sd > 0 and ch2.source == "Neuronales Netz"


def test_strukturpruefung_summiert_ueberlagertes_ch2():
    """Zwei =CH2-Signale in einem gemessenen Peak (2 H) sind kein Widerspruch."""
    m = core.resolve("C=CCl")[0]
    two = sorted(s.delta for s in spectra.predict_1h(m) if s.atoms == (0,))
    out = check.nmr_findings(m, chem.parse_smiles(m.smiles), "1H", [sum(two) / 2], [2.0])
    assert not any("Integral" in f["text"] for f in out)
