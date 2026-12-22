"""M3: Joback-Gruppenbeiträge, Gültigkeitsbereich und Aggregatzustand (ohne Netz)."""

import pytest

from peakwerk.mol import core, predict


def _p(smiles):
    return predict.predict(core.parse_local(smiles, "smiles"))


def test_aceton_rechenbeispiel():
    # Joback-Reid-Rechenbeispiel Aceton (2 × -CH3, 1 × >C=O Kette), wiedergegeben in der Wikipedia „Joback method“;
    # Pc mit Na = 10 Atomen (inkl. H): [0,113 + 0,032 − 0,0007]^-2
    p = _p("CC(C)=O")
    assert p.ok and p.groups == {"-CH3": 2, ">C=O (Kette)": 1}
    assert p.tb_joback == pytest.approx(322.11, abs=0.01)
    assert p.tm == pytest.approx(173.5, abs=0.01)
    assert p.tc == pytest.approx(500.559, abs=0.01)
    assert p.pc == pytest.approx(48.025, abs=0.01)
    assert p.vc == pytest.approx(209.5, abs=0.1)
    assert p.hf == pytest.approx(-217.83, abs=0.01)
    assert p.gf == pytest.approx(-154.54, abs=0.01)
    assert p.hvap == pytest.approx(15.30 + 2 * 2.373 + 8.972, abs=0.001)  # 29,02 kJ/mol


def test_kresol_siedepunkt_poling():
    # Poling/Prausnitz/O'Connell, Beispiel zur Joback-Methode: 2-Methylphenol (o-Kresol) =
    # -CH3 + 4 × =CH-(Ring) + 2 × =C<(Ring) + -OH(Phenol); Tb = 198,2 + 268,86 ≈ 467 K (gemessen 464,2 K)
    p = _p("Cc1ccccc1O")
    assert p.groups == {"-OH (Phenol)": 1, "-CH3": 1, "=CH- (Ring)": 4, "=C< (Ring)": 2}
    assert p.tb_joback == pytest.approx(198.2 + 23.58 + 4 * 26.73 + 2 * 31.01 + 76.34, abs=0.01)
    assert p.tb_joback == pytest.approx(467.06, abs=0.01)


def test_ethanol_handrechnung():
    # Handrechnung aus der Tabelle: -CH3 + -CH2- + -OH(Alkohol)
    p = _p("CCO")
    assert p.tb_joback == pytest.approx(198.2 + 23.58 + 22.88 + 92.88, abs=0.01)
    assert p.tm == pytest.approx(122.5 - 5.10 + 11.27 + 44.45, abs=0.01)
    assert p.vc == pytest.approx(17.5 + 65 + 56 + 28, abs=0.01)
    assert p.tb_stein_brown == pytest.approx(predict.stein_brown(p.tb_joback), abs=0.01)


def test_pyridin_handrechnung():
    p = _p("c1ccncc1")  # 5 × =CH-(Ring) + -N=(Ring): Tb = 198,2 + 133,65 + 57,55 = 389,4 K (gemessen 388,4 K)
    assert p.tb_joback == pytest.approx(389.40, abs=0.01)


def test_stein_brown_formel():
    assert predict.stein_brown(400.0) == pytest.approx(400 - 94.84 + 0.5577 * 400 - 0.0007705 * 400**2)
    assert predict.stein_brown(800.0) == pytest.approx(800 + 282.7 - 0.5209 * 800)


@pytest.mark.parametrize("smiles, erwartet", [
    ("CCO", {"-CH3": 1, "-CH2-": 1, "-OH (Alkohol)": 1}),
    ("Cc1ccccc1", {"-CH3": 1, "=CH- (Ring)": 5, "=C< (Ring)": 1}),
    ("CC(C)=O", {"-CH3": 2, ">C=O (Kette)": 1}),
    ("CC(=O)O", {"-CH3": 1, "-COOH (Säure)": 1}),
    ("c1ccncc1", {"=CH- (Ring)": 5, "-N= (Ring)": 1}),
    ("Clc1ccccc1", {"-Cl": 1, "=CH- (Ring)": 5, "=C< (Ring)": 1}),
    ("CC(=O)OCC", {"-CH3": 2, "-CH2-": 1, "-COO- (Ester)": 1}),
    ("C1CCCCC1", {"-CH2- (Ring)": 6}),
    ("CC#N", {"-CH3": 1, "-CN": 1}),
    ("CC=O", {"-CH3": 1, "O=CH- (Aldehyd)": 1}),
])
def test_gruppenzaehlung(smiles, erwartet):
    p = _p(smiles)
    assert p.ok and p.unassigned == []
    assert p.groups == erwartet


def test_jedes_schweratom_genau_einer_gruppe():
    from rdkit import Chem

    for smi in ["CC(C)(C)c1ccc(O)cc1", "OC(=O)c1ccccc1N", "CC(=O)Nc1ccc(O)cc1", "O=C1CCCCC1", "C1CCOC1", "c1ccsc1"]:
        mol = Chem.MolFromSmiles(smi)
        counts, rest = predict.assign_groups(mol)
        # Gruppen mit mehreren Atomen: Atomzahl je Gruppe aus der Muster-Beanspruchung ist nicht gespeichert,
        # deshalb nur die Obergrenze prüfen und dass nichts doppelt zählt
        assert sum(counts.values()) + len(rest) <= mol.GetNumHeavyAtoms()
        assert not rest, smi


def test_ausserhalb_gueltigkeitsbereich():
    salz = _p("CC(=O)[O-].[Na+]")
    assert not salz.ok and salz.tb is None and salz.tm is None and salz.tc is None
    assert any("Salz" in r for r in salz.reasons) and any("Metall" in r for r in salz.reasons)
    ferrocen = _p("[Fe+2].c1cc[cH-]c1.c1cc[cH-]c1")
    assert not ferrocen.ok and any("Metall: Fe" in r for r in ferrocen.reasons) and ferrocen.tb is None
    phosphin = _p("CP(C)C")  # Phosphor hat keine Gruppe
    assert not phosphin.ok and phosphin.unassigned == ["P 2"] and phosphin.tb is None
    assert phosphin.logp is not None and phosphin.tpsa == 0  # RDKit-Kennwerte bleiben
    polymer = _p("*CC*")
    assert not polymer.ok and any("Polymer" in r for r in polymer.reasons)


def test_rdkit_kennwerte():
    p = _p("CCO")
    assert p.logp == pytest.approx(-0.0014, abs=0.01)
    assert p.mr == pytest.approx(12.76, abs=0.1)
    assert p.tpsa == pytest.approx(20.23, abs=0.01)
    assert (p.hbd, p.hba) == (1, 1)


def test_tb_methode_waehlbar(monkeypatch):
    monkeypatch.setattr(predict, "BOILING_METHOD", "stein_brown")
    p = _p("CCO")
    assert p.tb == p.tb_stein_brown != p.tb_joback


def test_to_dict_serialisierbar():
    import json

    d = _p("CCO").to_dict()
    assert json.loads(json.dumps(d))["groups"]["-CH3"] == 1


def test_state_bekannte_werte():
    assert predict.state(-114.1, 78.3) == "flüssig"  # Ethanol
    assert predict.state(80.3, 218.0) == "fest"  # Naphthalin
    assert predict.state(-182.5, -161.5) == "gasförmig"  # Methan
    assert predict.state(None, -161.5) == "gasförmig"  # Schmelzpunkt unbekannt, Siedepunkt reicht
    assert predict.state(80.0, None) == "fest"
    assert predict.state(-20.0, None) == "unsicher"  # Siedepunkt fehlt: flüssig nicht belegt
    assert predict.state(25.0, 100.0) == "unsicher"  # genau 25 °C
    assert predict.state(None, None) == "unsicher"


def test_state_mit_band():
    b_tm, b_tb = predict.band(predict.MAE_TM), predict.band(predict.MAE_TB)
    assert (b_tm, b_tb) == (60.0, 34.0)
    assert predict.state(100.0, 300.0, b_tm, b_tb) == "fest"  # 100 − 46 > 25
    assert predict.state(60.0, 300.0, b_tm, b_tb) == "unsicher"  # 25 °C liegt im Tm-Band (14 … 106)
    assert predict.state(-100.0, 100.0, b_tm, b_tb) == "flüssig"
    assert predict.state(-100.0, 40.0, b_tm, b_tb) == "unsicher"  # Tb-Band (14 … 66) enthält 25 °C
    assert predict.state(-200.0, -50.0, b_tm, b_tb) == "gasförmig"


def test_state_bekannt_hat_vorrang():
    # gemessener Schmelzpunkt (ohne Band) macht die Vorhersage des Siedepunkts mit Band wirksam, nicht umgekehrt
    assert predict.state(-95.0, 40.0, None, 26.0) == "unsicher"
    assert predict.state(-95.0, 100.0, None, 26.0) == "flüssig"
    assert predict.state(150.0, 20.0, None, 26.0) == "fest"  # bekannter Tm über 25 °C entscheidet
    assert predict.state(30.0, 200.0, 46.0, None) == "unsicher"  # Tm-Band enthält 25 °C
    assert predict.state(30.0, 200.0, None, 26.0) == "fest"  # gleicher Wert, aber gemessen


def test_predict_zustand_pyridin_und_ethanol():
    assert _p("CCO").zustand == "flüssig"
    assert _p("c1ccncc1").zustand == "flüssig"
    assert _p("CC(C)=O").zustand == "unsicher"  # Tm_vorhergesagt 173 K, Band reicht nicht für Tb 49 ± 26 °C


def test_furan_sauerstoff_als_ring_ether():
    """Aromatischer Ring-Sauerstoff (Furan) zählt als -O- (Ring); Joback-Tb = 198,2 + 4·26,73 + 31,22."""
    from peakwerk.mol import core

    [m] = core.resolve("c1ccoc1")
    p = predict.predict(m)
    assert p.ok and p.groups.get("-O- (Ring)") == 1
    assert p.tb_joback == pytest.approx(198.2 + 2 * 26.73 + 2 * 26.73 + 31.22, abs=0.01)


def test_schmelzpunkt_ueber_siedepunkt_ergibt_keinen_wert():
    p = _p("OC1Cc2c(O)cc(O)cc2OC1c1ccc(O)c(O)c1")  # Epicatechin: wäre 595 °C
    assert not p.ok and p.tm_c is None and p.tb_c is None and p.logp and "über dem Siedepunkt" in p.reasons[0]
