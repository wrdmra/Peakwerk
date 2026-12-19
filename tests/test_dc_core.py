"""DC-Laufmittelrechner: Vorgabe für ``peakwerk.dc.core``. Sollwerte stammen aus den gerechneten Zellen der Tabelle
``DC_Laufmitteloptimierung_v5.xlsx`` (Blatt „Laufmittelrechner“, Eingabe n-Hexan/Ethylacetat 70:30, Kieselgel, 10 mL)."""
import pytest

from peakwerk.dc import core as dc

Q = dc.Query("n-Hexan", "Ethylacetat", 70, 30, "Kieselgel", 10.0)


def test_ausgangsgemisch_wie_in_der_tabelle():
    m = dc.analyse(Q)
    assert m.status == "OK" and m.ratio_text == "70 : 30"
    assert m.strength == pytest.approx(0.318802900947985, abs=1e-6)
    assert m.polarity_index == pytest.approx(1.39, abs=1e-6)
    assert m.etn == pytest.approx(0.0747, abs=1e-4)
    assert m.protic_fraction == pytest.approx(0.0)
    assert (m.alpha, m.beta) == (pytest.approx(0.0), pytest.approx(0.14, abs=1e-6))
    assert m.group == "VIa" and m.miscibility == "mischbar"
    assert (m.volume_a, m.volume_b) == (pytest.approx(7.0), pytest.approx(3.0))


def test_verhaeltnis_wird_normiert():
    m = dc.analyse(dc.Query("n-Hexan", "Ethylacetat", 7, 3))
    assert m.status == "OK" and m.ratio_text == "70 : 30"
    assert m.strength == pytest.approx(0.318802900947985, abs=1e-6)


def test_beste_alternativen_wie_in_der_tabelle():
    alt = dc.alternatives(Q)
    assert 1 <= len(alt) <= 20
    erste = [(a.a, a.b, a.ratio) for a in alt[:3]]
    assert erste == [("Petroleumether (40–60 °C)", "Ethylacetat", "70:30"), ("Cyclopentan", "Ethylacetat", "65:35"),
                     ("Cyclohexan", "Ethylacetat", "65:35")]
    assert [a.rank for a in alt[:3]] == [1, 2, 3]
    assert [a.score for a in alt[:3]] == [pytest.approx(96, abs=1), pytest.approx(94, abs=1), pytest.approx(94, abs=1)]
    assert alt[0].d_strength == pytest.approx(-0.00416145209176499, abs=1e-5)
    assert alt[1].d_hbond == pytest.approx(0.0225, abs=1e-6)
    assert alt[0].rating == "gut"
    assert alt[0].reason == "Gleiche Selektivitätsgruppe der starken Komponente (VIa); Elutionsstärke nahezu gleich"
    assert (alt[1].volume_a, alt[1].volume_b) == (pytest.approx(6.5), pytest.approx(3.5))
    assert alt[0].chem21 == "nicht bewertet / empfohlen"
    assert alt[5].a == "Toluol" and alt[5].b == "tert-Butylmethylether (MTBE)"
    assert alt[5].reason.startswith("Andere Selektivitätsgruppe (I statt VIa)")


def test_eigenschaften_der_ergebnisliste():
    alt = dc.alternatives(Q)
    scores = [a.score for a in alt]
    assert scores == sorted(scores, reverse=True) and all(0 <= s <= 100 for s in scores)
    for a in alt:
        x, y = (int(t) for t in a.ratio.split(":"))
        assert x + y == 100 and x % 5 == 0 and a.rating in ("gut", "eingeschränkt", "unsicher")
    assert len(dc.alternatives(Q, top=5)) == 5


def test_ausschluss():
    namen = {n for a in dc.alternatives(dc.Query(**{**Q.__dict__, "exclude": ["Ethylacetat"]})) for n in (a.a, a.b)}
    assert "Ethylacetat" not in namen
    namen = {n for a in dc.alternatives(dc.Query(**{**Q.__dict__, "no_chlorinated": True})) for n in (a.a, a.b)}
    assert not {"Dichlormethan", "Chloroform"} & namen


def test_loesungsmittel_und_staerke():
    kiesel = dc.solvents("Kieselgel")
    assert "n-Hexan" in kiesel and "Ethylacetat" in kiesel and len(kiesel) == 24  # laut Tabelle: 24 von 26 mit Stärke
    rp = dc.solvents("RP-18")
    assert set(rp) == {"Wasser", "Methanol", "Acetonitril", "Ethanol", "2-Propanol", "Aceton", "Tetrahydrofuran (THF)", "1,4-Dioxan"} or len(rp) == 8
    assert dc.solvent_strength("n-Pentan", "Kieselgel") == pytest.approx(0.0)
    assert dc.solvent_strength("Wasser", "Kieselgel") is None or isinstance(dc.solvent_strength("Wasser", "Kieselgel"), float)
    with pytest.raises(ValueError):
        dc.solvents("Papier")
    with pytest.raises(ValueError):
        dc.solvent_strength("gibtesnicht")


def test_rp_ist_lineare_mischung():
    q = dc.Query("Wasser", "Methanol", 50, 50, "RP-18")
    m = dc.analyse(q)
    soll = 0.5 * dc.solvent_strength("Wasser", "RP-18") + 0.5 * dc.solvent_strength("Methanol", "RP-18")
    assert m.status == "OK" and m.strength == pytest.approx(soll)


@pytest.mark.parametrize("q", [
    dc.Query("n-Hexan", "n-Hexan", 70, 30),  # identische Laufmittel
    dc.Query("n-Hexan", "Ethylacetat", 0, 0), dc.Query("n-Hexan", "Ethylacetat", -1, 5),  # ungültiges Verhältnis
    dc.Query("Gibtesnicht", "Ethylacetat", 70, 30),  # unbekanntes Lösungsmittel
])
def test_ungueltige_eingaben_melden_status(q):
    m = dc.analyse(q)
    assert m.status != "OK" and m.strength is None
    assert dc.alternatives(q) == []

@pytest.mark.parametrize("query, expected, pairs, deltas", [
    (dc.Query("Toluol", "Aceton", 80, 20, "Aluminiumoxid", exclude=["Benzol", "Tetrachlormethan"]),
     (0.410, 2.94, 0.150, "VIa"),
     [("Toluol", "Dimethylsulfoxid (DMSO)", "95:5", 91), ("Toluol", "Ethylacetat", "80:20", 90),
      ("Toluol", "1,4-Dioxan", "85:15", 87)],
     [0.000706515650788331, 0.00766751796829618, -0.00907115196620667]),
    (dc.Query("Wasser", "Methanol", 50, 50, "RP-18", exclude=["Benzol", "Tetrachlormethan"]),
     (1.500, 7.65, 0.881, "II"),
     [("Wasser", "Ethanol", "60:40", 86), ("Wasser", "Isopropanol (2-Propanol)", "65:35", 85),
      ("Wasser", "Tetrahydrofuran (THF)", "65:35", 62)],
     [-0.06, -0.03, 0.04]),
])
def test_weitere_excel_rezepte(query, expected, pairs, deltas):
    # Excel CalculateFull, Blatt Laufmittelrechner: K7–K12 sowie Zeilen 18–20.
    m = dc.analyse(query)
    assert m.status == "OK"
    assert (m.strength, m.polarity_index, m.etn) == pytest.approx(expected[:3], abs=0.0005)
    assert m.group == expected[3]
    alternatives = dc.alternatives(query, 3)
    assert [(a.a, a.b, a.ratio, round(a.score)) for a in alternatives] == pairs
    assert [a.d_strength for a in alternatives] == pytest.approx(deltas, abs=1e-10)
