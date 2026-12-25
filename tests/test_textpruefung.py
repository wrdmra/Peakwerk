"""SI-Textprüfung: erfundene Beispieltexte, je eingebautem Fehler ein Fall, dazu die fehlerfreie Gegenprobe."""
import pytest

from peakwerk import textpruefung as tp

H = ("1H NMR (400 MHz, CDCl3) δ 7.93 (d, J = 8.2 Hz, 2H), 7.23 (d, J = 8.2 Hz, 2H), 4.36 (q, J = 7.1 Hz, 2H), "
     "2.40 (s, 3H), 1.38 (t, J = 7.1 Hz, 3H).")
C = "13C{1H} NMR (101 MHz, CDCl3) δ 166.7, 143.4, 129.6 (2C), 129.0 (2C), 127.8, 60.7, 21.6, 14.3."
MS = "HRMS (ESI) m/z: [M + H]+ calcd for C10H13O2 165.0910; found 165.0908."
EA = "Anal. calcd for C10H12O2: C, 73.15; H, 7.37. Found: C, 73.02; H, 7.45."
MP = "mp 45–47 °C."
GOOD = f"Ethyl 4-methylbenzoate (1a)\nColourless solid (81%). {MP} {H} {C} {MS} {EA}\n"


def run(text):
    return [f for f in tp.check(text).findings]


def test_gegenprobe_fehlerfrei():
    assert run(GOOD) == []
    c, = tp.check(GOOD).compounds
    assert c.formula == {"C": 10, "H": 12, "O": 2} and c.label.endswith("(1a)")
    assert [n.nucleus for n in c.nmr] == ["1H", "13C"] and c.nmr[0].mhz == 400 and c.nmr[0].solvent == "CDCl3"
    assert c.hrms[0].found == 165.0908 and c.ea[0].found == {"C": 73.02, "H": 7.45} and c.mp[0][:2] == (45, 47)


def test_gegenprobe_deutsch_mit_komma_und_geschuetzten_zeichen():
    text = ("4-Methylbenzoesäureethylester (1a)\nSchmp. 45 – 47 °C. ¹H-NMR (400 MHz, CDCl₃): δ = 7,93 (d, J = 8,2 Hz, 2 H), "
            "7,23 (d, J = 8,2 Hz, 2 H), 4,36 (q, J = 7,1 Hz, 2 H), 2,40 (s, 3 H), 1,38 (t, J = 7,1 Hz, 3 H). "
            "¹³C-NMR (101 MHz, CDCl₃): δ = 166,7, 143,4, 129,6 (2 C), 129,0 (2 C), 127,8, 60,7, 21,6, 14,3. "
            "HRMS (ESI): m/z ber. für C10H13O2 [M+H]+: 165,0910; gef.: 165,0908. "
            "Elementaranalyse ber. (%) für C10H12O2: C 73,15, H 7,37; gef.: C 73,02, H 7,45.")
    res = tp.check(text)
    assert res.findings == []
    assert len(res.compounds[0].nmr[0].signals) == 5 and res.compounds[0].nmr[0].signals[0].js == [8.2]


def test_positionen_zeigen_auf_die_stelle():
    text = GOOD.replace("2.40 (s, 3H)", "2.40 (s, 5H)")
    f, = run(text)
    assert "1H NMR" in text[f.start:f.end].replace("¹", "1") and f.calc


@pytest.mark.parametrize("old,new,stage,word", [
    ("2.40 (s, 3H)", "2.40 (s, 5H)", tp.ERROR, "mehr als"),
    ("2.40 (s, 3H), ", "", tp.ERROR, "fehlen"),
    ("129.0 (2C), 127.8, 60.7", "129.0 (2C), 128.4, 127.8, 60.7", tp.ERROR, "C-Signale"),
    ("calcd for C10H13O2 165.0910", "calcd for C10H13O2 165.0961", tp.ERROR, "berechneter Wert"),
    ("calcd for C10H13O2 165.0910", "calcd for C10H13O2 165.0916", tp.HINT, "Elektronenmasse"),
    ("found 165.0908", "found 165.0935", tp.ERROR, "gefunden"),
    ("C, 73.15; H", "C, 72.51; H", tp.ERROR, "berechnetes C"),
    ("Found: C, 73.02", "Found: C, 72.10", tp.ERROR, "gefundenes C"),
    ("(d, J = 8.2 Hz, 2H), 7.23", "(d, J = 9.9 Hz, 2H), 7.23", tp.HINT, "ohne Partner"),
    ("(q, J = 7.1 Hz, 2H)", "(q, J = 7.1, 1.0 Hz, 2H)", tp.ERROR, "Multiplett"),
    ("(q, J = 7.1 Hz, 2H)", "(dq, J = 7.1 Hz, 2H)", tp.HINT, "Multiplett"),
    ("4.36 (q, J = 7.1 Hz, 2H), 2.40 (s, 3H)", "2.40 (s, 3H), 4.36 (q, J = 7.1 Hz, 2H)", tp.HINT, "Reihenfolge"),
    ("1H NMR (400 MHz, CDCl3)", "1H NMR (CDCl3)", tp.HINT, "MHz"),
    ("1H NMR (400 MHz, CDCl3)", "1H NMR (400 MHz)", tp.HINT, "Lösungsmittel fehlt"),
    ("2.40 (s, 3H), ", "7.26 (s), 2.40 (s, 3H), ", tp.HINT, "Restlösungsmittel"),
    ("127.8, 60.7", "127.8, 77.0, 60.7", tp.HINT, "Restlösungsmittel"),
    ("mp 45–47 °C", "mp 47–45 °C", tp.ERROR, "Schmelzbereich"),
])
def test_eingebauter_fehler(old, new, stage, word):
    assert old in GOOD
    found = [f for f in run(GOOD.replace(old, new)) if word in f.text]
    assert found and found[0].stage == stage and found[0].calc, [(f.stage, f.text) for f in run(GOOD.replace(old, new))]


def test_nicht_pruefbar_ohne_formel_und_ohne_integral():
    text = f"Product 2\nYellow oil. {H.replace('2.40 (s, 3H)', '2.40 (s)')}"
    stages = {f.stage for f in run(text)}
    assert stages == {tp.UNCHECKED}
    text = GOOD.replace("2.40 (s, 3H)", "2.40 (s)")
    assert [f.stage for f in run(text)] == [tp.UNCHECKED]


def test_austauschbare_h_fehlen_statt_falsch():
    # 4-Aminophenol, ohne die 3 austauschbaren H
    text = ("4-Aminophenol (3)\n1H NMR (400 MHz, DMSO-d6) δ 6.48 (d, J = 8.6 Hz, 2H), 6.41 (d, J = 8.6 Hz, 2H). "
            "HRMS (ESI) m/z calcd for C6H8NO [M+H]+ 110.0600, found 110.0601.")
    f, = run(text)
    assert f.stage == tp.HINT and "3 H fehlen" in f.text


def test_c_signale_weniger_ist_kein_fehler_und_cf_nur_hinweis():
    assert run(GOOD.replace("129.6 (2C), 129.0 (2C)", "129.6, 129.0")) == []
    text = ("4-Fluorotoluene (4)\n13C NMR (101 MHz, CDCl3) δ 162.5, 160.1, 133.4, 133.3, 130.2, 130.1, 115.0, 114.8, 20.6. "
            "HRMS (EI) m/z calcd for C7H7F [M]+ 110.0526, found 110.0527.")
    f, = run(text)
    assert f.stage == tp.HINT and "C-Signale" in f.text


def test_addukt_na_und_formel_widerspruch():
    ok = "Ester (5)\nHRMS (ESI) m/z [M+Na]+ calcd for C15H14NaO2 249.0886, found 249.0884."
    assert run(ok) == []
    neutral = ok.replace("C15H14NaO2", "C15H14O2")  # Summenformel von M mit Addukt-Angabe
    assert run(neutral) == []
    bad = GOOD.replace("C10H13O2 165.0910; found 165.0908", "C11H15O2 179.1067; found 179.1065")
    assert any("passt nicht zur Formel" in f.text for f in run(bad))


def test_ea_mit_solvat():
    f = tp.parse_formula("C10H12O2")
    from peakwerk.ms import core as ms
    comp = ms.composition(ms.with_solvate(f, "0.5 H2O"))
    text = (f"Hydrat (6)\nAnal. calcd for C10H12O2·0.5H2O: C, {comp['C']:.2f}; H, {comp['H']:.2f}. "
            f"Found: C, {comp['C'] + 0.1:.2f}; H, {comp['H'] - 0.1:.2f}.")
    assert run(text) == []


def test_allgemeiner_teil_nennt_messbedingungen():
    text = "General. NMR spectra were recorded at 400 MHz in CDCl3.\n\n" + GOOD.replace("(400 MHz, CDCl3) ", "")
    assert run(text) == []


def test_zwei_verbindungen_ohne_ueberschriftnummer():
    second = GOOD.replace("Ethyl 4-methylbenzoate (1a)", "Zweite Verbindung").replace("2.40 (s, 3H)", "2.40 (s, 4H)")
    text = GOOD + "\n" + second
    res = tp.check(text)
    assert len(res.compounds) == 2
    f, = res.findings
    assert f.compound == "Zweite Verbindung" and f.start > len(GOOD)


def test_umgebrochene_zeilen():
    text = GOOD.replace("), ", "),\n").replace("; found", ";\nfound")
    assert run(text) == []


def test_300_seiten_sind_schnell():
    import time
    text = "\n\n".join(GOOD for _ in range(1500))  # ≈ 900 000 Zeichen
    t = time.perf_counter()
    res = tp.check(text)
    assert len(res.compounds) == 1500 and res.findings == [] and time.perf_counter() - t < 20


def test_abgleich_mit_messung():
    from pathlib import Path

    from peakwerk.nmr import core
    spec = core.load(Path(__file__).parent / "data" / "ibuprofen_1h")
    c, = tp.check("Ibuprofen (7)\n1H NMR (400 MHz, CDCl3) δ 7.22 (d, J = 8.1 Hz, 2H), 5.55 (s, 1H), 0.90 (d, J = 6.6 Hz, 6H).").compounds
    texts = [f.text for f in tp.against_spectrum(c, c.nmr[0], spec)]
    assert any("5.55 ppm steht im Text" in x for x in texts) and any("fehlt im Text" in x for x in texts)


def test_allgemeiner_teil_verschiebt_die_zuordnung_nicht():
    """„NMR/HRMS wurden gemessen“ im Methodenteil zählt nicht als erste Angabe einer Verbindung."""
    general = ("General information. 1H NMR and 13C NMR spectra were recorded at 400 MHz in CDCl3 (δ 0.00 for TMS). "
               "HRMS were measured on a TOF instrument.\n\n")
    res = tp.check(general + GOOD + "\n" + GOOD.replace("(1a)", "(1b)"))
    assert res.findings == [] and [c.formula for c in res.compounds] == [{"C": 10, "H": 12, "O": 2}] * 2


def test_liste_endet_vor_massenangabe_und_klammerzahlen_sind_keine_signale():
    text = GOOD.replace("21.6, 14.3. HRMS", "21.6, 14.3; ESI-MS m/z: 165.10 [M + H]+. HRMS")
    assert run(text) == [] and len(tp.check(text).compounds[0].nmr[1].signals) == 8
    c, = tp.check("P (8)\n31P NMR (162 MHz, D2O) δ -11.2 d (2JPP = 19.4), -11.7 d (2JPP = 19.5).").compounds
    assert [s.lo for s in c.nmr[0].signals] == [-11.2, -11.7]


def test_falscher_berechneter_wert_gefunden_passt():
    """Nur der berechnete Wert ist falsch: gefunden wird gegen den nachgerechneten Wert verglichen (eine Meldung)."""
    f, = run("X (9)\nHRMS (ESI) m/z [M+H]+ calcd for C10H13O2 165.0837, found 165.0909.")
    assert f.stage == tp.ERROR and "berechneter Wert" in f.text


def test_fenster_markiert_die_stelle_und_laesst_den_text_stehen():
    import os
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtCore, QtWidgets

    from peakwerk.textpruefung_view import TextCheckDialog
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    d = TextCheckDialog(None)
    text = "𝐽 " + GOOD.replace("found 165.0908", "found 165.0935")  # Zeichen außerhalb der BMP davor
    d.text.setPlainText(text)
    d.check()
    deadline = QtCore.QDeadlineTimer(10000)
    while d.result is None and not deadline.hasExpired():
        app.processEvents()
    d.list.setCurrentRow(0)
    selection = d.text.extraSelections()  # Referenz halten, sonst gibt PySide den Cursor frei
    marked = selection[0].cursor.selectedText()
    assert marked.startswith("HRMS (ESI)") and "165.0935" in marked and d.text.toPlainText() == text
    assert not d.measure_button.isEnabled()  # kein Spektrum offen
    d.deleteLater()


@pytest.mark.parametrize("head", [
    "Methyl 4-nitrobenzoate", "2b: Methyl 4-nitrobenzoate", "Methyl 4-nitrobenzoate (2b). Yield 50%.",
])
def test_hrms_bleibt_bei_ihrer_verbindung(head):
    # erste Verbindung ohne HRMS, die zweite hat nur eine HRMS-Angabe
    text = (f"Ethyl 4-methylbenzoate (1a)\nColourless solid. {H} {C}\n{head}\n"
            "Yellow solid. HRMS (ESI) m/z: [M + H]+ calcd for C8H8NO4 182.0448; found 182.0450.\n")
    a, b = tp.check(text).compounds
    assert not a.hrms and len(b.hrms) == 1 and b.formula == {"C": 8, "H": 7, "N": 1, "O": 4}
    assert [f for f in run(text) if "HRMS" in f.text] == []


@pytest.mark.parametrize("lines", [
    "166.9, 164.4 (d, J = 254 Hz), 165.5, 132.1 (d, J = 9.3 Hz, 2C), 126.7, 115.5 (d, J = 22 Hz, 2C), 61.1, 14.3",
    "167.0 and 164.5 (d, J = 253 Hz), 165.5, 132.1 (d, J = 9.3 Hz, 2C), 126.7, 115.5 (d, J = 22 Hz, 2C), 61.1, 14.3",
    "128.0, 125.3, 122.6, 119.9 (q, J = 272 Hz), 165.5, 132.1, 131.0, 129.2, 126.7, 115.5, 61.1, 14.3",
])
def test_ausgeschriebene_cf_linien_zaehlen_als_ein_c(lines):
    formula = "C9H9FO2" if "(d, J = 25" in lines else "C9H9F3O2"
    text = f"Product (3a)\nOil. 13C NMR (101 MHz, CDCl3) δ {lines}. HRMS (EI) m/z: [M]+ calcd for {formula} 168.0587; found 168.0587."
    assert [f for f in run(text) if "C-Signale" in f.text] == []
    assert [f for f in run(text.replace("14.3.", "14.3, 13.0.")) if "C-Signale" in f.text]  # ein C zu viel bleibt
