import pytest

from peakwerk import fragmente, i18n
from peakwerk.nmr import core, gruppen


def mult(shift, n, kind, js=(), integral=None):
    return core.Multiplet(shift - 0.01, shift + 0.01, shift, kind, list(js), integral if integral is not None else n, n)


# Ethyl-4-chlorbenzoat, Literaturwerte (CDCl3); Lösungsmittel, TMS und Wasser zusätzlich in der Liste
MULTS = [mult(7.98, 2, "d", [8.6]), mult(7.40, 2, "d", [8.6]), mult(7.26, 0.3, "s"), mult(4.36, 2, "q", [7.1]),
         mult(1.56, 0.4, "s"), mult(1.38, 3, "t", [7.1]), mult(0.0, 0.2, "s")]
CARBONS = [165.6, 139.3, 130.9, 128.6, 128.9, 61.2, 14.3]


class Spec:
    nucleus, solvent, pulprog = "1H", "CDCl3", "zg30"

    def __getattr__(self, name):  # alles, was nur die Breitenprüfung bräuchte
        raise AttributeError(name)


def result(calibrated=True, formula="C9H9ClO2"):
    hs, index = gruppen.h_peaks([MULTS[i] for i in (0, 1, 3, 5)], None, calibrated)
    return gruppen.analyse(hs, [gruppen.CPeak(x) for x in CARBONS], formula, calibrated)


def test_solvent_tms_and_water_are_not_handed_over(monkeypatch):
    monkeypatch.setattr(core, "impurities", lambda *a: {})
    monkeypatch.setattr(gruppen.fragments, "_broad", lambda *a: False)
    hs, index = gruppen.h_peaks(MULTS, Spec())
    assert [p.shift for p in hs] == [7.98, 7.40, 4.36, 1.38]
    assert index == [0, 1, 3, 5]


def test_blocks_and_open_balance():
    res = result()
    names = [g.name for g in res.found]
    assert "ethyl ester (CO-O-CH2CH3)" in names
    assert any(n.startswith("1,4-disubstituted") for n in names)
    assert res.budget["dbe_left"] == 0


def test_uncalibrated_counts_are_never_certain():
    assert any(g.confidence == "certain" for g in result().found)
    assert not any(g.confidence == "certain" for g in result(calibrated=False).found)


def test_dept_ambiguity_keeps_ch_from_passing_as_quaternary():
    c = gruppen.CPeak(80.0, allowed=(1, 3))
    finder = gruppen.groups._Finder([], [c], {})
    assert finder.carbon(78, 84, 0) is None and finder.carbon(78, 84, 1) == 0


def ir(**p):
    return {"groups": [{"group": g.replace("_", "/"), "p": v, "evidence": [{"cm-1": 1720}]} for g, v in p.items()]}


def test_verdicts_against_ir(monkeypatch):
    from peakwerk.ir import core as ircore

    monkeypatch.delattr(ircore, "fragment_entries", raising=False)
    rows = {r.name: r for r in fragmente.build(result(), ir(Ester_Lacton=0.97, Nitril=0.99, Benzolring=0.99))}
    ester = next(r for n, r in rows.items() if n.startswith("Ethylester"))
    assert ester.verdict == fragmente.AGREE and ester.ir_target == 1720 and ester.formula == "C3H5O2"
    assert rows["Nitril"].verdict == fragmente.IR  # 13C 128 liegt im Nitrilbereich: NMR kann es nicht ausschließen
    ald = fragmente.build(result(), ir(Aldehyd=0.99))
    assert next(r for r in ald if r.name == "Aldehyd").verdict == fragmente.CONTRA  # kein 1H bei 9–11 ppm
    # ohne Trefferquote widerspricht ein niedriges p nie
    low = fragmente.build(result(), ir(Ester_Lacton=0.01))
    assert next(r for r in low if r.name.startswith("Ethylester")).verdict == fragmente.NMR
    # mit hoher Trefferquote schon
    monkeypatch.setattr(ircore, "fragment_entries", lambda res: [
        {"group": "Ester/Lacton", "p": 0.01, "bands": [], "precision": 0.9, "recall": 0.95}], raising=False)
    sure = fragmente.build(result(), ir(Ester_Lacton=0.01))
    assert next(r for r in sure if r.name.startswith("Ethylester")).verdict == fragmente.CONTRA


def test_block_needing_a_missing_element_contradicts_the_formula():
    rows = fragmente.build(result(formula="C9H9Cl"))
    assert next(r for r in rows if r.name.startswith("Ethylester")).verdict == fragmente.CONTRA


def test_english_shows_the_original_texts():
    i18n.set_language("en")
    try:
        assert gruppen.text("ethyl ester (CO-O-CH2CH3)") == "ethyl ester (CO-O-CH2CH3)"
    finally:
        i18n.set_language("de")
    assert gruppen.text("t 3H / q 2H share J=7.1 Hz") == "t 3H / q 2H mit gemeinsamem J=7.1 Hz"
    assert gruppen.text("benzo-fused furan ring (benzofuran/benzothiophene/indole)").startswith("benzanelliert: Furanring")


def test_hetero_ranges_give_the_usual_class():
    assert gruppen.hetero("19F", -63.0)[0][0] == "CF3"  # Aryl-CF3 (Literatur: um −63 ppm)
    assert gruppen.hetero("31P", -6.0)[0][0].startswith("Phosphan")  # PPh3
    rows = fragmente.hetero_rows([("19F", -63.0), ("31P", 5000.0)])
    assert len(rows) == 1 and rows[0].verdict == fragmente.OPEN


def test_sample_takes_h_and_c_from_the_datasets():
    from pathlib import Path

    class Data:
        h_user, peaks, mults = False, [], []

        def __init__(self, folder):
            self.spec = core.load(Path(__file__).parent / "data" / folder)

    res = gruppen.sample([Data("ibuprofen_1h"), Data("ibuprofen_13c")], formula="C13H18O2")
    names = [g.name for g in res.found]
    assert "isobutyl (CH2-CH(CH3)2)" in names and any(n.startswith("1,4-disubstituted") for n in names)
    assert res.cs and res.c_spec.nucleus == "13C"
    assert not any(g.confidence == "certain" for g in res.found)  # nicht kalibriert
    assert gruppen.sample([]) is None


@pytest.mark.slow
def test_dialog_and_report_from_the_main_window(monkeypatch):
    from PySide6 import QtWidgets

    from peakwerk import app as main, fragmente_view

    qt = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    monkeypatch.setattr(main.MainWindow, "_confirm_changes", lambda *a, **k: True)  # keine Rückfrage beim Schließen
    w = main.MainWindow()
    try:
        w.open_path(main.Path(__file__).parent / "data" / "ibuprofen_1h")
        dialog = fragmente_view.FragmentDialog(w)
        assert dialog.table.rowCount() >= 3
        assert any("Isobutyl" in r.name for r in dialog.rows)
        row = next(i for i, r in enumerate(dialog.rows) if r.nmr_target)
        dialog.goto(row, 1)
        assert w.tabs.currentWidget() is w.views[0]
        nmr = w.views[0]
        nmr.ds.mults = core.auto_analyse(nmr.ds.spec)
        nmr.redraw()
        assert any("Isobutyl" in f.name for f in nmr._frags) and nmr.frag_table.rowCount() == len(nmr._frags)
        dialog.reject()
        assert "Isobutyl" in fragmente.to_html(*fragmente_view.collect(w))
    finally:
        w.close()
        qt.processEvents()


def test_schwache_bausteine_nur_mit_beleg():
    """Nitril aus dem 13C allein ist zu oft falsch: neben einem IR ohne Nitril erscheint es nicht."""
    res = gruppen.analyse([], [gruppen.CPeak(118.8), gruppen.CPeak(132.0)], "C7H5N")
    name = gruppen.text("nitrile C≡N possible")
    ir = lambda p: {"groups": [{"group": "Nitril", "p": p, "evidence": []}]}  # noqa: E731
    assert name in [r.name for r in fragmente.build(res)]
    assert name not in [r.name for r in fragmente.build(res, ir(0.02))]
    assert next(r for r in fragmente.build(res, ir(0.9)) if r.name == name).verdict == fragmente.AGREE


def test_echtes_1h_neben_6h_ist_keine_verunreinigung(monkeypatch):
    """Ibuprofen ohne 13C: 3,71 q (Lage von Ethanol) und 1,85 m (THF) sind 1H-Signale, keine Fremdsignale."""
    from pathlib import Path

    spec = core.load(Path(__file__).parent / "data" / "ibuprofen_1h")
    mults = core.auto_analyse(spec)
    # nach der Referenzierung passt THF (3,76 und 1,85) auf Signal 2 und 4; hier fest vorgegeben
    monkeypatch.setattr(core, "impurities", lambda *_: {2: ["THF"], 4: ["THF"]})
    shifts = [p.shift for p in gruppen.h_peaks(mults, spec, False)[0]]
    assert any(abs(x - 3.71) < 0.03 for x in shifts) and any(abs(x - 1.85) < 0.03 for x in shifts)
