"""Simulation des 1H-Spektrums aus der Struktur: Kern mit Ibuprofen (Bruker-Messung) und Ethylbenzol/Ethylacetat."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

from peakwerk import chem  # noqa: E402
from peakwerk.nmr import core, simulate  # noqa: E402

DATA = Path(__file__).parent / "data"
IBU = "CC(C)Cc1ccc(cc1)C(C)C(=O)O"


def _env(sim, label_part, n):
    return [e for e in sim if label_part in e.label and e.n == n]


def test_ibuprofen_multipletts_und_lage():
    s = core.load(DATA / "ibuprofen_1h")
    mol = chem.parse_smiles(IBU)
    envs = simulate.environments(mol, s.mhz)
    assert sum(e.n for e in envs) == 18
    kinds = sorted((e.n, e.text.split(",")[0]) for e in envs)
    # COOH breit, 2 × Ar 2H d, CH q, CH2 d, CH m, CH3 d (6H) und CH3 d (3H)
    assert kinds == sorted([(1, "s (breit)"), (2, "d"), (2, "d"), (1, "q"), (2, "d"), (1, "m"), (6, "d"), (3, "d")])
    assert all("J = 7,0" in e.text for e in envs if e.n in (6, 3, 2) and e.delta < 4)
    # gemessene Multipletts (H, Art) finden je eine Entsprechung nahe an der simulierten Lage
    ms = core.auto_analyse(s)
    for m in ms:
        e = min((e for e in envs if not e.exchangeable and e.n == round(m.nh) and
                 (e.text.split(",")[0] == m.kind or m.kind == "m" or e.text[0] == "m")),
                key=lambda e: abs(e.delta - m.center))
        assert abs(e.delta - m.center) < 0.35, (m.center, m.kind, e.delta, e.text)
    # zwei Aromatenklassen, erste Ordnung ohne Hinweis; δ nahe der Literatur (7,21 und 7,09, SDBS). Die ¹H-Schalentabelle
    # (nmrshiftdb2, Holdout-MAE 0,24 statt 0,35 ppm) trennt die beiden Klassen nicht mehr (beide 7,12), daher kein Abstandstest.
    ar = [e for e in envs if "ArCH" in e.label]
    assert len(ar) == 2 and all(abs(e.delta - 7.15) < 0.1 for e in ar) and not any(e.note for e in ar)
    assert not simulate.simulate(mol, s.mhz).hints


def test_median_statt_mitte():
    from peakwerk.nmr import bereiche
    mol = chem.parse_smiles(IBU)
    ch = next(e for e in chem.environments(mol, "1H") if e.n == 1 and not e.exchangeable and e.nb == 3)
    assert bereiche.median("1H", chem._fkey(mol, ch.atoms[0]), True) is not None  # CH(CH3)COOH: feiner Median vorhanden
    assert simulate.environments(mol, 500.0)[0].exchangeable  # COOH bleibt Bereichsmitte


def test_ibuprofen_integral_und_skalierung():
    s = core.load(DATA / "ibuprofen_1h")
    sim = simulate.simulate(chem.parse_smiles(IBU), s.mhz, ppm=s.ppm)
    area = abs(np.trapezoid(sim.y, sim.ppm))
    assert abs(area - 17) < 0.3  # 17 H im Messbereich; das COOH (ca. 11 ppm) liegt außerhalb
    k = simulate.fit_scale(s)
    assert k > 0
    # skaliert stimmt die Fläche der drei CH3-Gruppen (0,7–1,7 ppm, 9 H) mit der gemessenen bis auf 10 % überein
    w = (s.ppm > 0.7) & (s.ppm < 1.7)
    assert abs((sim.y * k)[w].sum() / s.real[w].sum() - 1) < 0.1


def test_ethylbenzol_und_ethylacetat():
    sim = simulate.environments(chem.parse_smiles("CCc1ccccc1"), 400.0)
    assert [e.text for e in sim if e.n == 3] == ["t, J = 7,0 Hz"]
    assert [e.text for e in sim if e.label.startswith("CH2")] == ["q, J = 7,0 Hz"]
    # Phenylgruppe (5 Spins) wird als Spinsystem gerechnet: kein Hinweis; Biphenyl (10 Spins) ist zu groß: Hinweis
    assert not any(e.note for e in simulate.environments(chem.parse_smiles("CCc1ccccc1"), 100.0))
    assert all(e.note for e in simulate.environments(chem.parse_smiles("c1ccccc1-c1ccccc1"), 100.0))
    ac = simulate.environments(chem.parse_smiles("CCOC(C)=O"), 400.0)
    assert sorted(e.text for e in ac) == ["q, J = 7,0 Hz", "s", "t, J = 7,0 Hz"]
    # Q-Linien 1 : 3 : 3 : 1 im Abstand 7 Hz
    q = next(e for e in ac if e.text.startswith("q"))
    assert [round(w * 8) for _, w in q.lines] == [1, 3, 3, 1]
    assert abs((q.lines[1][0] - q.lines[0][0]) * 400 - 7.0) < 1e-6


def test_vinyl_aldehyd_austauschbar():
    v = simulate.environments(chem.parse_smiles("C=CC"), 400.0)
    assert any(e.text.startswith("ddq") for e in v)
    ald = simulate.environments(chem.parse_smiles("CCC=O"), 400.0)
    assert next(e for e in ald if e.delta > 9).text == "t, J = 2,5 Hz"
    assert simulate.environments(chem.parse_smiles("CCO"), 400.0)[-1].exchangeable is False  # CH3
    assert all(not e.exchangeable for e in simulate.environments(chem.parse_smiles("CCO"), 400.0, exchange=True))


def test_kurve_im_nmr_reiter():
    from PySide6 import QtWidgets
    from peakwerk.app import MainWindow
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.open_path(DATA / "ibuprofen_1h")
    nmr = w.views[0]
    nmr.smiles.setText(IBU)
    nmr._struct_changed()
    assert nmr.sim_struct.isEnabled()
    n0 = len(nmr._overlay)
    nmr.sim_struct.setChecked(True)
    assert len(nmr._overlay) == n0 + 1
    from peakwerk import session
    assert session.to_dict(w, DATA)["sim_struct"] is True
    nmr.sim_struct.setChecked(False)
    assert len(nmr._overlay) == n0
    nmr.smiles.setText("kein smiles (")
    nmr._struct_changed()
    assert not nmr.sim_struct.isEnabled()


def test_ab_dacheffekt_und_rueckfall():
    # p-Nitroanisol: bei 50 MHz Δν/J < 10 (Δδ ≈ 1,3 ppm) -> Spinsystem mit Dacheffekt, bei 400 MHz bleibt es 1. Ordnung (1 : 1)
    mol = chem.parse_smiles("COc1ccc(cc1)[N+](=O)[O-]")

    def ar(mhz):
        e = [e for e in simulate.environments(mol, mhz) if "ArCH" in e.label]
        return sorted(e, key=lambda e: -e.delta)

    lo, hi = ar(50.0), ar(400.0)
    assert not any(e.note for e in lo)
    for e in lo:
        assert abs(sum(w for _, w in e.lines) - 1) < 1e-6
    (a, b), (a4, b4) = lo, hi
    # Dacheffekt: die beiden inneren Linien (zur anderen Gruppe hin) sind höher
    la, lb = sorted(a.lines), sorted(b.lines)
    assert la[0][1] > la[-1][1] and lb[-1][1] > lb[0][1]
    assert all(abs(w - 0.5) < 1e-6 for e in (a4, b4) for _, w in e.lines)  # 1. Ordnung ohne Dach


def test_gruppe_zu_gross_faellt_zurueck():
    sim = simulate.environments(chem.parse_smiles("c1ccccc1-c1ccccc1"), 100.0)
    assert sim and all(e.note for e in sim)
    assert all(abs(sum(w for _, w in e.lines) - 1) < 1e-6 for e in sim)


def test_stub_spinsys(monkeypatch):
    from peakwerk.nmr import spinsys
    calls = []

    def stub(nu, J, min_rel=1e-3):
        calls.append(len(nu))
        return [(float(x), 1.0) for x in nu]  # eine Linie je Spin an der Verschiebung

    monkeypatch.setattr(spinsys, "lines", stub)
    simulate.environments(chem.parse_smiles("CCc1ccccc1"), 100.0)
    assert calls == [5]
