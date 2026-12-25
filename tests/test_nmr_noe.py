"""NOESY/ROESY: Volumina, Vorzeichen, Abstände und Strukturvergleich an künstlichen Daten."""
from pathlib import Path

import numpy as np
import pytest

from peakwerk import chem
from peakwerk.cif import core as cif_core
from peakwerk.nmr import core2d, noe

# Lagen in ppm und H-Abstände (Å): A–B 2,5 (Referenz), A–C 3,0, B–C 4,0, A–D kein Kontakt
SHIFTS = [7.2, 5.6, 3.4, 1.5]
NH = [1, 1, 3, 1]
DIST = {(0, 1): 2.5, (0, 2): 3.0, (1, 2): 4.0}


def spectrum(kind="NOESY", sign=-1.0, noise=1.0, magnitude=False, seed=1):
    ax = np.linspace(9.0, 0.0, 901)  # 0,01 ppm je Punkt, fallend wie bei Bruker
    g = lambda x: np.exp(-0.5 * ((ax - x) / 0.012) ** 2)  # noqa: E731
    data = np.random.default_rng(seed).normal(0, noise, (901, 901))
    for i, x in enumerate(SHIFTS):
        data += 3000.0 * NH[i] * np.outer(g(x), g(x))
        for j, y in enumerate(SHIFTS):
            r = DIST.get((min(i, j), max(i, j)))
            if i != j and r:
                data += sign * 3000.0 * 40.0 * NH[i] * NH[j] * r ** -6 * np.outer(g(y), g(x))
    if magnitude:
        data = np.abs(data)
    return core2d.Spectrum2D(Path("x"), data, ax, ax.copy(), "1H", "1H", 400.0, "CDCl3", "noesygpph", kind, False)


SIGNALS = [noe.Signal(x, n=n) for x, n in zip(SHIFTS, NH)]


def pair(pairs, a, b):
    return next(p for p in pairs if (p.a, p.b) == (a, b))


def test_volumina_abstaende_klassen():
    pairs = noe.analyse(spectrum(), SIGNALS)
    ref = pair(pairs, 0, 1)
    assert ref.found and ref.rel == -1 and ref.kind.startswith("NOE")
    noe.distances(pairs, SIGNALS, ref, 2.5)
    for (a, b), r in DIST.items():
        p = pair(pairs, a, b)
        assert p.found and abs(p.r - r) < 3 * p.sr + 0.05, (a, b, p.r, p.sr)
    assert [pair(pairs, *k).cls for k in DIST] == ["nah", "mittel", "weit"]
    assert not pair(pairs, 0, 3).found and pair(pairs, 0, 3).r is None


def test_handrechnung():
    # q = V / (n_A n_B): 100 / 1 und 10 / 3; r = 2,5 · (100 / (10/3))^(1/6) = 2,5 · 30^(1/6) = 4,407 Å
    signals = [noe.Signal(3), noe.Signal(2), noe.Signal(1, n=3)]
    ref = noe.Pair(0, 1, 100.0, 1.0, 100, 100, True, -1)
    other = noe.Pair(0, 2, 10.0, 1.0, 10, 10, True, -1)
    noe.distances([ref, other], signals, ref, 2.5)
    assert other.r == pytest.approx(4.407, abs=1e-3)
    assert other.sr == pytest.approx(4.407 / 6 * np.hypot(0.1, 0.01), abs=1e-3)


def test_rauschen_der_volumina():
    s = spectrum()
    n, ring = 9 * 9, 17 * 17 - 9 * 9  # ±0,04 ppm = 9 Punkte, Rahmen bis ±0,08
    theory = np.sqrt(n + n * n * np.pi / 2 / ring)  # weißes Rauschen σ = 1, Median-Basislinie
    assert noe.volume_noise(s, 0.04) == pytest.approx(theory, rel=0.35)


def test_vorzeichen_roesy_austausch_und_betrag():
    exch = spectrum("ROESY", sign=+1.0)
    pairs = noe.analyse(exch, SIGNALS)
    assert pair(pairs, 0, 1).rel == 1 and "Austausch" in pair(pairs, 0, 1).kind
    with pytest.raises(ValueError):
        noe.distances(pairs, SIGNALS, pair(pairs, 0, 1), 2.5, roesy=True)
    mag = spectrum(magnitude=True)
    assert not noe.phase_sensitive(mag) and not mag.signed
    p = pair(noe.analyse(mag, SIGNALS), 0, 1)
    assert p.found and p.rel == 0 and "nicht deutbar" in p.kind
    assert spectrum().signed  # kleine negative Kreuzpeaks gegen große Diagonale


def test_einseitiger_streifen_zaehlt_nicht():
    s = spectrum()
    ax = s.f2
    s.data -= 2000 * np.outer(np.exp(-0.5 * ((ax - 1.5) / 0.012) ** 2), np.exp(-0.5 * ((ax - 7.2) / 0.012) ** 2))
    p = pair(noe.analyse(s, SIGNALS), 0, 3)
    assert not p.found and "Seiten der Diagonale ungleich" in p.notes


ETHANOL = """data_e
_cell_length_a 12
_cell_length_b 12
_cell_length_c 12
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
""" + "".join(f"{n} {e} {x / 12 + 0.3:.5f} {y / 12 + 0.3:.5f} {z / 12 + 0.3:.5f}\n" for n, e, x, y, z in [
    ("C1", "C", 0, 0, 0), ("C2", "C", 1.52, 0, 0), ("O1", "O", 2.0, 1.35, 0), ("H1A", "H", -0.36, 1.03, 0),
    ("H1B", "H", -0.36, -0.51, 0.89), ("H1C", "H", -0.36, -0.51, -0.89), ("H2A", "H", 1.88, -0.51, 0.89),
    ("H2B", "H", 1.88, -0.51, -0.89), ("H1O", "H", 2.96, 1.35, 0)])


def structure(tmp_path, text):
    f = tmp_path / "s.cif"
    f.write_text(text)
    return cif_core.structure(*cif_core.read(f))


def test_zuordnung_und_strukturvergleich(tmp_path):
    s = structure(tmp_path, ETHANOL)
    mol = chem.parse_smiles("CCO")
    assert noe.auto_atoms(s, mol, [(0,), (1,), ()]) == ["H1A, H1B, H1C", "H2A, H2B", ""]
    signals = [noe.Signal(1.2, n=3, atoms="H1A,H1B,H1C"), noe.Signal(3.7, n=2, atoms="h2a h2b"),
               noe.Signal(2.0, atoms="H1O")]
    found = noe.Pair(0, 1, -5.0, 1, -5, -5, True, -1)
    missing = noe.Pair(1, 2, 0.0, 1, 0, 0, False, 0)
    noe.compare([found, missing], signals, s)
    a, b = noe.atom_indices(s, "H1A H1B H1C"), noe.atom_indices(s, "H2A H2B")
    d = np.array([np.linalg.norm(s.xyz[i] - s.xyz[j]) for i in a for j in b])
    assert found.d == pytest.approx(np.mean(d ** -6) ** (-1 / 6)) and found.verdict == "Nähe bestätigt"
    noe.distances([found], signals, noe.Pair(0, 1, -5.0 * (4 / found.d) ** 6, 1, 0, 0, True, -1), found.d)
    assert found.r == pytest.approx(4) and found.verdict == "Nähe bestätigt, Abstand weicht ab"
    assert "geminal/vicinal: COSY-Anteil möglich" in found.notes
    assert "kein Widerspruch" in missing.verdict
    with pytest.raises(ValueError):
        noe.atom_indices(s, "C1")
    assert noe.auto_atoms(s, chem.parse_smiles("CCCC"), [(0,)]) == [""]


def test_fenster(tmp_path):
    from PySide6 import QtWidgets
    from peakwerk.nmr.view2d import Dataset2D, Nmr2DPanel

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    panel = Nmr2DPanel()
    panel.show(Dataset2D(spectrum()), None, None)
    panel._set_peaks(core2d.pick_peaks(panel.ds.spec, panel.ds.level))
    panel._noesy()
    dlg = panel._noe_dialog
    assert [round(s.ppm, 2) for s in dlg.signals] == SHIFTS[:3]  # aus den Kreuzpeaks, D hat keinen
    assert dlg.table.rowCount() == 3 and dlg.ref.count() == 3
    dlg.set_cif(*cif_core.read(_cif(tmp_path)), "e.cif")
    dlg.sig_table.item(0, 3).setText("H1A")
    dlg.sig_table.item(1, 3).setText("H2A")
    dlg.ref.setCurrentIndex(1)
    dlg.ref.setCurrentIndex(0)
    p = dlg.pairs[0]
    assert dlg.r_ref.value() == pytest.approx(p.d, abs=0.01)  # Abstand der Struktur vorgeschlagen
    dlg.table.selectRow(0)
    assert len(panel.noe_marks.data) == 2
    text = dlg.text(";")
    assert "etwa" in text and "Struktur" in text.splitlines()[0]
    dlg.sig_table.item(0, 0).setText("x")
    assert dlg.table.rowCount() == 0 and "Zahlen" in dlg.status.text()
    dlg.close()
    assert not len(panel.noe_marks.data)
    assert app


def _cif(tmp_path):
    f = tmp_path / "e.cif"
    f.write_text(ETHANOL)
    return f


def test_diagonale_zaehlt_nicht():
    signals = SIGNALS + [noe.Signal(7.16)]  # zweite Linie desselben Multipletts
    p = pair(noe.analyse(spectrum(), signals), 0, 4)
    assert not p.found and "auf der Diagonale, nicht auswertbar" in p.notes
