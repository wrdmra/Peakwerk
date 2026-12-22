"""Phasensuche: simulierte Gemische gegen eine Sammlung von CIF-Dateien (in tmp_path erzeugt)."""
import gemmi
import numpy as np
import pytest

from peakwerk.cif import core as cif
from peakwerk.xrd import phases

LAM1, LAM2 = 1.540598, 1.544426
FM3M, P42 = "F m -3 m", "P 42/m n m"
# Name: (Raumgruppe, a, c, γ, Atome) – Literaturzellen
STRUCTURES = {
    "NaCl": (FM3M, 5.6402, 5.6402, 90, [("Na", 0, 0, 0), ("Cl", .5, .5, .5)]),
    "AgCl": (FM3M, 5.5491, 5.5491, 90, [("Ag", 0, 0, 0), ("Cl", .5, .5, .5)]),
    "KCl": (FM3M, 6.2917, 6.2917, 90, [("K", 0, 0, 0), ("Cl", .5, .5, .5)]),
    "MgO": (FM3M, 4.2112, 4.2112, 90, [("Mg", 0, 0, 0), ("O", .5, .5, .5)]),
    "Al": (FM3M, 4.0495, 4.0495, 90, [("Al", 0, 0, 0)]),
    "Cu": (FM3M, 3.6150, 3.6150, 90, [("Cu", 0, 0, 0)]),
    "Si": ("F d -3 m", 5.4312, 5.4312, 90, [("Si", .125, .125, .125)]),
    "CaF2": (FM3M, 5.4626, 5.4626, 90, [("Ca", 0, 0, 0), ("F", .25, .25, .25)]),
    "TiO2": (P42, 4.5937, 2.9587, 90, [("Ti", 0, 0, 0), ("O", .3048, .3048, 0)]),
    "SnO2": (P42, 4.7374, 3.1864, 90, [("Sn", 0, 0, 0), ("O", .307, .307, 0)]),
    "ZnO": ("P 63 m c", 3.2498, 5.2066, 120, [("Zn", 1 / 3, 2 / 3, 0), ("O", 1 / 3, 2 / 3, .382)]),
}


def write_cif(folder, name):
    sg, a, c, gamma, atoms = STRUCTURES[name]
    ops = [o.triplet() for o in gemmi.find_spacegroup_by_name(sg).operations()]
    text = [f"data_{name}", f"_chemical_formula_sum '{name}'", f"_space_group_name_H-M_alt '{sg}'", f"_cell_length_a {a}", f"_cell_length_b {a}",
            f"_cell_length_c {c}", "_cell_angle_alpha 90", "_cell_angle_beta 90", f"_cell_angle_gamma {gamma}",
            "loop_", "_symmetry_equiv_pos_as_xyz", *[f"'{o}'" for o in ops], "loop_", "_atom_site_label",
            "_atom_site_type_symbol", "_atom_site_fract_x", "_atom_site_fract_y", "_atom_site_fract_z",
            *[f"{el}{i} {el} {x:.5f} {y:.5f} {z:.5f}" for i, (el, x, y, z) in enumerate(atoms)]]
    (folder / f"{name}.cif").write_text("\n".join(text) + "\n", encoding="utf-8")


@pytest.fixture(scope="module")
def library(tmp_path_factory):
    folder = tmp_path_factory.mktemp("cifs")
    for name in STRUCTURES:
        write_cif(folder, name)
    (folder / "kaputt.cif").write_text("data_x\n", encoding="utf-8")
    return folder


def pattern(folder, parts, seed=0, zero=0.06):
    """Simuliertes Diffraktogramm (Kα-Dublett, Untergrund, Poisson); parts: Name → Skalenfaktor."""
    rng = np.random.default_rng(seed)
    tt = np.arange(10, 90, 0.02)
    y = np.full_like(tt, 40.0)
    for name, scale in parts.items():
        for t0, _d, inten, _h in cif.powder(*cif.read(folder / f"{name}.cif"), LAM1, 92):
            for lam, rel in ((LAM1, 1.0), (LAM2, 0.5)):
                x0 = 2 * np.degrees(np.arcsin(np.sin(np.radians(t0 / 2)) * lam / LAM1)) + zero
                y += rel * scale * inten * np.exp(-4 * np.log(2) * ((tt - x0) / 0.1) ** 2)
    return tt, rng.poisson(y).astype(float)


def names(hits):
    return [h.path.stem for h in hits]


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_zweiphasengemisch(library, tmp_path, seed):
    tt, y = pattern(library, {"NaCl": 30, "TiO2": 12}, seed)
    r = phases.search(tt, y, LAM1, phases.cif_files([library]), cache_dir=tmp_path)
    assert names(r.phases) == ["NaCl", "TiO2"]
    assert names(r.ranking)[0] == "NaCl"
    assert r.shift == pytest.approx(0.06, abs=0.02)
    assert all(h.found >= h.total - 1 for h in r.phases)
    assert r.skipped and "kaputt" in r.skipped[0]
    assert len(list(tmp_path.glob("*.json"))) == len(STRUCTURES)


def test_drei_phasen_und_unerklaerte_linien(library, tmp_path):
    tt, y = pattern(library, {"ZnO": 20, "Al": 14, "SnO2": 9, "Cu": 5})
    r = phases.search(tt, y, LAM1, phases.cif_files([library]), cache_dir=tmp_path)
    assert set(names(r.phases)) == {"ZnO", "Al", "SnO2"}
    assert any(abs(p.two_theta - 43.36) < 0.15 for p in r.unexplained)  # Cu (111), vierte Phase


def test_keine_passende_phase(library):
    tt, y = pattern(library, {"KCl": 20})
    r = phases.search(tt, y, LAM1, [library / "Cu.cif", library / "ZnO.cif"])
    assert not r.phases and r.unexplained


def test_abbruch_und_eingaben(library):
    tt, y = pattern(library, {"KCl": 20})
    assert phases.search(tt, y, LAM1, phases.cif_files([library]), cancel=lambda: True) is None
    with pytest.raises(ValueError, match="CIF"):
        phases.search(tt, y, LAM1, [])
    with pytest.raises(ValueError):
        phases.search(tt, np.full_like(tt, np.nan), LAM1, [library / "Cu.cif"])


def test_zwischenspeicher_folgt_dateiinhalt(tmp_path):
    write_cif(tmp_path, "Cu")
    before = (tmp_path / "Cu.cif").read_bytes()
    a = phases.simulate(tmp_path / "Cu.cif", LAM1, 90, tmp_path / "c")[1]
    (tmp_path / "Cu.cif").write_bytes(before.replace(b"3.615", b"3.700"))
    b = phases.simulate(tmp_path / "Cu.cif", LAM1, 90, tmp_path / "c")[1]
    assert a[0, 0] - b[0, 0] > 0.5


def test_echte_messung_mit_quarz(library, tmp_path):
    """XRD-918 (nomad-measurements, siehe tests/data/xrd/QUELLE.md) enthält Quarz neben weiteren Phasen.
    Kein zertifizierter Standard: Vergleich mit Literaturzelle a = 4,913 Å, c = 5,405 Å (Levien et al.,
    Am. Mineral. 65 (1980) 920)."""
    from pathlib import Path

    from peakwerk.xrd import core, pawley

    sg = "P 32 2 1"
    STRUCTURES["Quarz"] = (sg, 4.9134, 5.4052, 120, [("Si", .4697, 0, 2 / 3), ("O", .4135, .2669, .1191 + 2 / 3)])
    try:
        write_cif(tmp_path, "Quarz")
    finally:
        del STRUCTURES["Quarz"]
    tt, y = core.load(Path(__file__).parent / "data" / "xrd" / "XRD-918-16_10.xrdml")
    r = phases.search(tt, y, LAM1, phases.cif_files([library, tmp_path]))
    assert names(r.phases)[0] == "Quarz"
    assert any(abs(p.two_theta - 27.45) < 0.05 for p in r.unexplained)  # Fremdphase bleibt sichtbar
    fit = pawley.refine(tt, y, (4.91, 4.91, 5.40, 90, 90, 120), sg, LAM1, lam2=LAM2)
    assert fit.cell[0] == pytest.approx(4.913, abs=0.003) and fit.cell[2] == pytest.approx(5.405, abs=0.003)
    assert fit.rexp is None and fit.gof is None  # Impulse/s, keine Zählraten
