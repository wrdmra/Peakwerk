"""Fragmenterkennung an sauberen Literaturspektren (BMRB-Metabolomics, Bruker-Rohdaten in D2O).

Die Daten liegen nicht im Repository (BMRB nennt keine Lizenz für die Weitergabe). Der Test läuft, wenn der
Ordner aus ``APROGRAM_REFDATA`` (Vorgabe ``../aprogram_refdata``) die entpackten Einträge enthält, sonst wird er
übersprungen. Herkunft: https://bmrb.io/metabolomics/ (Einträge siehe REF).
"""
import os
from pathlib import Path

import pytest

from aprogram.nmr import core
from aprogram.nmr.fragments import find_fragments

ROOT = Path(os.environ.get("APROGRAM_REFDATA", Path(__file__).parents[1].parent / "aprogram_refdata"))

# Ordner (BMRB-Eintrag): erwartete Fragmente. Phenylalanin, p-Kresol (Ar-CH3) und Leucin fehlen bewusst: dort sind
# die Integrale selbst verzerrt (Aromaten-H ~30 % zu klein) bzw. die zwei CH3-d fallen zu einem „t“ zusammen.
REF = {
    "ethanol": {"Ethyl"},                                          # bmse000297
    "propionsaeure": {"Ethyl"},                                    # bmse000179
    "alanin": {"CH3–CH"},                                          # bmse000028
    "milchsaeure": {"CH3–CH"},                                     # bmse000208
    "valin": {"Isopropyl (diastereotope CH3)"},                    # bmse000052
    "p-kresol": {"para-disubstituierter Aromat"},                  # bmse000458
    "4-hydroxybenzoesaeure": {"para-disubstituierter Aromat"},     # bmse000092
    "acetophenon": {"Phenyl", "Acetyl/Ar-CH3"},                    # bmse000286
}


@pytest.mark.parametrize("name", sorted(REF))
def test_fragments_in_reference_spectra(name):
    path = ROOT / name
    if not (path / "acqus").exists():
        pytest.skip(f"Referenzdaten fehlen: {path}")
    s = core.load(path)
    core.reference_to_solvent(s)
    names = {f.name for f in find_fragments(core.auto_analyse(s), s)}
    assert names == REF[name]
