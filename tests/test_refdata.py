"""Fragmenterkennung an sauberen Literaturspektren (BMRB-Metabolomics, Bruker-Rohdaten in D2O).

Die Daten liegen nicht im Repository (BMRB nennt keine Lizenz für die Weitergabe). Der Test läuft, wenn der
Ordner aus ``PEAKWERK_REFDATA`` (Vorgabe ``../peakwerk_refdata``, Rückfall ``APROGRAM_REFDATA`` bzw. ``../aprogram_refdata``) die entpackten Einträge enthält, sonst wird er
übersprungen. Herkunft: https://bmrb.io/metabolomics/ (Einträge siehe REF).
"""
import os
from pathlib import Path

import pytest

from peakwerk.nmr import core
from peakwerk.nmr.fragments import find_fragments

ROOT = Path(os.environ.get("PEAKWERK_REFDATA") or os.environ.get("APROGRAM_REFDATA")  # alter Name als Rückfall
           or next((p for p in (Path(__file__).parents[2] / "peakwerk_refdata", Path(__file__).parents[2] / "aprogram_refdata") if p.exists()),
                   Path(__file__).parents[2] / "peakwerk_refdata"))

# Für p-Kresol prüfen wir nur den para-Ring. Die Grenzen bei der Methylgruppe,
# Phenylalanin und Leucin sind in docs/VALIDIERUNG.md dokumentiert.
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
