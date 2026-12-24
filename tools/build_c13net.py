"""Baut ``peakwerk/nmr/data/c13net.npz`` aus den Gewichten von shiftpred 1.2.0 (genaue Stufe), als float16.

Aufruf (PyTorch und shiftpred nur hier nötig, nicht im Programm):
    pip install "shiftpred[accurate]==1.2.0"
    python tools/build_c13net.py
Danach vergleicht das Skript Peakwerk mit dem Original an einigen Molekülen (höchstens 0,05 ppm Unterschied).
"""
from __future__ import annotations

import hashlib
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np  # noqa: E402
import shiftpred  # noqa: E402
import torch  # noqa: E402
from shiftpred.graph import HeavyGraph  # noqa: E402

from peakwerk import chem  # noqa: E402
from peakwerk.nmr import c13net  # noqa: E402

SHA256 = "421b0cd8bfc7bf66f63dc845c5f91f0e52449d23dc100c27a47ee91110ec59d7"  # accurate/model.pt, Version 1.2.0
SMILES = ("CCO", "Cc1ccccc1", "CC(=O)OCC", "O=C1CCCCC1", "CC(C)Cc1ccc(cc1)C(C)C(=O)O", "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
          "OC1CC2=C(O)C=C(O)C=C2OC1c1ccc(O)c(O)c1", "C[N+](C)(C)CC([O-])=O", "N#Cc1ccncc1", "c1ccc2[nH]ccc2c1", "ClC(Cl)Cl")


def main():
    path = Path(shiftpred.MODEL_DIR) / "accurate" / "model.pt"
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA256:
        raise SystemExit("model.pt ist nicht die Fassung aus shiftpred 1.2.0")
    np.savez_compressed(c13net.DATA, **{k: v.numpy().astype(np.float16)
                                        for k, v in torch.load(path, map_location="cpu", weights_only=True).items()})
    print(c13net.DATA.stat().st_size // 1024, "kB")
    original, worst = shiftpred.load_accurate(), 0.0
    for smiles in SMILES:
        for key, name in ((None, None), ("cdcl3", "CDCl3"), ("d2o", "D2O"), ("pyridine", "Pyr")):
            ref = original.predict(HeavyGraph.from_smiles(smiles), solvent=name)
            for p in c13net.predict(chem.parse_smiles(smiles), key):
                assert p["source"] == c13net.SOURCE, smiles
                worst = max(worst, abs(p["shift"] - ref[p["atom"]]["shift"]))
    print(f"größter Unterschied zum Original: {worst:.3f} ppm")
    assert worst < 0.05


if __name__ == "__main__":
    main()
