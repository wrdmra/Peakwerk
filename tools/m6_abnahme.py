"""M6-Abnahme: lädt für 10 Stoffe live (Einzelabrufe, ≥ 1 s zwischen NIST-Anfragen) die Referenzen und gibt eine
Tabelle aus: NMRShiftDB2 ¹H/¹³C (lokal), NIST IR/MS/Tboil/Tfus, MassBank-Trefferzahl. Kein Massenabruf, nur 10 Stoffe.
Aufruf: python tools/m6_abnahme.py"""
from __future__ import annotations

import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from rdkit import Chem, RDLogger  # noqa: E402

from peakwerk.mol import references as R  # noqa: E402

RDLogger.DisableLog("rdApp.*")
STOFFE = [  # Name, CAS, SMILES
    ("Aceton", "67-64-1", "CC(C)=O"), ("Ethanol", "64-17-5", "CCO"), ("Coffein", "58-08-2", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
    ("Toluol", "108-88-3", "Cc1ccccc1"), ("Benzoesäure", "65-85-0", "OC(=O)c1ccccc1"),
    ("Acetylsalicylsäure", "50-78-2", "CC(=O)Oc1ccccc1C(O)=O"), ("Paracetamol", "103-90-2", "CC(=O)Nc1ccc(O)cc1"),
    ("Cyclohexanon", "108-94-1", "O=C1CCCCC1"), ("Ethylacetat", "141-78-6", "CCOC(C)=O"),
    ("Menthol", "89-78-1", "CC(C)C1CCC(C)CC1O")]


def main() -> None:
    cache = Path(tempfile.mkdtemp(prefix="m6_abnahme_"))  # frischer Speicher: es wird wirklich live abgerufen
    print(f"{'Stoff':20} {'1H':3} {'13C':3} {'IR':3} {'MS':3} {'Tb (K)':>14} {'Tm (K)':>14} {'MassBank':>8}")
    for name, cas, smiles in STOFFE:
        key = Chem.MolToInchiKey(Chem.MolFromSmiles(smiles))
        loc = R.nmr_local(key)
        n = R.nist_all(cas, cache=cache)
        mb = R.massbank_search(key, cache=cache, limit=0).total
        ja = lambda x: "ja" if x else "-"  # noqa: E731
        p = n.phase
        tb = f"{p.tboil:g} ± {p.tboil_unc:g}" if p and p.tboil is not None and p.tboil_unc is not None else (f"{p.tboil:g}" if p and p.tboil is not None else "-")
        tm = f"{p.tfus:g} ± {p.tfus_unc:g}" if p and p.tfus is not None and p.tfus_unc is not None else (f"{p.tfus:g}" if p and p.tfus is not None else "-")
        print(f"{name:20} {ja(any(r.kind == 'nmr1h' for r in loc)):3} {ja(any(r.kind == 'nmr13c' for r in loc)):3} "
              f"{ja(n.ir):3} {ja(n.ms):3} {tb:>14} {tm:>14} {mb:>8}")
        for k, msg in n.notes.items():
            print(f"    {k}: {msg}")


if __name__ == "__main__":
    main()
