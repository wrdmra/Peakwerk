"""Baut ``peakwerk/nmr/data/hose13c.json.gz`` aus der NMRShiftDB2-SDF (gemessene 13C-Spektren, Feld „Spectrum 13C 0“).

Aufruf (RDKit nur hier nötig, nicht im Programm):
    python tools/build_hose.py nmrshiftdb2withsignals.sd.gz [--holdout 0.1]
Mit ``--holdout`` wird nichts geschrieben, sondern der mittlere Fehler an zurückgehaltenen Molekülen ausgegeben.
"""
from __future__ import annotations

import argparse
import gzip
import json
import random
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from rdkit import Chem, RDLogger  # noqa: E402

from peakwerk import chem  # noqa: E402
from peakwerk.nmr import hose  # noqa: E402

RDLogger.DisableLog("rdApp.*")
OUT = Path(__file__).resolve().parents[1] / "peakwerk" / "nmr" / "data" / "hose13c.json.gz"


def to_mol(rd) -> tuple[chem.Mol, dict[int, int]]:
    """RDKit → chem.Mol (nur Schweratome, H als Zahl, auch explizit gezeichnete H-Atome); zweiter Wert: SDF-Atomindex → Index im Mol."""
    idx = {a.GetIdx(): n for n, a in enumerate(x for x in rd.GetAtoms() if x.GetAtomicNum() > 1)}
    atoms = []
    for a in rd.GetAtoms():
        if a.GetAtomicNum() == 1:
            continue
        nb = [(idx[b.GetOtherAtomIdx(a.GetIdx())],
               1.5 if b.GetIsAromatic() else float(b.GetBondTypeAsDouble()))
              for b in a.GetBonds() if b.GetOtherAtom(a).GetAtomicNum() > 1]
        atoms.append(chem.Atom(a.GetSymbol(), a.GetIsAromatic(), a.GetTotalNumHs(includeNeighbors=True), nbrs=nb, charge=a.GetFormalCharge()))
    return chem.Mol(atoms), idx


def records(path):
    for m in Chem.ForwardSDMolSupplier(gzip.open(path), removeHs=False):
        if m is None or not m.HasProp("Spectrum 13C 0"):
            continue
        try:
            mol, idx = to_mol(m)
            sig = {}
            for item in m.GetProp("Spectrum 13C 0").split("|"):
                p = item.strip().split(";")
                if len(p) == 3 and p[2].strip().isdigit() and int(p[2]) in idx:
                    sig.setdefault(idx[int(p[2])], []).append(float(p[0]))
        except Exception:
            continue
        # nur eindeutig zugeordnete Kohlenstoffe, ein Wert je Atom
        sig = {i: v[0] for i, v in sig.items() if len(v) == 1 and mol.atoms[i].el == "C"}
        if sig:
            yield mol, sig


def build(recs):
    obs = defaultdict(list)
    for mol, sig in recs:
        for i, v in sig.items():
            for k in hose.keys(mol, i):
                obs[k].append(v)
    return {k: [round(st.median(v), 1), round(st.pstdev(v), 1), len(v)] for k, v in obs.items() if len(v) >= hose.MIN_N}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("sdf")
    ap.add_argument("--holdout", type=float, default=0.0)
    a = ap.parse_args()
    recs = list(records(a.sdf))
    print(len(recs), "Moleküle mit Zuordnung")
    if a.holdout:
        random.Random(1).shuffle(recs)
        n = int(len(recs) * a.holdout)
        test, train = recs[:n], recs[n:]
        hose.table.cache_clear()
        tab = build(train)
        hose.table = lambda: tab  # type: ignore[assignment]
        err, by = [], defaultdict(list)
        for mol, sig in test:
            for p in hose.predict(mol):
                if p["atom"] in sig and p["shift"] is not None:
                    e = abs(p["shift"] - sig[p["atom"]])
                    err.append(e)
                    by[p["sphere"]].append(e)
        miss = sum(1 for mol, sig in test for p in hose.predict(mol) if p["atom"] in sig and p["shift"] is None)
        print(f"{len(err)} Vorhersagen, ohne Treffer {miss}; MAE {st.mean(err):.2f} ppm, Median {st.median(err):.2f} ppm")
        for s in sorted(by):
            print(f"  Schale {s}: n={len(by[s])}, MAE {st.mean(by[s]):.2f}")
        return
    tab = build(recs)
    with gzip.open(OUT, "wt", encoding="utf-8", compresslevel=9) as f:
        json.dump({"version": 1, "source": "NMRShiftDB2", "molecules": len(recs), "table": tab}, f, separators=(",", ":"))
    print(len(tab), "Schlüssel,", OUT.stat().st_size // 1024, "kB")


if __name__ == "__main__":
    main()
