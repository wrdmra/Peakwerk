"""Baut ``peakwerk/nmr/data/hose1h.json.gz`` aus der NMRShiftDB2-SDF (gemessene 1H-Spektren, Felder „Spectrum 1H n“).

Je Kohlenstoff mit H: ein Wert = Median aller gemessenen Signale, die im SDF diesem Schweratom zugeordnet sind
(diastereotope H und mehrere Spektren zusammengefasst). Schlüssel wie ``hose.keys`` (Atom + Schalen 1…4); gleiche Schlüssel
eines Moleküls zählen als eine Beobachtung, Einzelwerte bleiben erhalten (``hose.predict_h`` wägt sie ab).
Berechnete Spektren (Felder „Program“/„NMRProgram“) sind ausgeschlossen, wie in ``nmr_bereiche_ableiten.py``.

Aufruf (RDKit nur hier nötig, nicht im Programm):
    python tools/build_hose1h.py nmrshiftdb2withsignals.sd.gz [--holdout 0.1 | --holdout-key] [--min-n 1]
``--holdout`` (zufällig, Random(1) wie ``build_hose.py``) und ``--holdout-key`` (dieselben 20 % der Strukturen wie die
Teststrukturen von ``bereiche.json``, nach InChIKey) schreiben nichts, sondern vergleichen den mittleren Fehler gegen
die heutige δ-Quelle von ``simulate.py`` (``bereiche.json``) auf denselben Atomen.
"""
from __future__ import annotations

import argparse
import gzip
import json
import random
import re
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from rdkit import Chem, RDLogger  # noqa: E402

from peakwerk import chem  # noqa: E402
from peakwerk.nmr import bereiche, hose  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_hose import to_mol  # noqa: E402
from nmr_bereiche_ableiten import _predicted, is_test  # noqa: E402

RDLogger.DisableLog("rdApp.*")
OUT = Path(__file__).resolve().parents[1] / "peakwerk" / "nmr" / "data" / "hose1h.json.gz"


def records(path, key=lambda m, fields: fields.get("INChI key", "")[:14]):
    """(Mol, {Atom: [δ…]}, InChIKey, {Atom: Lösungsmittel-Text}) je Molekül mit gemessenem 1H-Spektrum."""
    for m in Chem.ForwardSDMolSupplier(gzip.open(path) if str(path).endswith(".gz") else open(path, "rb"), removeHs=False):
        if m is None:
            continue
        fields = {k: m.GetProp(k) for k in m.GetPropNames()}
        bad = _predicted(fields)
        solv = dict(re.findall(r"(\d+):(.*?)(?= \d+:|$)", fields.get("Solvent", "").strip()))
        try:
            mol, idx = to_mol(m)
            sig, sol = {}, {}
            for name, val in fields.items():
                mm = re.fullmatch(r"Spectrum 1H (\d+)", name)
                if not mm or mm.group(1) in bad:
                    continue
                for item in val.split("|"):
                    p = item.strip().split(";")
                    if len(p) == 3 and p[2].strip().isdigit() and int(p[2]) in idx:
                        i = idx[int(p[2])]
                        sig.setdefault(i, []).append(float(p[0]))
                        sol.setdefault(i, set()).add(solv.get(mm.group(1), "").strip())
        except Exception:
            continue
        sig = {i: v for i, v in sig.items() if mol.atoms[i].el == "C" and mol.atoms[i].h + mol.atoms[i].d}
        if sig:
            yield mol, sig, key(m, fields), sol


def build(recs, min_n):
    obs = defaultdict(list)
    for mol, sig, *_ in recs:
        per = defaultdict(list)  # n zählt Moleküle, nicht Atome: gleiche Schlüssel eines Moleküls sind eine Beobachtung
        for i, v in sig.items():
            d = st.median(v)
            for k in hose.keys(mol, i):
                per[k].append(d)
        for k, v in per.items():
            obs[k].append(st.median(v))
    return {k: [round(st.median(v), 2), round(st.pstdev(v), 2), len(v)] for k, v in obs.items() if len(v) >= min_n}


def baseline(mol) -> dict[int, float]:
    """Atom → δ so, wie ``simulate.environments`` es heute bestimmt (Median fein, grob, sonst Bereichsmitte)."""
    out = {}
    mol.classes = chem._classes(mol.atoms)
    for e in chem.environments(mol, "1H"):
        if e.exchangeable:
            continue
        c = e.atoms[0]
        d = (bereiche.median("1H", chem._fkey(mol, c) + chem._flag(mol, c), True)
             or bereiche.median("1H", chem._skey(mol, c) + chem._flag(mol, c)))
        for a in e.atoms:
            out[a] = (e.lo + e.hi) / 2 if d is None else d
    return out


def holdout(train, test, min_n):
    tab = build(train, min_n)
    hose.table_h = lambda: tab  # type: ignore[assignment]
    new, old, by, miss = [], [], defaultdict(list), 0
    bysol = defaultdict(lambda: ([], []))
    for mol, sig, _, sol in test:
        base = baseline(mol)
        for p in hose.predict_h(mol):
            i = p["atom"]
            if i not in sig or i not in base:
                continue
            if p["shift"] is None:
                miss += 1
                continue
            ref = st.median(sig[i])
            en, eo = abs(p["shift"] - ref), abs(base[i] - ref)
            new.append(en)
            old.append(eo)
            by[p["sphere"]].append(en)
            s = "CDCl3" if any("CDCl3" in x for x in sol[i]) else "unbekannt" if sol[i] <= {"Unreported", ""} else "anderes"
            bysol[s][0].append(en)
            bysol[s][1].append(eo)
    print(f"{len(test)} Testmoleküle, {len(new)} Atome (ohne Treffer in der Tabelle: {miss})")
    print(f"  Schalentabelle: MAE {st.mean(new):.3f} ppm, Median {st.median(new):.3f}")
    print(f"  bereiche.json:  MAE {st.mean(old):.3f} ppm, Median {st.median(old):.3f}")
    for s in sorted(by):
        print(f"  Schale {s}: n={len(by[s])}, MAE {st.mean(by[s]):.3f}")
    for s, (a, b) in bysol.items():
        print(f"  Lösungsmittel {s}: n={len(a)}, neu {st.mean(a):.3f}, bereiche {st.mean(b):.3f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("sdf")
    ap.add_argument("--holdout", type=float, default=0.0)
    ap.add_argument("--holdout-key", action="store_true")
    ap.add_argument("--min-n", type=int, default=1)
    a = ap.parse_args()
    recs = list(records(a.sdf))
    print(len(recs), "Moleküle mit Zuordnung")
    if a.holdout:
        random.Random(1).shuffle(recs)
        n = int(len(recs) * a.holdout)
        holdout(recs[n:], recs[:n], a.min_n)
        return
    if a.holdout_key:
        holdout([r for r in recs if not is_test(r[2])], [r for r in recs if is_test(r[2])], a.min_n)
        return
    tab = build(recs, a.min_n)
    with gzip.open(OUT, "wt", encoding="utf-8", compresslevel=9) as f:
        json.dump({"version": 1, "source": "NMRShiftDB2", "molecules": len(recs), "table": tab}, f, separators=(",", ":"))
    print(len(tab), "Schlüssel,", OUT.stat().st_size // 1024, "kB")


if __name__ == "__main__":
    main()
