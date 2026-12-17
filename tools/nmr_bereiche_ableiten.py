"""Verschiebungsbereiche aus nmrshiftdb2 ableiten und gegen die Tabellen in Peakwerk messen.

Schritt 1 (braucht RDKit, z. B. die venv in ir-daten-neu; liest nur):
    python tools/nmr_bereiche_ableiten.py extract <nmrshiftdb2withsignals.sd.gz> <zwischen.jsonl.gz>
Schritt 2 (nur numpy):
    python tools/nmr_bereiche_ableiten.py fit <zwischen.jsonl.gz> <peakwerk/nmr/data/bereiche.json> [<metriken.json>]

Ein vorhandenes <bereiche.json> behält seine Felder klasse/umgebung/dichte; nur "median" und "median_fein" kommen dazu
(mit --neu am Ende wird alles neu geschrieben).
Es zählen nur gemessene Spektren (ohne Program/NMRProgram = berechnet/vorhergesagt), je Molekül und Atom der Median.
Aufteilung nach Struktur: Hash des InChIKey-Konnektivitätsblocks mod 10, 0 und 1 = Test (20 %), Rest = Ableitung.
"""
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
MIN_ANTEIL = 0.05  # Gruppen mit weniger als 5 % Anteil an der Verschiebung werden nicht vorgeschlagen
# Perzentile je Umgebung (Schritt B): 1H 5-95 % ist schmaler als die Regel; 13C 2,5-97,5 % ist noch deutlich schmaler
UMGEBUNG_PCT = {"1H": (5, 95), "13C": (2.5, 97.5)}
MIN_N = 30  # Umgebungen mit weniger Belegen bleiben bei der Regel in chem.py
MIN_FEIN = int(__import__("os").environ.get("MIN_FEIN", 5))  # feiner Schlüssel (Median für die Simulation): weniger Belege nötig


def is_test(key: str) -> bool:
    return int(hashlib.sha256(key.encode()).hexdigest(), 16) % 10 < 2


# ---------------------------------------------------------------- Klassen wie in literature.GROUPS (Abschnitt 1)

def _bond_to(a, symbol, order=None):
    return [b.GetOtherAtom(a) for b in a.GetBonds() if b.GetOtherAtom(a).GetSymbol() == symbol
            and (order is None or b.GetBondTypeAsDouble() == order)]


def _carbonyl(c):
    return c.GetSymbol() == "C" and not c.GetIsAromatic() and bool(_bond_to(c, "O", 2))


def _acyl_o(o):
    return any(_carbonyl(n) for n in o.GetNeighbors())


def class_h(a):
    el, nh = a.GetSymbol(), a.GetTotalNumHs()
    if not nh or a.GetFormalCharge():
        return None
    nbrs = list(a.GetNeighbors())
    if el == "O":
        c = nbrs[0] if nbrs else None
        if c is None or c.GetSymbol() != "C":
            return None
        return ("Carbonsäure COOH / H-Brücke" if _carbonyl(c) else
                "Phenol OH (breit, variabel)" if c.GetIsAromatic() else "OH / NH (breit, variabel)")
    if el == "N":
        return ("Amid NH" if any(_carbonyl(n) for n in nbrs) else
                None if a.GetIsAromatic() else "OH / NH (breit, variabel)")
    if el != "C":
        return None
    syms = [n.GetSymbol() for n in nbrs]
    if "Si" in syms or (a.IsInRingSize(3) and not a.GetIsAromatic()
                        and all(n.GetSymbol() == "C" for n in nbrs) and nh >= 1 and _cyclopropane(a)):
        return "Si-CH3 / Cyclopropyl"
    if a.GetIsAromatic():
        ring = [r for r in a.GetOwningMol().GetRingInfo().AtomRings() if a.GetIdx() in r]
        mol = a.GetOwningMol()
        hetero = any(mol.GetAtomWithIdx(i).GetSymbol() != "C" for r in ring for i in r)
        return "Heteroaromat / Ar-H neben N" if hetero else "Aromat Ar-H"
    if _carbonyl(a):
        return "Aldehyd CHO" if nh == 1 else None
    if any(b.GetBondTypeAsDouble() == 3 for b in a.GetBonds()):
        return "C≡C-H" if nh == 1 and "C" in syms else None
    if any(b.GetBondTypeAsDouble() == 2 for b in a.GetBonds()):
        return "Alken =C-H" if all(n.GetSymbol() == "C" for n in nbrs) else None
    hetero = [n for n in nbrs if n.GetSymbol() != "C"]
    if len({n.GetSymbol() for n in hetero}) > 1 or any(n.GetSymbol() not in "ON" for n in hetero):
        return None
    if hetero and hetero[0].GetSymbol() == "O":
        o = hetero[0]
        acyl, aryl = _acyl_o(o), any(n.GetIsAromatic() for n in o.GetNeighbors())
        if nh == 3:
            return "O-CH3 (Ester, Ar-OMe)" if acyl or aryl else "O-CH3 (Ether)"
        return "CH2-O-C(=O) (Ester)" if acyl else "CH-O / CH2-O (Alkohol, Ether)"
    if hetero:
        n = hetero[0]
        amine = not n.GetIsAromatic() and not any(_carbonyl(x) or x.GetSymbol() == "S" for x in n.GetNeighbors())
        return "N-CH2 / N-CH3 (Amin)" if amine and nh >= 2 else None
    c = nbrs
    if any(n.GetIsAromatic() for n in c):
        return "Ar-CH3 / Ar-CH2" if nh >= 2 else None
    if any(_carbonyl(n) for n in c):
        return "CH3/CH2 neben C=O" if nh >= 2 else None
    if any(any(b.GetBondTypeAsDouble() == 2 for b in n.GetBonds()) for n in c):
        return "CH3-C=C / CH3 an Acetat" if nh == 3 else None
    return {3: "CH3 aliphatisch", 2: "CH2 aliphatisch / CH3 an CH", 1: "CH aliphatisch"}.get(nh)


def _cyclopropane(a):
    mol = a.GetOwningMol()
    return any(a.GetIdx() in r and len(r) == 3 and all(mol.GetAtomWithIdx(i).GetSymbol() == "C" for i in r)
               for r in mol.GetRingInfo().AtomRings())


def class_c(a):
    if a.GetSymbol() != "C" or a.GetFormalCharge():
        return None
    nh, nbrs = a.GetTotalNumHs(), list(a.GetNeighbors())
    syms = [n.GetSymbol() for n in nbrs]
    bonds = [b.GetBondTypeAsDouble() for b in a.GetBonds()]
    if 3 in bonds:
        return "Nitril C≡N" if "N" in syms else "C≡C" if all(s == "C" for s in syms) else None
    if _carbonyl(a):
        single = [n for n in nbrs if n.GetSymbol() in "ON" and a.GetOwningMol().GetBondBetweenAtoms(
            a.GetIdx(), n.GetIdx()).GetBondTypeAsDouble() == 1]
        if len(single) >= 2:
            return "Carbamat / Harnstoff"
        if len(single) == 1:
            o = single[0]
            return ("Carbonsäure C=O" if o.GetSymbol() == "O" and o.GetTotalNumHs() == 1 else
                    "Ester / Lacton / Amid C=O")
        return "Aldehyd C=O" if nh == 1 else "Keton C=O" if syms.count("C") == 2 else None
    if a.GetIsAromatic():
        sub = [n for n in nbrs if not n.GetIsAromatic() and n.GetSymbol() in "ON"]
        return "Aromat C-O / C-N (ipso)" if sub else "Aromat"
    if 2 in bonds:
        return "Alken C=C" if all(s == "C" for s in syms) else None
    hetero = {s for s in syms if s != "C"}
    if "Si" in hetero:
        return "Si-CH3" if nh == 3 else None
    if hetero == {"O"}:
        return "O-CH3" if nh == 3 and len(nbrs) == 1 else "C-O (Alkohol, Ether, Ester)"
    if hetero == {"N"}:
        return "Cq aliphatisch / N-CH3" if nh == 3 else "N-CH2 / N-CH"
    if hetero:
        return None
    return {3: "CH3 aliphatisch", 2: "CH2 / CH aliphatisch", 1: "CH2 / CH aliphatisch", 0: "Cq aliphatisch / N-CH3"}.get(nh)


# ---------------------------------------------------------------- Schritt 1

def _parse(record):
    """(Molblock, {Spektrum-Name: Text}) eines SD-Eintrags."""
    head, _, rest = record.partition("M  END")
    fields = {m.group(1): m.group(2).strip() for m in re.finditer(r"^> <([^>]+)>\n(.*?)(?=\n\n|\Z)", rest, re.M | re.S)}
    return head.split("\n", 1)[1] if "\n" in head else head, head + "M  END", fields


def _predicted(fields):
    out = set()
    for k in ("Program", "NMRProgram"):
        out |= {m.group(1) for m in re.finditer(r"(\d+):(?=\S)", fields.get(k, ""))}
    return out


def extract(sd, out):
    from rdkit import Chem, RDLogger
    sys.path.insert(0, str(ROOT))
    from peakwerk import chem
    RDLogger.DisableLog("rdApp.*")
    text = gzip.open(sd, "rt", encoding="utf-8", errors="replace").read()
    n_mol = n_rec = 0
    with gzip.open(out, "wt", encoding="utf-8") as fo:
        for rec in text.split("$$$$"):
            if "M  END" not in rec:
                continue
            _, block, fields = _parse(rec)
            key = fields.get("INChI key", "")[:14]
            mol = Chem.MolFromMolBlock(block.lstrip("\n"))
            if mol is None or not key:
                continue
            smi = Chem.MolToSmiles(mol, isomericSmiles=False)
            try:
                pm = chem.parse_smiles(smi)
            except Exception:
                continue
            order = list(mol.GetPropsAsDict(includePrivate=True, includeComputed=True).get("_smilesAtomOutputOrder", []))
            if len(order) != len(pm.atoms):
                continue
            pos = {rd: k for k, rd in enumerate(order)}
            bad = _predicted(fields)
            per = {}
            for name, val in fields.items():
                m = re.fullmatch(r"Spectrum (1H|13C) (\d+)", name)
                if not m or m.group(2) in bad:
                    continue
                for sig in val.split("|"):
                    p = sig.split(";")
                    if len(p) < 3 or not p[2].strip().isdigit():
                        continue
                    i = int(p[2])
                    if i < mol.GetNumAtoms():
                        per.setdefault((m.group(1), i), []).append(float(p[0]))
            n_mol += 1
            for (nuc, i), vals in per.items():
                a, k = mol.GetAtomWithIdx(i), pos[i]
                if nuc == "13C" and a.GetSymbol() != "C":
                    continue
                if nuc == "1H" and not a.GetTotalNumHs():
                    continue
                pa = pm.atoms[k]
                if nuc == "13C":
                    lo, hi = chem._range_c(pm, k)
                    cls = class_c(a)
                elif a.GetSymbol() == "C":
                    lo, hi = chem._range_h(pm, k)
                    cls = class_h(a)
                else:
                    lo, hi = chem._range_xh(pm, k)
                    cls = class_h(a)
                lab = chem._skey(pm, k) + chem._flag(pm, k)
                fein = chem._fkey(pm, k) + chem._flag(pm, k)
                fo.write(json.dumps([key, nuc, round(float(np.median(vals)), 3), cls, lab, lo, hi,
                                     a.GetSymbol() != "C", fein], ensure_ascii=False) + "\n")
                n_rec += 1
    print(n_mol, "Moleküle,", n_rec, "Signale")


# ---------------------------------------------------------------- Schritt 2

def _load(path):
    rows = [json.loads(x) for x in gzip.open(path, "rt", encoding="utf-8")]
    return rows


def _pct(v, lo=5, hi=95):
    a, b = np.percentile(v, [lo, hi])
    return round(float(a), 2), round(float(b), 2)


def fit(zwischen, out, metrik=None):
    rows = _load(zwischen)
    res = {"quelle": "nmrshiftdb2 (gemessene Spektren); klasse: 5-95 %, umgebung: 1H 5-95 %, 13C 2,5-97,5 %; ohne 20 % Teststrukturen",
           "min_n": MIN_N, "min_anteil": MIN_ANTEIL, "klasse": {}, "umgebung": {}}
    metr = {}
    for nuc in ("1H", "13C"):
        sel = [r for r in rows if r[1] == nuc]
        tr = [r for r in sel if not is_test(r[0])]
        te = [r for r in sel if is_test(r[0])]
        # --- A: Gruppe je Signal (ohne Struktur)
        cl = sorted({r[3] for r in tr if r[3]})
        step = 0.05 if nuc == "1H" else 0.5
        lo_x, hi_x = (-1.0, 16.0) if nuc == "1H" else (-20.0, 240.0)
        edges = np.arange(lo_x, hi_x + step, step)
        hist = np.array([np.histogram([r[2] for r in tr if r[3] == c], edges)[0] for c in cl], float)
        sm = np.array([np.convolve(h, np.ones(5) / 5, "same") for h in hist])  # 5 Behälter glätten
        dens = (sm + 0.01) / (sm + 0.01).sum(1, keepdims=True)
        prior = hist.sum(1) / hist.sum()
        res["klasse"][nuc] = {c: {"bereich": _pct([r[2] for r in tr if r[3] == c]), "n": int(hist[i].sum())}
                              for i, c in enumerate(cl)}
        # Wahrscheinlichkeit je Klasse und Behälter, auf 3 Stellen gerundet (so wird sie im Programm gelesen)
        pt = np.array([[float(f"{v:.3g}") for v in row] for row in dens * prior[:, None] * 100])
        res.setdefault("dichte", {})[nuc] = {"von": lo_x, "schritt": step, "klassen": cl, "p": pt.tolist()}
        # Messung auf Teststrukturen
        lt = [r for r in te if r[3] in cl]
        ci = {c: i for i, c in enumerate(cl)}
        sys.path.insert(0, str(ROOT))
        from peakwerk.nmr.literature import GROUPS
        old = GROUPS[nuc]
        top1 = top3 = o1 = o3 = inn = oin = 0
        wn = wo = 0.0
        for r in lt:
            b = min(max(int((r[2] - lo_x) / step), 0), len(edges) - 2)
            col = pt[:, b]
            order = np.argsort(-col)
            share = col[order] / max(col.sum(), 1e-12)
            rank = [cl[j] for j, w in zip(order[:4], share) if w >= MIN_ANTEIL] or [cl[order[0]]]
            top1 += rank[0] == r[3]
            top3 += r[3] in rank[:3]
            x = r[2]
            names = [g for _, g in sorted((abs(x - (a + b_) / 2) / (b_ - a), g) for a, b_, g in old if a <= x <= b_)]
            o1 += bool(names) and names[0] == r[3]
            o3 += r[3] in names[:3]
            nl, nh = res["klasse"][nuc][r[3]]["bereich"]
            inn += nl <= x <= nh
            ol = [(a, b_) for a, b_, g in old if g == r[3]]
            oin += any(a <= x <= b_ for a, b_ in ol)
        for c in cl:
            ol = [(a, b_) for a, b_, g in old if g == c]
            nl, nh = res["klasse"][nuc][c]["bereich"]
            wn += nh - nl
            wo += (ol[0][1] - ol[0][0]) if ol else float("nan")
        n = len(lt)
        metr[nuc] = {"A_signale_test": n, "A_strukturen_test": len({r[0] for r in lt}),
                     "neu_top1": top1 / n, "neu_top3": top3 / n, "alt_top1": o1 / n, "alt_top3": o3 / n,
                     "neu_im_bereich": inn / n, "alt_im_bereich": oin / n,
                     "mittlere_breite_neu": wn / len(cl), "mittlere_breite_alt": wo / len(cl)}
        # --- B: Bereich je Umgebung (Schlüssel wie chem._skey), Ersatz für die Regeln in chem.py
        by = {}
        for r in tr:
            by.setdefault(r[4], []).append(r[2])
        tab = {k: _pct(v, *UMGEBUNG_PCT[nuc]) for k, v in by.items() if len(v) >= MIN_N and "unsicher" not in k and not k.startswith(("O", "N", "S"))}
        res["umgebung"][nuc] = tab
        # Median je Umgebung (für die Simulation, ``simulate.py``): grob wie ``tab``, 1H zusätzlich fein (``chem._fkey``)
        res.setdefault("median", {})[nuc] = {k: round(float(np.median(v)), 2) for k, v in by.items() if k in tab}
        if nuc == "1H":
            fb = {}
            for r in tr:
                fb.setdefault(r[8], []).append(r[2])
            res["median_fein"] = {k: round(float(np.median(v)), 2) for k, v in fb.items()
                                  if len(v) >= MIN_FEIN and "unsicher" not in k and not k.startswith(("O", "N", "S"))}
        tb = [r for r in te if r[4] in tab and not r[7]] if nuc == "1H" else [r for r in te if r[4] in tab]
        allt = [r for r in te if not (nuc == "1H" and r[7])]
        med, fein = res["median"][nuc], res.get("median_fein", {}) if nuc == "1H" else {}
        mid = [(r[5] + r[6]) / 2 for r in allt]
        m1 = [med.get(r[4], (r[5] + r[6]) / 2) for r in allt]
        m2 = [fein.get(r[8], med.get(r[4], (r[5] + r[6]) / 2)) for r in allt]
        ad = lambda p: float(np.mean([abs(x - r[2]) for x, r in zip(p, allt)]))
        metr[nuc].update({"D_mae_bereichsmitte": ad(mid), "D_mae_median": ad(m1), "D_mae_median_fein": ad(m2)})
        nin = sum(tab[r[4]][0] <= r[2] <= tab[r[4]][1] for r in tb)
        oin2 = sum(r[5] <= r[2] <= r[6] for r in tb)
        oall = sum(r[5] <= r[2] <= r[6] for r in allt)
        # Mischung wie im Programm: Tabelle, wo sie Belege hat, sonst die Regel
        mix = [(tab[r[4]] if r[4] in tab and not r[7] else (r[5], r[6])) for r in allt]
        hyb_in = sum(a <= r[2] <= b for (a, b), r in zip(mix, allt)) / len(allt)
        hyb_w = float(np.mean([b - a for a, b in mix]))
        metr[nuc].update({"B_signale_test": len(allt), "B_abgedeckt_durch_tabelle": len(tb) / len(allt),
                          "B_neu_im_bereich": nin / len(tb), "B_alt_im_bereich": oin2 / len(tb),
                          "B_alt_im_bereich_alle": oall / len(allt),
                          "B_mix_im_bereich_alle": hyb_in, "B_mix_breite_alle": hyb_w,
                          "B_alt_breite_alle": float(np.mean([r[6] - r[5] for r in allt])),
                          "B_breite_neu": float(np.mean([tab[r[4]][1] - tab[r[4]][0] for r in tb])),
                          "B_breite_alt": float(np.mean([r[6] - r[5] for r in tb])),
                          "B_umgebungen": len(tab)})
    if Path(out).is_file() and "--neu" not in sys.argv:  # bestehende Felder bleiben (Tests und Regeln von 2.6.0), nur Median kommt dazu
        old = json.loads(Path(out).read_text(encoding="utf-8"))
        res.update({k: old[k] for k in ("quelle", "klasse", "umgebung", "dichte") if k in old})
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    Path(out).write_text(json.dumps(res, ensure_ascii=False, separators=(",", ":")), encoding="utf-8")
    print(json.dumps(metr, indent=1, ensure_ascii=False))
    if metrik:
        Path(metrik).write_text(json.dumps(metr, indent=1, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    cmd, *args = [a for a in sys.argv[1:] if a != "--neu"]
    {"extract": extract, "fit": fit}[cmd](*args)
