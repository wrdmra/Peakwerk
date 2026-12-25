"""Trainiert den ¹H-Kopf ``peakwerk/nmr/data/h1net.npz`` (nur numpy; RDKit zum Lesen, scipy für die Streuung).

Aufruf:
    python tools/build_h1net.py nmrshiftdb2withsignals.sd.gz bmrb_metabolomics.sd [--out datei.npz]
Variante, Epochen, Größe, Mischung und Streuung werden auf der Validierung gewählt; Test und BMRB-Satz werden danach
einmal ausgewertet. Aufteilung nach InChIKey-Block: sha256("z2b"+Block) mod 10: 0,1 Test, 2 Validierung, sonst Training.
"""
from __future__ import annotations

import argparse
import hashlib
import statistics as st
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
from rdkit import Chem  # noqa: E402

import build_hose1h as B  # noqa: E402
from peakwerk import chem  # noqa: E402
from peakwerk.nmr import bereiche, h1net, hose  # noqa: E402

SIZES, EPOCHS, SEEDS, MIXES = ((128, 64), (256, 128)), (20, 40, 60), (1, 3), (0.25, 0.5, 0.75, 1.0)
T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:5.0f}s]", *a, flush=True)


def block(rd) -> str:
    return Chem.MolToInchiKey(rd)[:14] or Chem.MolToSmiles(rd)


def key(rd, fields) -> str:
    return fields.get("INChI key", "")[:14] or block(rd)


def part(k: str) -> str:
    n = int(hashlib.sha256(("z2b" + k).encode()).hexdigest(), 16) % 10
    return "test" if n < 2 else "val" if n == 2 else "train"


def table_rows(mol) -> dict[int, dict]:
    """Heutige Vorhersage je C mit H (wie ``simulate.prepare``: ohne Tabellenwert Gruppenmedian/Bereichsmitte)."""
    mol.classes = chem._classes(mol.atoms)
    rows = {p["atom"]: p for p in hose.predict_h(mol)}
    missing = [i for i, p in rows.items() if p["shift"] is None]
    if missing:
        fallback = B.baseline(mol)
        for i in missing:
            rows[i] = rows[i] | {"shift": fallback.get(i, 3.0), "sphere": -1}
    return rows


def kind(mol, i) -> str:
    a = mol.atoms[i]
    orders = [o for _, o in a.nbrs]
    return "aromatisch" if a.arom or 1.5 in orders else "sp2/sp" if 2 in orders or 3 in orders else "sp3"


def collect(recs, table) -> dict:
    """Arrays je C mit H: Netzzustand, Messwert, heutige Vorhersage (mit ``table``), Molekülnummer, Art."""
    hose.table_h = lambda: table
    h, y, rows, mols, kinds, metal, fail = [], [], [], [], [], [], 0
    for n, (mol, sig, *_) in enumerate(recs):
        try:
            hidden = h1net.trunk(mol)
        except (ValueError, RuntimeError, KeyError):
            fail += 1
            continue
        pred = table_rows(mol)
        for i, v in sig.items():
            if i not in pred:
                continue
            h.append(hidden[i])
            y.append(st.median(v))
            rows.append({k: pred[i][k] for k in ("shift", "sphere")})
            mols.append(n)
            kinds.append(kind(mol, i))
            metal.append(chem.am_metall(mol, i))
    log(len(recs), "Moleküle,", len(y), "C,", fail, "nicht lesbar")
    return {"h": np.array(h, np.float32), "y": np.array(y, np.float32), "rows": rows,
            "t": np.array([r["shift"] for r in rows], np.float32), "mol": np.array(mols), "kind": np.array(kinds),
            "metal": np.array(metal, bool)}


def train(x, y, size, epochs, seed) -> list[np.ndarray]:
    """AdamW, Kosinus, Huber (0,1 ppm)."""
    rng = np.random.default_rng(seed)
    dims = (x.shape[1], *size, 1)
    p = [q for a, b in zip(dims, dims[1:]) for q in
         ((rng.standard_normal((a, b)) / np.sqrt(a)).astype(np.float32), np.zeros(b, np.float32))]
    p[-1][:] = np.median(y)
    m, v, t = [np.zeros_like(q) for q in p], [np.zeros_like(q) for q in p], 0
    for ep in range(epochs):
        lr = 1e-3 * (1 + np.cos(np.pi * ep / epochs)) / 2 + 1e-5
        idx = rng.permutation(len(y))
        for s in range(0, len(idx), 256):
            j = idx[s:s + 256]
            xj = x[j]
            a = xj @ p[0] + p[1]
            za = np.maximum(a, 0)
            b = za @ p[2] + p[3]
            zb = np.maximum(b, 0)
            g = np.clip(((zb @ p[4] + p[5])[:, 0] - y[j]) / 0.1, -1, 1).astype(np.float32)[:, None] / len(j)
            gb = (g @ p[4].T) * (b > 0)
            ga = (gb @ p[2].T) * (a > 0)
            grads = [xj.T @ ga, ga.sum(0), za.T @ gb, gb.sum(0), zb.T @ g, g.sum(0)]
            t += 1
            c1, c2 = 1 - .9 ** t, 1 - .999 ** t
            for k, gr in enumerate(grads):
                m[k] += .1 * (gr - m[k])
                v[k] += .001 * (gr * gr - v[k])
                step = (m[k] / c1) / (np.sqrt(v[k] / c2) + 1e-8)
                if k % 2 == 0:
                    step += 0.01 * p[k]  # Gewichtsabfall
                p[k] -= np.float32(lr) * step
    return p


def inputs(d, mu, std, residual) -> np.ndarray:
    x = (d["h"] - mu) / std
    return np.hstack([x, h1net.table_features(d["rows"])]) if residual else x


def half(seed):
    """Wie gespeichert (float16), damit geprüft wird, was ausgeliefert wird."""
    return [q.astype(np.float16).astype(np.float32) for q in seed]


def fit_sigma(d, head, spread, err) -> np.ndarray:
    """Nichtnegative Koeffizienten: 68-%-Quantil von |Fehler| (Pinball, geglättet)."""
    from scipy.optimize import minimize

    floor = np.array([hose.H_FLOOR[r["sphere"]] for r in d["rows"]])
    a = np.stack([np.ones_like(floor), np.abs(head - d["t"]), spread, floor], 1).astype(float)

    def loss(c):
        r = np.abs(err) - a @ c
        s = np.sqrt(r * r + 1e-4)
        return np.mean((s + 0.36 * r) / 2), -a.T @ ((r / s + 0.36) / 2) / len(r)  # 0,68 − 0,32 = 0,36

    return minimize(loss, np.array([0.05, 0.3, 0.3, 0.3]), jac=True, bounds=[(0, None)] * 4, method="L-BFGS-B").x


def metrics(e) -> str:
    return f"n {len(e):6d}  MAE {e.mean():.3f}  Median {np.median(e):.3f}  >0,5 {100 * (e > 0.5).mean():5.1f} %"


def bootstrap(new, old, mol, n=10000):
    """95-%-Intervalle der Differenz neu − heute (MAE in ppm, Anteil > 0,5 ppm in %-Punkten), Moleküle gezogen."""
    ids, inv = np.unique(mol, return_inverse=True)
    count = np.bincount(inv).astype(float)
    diff = [np.bincount(inv, new - old), np.bincount(inv, 100 * ((new > 0.5) * 1.0 - (old > 0.5)))]
    rng = np.random.default_rng(0)
    out = np.empty((n, 2))
    for k in range(n):
        j = rng.integers(0, len(ids), len(ids))
        out[k] = [dd[j].sum() / count[j].sum() for dd in diff]
    return [(dd.sum() / count.sum(), *np.percentile(out[:, c], [2.5, 97.5])) for c, dd in enumerate(diff)]


def report(name, d, m) -> None:
    pred, sd = h1net.combine(m, d["h"], d["rows"])
    pred = np.where(d["metal"], d["t"], pred)  # am Metall bleibt die Tabelle (wie im Programm)
    new, old = np.abs(pred - d["y"]), np.abs(d["t"] - d["y"])
    log(f"=== {name}: {len(np.unique(d['mol']))} Moleküle")
    spheres = np.array([r["sphere"] for r in d["rows"]])
    groups = ([("alle", np.ones(len(new), bool))] + [(f"Schale {s}", spheres == s) for s in h1net.SPHERES]
              + [(k, d["kind"] == k) for k in ("sp3", "sp2/sp", "aromatisch")])
    for g, mask in groups:
        if mask.any():
            print(f"  {g:11s} heute {metrics(old[mask])}\n  {'':11s} neu   {metrics(new[mask])}"
                  f"  Deckung ±sd {100 * (new[mask] <= sd[mask]).mean():.1f} %  sd-Median {np.median(sd[mask]):.3f}")
    table_sd = np.array([hose.H_FLOOR[s] for s in spheres])
    print(f"  (Deckung heute mit Mindeststreuung je Schale: {100 * (old <= table_sd).mean():.1f} %)")
    for what, (d0, lo, hi) in zip(("MAE (ppm)", "Anteil >0,5 (%-Punkte)"), bootstrap(new, old, d["mol"])):
        print(f"  Differenz neu − heute {what}: {d0:+.4f}  95 % [{lo:+.4f}; {hi:+.4f}]")


def plausible(rec) -> bool:
    """Vorab festgelegte Regel gegen offensichtliche Datenbankfehler (ganzer Eintrag)."""
    mol, sig, *_ = rec
    for i, values in sig.items():
        v, k = st.median(values), kind(mol, i)
        if not -1 <= v <= 12 or (k == "aromatisch" and v < 4.5) or (k == "sp3" and v > 7.5):
            return False
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("sdf")
    ap.add_argument("bmrb")
    ap.add_argument("--out", default=str(h1net.DATA))
    args = ap.parse_args()

    recs = list(B.records(args.sdf, key))
    split = {p: [r for r in recs if part(r[2]) == p] for p in ("train", "val", "test")}
    log({p: len(v) for p, v in split.items()})

    # Tabelle für das Training fremdbestimmt (5 Teile), für die Validierung nur aus dem Training
    tr = split["train"]
    folds = [int(hashlib.sha256(("fold" + r[2]).encode()).hexdigest(), 16) % 5 for r in tr]
    parts = [collect([r for r, f in zip(tr, folds) if f == k], B.build([r for r, f in zip(tr, folds) if f != k], 1))
             for k in range(5)]
    offset = np.cumsum([0] + [p["mol"].max() + 1 for p in parts[:-1]])
    dtr = {k: np.concatenate([p[k] for p in parts]) for k in ("h", "y", "t", "kind", "metal")}
    dtr["mol"] = np.concatenate([p["mol"] + o for p, o in zip(parts, offset)])
    dtr["rows"] = [r for p in parts for r in p["rows"]]
    val = collect(split["val"], B.build(tr, 1))

    mu, std = dtr["h"].mean(0), dtr["h"].std(0) + 1e-6
    best = (9.0,)
    for residual in (False, True):
        x, xv = inputs(dtr, mu, std, residual), inputs(val, mu, std, residual)
        y = dtr["y"] - dtr["t"] if residual else dtr["y"]
        for size in SIZES:
            for epochs in EPOCHS:
                seeds = [half(train(x, y, size, epochs, s)) for s in range(max(SEEDS))]
                outs = np.stack([h1net.forward(xv, s) for s in seeds]) + (val["t"] if residual else 0)
                for n in SEEDS:
                    head = outs[:n].mean(0)
                    for mix in MIXES:
                        mae = np.abs(mix * head + (1 - mix) * val["t"] - val["y"]).mean()
                        if mae < best[0]:
                            best = (mae, residual, size, epochs, n, mix, seeds[:n], head, outs[:n].std(0))
                    log(f"Art {'B' if residual else 'A'} {size} {epochs} Epochen, {n} Keim(e): "
                        + "  ".join(f"w={mix}: {np.abs(mix * head + (1 - mix) * val['t'] - val['y']).mean():.4f}"
                                    for mix in MIXES))
    mae, residual, size, epochs, n, mix, seeds, head, spread = best
    log(f"Gewählt: Art {'B' if residual else 'A'}, {size}, {epochs} Epochen, {n} Keim(e), w={mix}, Val-MAE {mae:.4f}")
    sigma = fit_sigma(val, head, spread, mix * head + (1 - mix) * val["t"] - val["y"])
    log("Streuung: Koeffizienten [1, |Kopf−Tabelle|, Keimspanne, Mindestwert Schale]", np.round(sigma, 4))

    np.savez_compressed(args.out, seeds=n, residual=residual, mix=mix, sigma=sigma.astype(np.float32),
                        mu=mu.astype(np.float16), std=std.astype(np.float16),
                        **{f"s{i}.{k}": q.astype(np.float16) for i, s in enumerate(seeds) for k, q in enumerate(s)})
    log(args.out, Path(args.out).stat().st_size // 1024, "kB")
    h1net.DATA = Path(args.out)
    h1net.model.cache_clear()
    m = h1net.model()
    report("Validierung", val, m)

    # Test: einmal, Vergleichstabelle aus Training + Validierung
    report("Innerer Test", collect(split["test"], B.build(tr + split["val"], 1)), m)

    # Äußerer Satz mit der ausgelieferten Tabelle
    known = set()
    for rd in Chem.ForwardSDMolSupplier(__import__("gzip").open(args.sdf)):
        if rd is not None:
            known.add(block(rd))
            if rd.HasProp("INChI key"):
                known.add(rd.GetProp("INChI key")[:14])
    ext = list(B.records(args.bmrb, lambda rd, fields: block(rd)))
    fresh = list({r[2]: r for r in ext if r[2] not in known}.values())
    good = [r for r in fresh if plausible(r)]
    log(f"BMRB: {len(ext)} lesbar, {len(fresh)} nicht in NMRShiftDB2, {len(good)} nach Fehlerregel")
    shipped = hose._load(hose.DATA_H)
    report("Äußerer Satz BMRB (mit Fehlerregel)", collect(good, shipped), m)
    report("Äußerer Satz BMRB ohne Fehlerregel", collect(fresh, shipped), m)


if __name__ == "__main__":
    main()
