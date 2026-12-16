"""Gruppenmodell-Vergleich auf ATR-Messungen mit dem Peakwerk-IR-Kern (vendor/ir.py).

Aufruf: python tools/ir_gruppen_vergleich.py <atr-praxistest.json> <openir-Ordner> <neues-modell.json> [alt-modell.json]
Die JSON-Datei liefert Prüfstrukturen (ids), Gruppennamen und die Wahrheit (truth) aus ir-daten-neu; die Prüfstrukturen
liegen nach Struktur getrennt vom Training des neuen Modells. Gemessen wird p >= 0,5 mit Makro-/Mikro-F1.
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from peakwerk.ir import irlib  # noqa: E402


def _probs(args):
    path, model, atr, names = args
    irlib.FG_MODEL = model
    p = {g["group"]: g["p"] for g in irlib.analyze(path, atr=atr)["groups"]}
    return [p.get(n, 0.0) for n in names]


def f1(truth, prob, names):
    pred = prob >= 0.5
    tp, n, m = (truth & pred).sum(0), truth.sum(0), pred.sum(0)
    f = 2 * tp / np.maximum(n + m, 1)
    return float(f[n > 0].mean()), float(2 * tp.sum() / (n.sum() + m.sum())), dict(zip(names, f.round(3)))


def main(js, openir, neu, alt=None):
    d = json.loads(Path(js).read_text(encoding="utf-8"))
    names, truth = d["groups"], np.array(d["truth"], dtype=bool)
    alt = alt or str(Path(__file__).resolve().parents[1] / "peakwerk/ir/vendor/data/fg_model.json")
    files = [str(next(Path(openir).glob(f"chemotion*/pairs/{i}.jdx"))) for i in d["ids"]]
    runs = {"alt + ATR-Korrektur": (alt, True), "alt roh": (alt, False),
            "neu + ATR-Korrektur": (neu, True), "neu roh": (neu, False)}
    with ProcessPoolExecutor(4) as pool:
        for k, (model, atr) in runs.items():
            prob = np.array(list(pool.map(_probs, [(f, model, atr, names) for f in files], chunksize=8)))
            ma, mi, per = f1(truth, prob, names)
            print(f"{k}: n={len(files)} Makro-F1 {ma:.3f} Mikro-F1 {mi:.3f}")
            if k == "neu roh":
                print({g: v for g, v in per.items() if v})


if __name__ == "__main__":
    main(*sys.argv[1:5])
