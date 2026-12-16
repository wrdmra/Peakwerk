"""Gruppenmodell fürs Programm verkleinern: Trainings-IDs und Validierungsdaten weglassen.

Aufruf: python tools/ir_modell_export.py <modell-neu.json> peakwerk/ir/data/fg_model.json
Das Modell selbst (Netzgewichte) wird mit tools/fg_experiment.py aus dem Repo wrdmra/ir trainiert.
"""
import json
import sys

KEEP = ("features", "groups", "req", "metrics", "nets", "trained_on")

src, dst = sys.argv[1:3]
with open(src, encoding="utf-8") as f:
    m = json.load(f)
out = {k: m[k] for k in KEEP}
with open(dst, "w", encoding="utf-8") as f:
    json.dump(out, f, ensure_ascii=False, separators=(",", ":"))
print(dst, len(out["groups"]), "Gruppen, trainiert auf", out["trained_on"])
