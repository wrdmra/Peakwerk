"""IR-Modul. Die Auswertung stammt unverändert aus wrdmra/ir (vendor/scripts/ir.py)."""

import importlib.util
import os
from pathlib import Path

_spec = importlib.util.spec_from_file_location("ir_vendor", Path(__file__).parent / "vendor" / "scripts" / "ir.py")
irlib = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(irlib)

# Eigenes Gruppenmodell (trainiert auf Transmission und ATR, siehe data/QUELLEN.md). Fehlt die Datei oder setzt
# IR_FG_MODEL ein anderes Modell, bleibt das Modell aus vendor/data gültig.
FG_MODEL = Path(__file__).parent / "data" / "fg_model.json"
EIGENES_MODELL = FG_MODEL.is_file() and not os.environ.get("IR_FG_MODEL")
if EIGENES_MODELL:
    irlib.FG_MODEL = str(FG_MODEL)

from . import core  # noqa: E402  (braucht irlib)

core.install()


def analyze(path, min_prom=0.05, formula=None, **pre):
    """Wie ``irlib.analyze``. Das eigene Modell kennt ATR-Rohspektren: Gruppen kommen dann aus der Messung ohne
    ATR-Korrektur, Peaks und Hinweise aus der korrigierten."""
    res = irlib.analyze(path, min_prom, formula, **pre)
    if EIGENES_MODELL and pre.get("atr"):
        roh = irlib.analyze(path, min_prom, formula, **{**pre, "atr": False})
        res["groups"] = roh["groups"]
    return res

def analyze_arrays(xs, ys, metadata, min_prom=0.05, formula=None):
    """IR-Analyse auf bereits korrigierten Absorbanzdaten mit den Vendor-Rechenfunktionen."""
    xs, ys = list(xs), list(ys)
    f = irlib.formula(formula) if formula else None
    gas = irlib.is_gas(metadata["STATE"])
    pk = irlib.assign(irlib.peaks(xs,ys,min_prom),irlib._bands(),f,gas,
                      irlib.peaks(xs,ys,min(min_prom,.02)))
    groups = irlib.fg_predict(xs,ys,gas,None,f)
    irlib.rerank(pk,groups)
    irlib.label_evidence(groups,pk)
    probabilities = {g["group"]:g["p"] for g in groups}
    absent = [a for a in irlib.absence(pk,xs) if not (
        "O-H/N-H" in a and probabilities.get("O-H oder N-H",0)>=.5 or
        "C=O" in a and probabilities.get("Aldehyd/Keton/Ester/Säure (C=O)",0)>=.5)]
    result = {"title":metadata["TITLE"],"state":metadata["STATE"],
              "range_cm-1":[round(xs[0]),round(xs[-1])],"groups":groups,"peaks":pk,
              "absent":absent,"notes":irlib.notes(metadata["STATE"],f,groups)}
    if formula:
        result.update(formula=formula,DBE=irlib.dbe(formula))
    return result
