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
