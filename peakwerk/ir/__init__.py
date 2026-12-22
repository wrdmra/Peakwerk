"""IR-Modul. Auswertung und Gruppenmodell stammen unverändert aus wrdmra/ir (vendor/, Stand AUSWERTUNG)."""

import importlib.util
from pathlib import Path

_spec = importlib.util.spec_from_file_location("ir_vendor", Path(__file__).parent / "vendor" / "scripts" / "ir.py")
irlib = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(irlib)

# Stand der Kopie in vendor/; steht in gespeicherten Sitzungen, damit neu gerechnete Ergebnisse erkennbar sind.
AUSWERTUNG = "wrdmra/ir c267124"

from . import core, status  # noqa: E402  (core braucht irlib)

core.install()

# Hinweise aus ir.py, die auf die Kommandozeile zielen (None: entfällt)
_HINWEISE = {"--atr verschlechtert": None,
             "Schräge Grundlinie erkannt": "Schräge Grundlinie erkannt und für die Auswertung automatisch korrigiert"}
CO2_HINWEIS = "Luft-CO₂-Bande (um 2350 cm⁻¹) für die Gruppenerkennung überbrückt"


def analyze(path, min_prom=0.05, formula=None, **pre):
    """Wie ``irlib.analyze``; ohne ``baseline=True`` wird eine schräge Grundlinie automatisch korrigiert. Das Modell
    ist auf ATR-Rohdaten trainiert: mit ``atr`` kommen die Gruppen aus der Messung ohne ATR-Korrektur, Peaks und
    Hinweise aus der korrigierten."""
    # shortcut: die Automatik ist in der Oberfläche nicht abschaltbar, Schalter nachrüsten, wenn sie einmal stört
    pre["baseline"] = True if pre.get("baseline") else None
    return _analyze(path, min_prom, formula, **pre)


def analyze_arrays(xs, ys, metadata, min_prom=0.05, formula=None):
    """Wie ``analyze`` für schon geladene Daten mit der Grundlinie des Programms: keine zweite Korrektur."""
    return _analyze(core.Arrays(xs, ys, metadata), min_prom, formula, baseline=False)


def _analyze(path, min_prom, formula, **pre):
    res = irlib.analyze(path, min_prom, formula, **pre)
    if pre.get("atr"):
        res["groups"] = irlib.analyze(path, min_prom, formula, **{**pre, "atr": False})["groups"]
    notes = [next((neu for alt, neu in _HINWEISE.items() if n.startswith(alt)), n) for n in res["notes"]]
    res["notes"] = [n for n in notes if n]
    corrected = pre["baseline"] or any(n.startswith("Schräge Grundlinie") for n in res["notes"])
    xs, ys, _ = irlib.load(path, baseline=bool(corrected))
    bridged = irlib.bridge_co2(xs, ys)
    if bridged is not ys:
        res["notes"].append(CO2_HINWEIS)
    status.apply(res["groups"], xs, bridged)
    return res
