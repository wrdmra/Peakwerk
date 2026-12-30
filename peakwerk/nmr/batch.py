"""Stapelauswertung: alle 1D-Experimente eines Datenordners automatisch auswerten (Referenz, Multipletts bzw. Peaks,
Experimentalzeile, Restlösungsmittel) und als Tabelle für Excel speichern. Rechenkern ohne Oberfläche.

shortcut: je Experiment die gespeicherte TopSpin-Verarbeitung (pdata/1) bzw. FID mit Autophase, ohne Strukturabgleich
und Bibliothek; für Feinarbeit das Experiment einzeln öffnen.
"""

from __future__ import annotations

import csv
from collections.abc import Callable, Iterator
from pathlib import Path

from . import core, purity

HEADERS = ["Probe", "Exp.", "Kern", "Lösungsmittel", "MHz", "Pulsprogramm", "Titel", "Experimentalzeile",
           "Restlösungsmittel", "Hinweis"]


def _row(path: Path) -> list[str]:
    s = core.load(path)
    base = [path.parent.name, path.name, s.nucleus, s.solvent or "", f"{s.mhz:.0f}", s.pulprog, s.title.splitlines()[0] if s.title else ""]
    if s.pulprog.lower().startswith(("dept", "apt", "jmod")):
        return base + ["", "", "DEPT/APT übersprungen"]
    core.reference_to_solvent(s)
    if s.nucleus == "1H":
        mults = core.auto_analyse(s)
        line = core.report(s, mults) if mults else ""
        res = [r for r in purity.quantify(s, mults) if not r.doubtful]
        rest = ", ".join(f"{r.name} {r.mol_pct:.1f} mol-%" for r in res)
        hints = [core.nh_hint(mults or []), core.quant_hint(s)]
    else:
        line = core.peak_report(s, core.drop_solvent(s, core.pick_peaks(s, snr=8, min_rel=0.02)))
        rest = ""
        hints = [core.quant_hint(s)]
    return base + [line, rest, " · ".join(h for h in hints if h)]


def evaluate(folder: Path, progress: Callable[[int, int], bool] | None = None) -> Iterator[list[str]]:
    """Je 1D-Experiment eine Zeile (HEADERS). ``progress(i, n)`` gibt False zurück, um abzubrechen.
    Fehler eines Experiments stehen in der Spalte „Hinweis“, die übrigen laufen weiter."""
    exps = [p for p in core.experiments(Path(folder)) if not core.is_2d(p)]
    for i, p in enumerate(exps):
        if progress and progress(i, len(exps)) is False:
            return
        try:
            yield _row(p)
        except Exception as e:  # defekte/unvollständige Experimente sollen den Stapel nicht abbrechen
            yield [p.parent.name, p.name] + [""] * (len(HEADERS) - 3) + [f"Fehler: {e}"]


def write_csv(rows: list[list[str]], path: Path) -> None:
    """Semikolon und BOM: öffnet sich in deutschem Excel per Doppelklick richtig."""
    with open(path, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f, delimiter=";")
        w.writerow(HEADERS)
        w.writerows(rows)
