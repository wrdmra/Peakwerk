"""M3-Validierung: Joback-/Stein-Brown-Vorhersagen gegen Messwerte.

Aufruf: .venv/Scripts/python tools/m3_validierung.py stoffe.csv
CSV (UTF-8): name,cid,smiles,tm_c,tb_c[,weitere Spalten]; leere tm_c/tb_c = kein Messwert.
Ausgabe: je Eigenschaft MAE, Median-Fehler, Anteil |Fehler| < 25 K, Fehlerverteilung und die Trefferquote des
Aggregatzustands (nur Stoffe, deren Zustand aus den Messwerten eindeutig ist). Schreibt nichts."""

from __future__ import annotations

import csv
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from peakwerk.mol import core, predict  # noqa: E402

BINS = [(0, 10), (10, 25), (25, 50), (50, 100), (100, float("inf"))]


def _num(text) -> float | None:
    try:
        return float(str(text).strip().replace(",", "."))
    except ValueError:
        return None


def _report(label: str, errors: list[float]) -> None:
    if not errors:
        print(f"{label}: keine Daten")
        return
    ab = [abs(e) for e in errors]
    print(f"{label} (n={len(errors)}): MAE {statistics.mean(ab):.1f} K, Median |Fehler| {statistics.median(ab):.1f} K, "
          f"mittlerer Fehler {statistics.mean(errors):+.1f} K, |Fehler| < 25 K: {100 * sum(a < 25 for a in ab) / len(ab):.0f} %")
    print("    Verteilung |Fehler|: " + ", ".join(
        f"{lo}–{hi if hi != float('inf') else '∞'} K: {sum(lo <= a < hi for a in ab)}" for lo, hi in BINS))


def run(path: Path) -> dict:
    tb_j, tb_s, tm_j = [], [], []
    treffer = falsch = unsicher = 0
    uebersprungen: list[str] = []
    falsche: list[str] = []
    with open(path, newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        name = r.get("name") or r.get("smiles", "?")
        try:
            p = predict.predict(core.parse_local(r["smiles"], "smiles"))
        except (ValueError, KeyError) as e:
            uebersprungen.append(f"{name}: {e}")
            continue
        if not p.ok:
            uebersprungen.append(f"{name}: " + "; ".join(p.reasons))
            continue
        tm, tb = _num(r.get("tm_c")), _num(r.get("tb_c"))
        if tb is not None and p.tb_joback is not None:
            tb_j.append(p.tb_joback - 273.15 - tb)
            tb_s.append(p.tb_stein_brown - 273.15 - tb)
        if tm is not None and p.tm is not None:
            tm_j.append(p.tm - 273.15 - tm)
        echt = predict.state(tm, tb)
        if echt != "unsicher":
            if p.zustand == echt:
                treffer += 1
            elif p.zustand == "unsicher":
                unsicher += 1
            else:
                falsch += 1
                falsche.append(f"{name}: gemessen {echt}, vorhergesagt {p.zustand}")
    print(f"{len(rows)} Stoffe, davon {len(uebersprungen)} außerhalb des Gültigkeitsbereichs/unlesbar")
    _report("Tb Joback", tb_j)
    _report("Tb Stein-Brown", tb_s)
    _report("Tm Joback", tm_j)
    n = treffer + falsch + unsicher
    if n:
        print(f"Aggregatzustand (n={n} eindeutige Fälle): richtig {treffer} ({100 * treffer / n:.0f} %), "
              f"falsch {falsch}, „unsicher“ {unsicher}")
    for s in falsche:
        print("  falsch:", s)
    for s in uebersprungen:
        print("  übersprungen:", s)
    return {"tb_joback": tb_j, "tb_stein_brown": tb_s, "tm": tm_j, "richtig": treffer, "falsch": falsch, "unsicher": unsicher}


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    run(Path(sys.argv[1]))
