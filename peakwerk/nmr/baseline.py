"""Vergleichsbasis der ¹H-Auswertung (Roadmap 1.11.0): Normierung, Integrale, H-Zahlen und Fragmentvorschläge
eines Datensatzes festhalten und zwei Stände vergleichen. Abweichungen der Integrale, fehlende und zusätzliche
Fragmente werden getrennt berichtet.

    python -m peakwerk.nmr.baseline ORDNER ... > basis.json
    python -m peakwerk.nmr.baseline --vergleich basis.json ORDNER ...
"""
import json
import sys
from pathlib import Path

from . import core
from .fragments import find_fragments

SHIFT_TOL = 0.03  # ppm; gleiches Signal in beiden Ständen
NH_TOL = 0.1      # H; kleinere Änderungen der H-Zahl gelten als gleich


def snapshot(path: Path) -> dict:
    s = core.load(Path(path))
    core.reference_to_solvent(s)
    mults = core.auto_analyse(s)
    unit = mults[0].integral / mults[0].nh if mults and mults[0].nh else None
    return {"name": Path(path).name, "mhz": round(s.mhz, 2), "solvent": s.solvent, "unit": unit,
            "signals": [{"center": round(m.center, 4), "lo": round(m.lo, 4), "hi": round(m.hi, 4), "kind": m.kind,
                         "integral": m.integral, "nh": m.nh} for m in mults],
            "fragments": sorted(f.name for f in find_fragments(mults, s))}


def compare(old: dict, new: dict, expected: set[str] | None = None) -> dict:
    """Signale nach Verschiebung zuordnen. ``expected``: Sollfragmente; ohne sie gilt der alte Stand als Soll."""
    rest = list(new["signals"])
    integrals, lost = [], []
    for a in old["signals"]:
        b = min(rest, key=lambda b: abs(b["center"] - a["center"]), default=None)
        if b is None or abs(b["center"] - a["center"]) > SHIFT_TOL:
            lost.append(a["center"])
            continue
        rest.remove(b)
        if abs((b["nh"] or 0) - (a["nh"] or 0)) > NH_TOL or b["kind"] != a["kind"]:
            integrals.append((a["center"], a["kind"], a["nh"], b["kind"], b["nh"]))
    want = set(old["fragments"]) if expected is None else set(expected)
    found = set(new["fragments"])
    return {"integrals": integrals, "only_old": lost, "only_new": [b["center"] for b in rest],
            "missing": sorted(want - found), "wrong": sorted(found - want)}


def text(name: str, d: dict) -> str:
    lines = [f"{name}:"]
    lines += [f"  Integral {c:.2f} ppm: {k0} {n0} H → {k1} {n1} H" for c, k0, n0, k1, n1 in d["integrals"]]
    lines += [f"  Signal nur vorher: {c:.2f} ppm" for c in d["only_old"]]
    lines += [f"  Signal nur nachher: {c:.2f} ppm" for c in d["only_new"]]
    lines += [f"  Fragment fehlt: {f}" for f in d["missing"]]
    lines += [f"  Fragment falsch/zusätzlich: {f}" for f in d["wrong"]]
    return "\n".join(lines if len(lines) > 1 else [f"{name}: unverändert"])


def main(argv: list[str]) -> int:
    if argv[:1] == ["--vergleich"]:
        old = {s["name"]: s for s in json.loads(Path(argv[1]).read_text(encoding="utf-8"))}
        for folder in argv[2:]:
            new = snapshot(Path(folder))
            print(text(new["name"], compare(old[new["name"]], new)) if new["name"] in old
                  else f"{new['name']}: nicht in der Basis")
        return 0
    json.dump([snapshot(Path(p)) for p in argv], sys.stdout, ensure_ascii=False, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
