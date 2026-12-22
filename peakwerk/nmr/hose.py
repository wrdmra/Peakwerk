"""¹³C-Verschiebungsvorhersage aus Umgebungscodes (HOSE-artig, ohne RDKit).

Je Kohlenstoff entsteht ein Schlüssel aus dem Atom selbst und den Schalen 1…4 (Graphabstand). Jedes Atom erscheint als
Element + Zustand (``3`` = nur Einfachbindungen, ``2`` = Doppel-/aromatische Bindung, ``1`` = Dreifachbindung); beim
Zentrum und in Schale 1 kommt die H-Zahl dazu. Die Tabelle ``data/hose13c.json.gz`` (gemessene Werte aus NMRShiftDB2,
gebaut mit ``tools/build_hose.py``) bildet jeden Schlüssel auf Median, Streuung und Zahl der Beobachtungen ab.
Vorhersage ¹³C: größte Schale mit mindestens ``MIN_N`` Beobachtungen. ¹H (``predict_h``): Inkrementregel als Vorwert,
dann Schale 1…4 nach n und Streuung dagegen abgewogen; Schale 0 (nur das Atom selbst) wird nie verwendet.
"""

from __future__ import annotations

import gzip
import json
from functools import lru_cache
from pathlib import Path

from ..chem import Mol
from . import increments

DATA = Path(__file__).parent / "data" / "hose13c.json.gz"
DATA_H = Path(__file__).parent / "data" / "hose1h.json.gz"
MAX_SPHERE = 4
MIN_N = 2  # ¹³C; die ¹H-Tabelle behält auch Einzelwerte (kleine Moleküle kommen nur einmal vor)
# ¹H-Abwägung, per Kreuzvalidierung an ganzen Molekülen gewählt (docs/VALIDIERUNG.md): Gewicht n/(n + (s² + a)/b),
# n = Zahl der Moleküle. Ausreißerschutz: bei n = 2 der Wert zwischen beiden, der dem Vorwert am nächsten liegt; ein
# Einzelwert zieht höchstens um H_CLIP × Streuung der letzten Schale mit n ≥ 3
H_A, H_B = 0.02, 0.1
H_CLIP = 1.5
H_FLOOR = {-1: 0.5, 1: 0.8, 2: 0.45, 3: 0.27, 4: 0.15}  # ppm, 68-%-Fehler derselben Kreuzvalidierung je größter Schale

# shortcut: Schlüssel ohne Stereochemie, Ladung und Ringgröße; Lösungsmittel/Temperatur der Messwerte gemischt (meist CDCl3), bei Bedarf nachrüsten


def _state(mol: Mol, i: int) -> str:
    orders = [o for _, o in mol.atoms[i].nbrs]
    if mol.atoms[i].arom or any(o in (1.5, 2) for o in orders):
        return "2"
    return "1" if any(o == 3 for o in orders) else "3"


def _token(mol: Mol, i: int, with_h: bool) -> str:
    a = mol.atoms[i]
    return f"{a.el}{_state(mol, i)}" + (f"H{a.h + a.d}" if with_h else "")


def keys(mol: Mol, i: int, max_sphere: int = MAX_SPHERE) -> list[str]:
    """Schlüssel für Schale 0…``max_sphere`` (je Eintrag die Schalen bis dahin, ``|``-getrennt)."""
    seen = {i}
    shell = [i]
    parts = [_token(mol, i, True)]
    out = [parts[0]]
    for k in range(1, max_sphere + 1):
        nxt = sorted({j for a in shell for j, _ in mol.atoms[a].nbrs} - seen)
        seen.update(nxt)
        parts.append(",".join(sorted(_token(mol, j, k == 1) for j in nxt)))
        out.append("|".join(parts))
        shell = nxt
    return out


def _load(path: Path) -> dict[str, list]:
    try:
        with gzip.open(path, "rt", encoding="utf-8") as f:
            return json.load(f)["table"]
    except OSError:
        return {}


@lru_cache(maxsize=1)
def table() -> dict[str, list]:
    """Schlüssel → [Median, Streuung, n]; leer, wenn die Datei fehlt."""
    return _load(DATA)


@lru_cache(maxsize=1)
def table_h() -> dict[str, list]:
    """Wie ``table`` für ¹H: Verschiebung der H am Kohlenstoff (``data/hose1h.json.gz``, ``tools/build_hose1h.py``)."""
    return _load(DATA_H)


def predict(mol: Mol) -> list[dict]:
    """Je Kohlenstoff ``{"atom", "shift", "sd", "n", "sphere"}``; ``shift`` ist ``None`` ohne Treffer."""
    tab, res = table(), []
    for i, a in enumerate(mol.atoms):
        if a.el != "C":
            continue
        hit = None
        for sphere, key in reversed(list(enumerate(keys(mol, i)))):
            row = tab.get(key)
            if row and row[2] >= MIN_N:
                hit = (row, sphere)
                break
        res.append({"atom": i, "shift": hit[0][0] if hit else None, "sd": hit[0][1] if hit else None,
                    "n": hit[0][2] if hit else 0, "sphere": hit[1] if hit else -1})
    return res


def predict_h(mol: Mol) -> list[dict]:
    """Wie ``predict`` für die H-Verschiebung je Kohlenstoff mit H (ein Wert je Kohlenstoff, Mittel seiner H), dazu
    ``source`` ("Schalentabelle", "Inkrementregel" oder ``None`` ohne Treffer). ``sd``: Streuung, mindestens ``H_FLOOR``."""
    tab, res = table_h(), []
    for i, a in enumerate(mol.atoms):
        if a.el != "C" or not a.h + a.d:
            continue
        est = increments.estimate(mol, i)
        source = None if est is None else "Inkrementregel"
        sphere, n, spread, parent, seen = -1, 0, 0.0, None, None
        for s, key in enumerate(keys(mol, i)[1:], 1):
            row = tab.get(key)
            if row and row != seen:  # gleiche Zeile wie die Schale davor: dieselben Beobachtungen, nicht zweimal zählen
                med, spread, n = seen = row
                if est is None:
                    est = med
                elif n == 2:  # med ± spread sind die beiden Beobachtungen
                    est = min(max(est, med - spread), med + spread)
                else:
                    d = med - est
                    if n == 1 and parent is not None:
                        lim = H_CLIP * max(parent, 0.15)
                        d = max(-lim, min(lim, d))
                    est += n / (n + (spread ** 2 + H_A) / H_B) * d
                if n >= 3:
                    parent = spread
                sphere, source = s, "Schalentabelle"
        sd = None if est is None else max(spread, H_FLOOR[sphere])
        res.append({"atom": i, "shift": est, "sd": sd, "n": n, "sphere": sphere, "source": source})
    return res
