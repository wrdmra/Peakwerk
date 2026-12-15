"""Eigene IR-Bibliothek: Spektren als Vergleichsraster in einer JSON-Datei, Suche per Korrelation."""

from __future__ import annotations

import json
from pathlib import Path

from .. import fileio
from . import irlib, measurement


def load_library(path: Path) -> list[dict]:
    return json.loads(Path(path).read_text(encoding="utf-8")) if Path(path).exists() else []


def add_spectrum(path: Path, name: str, xs, ys, smiles: str = "", mode: str = "") -> None:
    """Spektrum (aufsteigende Wellenzahlen) aufs Raster bringen und unter `name` ablegen; gleicher Name ersetzt.
    ``mode``: Messart (``measurement.MODES``), leer = unbekannt."""
    lib = [e for e in load_library(path) if e["name"] != name]
    lib.append({"name": name, "smiles": smiles, "mode": mode, "grid": irlib.to_grid(list(xs), list(ys))})
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    fileio.write_text(path, json.dumps(lib, ensure_ascii=False))


def search(path: Path, xs, ys, top: int = 10, mode: str = "") -> list[dict]:
    """Rangliste nach Pearson-Korrelation (`irlib.similarity`), getrennt nach Phase: erst gleiche Phase,
    dann unbekannte, zuletzt andere Phase (``comparable`` True/None/False). Einträge bis 1.10 haben keine Messart."""
    grid = irlib.to_grid(list(xs), list(ys))
    hits = [{"name": e["name"], "smiles": e["smiles"], "mode": e.get("mode", ""),
             "comparable": measurement.comparable(mode, e.get("mode", "")),
             "similarity": irlib.similarity(grid, e["grid"])} for e in load_library(path)]
    rank = {True: 0, None: 1, False: 2}
    return sorted(hits, key=lambda h: (rank[h["comparable"]], -h["similarity"]))[:top]


def entry_xy(path: Path, name: str) -> tuple[list[float], list[float]]:
    """Gespeichertes Raster eines Eintrags als (x, y) ohne Lücken, z. B. zum Überlagern."""
    e = next(e for e in load_library(path) if e["name"] == name)
    pts = [(k, v) for k, v in zip(range(irlib.GRID_LO, irlib.GRID_HI + 1, irlib.GRID_STEP), e["grid"]) if v is not None]
    return [p[0] for p in pts], [p[1] for p in pts]
