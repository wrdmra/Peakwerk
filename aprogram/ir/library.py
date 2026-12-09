"""Eigene IR-Bibliothek: Spektren als Vergleichsraster in einer JSON-Datei, Suche per Korrelation."""

from __future__ import annotations

import json
from pathlib import Path

from .. import fileio
from . import irlib


def load_library(path: Path) -> list[dict]:
    return json.loads(Path(path).read_text(encoding="utf-8")) if Path(path).exists() else []


def add_spectrum(path: Path, name: str, xs, ys, smiles: str = "") -> None:
    """Spektrum (aufsteigende Wellenzahlen) aufs Raster bringen und unter `name` ablegen; gleicher Name ersetzt."""
    lib = [e for e in load_library(path) if e["name"] != name]
    lib.append({"name": name, "smiles": smiles, "grid": irlib.to_grid(list(xs), list(ys))})
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    fileio.write_text(path, json.dumps(lib, ensure_ascii=False))


def search(path: Path, xs, ys, top: int = 10) -> list[dict]:
    """Rangliste (beste zuerst) der Bibliothekseinträge nach Pearson-Korrelation (`irlib.similarity`)."""
    grid = irlib.to_grid(list(xs), list(ys))
    hits = [{"name": e["name"], "smiles": e["smiles"], "similarity": irlib.similarity(grid, e["grid"])}
            for e in load_library(path)]
    return sorted(hits, key=lambda h: -h["similarity"])[:top]


def entry_xy(path: Path, name: str) -> tuple[list[float], list[float]]:
    """Gespeichertes Raster eines Eintrags als (x, y) ohne Lücken, z. B. zum Überlagern."""
    e = next(e for e in load_library(path) if e["name"] == name)
    pts = [(k, v) for k, v in zip(range(irlib.GRID_LO, irlib.GRID_HI + 1, irlib.GRID_STEP), e["grid"]) if v is not None]
    return [p[0] for p in pts], [p[1] for p in pts]
