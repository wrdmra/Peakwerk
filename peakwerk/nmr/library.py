"""Eigene NMR-Bibliothek: Literaturzeilen in einer JSON-Datei, Suche per `literature.match`."""

from __future__ import annotations

import json
import re
from pathlib import Path

from .. import fileio
from . import literature
from .core import Spectrum


def load_library(path: Path) -> list[dict]:
    return json.loads(Path(path).read_text(encoding="utf-8")) if Path(path).exists() else []


def _nucleus(text: str) -> str:
    head = re.split(r"δ|delta", text, maxsplit=1)[0]
    return "13C" if "13C" in head or "¹³C" in head else "1H"


def add_entry(path: Path, name: str, text: str, nucleus: str | None = None, solvent: str = "",
              smiles: str = "") -> None:
    """Eintrag mit Literaturzeile `text` (wie `literature.parse` sie liest) ablegen; gleicher Name und Kern ersetzt."""
    nucleus = nucleus or _nucleus(text)
    lib = [e for e in load_library(path) if (e["name"], e["nucleus"]) != (name, nucleus)]
    lib.append({"name": name, "nucleus": nucleus, "solvent": solvent, "smiles": smiles, "text": text.strip()})
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    fileio.write_text(path, json.dumps(lib, ensure_ascii=False, indent=1))


def import_text(path: Path, text: str) -> int:
    """Mehrere Verbindungen aus Text: Absätze durch Leerzeilen getrennt, erste Zeile = Name, Rest = Literaturzeile.
    Absätze ohne Verschiebungen werden übersprungen. Gibt die Zahl der aufgenommenen Einträge zurück."""
    n = 0
    for block in re.split(r"\n\s*\n", text.strip()):
        name, _, body = block.strip().partition("\n")
        body = " ".join(body.split())
        if name.strip() and literature.parse(body):
            m = re.search(r"MHz,\s*([^,)]+)", body)
            add_entry(path, name.strip(), body, solvent=m.group(1).strip() if m else "")
            n += 1
    return n


def search(path: Path, spec: Spectrum, top: int = 10, tol: float | None = None) -> list[dict]:
    """Rangliste (beste zuerst) der Einträge desselben Kerns: Urteil, dann Anteil gefundener Signale, dann
    wenige zusätzliche Signale. Jeder Treffer trägt `verdict`, `found`, `total` und den Eintrag selbst."""
    hits = []
    for e in load_library(path):
        sigs = literature.parse(e["text"]) if e["nucleus"] == spec.nucleus else []
        if not sigs:
            continue
        r = literature.match(spec, sigs, tol)
        found = sum(s.found for s in sigs)
        rank = 0 if r.verdict.startswith("Verbindung") else 1 if r.verdict.startswith("Wahr") else 2
        hits.append({**e, "verdict": r.verdict, "detail": r.detail, "found": found, "total": len(sigs),
                     "_key": (rank, -found / len(sigs), len(r.extra))})
    hits.sort(key=lambda h: h["_key"])
    return [{k: v for k, v in h.items() if k != "_key"} for h in hits[:top]]
