"""Kommandozeile ohne Fenster (Roadmap 3.4.0):
``python -m peakwerk batch <Ordner|Reihe.aprog> --out <Ordner> [--methods nmr,ir,...]``.
Wertet einen Probenordner oder eine gespeicherte Reihe aus und schreibt Berichte und CSV nur nach ``--out``."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from . import series


def _load(src: Path) -> dict:
    if src.is_dir():
        ser = series.new()
        ser["samples"] = series.scan(src)
        return ser
    data = json.loads(src.read_text(encoding="utf-8"))
    ser = data.get("series") if isinstance(data, dict) else None
    if not isinstance(ser, dict) or not isinstance(ser.get("samples"), list):
        raise ValueError("keine Messreihe in der Sitzung")
    if data.get("portable"):  # Projektkopie: Pfade gelten relativ zur Auswertung, nicht zum aktuellen Ordner
        for s in ser["samples"]:
            s["files"] = {m: str(src.resolve().parent / p) if p else p for m, p in s["files"].items()}
    return ser


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser(prog="peakwerk batch", description="Messreihe ohne Fenster auswerten")
    ap.add_argument("source", type=Path, help="Ordner mit Probenunterordnern oder gespeicherte Sitzung (.aprog)")
    ap.add_argument("--out", type=Path, required=True, help="Zielordner für Berichte und CSV (darf nicht existieren oder muss leer sein)")
    ap.add_argument("--methods", default="", help="Methoden, durch Komma getrennt (" + ",".join(series.METHODS) + "); Standard alle")
    try:
        a = ap.parse_args(argv)
    except SystemExit as exc:  # argparse: 2 bei falschem Aufruf, 0 bei --help
        return int(exc.code or 0)
    methods = [m for m in a.methods.replace(" ", "").split(",") if m]
    if bad := [m for m in methods if m not in series.METHODS]:
        print(f"Unbekannte Methode: {', '.join(bad)}", file=sys.stderr)
        return 2
    if not a.source.exists():
        print(f"Nicht gefunden: {a.source}", file=sys.stderr)
        return 2
    out = a.out
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        print(f"Zielordner existiert und ist nicht leer: {out}", file=sys.stderr)
        return 2
    try:
        ser = _load(a.source)
    except (OSError, ValueError) as exc:
        print(f"Fehler beim Laden: {exc}", file=sys.stderr)
        return 1
    series.fill(ser)
    if not ser["samples"]:
        print("Keine Probe gefunden.", file=sys.stderr)
        return 1
    if methods:  # shortcut: Methodenwahl blendet nur die Dateien der übrigen aus (nur im Speicher), NMR/IR/HPLC bleiben als „fehlt“ in der Tabelle
        for s in ser["samples"]:
            s["files"] = {m: p for m, p in s["files"].items() if m in methods}

    def progress(i: int, n: int, name: str) -> bool:
        print(f"[{i + 1}/{n}] {name}", flush=True)
        return True

    series.run(ser, progress)
    errors = [f"{s['name']}: {series.LABELS[m]}: {st}" for s in ser["samples"] if not s.get("excluded")
              for m, st in s.get("status", {}).items() if st.startswith("Fehler") or st == "Datei nicht gefunden"]
    if out.is_dir():
        out.rmdir()  # leer; write_reports legt den Ordner selbst an
    try:
        written = series.write_reports(ser, out)
    except OSError as exc:
        print(f"Fehler beim Schreiben: {exc}", file=sys.stderr)
        return 1
    print(f"{len(ser['samples'])} Proben, {len(written)} Dateien in {out}")
    for e in errors:
        print("FEHLER " + e, file=sys.stderr)
    return 1 if errors else 0
