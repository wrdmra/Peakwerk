"""Baut ``peakwerk/nmr/data/nmrshiftdb_ref.json.gz`` aus der NMRShiftDB2-SDF: gemessene 1H- und 13C-Signallisten je
InChIKey (Feld „INChI key“ der SDF, ohne RDKit). Berechnete Spektren (Felder „Program“/„NMRProgram“) sind ausgeschlossen
(wie ``build_hose1h.py``). Je Spektrum: Lösungsmittel, Feldstärke (MHz, bei 13C die 13C-Frequenz) und Signale.

Format (JSON): ``{InChIKey: [nmrshiftdb2-ID, [1H-Spektren], [13C-Spektren]]}``; Spektrum =
``[Lösungsmittel, MHz oder 0, Signale]``; 1H-Signal = ``[δ]``, 13C-Signal = ``[δ, Multiplizität]`` (S/D/T/Q oder "").
Signale in Dateireihenfolge der Atome, δ in ppm. Je Kern höchstens ``MAX_SPECTRA`` Spektren.

Aufruf: python tools/build_nmrshiftdb_index.py D:/claude/nmr/data/reference/nmrshiftdb2withsignals.sd.gz
"""
from __future__ import annotations

import gzip
import json
import re
import sys
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "peakwerk" / "nmr" / "data" / "nmrshiftdb_ref.json.gz"
MAX_SPECTRA = 3  # Größe: darüber hinaus bringt jedes weitere Spektrum wenig


def _per_index(text: str) -> dict[str, str]:
    """„0:Wert 1:Wert“ → {"0": "Wert", …} (Werte dürfen Leerzeichen enthalten)."""
    return {k: v.strip() for k, v in re.findall(r"(\d+):(.*?)(?= \d+:|$)", text.strip())}


def _predicted(fields: dict[str, str]) -> set[str]:
    out: set[str] = set()
    for k in ("Program", "NMRProgram"):
        out |= {m.group(1) for m in re.finditer(r"(\d+):(?=\S)", fields.get(k, ""))}
    return out


def _signals(val: str, nucleus: str) -> list:
    out = []
    for item in val.split("|"):
        p = item.strip().split(";")
        if len(p) < 2:
            continue
        try:
            d = round(float(p[0]), 2)
        except ValueError:
            continue
        out.append([d] if nucleus == "1H" else [d, re.sub(r"[^SDTQ]", "", p[1])[:1]])
    return out


def records(path):
    """(InChIKey, nmrshiftdb2-ID, {1H: [...], 13C: [...]}) je SDF-Eintrag mit mindestens einem gemessenen Spektrum."""
    buf: list[str] = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith("$$$$"):
                buf.append(line)
                continue
            text, buf = "".join(buf), []
            fields = {m.group(1): m.group(2).strip() for m in re.finditer(r"^> <([^>]+)>\n(.*?)(?=\n>|\n\n|\Z)", text, re.S | re.M)}
            key = fields.get("INChI key", "")
            if not key:
                continue
            bad = _predicted(fields)
            solv, mhz = _per_index(fields.get("Solvent", "")), _per_index(fields.get("Field Strength [MHz]", ""))
            spectra: dict[str, list] = {"1H": [], "13C": []}
            for name, val in fields.items():
                m = re.fullmatch(r"Spectrum (1H|13C) (\d+)", name)
                if not m or m.group(2) in bad or len(spectra[m.group(1)]) >= MAX_SPECTRA:
                    continue
                sig = _signals(val, m.group(1))
                if sig:
                    try:
                        f = float(mhz.get(m.group(2), 0))
                    except ValueError:
                        f = 0
                    spectra[m.group(1)].append([solv.get(m.group(2), ""), f, sig])
            if spectra["1H"] or spectra["13C"]:
                try:
                    ident = int(fields.get("nmrshiftdb2 ID", "0"))
                except ValueError:
                    ident = 0
                yield key, ident, spectra


def main(sd: str) -> None:
    data: dict = {}
    for key, ident, sp in records(sd):
        old = data.get(key)
        if old is None:
            data[key] = [ident, sp["1H"], sp["13C"]]
        else:  # dieselbe Verbindung mehrfach (andere Einträge): auffüllen bis MAX_SPECTRA
            old[1] = (old[1] + sp["1H"])[:MAX_SPECTRA]
            old[2] = (old[2] + sp["13C"])[:MAX_SPECTRA]
    with gzip.open(OUT, "wt", encoding="utf-8", compresslevel=9) as fo:
        json.dump(data, fo, separators=(",", ":"), ensure_ascii=False)
    print(f"{len(data)} Verbindungen, {sum(1 for v in data.values() if v[1])} mit 1H, "
          f"{sum(1 for v in data.values() if v[2])} mit 13C, {OUT.stat().st_size / 1e6:.2f} MB")


if __name__ == "__main__":
    main(sys.argv[1])
