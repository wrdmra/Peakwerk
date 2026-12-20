"""Schmelz- und Siedepunkte (Median bei Normaldruck) aus PubChem für eine Stoffliste in eine CSV schreiben.

    python tools/fetch_props.py stoffe.txt ausgabe.csv [zwischenspeicher-ordner]

``stoffe.txt``: je Zeile ein Name, eine CAS-Nummer oder eine PubChem-CID (``#`` = Kommentar).
CSV-Spalten: ``name,cid,smiles,tm_c,tb_c,tm_n,tb_n`` (``*_n`` = Zahl der Werte im Median, leer ohne Wert).
Anfragen laufen gedrosselt (höchstens 5 pro Sekunde), kein Massenabruf."""

from __future__ import annotations

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from peakwerk.mol import core, pubchem  # noqa: E402


def collect(items: list[str], cache: Path | None = None, log=print) -> list[dict]:
    """Je Eintrag eine Zeile; nicht auflösbare Einträge bekommen ``cid`` leer."""
    rows = []
    for item in items:
        row = dict(name=item, cid="", smiles="", tm_c="", tb_c="", tm_n="", tb_n="")
        try:
            hits = core.resolve(item, cache=cache)
            if hits and hits[0].cid:
                m = hits[0]
                row.update(name=m.name or item, cid=m.cid, smiles=m.smiles)
                p = pubchem.fetch_props(m.cid, cache=cache)
                for key, short in (("melting_point", "tm"), ("boiling_point", "tb")):
                    s = p.summary(key)
                    if s:
                        row[f"{short}_c"], row[f"{short}_n"] = round(s.median, 1), s.n
            else:
                log(f"nicht gefunden: {item}")
        except (ValueError, ConnectionError) as e:
            log(f"{item}: {e}")
        rows.append(row)
    return rows


def write_csv(rows: list[dict], path: Path) -> None:
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, ["name", "cid", "smiles", "tm_c", "tb_c", "tm_n", "tb_n"])
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    names = [z.strip() for z in Path(sys.argv[1]).read_text(encoding="utf-8").splitlines()
             if z.strip() and not z.startswith("#")]
    write_csv(collect(names, Path(sys.argv[3]) if len(sys.argv) > 3 else None), Path(sys.argv[2]))
