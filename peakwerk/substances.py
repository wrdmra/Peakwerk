"""Lokale Chargen, Strukturfilter und Vergleich mit Mess- und Literaturdaten."""
from __future__ import annotations

import json
import math
import sqlite3
from bisect import bisect_left, bisect_right
from contextlib import closing
from dataclasses import asdict, dataclass, field
from pathlib import Path

from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import min_weight_full_bipartite_matching

from . import candidates
from .ir import irlib
from .nmr import core, literature


@dataclass
class Record:
    name: str
    batch: str = ""
    smiles: str = ""
    note: str = ""
    h: list[float] = field(default_factory=list)
    c: list[float] = field(default_factory=list)
    grid: list = field(default_factory=list)
    solvent_h: str = ""
    solvent_c: str = ""
    source: str = "Datenbank"
    # Molekül (M7), alles optional; alte Dateien ohne diese Felder laden unverändert
    inchikey: str = ""
    cas: str = ""
    cid: int | None = None
    mol_name: str = ""
    known: dict = field(default_factory=dict)  # bekannte Werte: {"melting_point": {"value": "135.0 °C", "source": …}}

    def __post_init__(self):
        if not all(isinstance(s, str) for s in (self.name, self.batch, self.smiles, self.note, self.solvent_h,
                                               self.solvent_c, self.source, self.inchikey, self.cas, self.mol_name)):
            raise ValueError("Fehlerhafte Textfelder.")
        if not isinstance(self.known, dict) or not (self.cid is None or type(self.cid) is int):
            raise ValueError("Fehlerhafte Moleküldaten.")
        if not all(isinstance(v, list) for v in (self.h, self.c, self.grid)) or not (
                all(math.isfinite(x) for x in self.h + self.c) and
                all(x is None or math.isfinite(x) for x in self.grid)):
            raise ValueError("Fehlerhafte Messwerte.")

    @property
    def title(self):
        return " · ".join(filter(None, (self.name, self.batch, self.source)))

    def molecule(self):
        return candidates.parse_candidate(self.smiles) if self.smiles else None


def save(path: Path, entry: Record):
    entry.name, entry.batch = entry.name.strip(), entry.batch.strip()
    if not entry.name or not (entry.smiles or entry.h or entry.c or entry.grid):
        raise ValueError("Name und mindestens eine Struktur oder Messung angeben.")
    entry.molecule()
    payload = json.dumps(asdict(entry), ensure_ascii=False, allow_nan=False)
    path.parent.mkdir(parents=True, exist_ok=True)
    with closing(sqlite3.connect(path)) as db, db:
        db.execute("CREATE TABLE IF NOT EXISTS samples (name TEXT, batch TEXT, record TEXT, PRIMARY KEY(name,batch))")
        try:
            db.execute("INSERT INTO samples VALUES (?,?,?)", (entry.name.casefold(), entry.batch.casefold(), payload))
        except sqlite3.IntegrityError as exc:
            raise ValueError("Name und Charge existieren bereits. Eine andere Chargenkennung wählen.") from exc


def load(path: Path):
    if not path.exists():
        return []
    with closing(sqlite3.connect(path)) as db:
        return [Record(**json.loads(row[0])) for row in db.execute("SELECT record FROM samples ORDER BY name,batch")]


def from_library(row, source):
    values = {}
    if source == "IR":
        values["grid"] = row["grid"]
    else:
        values["note"] = row["text"]
        if row["nucleus"] in ("1H", "13C"):
            key = "h" if row["nucleus"] == "1H" else "c"
            values[key] = [s.center for s in literature.parse(row["text"])]
            values["solvent_" + key] = row.get("solvent") or ""
    return Record(row["name"], smiles=row.get("smiles") or "", source=source, **values)


def contains(mol, query, exact=False):
    """Schweratomgraph mit Element, Aromatizität und Bindungsordnung. Kein SMARTS."""
    if mol is None or len(query.atoms) > len(mol.atoms):
        return False
    if exact and len(query.atoms) != len(mol.atoms):
        return False
    choices = [[j for j, b in enumerate(mol.atoms) if a.el == b.el and a.arom == b.arom
                and len(a.nbrs) <= len(b.nbrs) and (not exact or len(a.nbrs) == len(b.nbrs))]
               for a in query.atoms]
    if not all(choices):
        return False
    bonds = [dict(a.nbrs) for a in mol.atoms]
    order = []
    remaining = set(range(len(query.atoms)))
    while remaining:
        i = min(remaining, key=lambda k: (-sum(j not in remaining for j, _ in query.atoms[k].nbrs), len(choices[k])))
        order.append(i)
        remaining.remove(i)
    mapping = {}

    def visit(depth):
        if depth == len(order):
            return True
        i = order[depth]
        for j in choices[i]:
            if j in mapping.values():
                continue
            if all(bonds[j].get(mapping[k]) == bond for k, bond in query.atoms[i].nbrs if k in mapping):
                mapping[i] = j
                if visit(depth + 1):
                    return True
                del mapping[i]
        return False

    return visit(0)


def align(observed, expected, tolerance):
    """Eindeutige Paarung auf der ppm-Achse mit maximaler Trefferzahl."""
    a, b = sorted(observed), sorted(expected)
    if not a or not b:
        return a, b
    # Je Signal eine eigene teure Ausweichspalte. Bei gleich vielen Paaren gewinnt der kleinste Abstand.
    rows, cols, costs = [], [], []
    for i, x in enumerate(a):
        for j in range(bisect_left(b, x-tolerance-1e-10), bisect_right(b, x+tolerance+1e-10)):
            rows.append(i)
            cols.append(j)
            costs.append(1 + abs(x-b[j]))
        rows.append(i)
        cols.append(len(b) + i)
        costs.append((len(a)+1) * (1+tolerance))
    matrix = csr_matrix((costs, (rows, cols)), shape=(len(a), len(a)+len(b)))
    ix, iy = min_weight_full_bipartite_matching(matrix)
    used = set(iy)
    return [a[i] for i, j in zip(ix, iy) if j >= len(b)], [x for j, x in enumerate(b) if j not in used]


def _solvent(text):
    return core.solvent_key(text) or text.casefold().strip()


def _ppm(xs):
    return ", ".join(f"{x:.3f}" for x in xs) + " ppm" if xs else "keine"


def compare(sample, ref):
    scores, details = {}, []
    for key, label, tol in (("h", "¹H", 0.03), ("c", "¹³C", 0.5)):
        a, b = getattr(sample, key), getattr(ref, key)
        if not a or not b:
            continue
        sa, sb = (_solvent(getattr(r, "solvent_" + key)) for r in (sample, ref))
        if sa and sb and sa != sb:
            details.append(f"{label} ausgelassen – verschiedene Lösungsmittel ({sa}, {sb}).")
            continue
        extra, missing = align(a, b, tol)
        hits = len(a) - len(extra)
        scores[label] = 2 * hits / (len(a) + len(b))
        details.extend([f"{label}  {hits} Paare bei ±{tol:g} ppm" + (" · Lösungsmittel unbekannt" if not sa or not sb else ""),
                        "Nur Probe    " + _ppm(extra), "Nur Referenz    " + _ppm(missing)])
    if sample.grid and ref.grid:
        pairs = [(x, y) for k, (x, y) in enumerate(zip(sample.grid, ref.grid))
                 if x is not None and y is not None
                 and not irlib.CO2[0] <= irlib.GRID_LO + k * irlib.GRID_STEP <= irlib.CO2[1]]
        if len(pairs) >= 50 and all(max(col) > min(col) for col in zip(*pairs)):
            scores["IR"] = irlib.similarity(sample.grid, ref.grid)
        else:
            details.append("IR ohne ausreichenden gemeinsamen Messbereich oder ohne Kontrast.")
    return scores, details


def solvent_peaks(spec):
    table = core.SOLVENTS.get(core.solvent_key(spec.solvent), {})
    peaks = core.pick_peaks(spec, snr=10, min_rel=0.015)
    notes = []
    for key, name in (("1H", "Messlösungsmittel"), ("water", "Wasser")):
        for ppm in table.get(key, []):
            peak = min(peaks, key=lambda p: abs(p.ppm-ppm), default=None)
            if peak and abs(peak.ppm-ppm) <= 0.03:
                notes.append(f"{peak.ppm:.3f} ppm  ·  möglich: {name} (Peaklage)")
    return notes


def impurities(data, ref, records):
    """Nur zusätzliche ¹H-Signale als Verdacht markieren. Keine Identitäts- oder Reinheitsaussage."""
    if not data.h:
        return ["Kein auswertbares ¹H-Spektrum der aktuellen Probe."]
    spec = data.spectra["1H"]
    solvent = _solvent(spec.solvent or "")
    lines = ["¹H · Hinweise für die aktuelle Probe · Überlagerungen möglich"]
    labels = core.impurities(spec, data.h)
    if solvent not in core.IMPURITIES:
        lines.append("Keine Fremdstofftabelle für das angegebene Lösungsmittel.")
    comparable = ref and ref.h and solvent in core.SOLVENTS and solvent == _solvent(ref.solvent_h)
    if not comparable:
        lines.append("Für zusätzliche Signale eine ¹H-Referenz im selben bekannten Lösungsmittel auswählen.")
    extra, missing = align([m.center for m in data.h], ref.h, 0.03) if comparable else ([], [])
    rest = []
    for i, m in enumerate(data.h):
        x = m.center
        names = list(labels.get(i, []))
        if any(abs(x-y) <= 0.03 for y in core.SOLVENTS.get(solvent, {}).get("1H", [])):
            names.append("Messlösungsmittel")
        overlap = comparable and x not in extra
        if comparable and not overlap:
            extra.remove(x)
        if names:
            lines.append(f"{x:.3f} ppm  ·  möglich: {', '.join(names)}" +
                         ("  ·  auch in Referenz" if overlap else ""))
        elif comparable and not overlap:
            rest.append(x)
    if comparable:
        lines.append("Zusätzlich, ohne Lösungsmittelzuordnung    " + _ppm(rest))
        if missing:
            lines.append("Referenz nicht vollständig wiedergefunden. Probenzuordnung prüfen.")
            return lines
        for other in records:
            if other is ref or not 2 <= len(set(other.h)) <= len(rest) or solvent != _solvent(other.solvent_h):
                continue
            _, missing = align(rest, other.h, 0.03)
            if not missing:
                lines.append(f"Mögliche weitere Komponente  ·  {other.title}  ·  {len(other.h)} passende Signale")
    return lines
