"""Substanz am NMR erkennen: ¹³C-Liste (wahlweise ¹H, Multiplizität, Summenformel) gegen die gemessenen Listen aus
NMRShiftDB2 (``data/nmrshiftdb_ref.json.gz``), ohne GUI und ohne Netz.

Je Spektrum werden die Signale eins zu eins zugeordnet; fehlende (nur im Datensatz) und überzählige (nur gemessen)
Signale senken die Übereinstimmung. Gleiche Werte im Datensatz (symmetrische C) zählen einmal; ein Referenzsignal
dicht neben einem zugeordneten gilt als zusammengefallen und fehlt nicht. Ein gemeinsamer Versatz (Referenzierung)
wird je Kandidat geschätzt und abgezogen. Stoffe = InChIKey ohne Stereoblock. Die Übereinstimmung ist eine
Rangzahl, **keine Wahrscheinlichkeit**. Messwerte und Parameterwahl: docs/VALIDIERUNG.md.

Die Tabelle enthält keine Summenformel. Mit Formel fallen nur Datensätze weg, die **mehr** C oder H (an C) zuordnen,
als die Formel hat; die genaue Formel kennt erst PubChem (``lookup.lookup_inchikey``)."""
from __future__ import annotations

import gc
import re
from dataclasses import dataclass, field

import numpy as np

from . import core

# Gewählt auf der Abstimm-Stoffmenge , gemessen auf einer anderen (docs/VALIDIERUNG.md)
TOL_C = 1.5  # ppm
TOL_H = 0.15
MULT_WRONG = 0.3  # Gewicht eines Paares, dessen Multiplizität nicht passt
MAX_OFFSET = 0.6  # ppm, gemeinsamer Versatz, der herausgerechnet wird
H_WEIGHT = 0.3  # Anteil der ¹H-Übereinstimmung, wenn der Datensatz ¹H hat
COINCIDE = 0.3  # ppm, Referenzsignal neben einem zugeordneten: zusammengefallen
CANDIDATES = 600  # so viele Spektren aus der Vorauswahl werden genau bewertet

_H_OF = {"S": 0, "D": 1, "T": 2, "Q": 3}


@dataclass
class Signal:
    ppm: float
    mult: str = ""  # erlaubte Multiplizitäten aus "SDTQ", leer = unbekannt


@dataclass
class Hit:
    key: str  # voller InChIKey (für PubChem)
    ident: int  # NMRShiftDB2-ID
    solvent: str
    mhz: float
    score: float
    matched: list  # [(gemessen, Datensatz)]
    missing: list  # ppm nur im Datensatz
    extra: list  # ppm nur gemessen
    offset: float  # Datensatz minus gemessen
    signals: list  # [(ppm, Multiplizität)] des Datensatzes
    n_c: int  # zugeordnete C im Datensatz
    mult_wrong: int = 0
    h_score: float | None = None
    stereo: int = 1  # Stereoformen dieses Stoffs in der Tabelle
    level: str = ""  # "voll", "teilweise", "schwach"


@dataclass
class Index:
    spectra: list  # (Block, Key, ID, Lösungsmittel, MHz, ((ppm, mult), …), n_c, h_c)
    h: dict  # Block -> [¹H-Signale je Spektrum, wie in der Tabelle]
    stereo: dict
    x: np.ndarray  # alle ¹³C-Werte sortiert
    owner: np.ndarray  # Spektrum je Wert
    size: np.ndarray  # Signale je Spektrum


def build_index(table: dict) -> Index:
    spectra, hs, stereo, xs, owner, size = [], {}, {}, [], [], []
    for key, (ident, h1, c13) in table.items():
        block = key[:14]
        stereo[block] = stereo.get(block, 0) + 1
        if h1:
            hs.setdefault(block, []).extend(sig for _, _, sig in h1)
        for solvent, mhz, sig in c13:
            d = dict(sig)  # gleiche Werte einmal; danach die Multiplizität nachtragen, wo nur ein Eintrag sie kennt
            if len(d) != len(sig):
                d.update((v, m) for v, m in sig if m)
            k = len(spectra)
            spectra.append((block, key, ident, solvent, mhz, tuple(sorted(d.items())), len(sig),
                            sum([_H_OF.get(m, 0) for _, m in sig])))
            xs += d
            owner += [k] * len(d)
            size.append(len(d))
    x, own = np.array(xs, float), np.array(owner, np.int32)
    order = np.argsort(x, kind="stable")
    return Index(spectra, hs, stereo, x[order], own[order], np.array(size, float))


_index: Index | None = None


def index() -> Index:
    """Einmal je Programmlauf aus der Tabelle gebaut (erst beim ersten Suchen)."""
    global _index
    if _index is None:
        from ..mol.references import _nmr_table

        enabled = gc.isenabled()
        gc.disable()  # viele kleine Listen und Tupel ohne Zyklen: die Speicherbereinigung würde nur bremsen
        try:
            table = _nmr_table()
            if not table:
                raise ValueError("Referenztabelle nmrshiftdb_ref.json.gz fehlt oder ist nicht lesbar.")
            _index = build_index(table)
        finally:
            if enabled:
                gc.enable()
    return _index


def parse_list(text: str) -> list[Signal]:
    """„180.6 S, 45.0 T, 30.1“ (auch „45,0“, eine je Zeile). Buchstaben S/D/T/Q = Multiplizität, mehrere = eine davon."""
    text = text.strip()
    if "." not in text:  # deutsche Kommazahlen: Komma direkt zwischen Ziffern ist dann das Dezimalzeichen
        text = re.sub(r"(?<=\d),(?=\d{1,2}(?!\d))", ".", text)
    out = []
    pos = 0
    for m in re.finditer(r"(-?\d+(?:\.\d+)?)\s*([SDTQsdtq]{0,4})", text):
        if text[pos:m.start()].strip(" \t\r\n,;"):
            break
        out.append(Signal(float(m[1]), m[2].upper()))
        pos = m.end()
    if text[pos:].strip(" \t\r\n,;"):
        raise ValueError(f"Signalliste nicht lesbar bei „{text[pos:].strip()[:20]}“.")
    if any(not -50 <= s.ppm <= 300 for s in out):
        raise ValueError("Verschiebung außerhalb −50 bis 300 ppm.")
    return out


def split_solvent(signals: list[Signal], solvent: str | None, mhz: float = 100.0,
                  nucleus: str = "13C") -> tuple[list[Signal], list[Signal]]:
    """(behalten, ausgenommen): TMS, Restlösungsmittel (¹³C samt Multiplett) und bei ¹H Wasser, wie
    ``core.drop_solvent``. shortcut: für ¹³C keine Tabelle weiterer Fremdsignale; solche Signale von Hand löschen."""
    key = core.solvent_key(solvent)
    table = core.SOLVENTS.get(key, {})
    spots = table.get(nucleus, []) + (table.get("water", []) if nucleus == "1H" else [])
    tol = 0.02 if nucleus == "1H" else 0.2
    spread = core._CD_SPREAD.get(key, 63.0) / (mhz or 100.0) if nucleus == "13C" and key else 0.0
    keep, out = [], []
    for s in signals:
        hit = abs(s.ppm) <= tol or any(abs(s.ppm - x) <= tol + spread for x in spots)
        (out if hit else keep).append(s)
    return keep, out


def _pairs(q: list[Signal], ref: list, tol: float, offset: float) -> list:
    """Eins-zu-eins: die engsten Paare zuerst. Liefert [(i, j, Abstand)]."""
    cand = sorted((abs(r - s.ppm - offset), i, j) for i, s in enumerate(q) for j, (r, _) in enumerate(ref)
                  if abs(r - s.ppm - offset) <= tol)
    used_i, used_j, out = set(), set(), []
    for d, i, j in cand:
        if i not in used_i and j not in used_j:
            used_i.add(i)
            used_j.add(j)
            out.append((i, j, d))
    return out


def mixture_score(total: float, n: int, missing: int) -> float:
    """Übrige Signale frei; wenige Signale dürfen dadurch nicht oben stehen."""
    return total / (n + missing) * min(1.0, n / 6) if n else 0.0


def match(q: list[Signal], ref: list, tol: float, mixture: bool = False) -> tuple:
    """(Übereinstimmung, Paare, fehlende Ref-Indizes, Versatz, falsche Multiplizitäten)."""
    offset = 0.0
    wide = _pairs(q, ref, tol + MAX_OFFSET, 0.0)
    if len(wide) >= 3:
        diffs = sorted(ref[j][0] - q[i].ppm for i, j, _ in wide)
        offset = max(-MAX_OFFSET, min(MAX_OFFSET, float(diffs[len(diffs) // 2])))
        if abs(offset) < 0.05:
            offset = 0.0
    pairs = _pairs(q, ref, tol, offset)
    used = {j for _, j, _ in pairs}
    near = [ref[j][0] for j in used]
    missing = [j for j, (r, _) in enumerate(ref) if j not in used and not any(abs(r - x) <= COINCIDE for x in near)]
    total, wrong = 0.0, 0
    for i, j, d in pairs:
        w = 1.0 - (d / tol) ** 2 * 0.75
        if q[i].mult and ref[j][1] and ref[j][1] not in q[i].mult:
            w *= MULT_WRONG
            wrong += 1
        total += w
    n = len(pairs)
    if mixture:
        score = mixture_score(total, n, len(missing))
    else:
        score = total / (len(q) + len(missing)) if n else 0.0
    return score, pairs, missing, offset, wrong


def level(hit: Hit, n_query: int) -> str:
    """„voll“: alle Signale zugeordnet, keins fehlt oder ist übrig, mittlerer Abstand ≤ 0,7 ppm, ab 6 Signalen.
    Wie oft das trotzdem ein falscher Stoff ist: docs/VALIDIERUNG.md."""
    if not hit.matched:
        return "schwach"
    mean = sum(abs(r - q - hit.offset) for q, r in hit.matched) / len(hit.matched)
    if n_query >= 6 and not hit.missing and not hit.extra and not hit.mult_wrong and mean <= 0.7:
        return "voll"
    return "teilweise" if len(hit.matched) >= 0.7 * n_query and len(hit.missing) <= 0.3 * n_query else "schwach"


def search(c: list[Signal], h: list[Signal] | None = None, formula: str = "", mixture: bool = False, top: int = 50,
           idx: Index | None = None, exclude: set | None = None) -> list[Hit]:
    """Rangliste (höchstens ``top`` Stoffe, je Stoff sein bestes Spektrum). Lösungsmittel vorher mit
    ``split_solvent`` ausnehmen. ``exclude``: Nummern von Spektren, die nicht mitsuchen (für die Messung)."""
    if not c:
        raise ValueError("Keine ¹³C-Signale.")
    idx = idx or index()
    q = sorted({(s.ppm, s.mult) for s in c})
    q = [Signal(*s) for s in q]
    count = np.zeros(len(idx.spectra))
    flag = np.zeros(len(idx.spectra), bool)
    pre = TOL_C + MAX_OFFSET
    for s in q:
        lo, hi = np.searchsorted(idx.x, (s.ppm - pre, s.ppm + pre))
        flag[:] = False
        flag[idx.owner[lo:hi]] = True
        count += flag
    count = np.minimum(count, idx.size)
    if mixture:
        rough = count / np.maximum(idx.size, 1) * np.minimum(1.0, count / 6)
    else:
        rough = count / (len(q) + idx.size - count)
    if exclude:
        rough[list(exclude)] = 0.0
    limit_c = limit_h = None
    if formula.strip():
        from ..ms.core import parse_formula

        f = parse_formula(formula)
        limit_c, limit_h = f.get("C", 0), f.get("H", 0)
        for k in np.flatnonzero(rough):
            sp = idx.spectra[k]
            if sp[6] > limit_c or sp[7] > limit_h:
                rough[k] = 0.0
    nz = np.flatnonzero(rough)
    order = nz[np.argsort(-rough[nz], kind="stable")][:CANDIDATES]
    hq = sorted({s.ppm for s in h or []})
    hsig = [Signal(x) for x in hq]
    h_cache: dict[str, float | None] = {}

    def h_score(block: str) -> float | None:
        if block not in h_cache:
            h_cache[block] = max((match(hsig, [(x, "") for x in sorted({v[0] for v in ref})], TOL_H, mixture)[0]
                                  for ref in idx.h.get(block, [])), default=None) if hsig else None
        return h_cache[block]

    best: dict[str, tuple] = {}
    for k in order.tolist():
        sp = idx.spectra[k]
        score, pairs, missing, offset, wrong = match(q, sp[5], TOL_C, mixture)
        if not pairs:
            continue
        hs = h_score(sp[0])
        if hs is not None:
            score = (1 - H_WEIGHT) * score + H_WEIGHT * hs
        old = best.get(sp[0])
        if old is None or score > old[0]:
            best[sp[0]] = (score, k, pairs, missing, offset, wrong, hs)
    hits = []
    for block, (score, k, pairs, missing, offset, wrong, hs) in sorted(
            best.items(), key=lambda kv: (-kv[1][0], -len(kv[1][2]), kv[0]))[:top]:
        sp = idx.spectra[k]
        used = {i for i, _, _ in pairs}
        hit = Hit(sp[1], sp[2], sp[3], sp[4], score, [(q[i].ppm, sp[5][j][0]) for i, j, _ in sorted(pairs)],
                  [sp[5][j][0] for j in missing], [s.ppm for i, s in enumerate(q) if i not in used], offset,
                  list(sp[5]), sp[6], wrong, hs, idx.stereo[block])
        hit.level = level(hit, len(q))
        hits.append(hit)
    return hits
