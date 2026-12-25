"""NOESY/ROESY auswerten ohne GUI: Kreuzpeak-Volumina, Abstände über ein Referenzpaar, Vergleich mit der Struktur.

r = r_ref · (q_ref / q)^(1/6) mit q = Volumen / (n_A · n_B), isolierte Zweispin-Näherung (keine Spindiffusion, gleiche
Korrelationszeit für alle Paare). Klassengrenzen nah ≤ 2,8, mittel ≤ 3,5, weit ≤ 5,0 Å wie in der Strukturrechnung
üblich (Tabelle in PNAS, PMC1087922); andere Arbeiten ziehen die Grenzen etwas anders.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

import numpy as np

from ..i18n import tr
from .core2d import Spectrum2D

CLASSES = ((2.8, "nah"), (3.5, "mittel"), (5.0, "weit"))
REACH = CLASSES[-1][0]  # Å, darüber ist kein NOE zu erwarten
DETECT = 3.0  # Nachweis: Volumen über 3 σ


@dataclass
class Signal:
    ppm: float
    name: str = ""
    n: int = 1  # äquivalente Protonen
    atoms: str = ""  # Atomnamen der CIF, durch Komma getrennt


@dataclass
class Pair:
    a: int
    b: int
    v: float  # Mittel beider Seiten der Diagonale
    sv: float
    v_ab: float  # F2 = δa, F1 = δb
    v_ba: float
    found: bool
    rel: int  # Vorzeichen zur Diagonale: +1 gleich, −1 entgegengesetzt, 0 unbekannt (Betrag)
    kind: str = ""  # Deutung
    r: float | None = None
    sr: float | None = None
    cls: str = ""
    d: float | None = None  # Abstand in der Kristallstruktur
    verdict: str = ""
    notes: list[str] = field(default_factory=list)


def phase_sensitive(spec: Spectrum2D) -> bool:
    """Betragsspektren haben (fast) keine negativen Punkte, phasenempfindliche im Rauschen etwa die Hälfte."""
    return not spec.from_ser and float(np.mean(spec.data < 0)) > 0.05


def volume(spec: Spectrum2D, f2: float, f1: float, h: float) -> float:
    """Summe im Quadrat ±h ppm um (f2, f1) minus örtliche Basislinie (Median des Rahmens bis ±2h)."""
    # Achsen fallen: über die negierten Werte suchen
    j0, j1 = np.searchsorted(-spec.f2, (-(f2 + 2 * h), -(f2 - 2 * h)))
    i0, i1 = np.searchsorted(-spec.f1, (-(f1 + 2 * h), -(f1 - 2 * h)))
    win = spec.data[i0:i1, j0:j1]
    inner = (np.abs(spec.f1[i0:i1] - f1) <= h)[:, None] & (np.abs(spec.f2[j0:j1] - f2) <= h)[None, :]
    if not inner.any():
        return 0.0
    base = float(np.median(win[~inner])) if (~inner).any() else 0.0
    return float(win[inner].sum() - base * inner.sum())


def volume_noise(spec: Spectrum2D, h: float, grid: int = 17) -> float:
    """Streuung von ``volume`` über ein Raster von Lagen (MAD): erfasst korreliertes Rauschen und t1-Streifen."""
    x2 = np.linspace(spec.f2.min() + 2 * h, spec.f2.max() - 2 * h, grid)
    x1 = np.linspace(spec.f1.min() + 2 * h, spec.f1.max() - 2 * h, grid)
    v = np.array([volume(spec, a, b, h) for a in x2 for b in x1])
    return float(1.4826 * np.median(np.abs(v - np.median(v)))) or 1e-12


def signals_from_peaks(peaks: list, tol: float = 0.03) -> list[Signal]:
    """Protonensignale aus den Lagen der Kreuzpeaks (beide Achsen, Nachbarn bis ``tol`` ppm zusammengefasst)."""
    groups: list[list[float]] = []
    for x in sorted((v for p in peaks for v in (p.f2, p.f1)), reverse=True):
        if groups and groups[-1][-1] - x <= tol:
            groups[-1].append(x)
        else:
            groups.append([x])
    return [Signal(round(float(np.mean(g)), 3)) for g in groups]


def distance_class(r: float) -> str:
    return next((tr(name) for limit, name in CLASSES if r <= limit), tr("über {0} Å").format(REACH))


def _meaning(kind: str, rel: int) -> str:
    if rel == 0:
        return tr("ohne Vorzeichen, nicht deutbar")
    if kind == "ROESY":
        return tr("ROE") if rel < 0 else tr("Austausch, TOCSY oder Artefakt möglich")
    if kind == "NOESY":
        return tr("NOE (positiv, kleines Molekül)") if rel < 0 else tr("negativer NOE oder Austausch")
    return tr("Vorzeichen wie Diagonale") if rel > 0 else tr("Vorzeichen gegen Diagonale")


def analyse(spec: Spectrum2D, signals: list[Signal], h: float = 0.04) -> list[Pair]:
    """Alle Signalpaare (a < b): Volumen an beiden Seiten der Diagonale, Vorzeichen, Deutung, Hinweise."""
    sigma = volume_noise(spec, h)
    signed = phase_sensitive(spec)
    diag = [volume(spec, s.ppm, s.ppm, h) for s in signals]
    dsign = int(np.sign(max(diag, key=abs))) if signed and diag else 0
    out = []
    for a in range(len(signals)):
        for b in range(a + 1, len(signals)):
            xa, xb = signals[a].ppm, signals[b].ppm
            v1, v2 = volume(spec, xa, xb, h), volume(spec, xb, xa, h)
            v, sv = (v1 + v2) / 2, sigma / np.sqrt(2)
            # beide Seiten müssen mitgehen, sonst ist es ein Streifen oder Artefakt
            found = bool(abs(v) > DETECT * sv and min(v1 * np.sign(v), v2 * np.sign(v)) > sigma)
            p = Pair(a, b, v, sv, v1, v2, found, int(np.sign(v)) * dsign)
            if abs(xa - xb) < 2 * h:  # das Quadrat liegt auf der Diagonale
                p.found = False
                p.notes.append(tr("auf der Diagonale, nicht auswertbar"))
            if p.found:
                p.kind = _meaning(spec.kind, p.rel)
            if abs(v1 - v2) > DETECT * sigma * np.sqrt(2) and abs(v1 - v2) > 0.5 * max(abs(v1), abs(v2)):
                p.notes.append(tr("Seiten der Diagonale ungleich"))
            elif abs(xa - xb) < 4 * h:
                p.notes.append(tr("diagonalnah"))
            if any(k not in (a, b) and min(abs(s.ppm - xa), abs(s.ppm - xb)) < 2 * h for k, s in enumerate(signals)):
                p.notes.append(tr("Überlagerung möglich"))
            out.append(p)
    return out


def distances(pairs: list[Pair], signals: list[Signal], ref: Pair, r_ref: float, roesy: bool = False) -> None:
    """Setzt r, σ(r) und Klasse aller Kreuzpeaks mit gleicher Art (Vorzeichen) wie das Referenzpaar."""
    if not ref.found or (roesy and ref.rel > 0):
        raise ValueError(tr("Referenzpaar hat keinen verwertbaren Kreuzpeak."))
    q_ref = abs(ref.v) / (signals[ref.a].n * signals[ref.b].n)
    for p in pairs:
        p.r = p.sr = None
        p.cls = ""
        if p.found and p.rel == ref.rel:
            q = abs(p.v) / (signals[p.a].n * signals[p.b].n)
            p.r = r_ref * (q_ref / q) ** (1 / 6)
            p.sr = 0.0 if p is ref else p.r / 6 * float(np.hypot(p.sv / p.v, ref.sv / ref.v))
            p.cls = distance_class(p.r)
            if p.verdict == tr("Nähe bestätigt") and distance_class(p.d) != p.cls:
                p.verdict = tr("Nähe bestätigt, Abstand weicht ab")


# ------------------------------------------------------------ Struktur

def _adjacency(struct) -> list[list[int]]:
    adj: list[list[int]] = [[] for _ in struct.elements]
    for i, j in struct.bonds:
        adj[i].append(j)
        adj[j].append(i)
    return adj


def _molecules(struct) -> list[int]:
    """Nummer des Moleküls je Atom."""
    from ..cif.core import _components

    comp = [0] * len(struct.elements)
    for k, group in enumerate(_components(len(comp), struct.bonds)):
        for i in group:
            comp[i] = k
    return comp


def auto_atoms(struct, mol, rows: list[tuple[int, ...]]) -> list[str]:
    """H-Atomnamen der CIF je Zeile; ``rows``: Nummern der schweren Atome im SMILES-Molekül ``mol``. Der Bindungsgraph
    der Struktur wird dem SMILES zugeordnet (erstes vollständig passendes Molekül). Leer, wenn keines passt."""
    from ..cif import graphmatch

    adj, comp = _adjacency(struct), _molecules(struct)
    smiles_el = [a.el for a in mol.atoms]
    smiles_adj = [[j for j, _ in a.nbrs] for a in mol.atoms]
    for k in sorted(set(comp)):
        ids = [i for i, c in enumerate(comp) if c == k]
        pos = {i: n for n, i in enumerate(ids)}
        res = graphmatch.match(smiles_el, smiles_adj, [struct.elements[i] for i in ids],
                               [[pos[j] for j in adj[i]] for i in ids])
        if res.n_unmatched_a or res.n_unmatched_b:
            continue
        to = {a: ids[b] for a, b in res.pairs}
        out = []
        for heavy in rows:
            names = [struct.name(j) for a in heavy if a in to for j in adj[to[a]] if struct.elements[j] in ("H", "D")]
            out.append(", ".join(dict.fromkeys(names)))
        return out
    return [""] * len(rows)


def atom_indices(struct, text: str) -> list[int]:
    """Alle Atome mit diesen CIF-Namen (Symmetriekopien im Molekül eingeschlossen)."""
    out: list[int] = []
    for name in filter(None, re.split(r"[,;\s]+", text)):
        hits = [i for i in range(len(struct.labels)) if struct.name(i).lower() == name.lower()]
        if not hits:
            raise ValueError(tr("Atom {0} gibt es in der Struktur nicht.").format(name))
        if struct.elements[hits[0]] not in ("H", "D"):
            raise ValueError(tr("{0} ist kein H-Atom.").format(name))
        out += hits
    return sorted(set(out))


def compare(pairs: list[Pair], signals: list[Signal], struct, roesy: bool = False) -> None:
    """Setzt Strukturabstand d (r⁻⁶-Mittel über alle H-Paare innerhalb eines Moleküls), Urteil und COSY-Hinweise."""
    sets = [atom_indices(struct, s.atoms) for s in signals]
    comp, adj = _molecules(struct), _adjacency(struct)
    for p in pairs:
        p.d, p.verdict = None, ""
        ij = [(i, j) for i in sets[p.a] for j in sets[p.b] if i != j and comp[i] == comp[j]]
        if not ij:
            continue
        r = np.array([np.linalg.norm(struct.xyz[i] - struct.xyz[j]) for i, j in ij])
        p.d = float(np.mean(r ** -6) ** (-1 / 6))
        # geminal: gleiches Trägeratom, vicinal: Träger gebunden
        for i, j in ij:
            ci, cj = adj[i][:1], adj[j][:1]
            if ci and cj and (ci == cj or cj[0] in adj[ci[0]]):
                p.notes.append(tr("geminal/vicinal: COSY-Anteil möglich"))
                break
        if p.found and p.rel > 0 and roesy:
            p.verdict = tr("nicht als NOE gewertet")
        elif p.found:
            p.verdict = tr("Nähe bestätigt") if p.d <= REACH else tr("Kreuzpeak ohne Nähe")
        elif p.d <= REACH:
            p.verdict = tr("Nähe ohne Kreuzpeak (kein Widerspruch)")


def shown(pairs: list[Pair]) -> list[Pair]:
    """Zeilen der Tabelle: nachgewiesene Kreuzpeaks, dazu in der Struktur nahe Paare ohne Kreuzpeak."""
    return [p for p in pairs if p.found or (p.d is not None and p.d <= REACH)]


HEADERS = ["Signal A", "Signal B", "Volumen", "± σ", "Vorzeichen", "Deutung", "etwa r (Å)", "Klasse",
           "Struktur (Å)", "Vergleich", "Hinweise"]


def table_rows(pairs: list[Pair], signals: list[Signal]) -> list[list[str]]:
    """Textzeilen zu ``HEADERS``; Volumina relativ zum größten Kreuzpeak."""
    top = max((abs(p.v) for p in pairs if p.found), default=0.0) or 1.0
    name = lambda s: f"{s.ppm:.3f}" + (f" {s.name}" if s.name else "")  # noqa: E731
    sign = {1: "+", -1: "−", 0: "?"}
    return [[name(signals[p.a]), name(signals[p.b]), f"{p.v / top:.3f}" if p.found else "–", f"{p.sv / top:.2g}",
             sign[p.rel] if p.found else "", p.kind,
             "" if p.r is None else tr("etwa {0}").format(f"{p.r:.1f}"), p.cls,
             "" if p.d is None else f"{p.d:.2f}", p.verdict, "; ".join(p.notes)] for p in pairs]
