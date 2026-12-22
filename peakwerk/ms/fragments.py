"""MS/MS ohne GUI: mögliche Fragmentformeln, Neutralverluste, mögliche Teilstrukturen und Spektrenähnlichkeit.

Alles sind Vorschläge zu einem Peak, keine Identifizierung. Nur einfach geladene Ionen (z = ±1).

Quellen:
- Gerade-Elektronen-Regel, typische Neutralverluste bei ESI: Levsen et al., J. Mass Spectrom. 2007, 42, 1024;
  Holčapek, Jirásko, Lísa, J. Chromatogr. A 2010, 1217, 3908.
- Kombinatorischer Bindungsbruch mit H-Verschiebung: MetFrag (Ruttkies et al., J. Cheminform. 2016, 8, 3),
  MAGMa (Ridder et al., Rapid Commun. Mass Spectrom. 2012, 26, 2461). Die Strafe hier (1 je Bruch, 0,5 je
  H-Verschiebung) ist eine vereinfachte Fassung ohne Bindungsenergien.
- Kosinus-Ähnlichkeit: Stein und Scott, J. Am. Soc. Mass Spectrom. 1994, 5, 859 (hier Gewicht √Intensität).
"""
from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations, combinations_with_replacement
from pathlib import Path

import numpy as np

from . import core

# shortcut: nur diese Verluste und Summen zweier davon werden benannt; alles andere erscheint als Formel
_LOSS_TEXT = ("H2 H2O NH3 CO CO2 HCl HBr HF HCN CH4 C2H2 C2H4 CH2O CH3OH HCOOH C2H2O C3H6 C4H8 SO2 SO3 H2S "
              "H3PO4 HPO3 HNCO NO NO2").split()
_RADICALS = {"CH3": "CH3•", "C2H5": "C2H5•"}
LOSSES: dict[str, dict[str, int]] = {name: core.parse_formula(name) for name in _LOSS_TEXT} | {
    shown: core.parse_formula(f) for f, shown in _RADICALS.items()}
MAX_SHIFT = 2  # H-Verschiebung je Fragment, ±
MAX_HEAVY = 100  # Schweratome bzw. Bindungen, darüber werden die Kombinationen zu viele
MAX_BONDS = 110
MAX_COMBOS = 2_000_000  # Teilformeln ohne H


def _combined() -> dict[frozenset, str]:
    out = {frozenset(f.items()): n for n, f in LOSSES.items()}
    for (a, fa), (b, fb) in combinations_with_replacement(LOSSES.items(), 2):
        f = dict(fa)
        for el, k in fb.items():
            f[el] = f.get(el, 0) + k
        parts = f"2 {a}" if a == b else f"{a} + {b}"
        # Summe aus zweien: Formel voran, die Zerlegung ist nur eine Lesart (C4H11N kann auch ein Stück sein)
        out.setdefault(frozenset(f.items()), f"{core.hill(f)} (= {parts})" if "•" not in parts else parts)
    return out


_NAMED = _combined()


def tolerance(mz: float, ppm: float, mda: float) -> float:
    """Halbe Fensterbreite in m/z: ``ppm`` des Wertes, mindestens ``mda`` Millidalton."""
    return max(mz * ppm * 1e-6, mda * 1e-3)


def _check(peaks, ppm: float, mda: float) -> None:
    if not (np.isfinite([ppm, mda]).all() and ppm >= 0 and mda >= 0 and (ppm or mda)):
        raise ValueError("Toleranz muss positiv sein")
    for m in peaks:
        if not (np.isfinite(m) and m > 0):
            raise ValueError("m/z muss positiv sein")


def ion_of(formula: dict[str, int], name: str) -> tuple[dict[str, int], int]:
    """(Summenformel des Vorläuferions, Ladung) für einfach geladene Ionen aus ``core.ADDUCTS``."""
    _, z = core.adduct(name)
    if abs(z) != 1:
        raise ValueError("Nur einfach geladene Vorläufer werden ausgewertet")
    return core.ion(formula, name), z


@dataclass
class FormulaHit:
    formula: dict[str, int]  # Fragmention
    mz: float  # berechnet
    ppm: float  # (gemessen − berechnet)/berechnet · 10⁶
    dbe: float
    even: bool  # geradelektronisch (halbzahlige DBE)
    loss: dict[str, int]  # Vorläuferion − Fragmention
    loss_name: str  # Name aus der Liste, sonst Formel; "" = Vorläufer selbst
    plausible: bool  # Neutralverlust valenzmäßig möglich
    charge: int = 1

    @property
    def text(self) -> str:
        return core.hill(self.formula) + ("+" if self.charge > 0 else "−") + ("" if self.even else "•")


def formula_hits(peaks: list[float], precursor_ion: dict[str, int], charge: int = 1, ppm: float = 5.0,
                 mda: float = 1.0) -> list[list[FormulaHit]]:
    """Je Peak alle Teilformeln des Vorläuferions, deren exakte Ionenmasse (Atommassen − z · Elektronenmasse) im
    Fenster liegt, DBE ≥ −0,5. Sortiert: möglicher Neutralverlust zuerst, dann nach |ppm|. Ein Na aus [M+Na]+ darf im
    Fragment enthalten sein oder fehlen (normale Teilformel)."""
    _check(peaks, ppm, mda)
    els = [e for e in precursor_ion if e != "H" and precursor_ion[e] > 0]
    n_h = precursor_ion.get("H", 0)
    size = int(np.prod([precursor_ion[e] + 1 for e in els], dtype=float))
    if size > MAX_COMBOS:
        raise ValueError("Vorläuferformel zu groß für die Aufzählung aller Teilformeln")
    grid = np.indices([precursor_ion[e] + 1 for e in els]).reshape(len(els), -1).T if els else np.zeros((1, 0), int)
    heavy = grid @ np.array([core.MONO[e] for e in els])
    out = []
    for found in peaks:
        tol = tolerance(found, ppm, mda)
        atoms = found + charge * core.ELECTRON  # Atommasse des Ions
        h = np.clip(np.rint((atoms - heavy) / core.MONO["H"]), 0, n_h).astype(int)
        hits = []
        for i in np.flatnonzero(np.abs(heavy + h * core.MONO["H"] - atoms) <= tol):
            f = {e: int(k) for e, k in zip(els, grid[i]) if k}
            if h[i]:
                f["H"] = int(h[i])
            if not f or core.dbe(f) < -0.5:
                continue
            calc = core.mass(f) - charge * core.ELECTRON
            loss = {e: k - f.get(e, 0) for e, k in precursor_ion.items() if k - f.get(e, 0)}
            name = _NAMED.get(frozenset(loss.items()), "")
            hits.append(FormulaHit(f, calc, core.ppm(found, calc), core.dbe(f), core.dbe(f) % 1 != 0, loss,
                                   name or core.hill(loss), not loss or bool(name) or core.dbe(loss) >= 0, charge))
        hits.sort(key=lambda c: (not c.plausible, abs(c.ppm)))
        out.append(hits)
    return out


def loss_by_mass(precursor_mz: float, found: float, ppm: float = 5.0, mda: float = 1.0) -> str:
    """Name des Neutralverlusts allein aus der m/z-Differenz (ohne Summenformel); "" = keiner in der Liste."""
    d = precursor_mz - found
    # beide m/z tragen ihren Fehler: Fenster auf den Vorläufer bezogen
    tol = tolerance(precursor_mz, ppm, mda)
    best = min(((abs(core.mass(dict(f)) - d), n) for f, n in _NAMED.items()), default=(np.inf, ""))
    return best[1] if best[0] <= tol else ""


# ----------------------------------------------------------------------------- Teilstrukturen

@dataclass
class SubHit:
    atoms: tuple[int, ...]  # Atomindizes (RDKit, Schweratome)
    bonds_broken: int
    h_shift: int  # H gegenüber dem Stück im Molekül
    cost: float
    ppm: float
    smiles: str
    carrier: str  # "" (Proton/Hydrid in h_shift) oder "Na"/"Cl"


def _mol(smiles: str):
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    m = Chem.MolFromSmiles(smiles.strip()) if smiles.strip() else None
    if m is None:
        raise ValueError("SMILES nicht lesbar.")
    if len(Chem.GetMolFrags(m)) > 1:
        raise ValueError("Salze und Gemische nicht auswertbar: nur eine zusammenhängende Struktur angeben")
    return m


def _symbol(atom) -> str:
    sym, iso = atom.GetSymbol(), atom.GetIsotope()
    if iso:
        sym = "D" if (sym, iso) == ("H", 2) else f"{iso}{sym}"
    if sym not in core.MONO:
        raise ValueError(f"Element nicht unterstützt: {sym}")
    return sym


def smiles_formula(smiles: str) -> dict[str, int]:
    """Summenformel zum SMILES (mit allen H)."""
    f: dict[str, int] = {}
    for a in _mol(smiles).GetAtoms():
        s = _symbol(a)
        f[s] = f.get(s, 0) + 1
        h = a.GetTotalNumHs()
        if h:
            f["H"] = f.get("H", 0) + h
    return f


def _fragments(m) -> dict[tuple[int, ...], int]:
    """Alle Atommengen, die durch Bruch von 0, 1 oder 2 Bindungen als zusammenhängendes Stück entstehen
    → kleinste Zahl gebrochener Bindungen."""
    n = m.GetNumAtoms()
    if n > MAX_HEAVY or m.GetNumBonds() > MAX_BONDS:
        raise ValueError(f"Molekül zu groß für Teilstrukturen (höchstens {MAX_HEAVY} Schweratome, "
                         f"{MAX_BONDS} Bindungen)")
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds()]
    out: dict[tuple[int, ...], int] = {}
    for k in (0, 1, 2):
        for cut in combinations(range(len(bonds)), k):
            parent = list(range(n))

            def find(i):
                while parent[i] != i:
                    parent[i] = parent[parent[i]]
                    i = parent[i]
                return i

            for j, (a, b) in enumerate(bonds):
                if j not in cut:
                    parent[find(a)] = find(b)
            parts: dict[int, list[int]] = {}
            for i in range(n):
                parts.setdefault(find(i), []).append(i)
            for p in parts.values():
                key = tuple(p)
                if key not in out:  # k steigt, der erste Fund hat die wenigsten Brüche
                    out[key] = sum((a in p) != (b in p) for a, b in bonds)
    return out


def substructure_hits(peaks: list[float], smiles: str, adduct: str = "[M+H]+", ppm: float = 5.0,
                      mda: float = 1.0) -> list[SubHit | None]:
    """Je Peak die günstigste mögliche Teilstruktur (wenigste Brüche und H-Verschiebungen, dann |ppm|) oder None.
    Ion = Stück wie im Molekül ± bis zu 2 H, bei [M+Na]+/[M+Cl]- wahlweise mit dem Na/Cl."""
    from rdkit import Chem

    _check(peaks, ppm, mda)
    m = _mol(smiles)
    delta, z = core.adduct(adduct)
    if abs(z) != 1:
        raise ValueError("Nur einfach geladene Vorläufer werden ausgewertet")
    frags = _fragments(m)
    keys = list(frags)
    base = np.array([sum(core.MONO[_symbol(a)] + a.GetTotalNumHs() * core.MONO["H"]
                         for a in map(m.GetAtomWithIdx, k)) for k in keys])
    broken = np.array([frags[k] for k in keys])
    n_h = np.array([sum(m.GetAtomWithIdx(i).GetTotalNumHs() for i in k) for k in keys])
    # (Träger, erwartete H-Verschiebung): Proton bzw. abgegebenes H steckt in der Verschiebung
    carriers = [("", 1 if z > 0 else -1)] + [(el, 0) for el in ("Na", "Cl", "K") if delta.get(el)]
    out: list[SubHit | None] = []
    for found in peaks:
        tol = tolerance(found, ppm, mda)
        best = None
        for carrier, expect in carriers:
            extra = core.MONO[carrier] if carrier else 0.0
            for shift in range(-MAX_SHIFT, MAX_SHIFT + 1):
                calc = base + extra + shift * core.MONO["H"] - z * core.ELECTRON
                ok = (np.abs(calc - found) <= tol) & (n_h + shift >= 0)
                for i in np.flatnonzero(ok):
                    cost = float(broken[i]) + 0.5 * abs(shift - expect)
                    key = (cost, abs(core.ppm(found, calc[i])), len(keys[i]))
                    if best is None or key < best[0]:
                        best = (key, int(i), shift, carrier, core.ppm(found, calc[i]))
        if best is None:
            out.append(None)
            continue
        (cost, _, _), i, shift, carrier, dev = best
        atoms = keys[i]
        smi = Chem.MolFragmentToSmiles(m, atomsToUse=list(atoms), canonical=True) if len(atoms) < m.GetNumAtoms() \
            else Chem.MolToSmiles(m)
        out.append(SubHit(atoms, int(broken[i]), shift, cost, dev, smi, carrier))
    return out


def highlight_svg(smiles: str, atoms: tuple[int, ...] = (), width: int = 360, height: int = 260) -> str:
    """Strukturbild; die Atome der Teilstruktur und die Bindungen dazwischen sind hervorgehoben."""
    from rdkit.Chem import rdDepictor
    from rdkit.Chem.Draw import rdMolDraw2D

    m = _mol(smiles)
    rdDepictor.Compute2DCoords(m)
    sel = set(atoms)
    bonds = [b.GetIdx() for b in m.GetBonds() if b.GetBeginAtomIdx() in sel and b.GetEndAtomIdx() in sel]
    d = rdMolDraw2D.MolDraw2DSVG(width, height)
    d.drawOptions().clearBackground = False
    rdMolDraw2D.PrepareAndDrawMolecule(d, m, highlightAtoms=list(sel), highlightBonds=bonds)
    d.FinishDrawing()
    return d.GetDrawingText()


# ----------------------------------------------------------------------------- Vergleich

def explained(intensities: list[float], hit: list[bool], peaks: list[float], precursor_mz: float | None = None,
              ppm: float = 5.0, mda: float = 1.0) -> float | None:
    """Anteil der Intensität (0…1), zu der es eine Zuordnung gibt, ohne den Vorläuferpeak (den erklärt jede
    Struktur gleicher Formel). None, wenn außer ihm nichts da ist."""
    keep = [not (precursor_mz and abs(m - precursor_mz) <= tolerance(precursor_mz, ppm, mda)) for m in peaks]
    total = sum(i for i, k in zip(intensities, keep) if k)
    return sum(i for i, h, k in zip(intensities, hit, keep) if h and k) / total if total > 0 else None


def cosine(a: list[tuple[float, float]], b: list[tuple[float, float]], ppm: float = 10.0,
           mda: float = 5.0) -> tuple[float, int]:
    """(Kosinus, Zahl gemeinsamer Peaks) zweier Peaklisten (m/z, Intensität). Gewicht √Intensität; Zuordnung
    gierig nach dem größten Produkt, jeder Peak höchstens einmal, Abstand höchstens die Toleranz."""
    def vec(p):
        arr = np.array([(m, i) for m, i in p if np.isfinite(m) and np.isfinite(i) and i > 0], float).reshape(-1, 2)
        return arr[:, 0], np.sqrt(arr[:, 1])

    (xa, wa), (xb, wb) = vec(a), vec(b)
    if not len(xa) or not len(xb):
        raise ValueError("Zum Vergleich braucht jedes Spektrum mindestens einen Peak")
    pairs = sorted(((wa[i] * wb[j], i, j) for i in range(len(xa)) for j in range(len(xb))
                    if abs(xa[i] - xb[j]) <= tolerance(xa[i], ppm, mda)), reverse=True)
    ua, ub, s = set(), set(), 0.0
    for v, i, j in pairs:
        if i not in ua and j not in ub:
            ua.add(i)
            ub.add(j)
            s += v
    return float(min(1.0, s / (np.linalg.norm(wa) * np.linalg.norm(wb)))), len(ua)


def mgf_precursor(path: Path) -> float | None:
    """``PEPMASS`` des ersten Spektrums einer MGF-Datei (nur das wird gelesen, siehe ``core.read_mgf``)."""
    for line in Path(path).read_text(encoding="utf-8-sig", errors="replace").splitlines():
        line = line.strip()
        if line.upper() == "END IONS":
            return None
        if line.upper().startswith("PEPMASS="):
            try:
                v = float(line.split("=", 1)[1].split()[0])
            except (ValueError, IndexError):
                return None
            return v if np.isfinite(v) and v > 0 else None
    return None
