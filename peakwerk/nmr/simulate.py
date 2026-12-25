"""1H-Spektrum aus einer SMILES-Struktur simulieren (1. Ordnung, stark gekoppelte Gruppen mit Spin-Hamilton), ohne Oberfläche.

Je Äquivalenzklasse (``chem.environments``): Verschiebung, H-Zahl, Kopplungen über 3 Bindungen (H–C–C–H) zu den
H der Nachbar-C, bei Aromaten zusätzlich meta (4J). Multiplett = Produkt der Aufspaltungen je Partnergruppe.

Klassen, deren Kopplung Δν/J < 10 hat, bilden zusammenhängend ein Spinsystem (je H ein Spin, höchstens 8 Spins) und
werden mit ``spinsys.lines`` gerechnet (AB, ABX, AA'BB': Dacheffekt); schwächer gekoppelte Partner spalten die Linien
danach in 1. Ordnung auf. Größere Gruppen bleiben 1. Ordnung mit Hinweis „höhere Ordnung“.

shortcut: Klassen sind magnetisch äquivalent (keine Kopplung innerhalb; geminale nur bei endständigem =CH2 mit verschiedenen H), Spinsystem je Gruppe ohne
Zuordnung der Linien je Spin (nächste Verschiebung); δ = ``h1net.predict`` (Netzkopf ``h1net.npz`` über Schalentabelle ``hose1h.json.gz`` aus nmrshiftdb2 und Inkrementregeln), sonst Median aus ``bereiche.json`` (fein, grob), sonst Bereichsmitte; J sind Mittelwerte
(Alken: Ring cis 10 Hz, sonst trans 16 Hz, ohne Stereo-Auswertung; endständiges =CH2: trans 17, cis 10, geminal 1,5 Hz;
übrige geminale H und Fernkopplungen außer aromatisch meta fehlen; Heteroaromaten wie Benzol); austauschbare H (OH, NH, SH) breites Singulett ohne
Kopplung; nachrüsten mit einer Spin-Hamilton-Rechnung, wenn Dacheffekte stören.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from math import comb

import numpy as np

from .. import chem
from . import bereiche, core, h1net, hose, increments

J_ALIPH, J_ORTHO, J_META, J_CIS, J_TRANS, J_ALDEHYD = 7.0, 7.8, 1.8, 10.0, 16.0, 2.5
J_TRANS_VINYL, J_GEM = 17.0, 1.5  # endständiges =CH2
BREIT = "breit, lösungsmittelabhängig"  # Quelle/Hinweis austauschbarer H
BREIT_HZ = 25.0  # Halbwertsbreite austauschbarer H
_NAMEN = {1: "d", 2: "t", 3: "q", 4: "quint", 5: "sext", 6: "sept"}


@dataclass
class SimEnv:
    atoms: tuple[int, ...]  # Atome (C bzw. O/N/S) der Klasse
    label: str
    delta: float  # ppm
    n: int  # H-Zahl
    text: str  # z. B. "dd, J = 7,8/1,8 Hz"
    groups: list[tuple[int, float]] = field(default_factory=list)  # (Zahl Nachbar-H, J in Hz)
    lines: list[tuple[float, float]] = field(default_factory=list)  # (ppm, relative Höhe, Summe 1)
    exchangeable: bool = False
    note: str = ""
    sd: float | None = None  # ppm, ohne Angabe None
    source: str = ""  # "Schalentabelle", "Inkrementregel", "Gruppenmedian", "Bereichsmitte" oder ``BREIT``

    def span(self) -> tuple[float, float]:
        xs = [x for x, _ in self.lines]
        return min(xs), max(xs)


@dataclass
class Simulation:
    ppm: np.ndarray
    y: np.ndarray  # Fläche je ppm = H-Zahl (Einheit: H/ppm)
    envs: list[SimEnv]
    mhz: float
    hints: list[str] = field(default_factory=list)

    def env_at(self, x: float, tol_hz: float = 6.0) -> SimEnv | None:
        """Umgebung, deren Multiplett (± tol_hz) bei x liegt; bei mehreren die nächste."""
        t = tol_hz / self.mhz
        hit = [e for e in self.envs if e.span()[0] - t <= x <= e.span()[1] + t]
        return min(hit, key=lambda e: abs(e.delta - x), default=None)


def _in_ring(mol: chem.Mol, a: int, b: int) -> bool:
    """Liegt die Bindung a–b in einem Ring (b ohne diese Bindung von a aus erreichbar)?"""
    seen, todo = {a}, [n for n, _ in mol.atoms[a].nbrs if n != b]
    while todo:
        i = todo.pop()
        if i == b:
            return True
        if i not in seen:
            seen.add(i)
            todo += [n for n, _ in mol.atoms[i].nbrs]
    return False


def _pairs(mol: chem.Mol, c: int) -> list[tuple[int, int, float]]:
    """(Partneratom j, Zahl seiner H, J) für das H-tragende Atom c; gleiche Klasse koppelt nicht (magnetisch äquivalent)."""
    cls, a, out = mol.classes, mol.atoms[c], []
    for j, order in a.nbrs:
        b = mol.atoms[j]
        if b.el != "C" or not b.h or cls[j] == cls[c]:
            continue
        if chem._is_carbonyl(mol, c) or chem._is_carbonyl(mol, j):  # Aldehyd-H
            out.append((j, b.h, J_ALDEHYD))
        elif a.arom and b.arom:
            out.append((j, b.h, J_ORTHO))
        elif order == 2 and b.h == 2:  # CH=CH2: dd (cis und trans)
            out += [(j, 1, J_CIS), (j, 1, J_TRANS)]
        elif order == 2 and a.h == 2:  # =CH2: beide H als ein Signal, cis/trans gemittelt
            out.append((j, b.h, (J_CIS + J_TRANS) / 2))
        elif order == 2:
            out.append((j, b.h, J_CIS if _in_ring(mol, c, j) else J_TRANS))
        else:
            out.append((j, b.h, J_ALIPH))
    if a.arom and a.el == "C":  # meta (4J) über einen aromatischen Zwischenatom
        meta = set()
        for x, _ in a.nbrs:
            if mol.atoms[x].arom:
                for k, _ in mol.atoms[x].nbrs:
                    if k != c and mol.atoms[k].arom and mol.atoms[k].h and cls[k] != cls[c] and k not in dict(a.nbrs):
                        meta.add(k)
        out += [(k, mol.atoms[k].h, J_META) for k in sorted(meta)]
    return out


def _unit_pairs(mol: chem.Mol, u: int, split: set[int]) -> list[tuple[int, int, float]]:
    """Wie ``_pairs`` für die H-Gruppe ``u``. Ein Atom in ``split`` (=CH2 mit zwei verschiedenen H) hat zwei Gruppen:
    ``c`` (cis zum Rest, also trans zum H des Partner-C) und ``c + len(mol.atoms)``."""
    n = len(mol.atoms)
    part, c = divmod(u, n)
    out, done = [], set()
    for j, nh, J in _pairs(mol, c):
        if c in split:
            out.append((j, nh, J_CIS if part else J_TRANS_VINYL))
        elif j in split:
            if j not in done:  # ``_pairs`` nennt j für CH=CH2 zweimal
                out += [(j, 1, J_TRANS_VINYL), (j + n, 1, J_CIS)]
                done.add(j)
        else:
            out.append((j, nh, J))
    if c in split:
        out.append((c + (1 - part) * n, 1, J_GEM))
    return out


def _couplings(pairs: list[tuple[int, int, float]], cls: dict[int, int]) -> list[tuple[int, int, float]]:
    """(Klasse des Partners, Zahl H, J): Partner gruppenweise aus ``_unit_pairs``, je Klasse und J summiert."""
    agg: dict[tuple[int, float], int] = {}
    for j, nh, J in pairs:
        agg[cls[j], J] = agg.get((cls[j], J), 0) + nh
    return [(k, n, J) for (k, J), n in agg.items()]


def _merge(groups: list[tuple[int, float]]) -> list[tuple[int, float]]:
    """Gruppen mit gleichem J (auf 0,1 Hz) zusammenfassen, größtes J zuerst."""
    m: dict[float, int] = {}
    for n, J in groups:
        m[round(J, 1)] = m.get(round(J, 1), 0) + n
    return sorted(((n, J) for J, n in m.items()), key=lambda g: -g[1])


def _text(groups: list[tuple[int, float]]) -> str:
    if not groups:
        return "s"
    if any(n > 6 for n, _ in groups):
        return "m, J ≈ " + "/".join(f"{J:.1f}" for _, J in groups).replace(".", ",") + " Hz"
    return "".join(_NAMEN[n] for n, _ in groups) + ", J = " + "/".join(f"{J:.1f}" for _, J in groups).replace(".", ",") + " Hz"


def _lines(groups: list[tuple[int, float]]) -> list[tuple[float, float]]:
    """Linien (Versatz in Hz, relative Höhe) als Faltung der Binomialmuster je Gruppe."""
    out = {0.0: 1.0}
    for n, J in groups:
        new: dict[float, float] = {}
        for off, w in out.items():
            for k in range(n + 1):
                x = round(off + (k - n / 2) * J, 4)
                new[x] = new.get(x, 0.0) + w * comb(n, k)
        out = new
    tot = sum(out.values())
    return sorted((x, w / tot) for x, w in out.items())


MAX_SPINS = 8  # Grenze von ``spinsys.lines``


def _strong_groups(raw: dict[int, list[tuple[int, int, float]]], delta: dict[int, float], mhz: float) -> list[set[int]]:
    """Zusammenhangskomponenten (≥ 2 Klassen) der Kopplungen mit Δν/J < 10 (Spektrum nicht mehr erster Ordnung)."""
    adj: dict[int, set[int]] = {}
    for k, lst in raw.items():
        for l, _, J in lst:
            if l in raw and abs(delta[k] - delta[l]) * mhz < 10 * J:
                adj.setdefault(k, set()).add(l)
                adj.setdefault(l, set()).add(k)
    seen, out = set(), []
    for k in adj:
        if k in seen:
            continue
        comp, todo = set(), [k]
        while todo:
            i = todo.pop()
            if i not in comp:
                comp.add(i)
                todo += adj[i]
        seen |= comp
        out.append(comp)
    return out


def _group_lines(ks: set[int], units: dict[int, list[int]], nh_of: dict[int, int], cls: dict[int, int],
                 upairs: dict[int, list[tuple[int, int, float]]], delta: dict[int, float], mhz: float) -> dict[int, list[tuple[float, float]]] | None:
    """Spinsystem aus allen H der Klassen ``ks`` (je H ein Spin) mit ``spinsys.lines`` rechnen; je Klasse
    Linien (Versatz in ppm von δ der Klasse, Summe 1) oder None bei mehr als ``MAX_SPINS`` Spins.

    shortcut: Linien werden der Klasse mit der nächsten Verschiebung zugeordnet (spinsys liefert sie nicht je Spin),
    bei stark gemischten Linien (z. B. AB2 bei kleinem Δν) ist die Zuordnung ungefähr; nachrüsten mit Intensitäten je Spin.
    Geminale und gleichklassige Kopplungen fehlen wie in der 1. Ordnung."""
    from . import spinsys
    atoms = sorted(a for k in ks for a in units[k] if nh_of[a])
    base, n = {}, 0
    for a in atoms:
        base[a] = n
        n += nh_of[a]
    if n > MAX_SPINS:
        return None
    d0 = float(np.mean([delta[k] for k in ks]))
    nu, J = np.zeros(n), np.zeros((n, n))
    for a in atoms:
        nu[base[a]:base[a] + nh_of[a]] = (delta[cls[a]] - d0) * mhz
    done: set[frozenset[int]] = set()  # Paar von der H-ärmeren Seite aus setzen (CH=CH2: cis/trans nur dort getrennt)
    for c in sorted(atoms, key=lambda a: (nh_of[a], a)):
        pairs, used = upairs[c], {}
        for j, nh, v in pairs:
            if j not in base or frozenset((c, j)) in done:
                continue
            s0 = used.get(j, 0)
            used[j] = s0 + nh
            for x in range(base[c], base[c] + nh_of[c]):
                for y in range(base[j] + s0, base[j] + min(s0 + nh, nh_of[j])):
                    J[x, y] = J[y, x] = v
        done.update(frozenset((c, j)) for j, _, _ in pairs)
    try:
        lines = spinsys.lines(nu, J)
    except ValueError:
        return None
    keys = list(ks)
    cen = np.array([(delta[k] - d0) * mhz for k in keys])
    nspin = np.array([sum(nh_of[a] for a in units[k]) for k in keys], float)
    f, w = np.array(lines).T
    dist = np.abs(f[:, None] - cen)
    near = dist < dist.min(axis=1, keepdims=True) + 1e-6  # gleiche Verschiebung: nach Spinzahl teilen
    share = w[:, None] * near * nspin / (near @ nspin)[:, None]
    pos = np.round(f, 3)
    out = {}
    for i, k in enumerate(keys):
        xs, inv = np.unique(pos[near[:, i]], return_inverse=True)
        sums = np.bincount(inv, share[near[:, i], i], len(xs))
        if sums.sum() <= 0:
            return None
        out[k] = list(zip(((xs - cen[i]) / mhz).tolist(), (sums / sums.sum()).tolist()))
    return out


def prepare(mol: chem.Mol, exchange: bool = False):
    """Klassen mit H vor dem Koppeln: δ, H-Gruppen, H je Gruppe, Gruppe→Klasse, Kopplungen je Atom und je Klasse,
    Umgebung und (Streuung, Quelle) je Klasse, dazu die austauschbaren H als fertige ``SimEnv``."""
    envs = [e for e in chem.environments(mol, "1H") if not (exchange and e.exchangeable)]
    n = len(mol.atoms)
    pred = {p["atom"]: p for p in h1net.predict(mol)} if any(not e.exchangeable for e in envs) else {}
    delta: dict[int, float] = {}  # Klasse -> δ (zweite Gruppe eines =CH2: Klasse + Atomzahl)
    units: dict[int, list[int]] = {}  # Klasse -> H-Gruppen (Atomindex, zweite Gruppe + Atomzahl)
    env_of: dict[int, chem.Env] = {}
    info: dict[int, tuple[float | None, str]] = {}  # Klasse -> (Streuung, Quelle)
    nh_of: dict[int, int] = {}  # H je Gruppe
    split: set[int] = set()
    rest: list[SimEnv] = []  # austauschbare H
    for e in envs:
        c = e.atoms[0]
        if e.exchangeable:
            d = (e.lo + e.hi) / 2
            rest.append(SimEnv(e.atoms, e.label, d, e.n, "s (breit)", [], [(d, 1.0)], True, BREIT, None, BREIT))
            continue
        p = pred.get(c)
        if p and p["shift"] is not None:
            d, sd, source = p["shift"], p["sd"], p["source"]
        else:  # Median aus nmrshiftdb2 (fein, grob), sonst Mitte des Bereichs
            d = (bereiche.median("1H", chem._fkey(mol, c) + chem._flag(mol, c), True)
                 or bereiche.median("1H", chem._skey(mol, c) + chem._flag(mol, c)))
            sd, source = hose.H_FLOOR[-1], "Gruppenmedian"
            if d is None:
                d, sd, source = (e.lo + e.hi) / 2, (e.hi - e.lo) / 2, "Bereichsmitte"
        two = increments.terminal(mol, c)
        half = (two[0] - two[1]) / 2 if two else 0.0
        if two:
            split.update(e.atoms)
        for part in range(2 if two else 1):
            k = mol.classes[c] + part * n
            delta[k], env_of[k], info[k] = d - half if part else d + half, e, (sd, source)
            units[k] = [a + part * n for a in e.atoms]
            nh_of.update({a + part * n: 1 if two else mol.atoms[a].h for a in e.atoms})
    cls = {u: k for k, us in units.items() for u in us}
    upairs = {u: _unit_pairs(mol, u, split) for u in cls}
    cls_all = dict(enumerate(mol.classes)) | cls  # Partner ohne eigene Umgebung behalten ihre Klasse
    raw = {k: _couplings(upairs[us[0]], cls_all) for k, us in units.items()}
    return delta, units, nh_of, cls, upairs, raw, env_of, info, rest


def outer_split(d: float, lines: list[tuple[float, float]], partners: list[tuple[int, int, float]], inside: set[int],
                mhz: float) -> list[tuple[float, float]]:
    """Linien einer Klasse aus dem Spinsystem (Versatz in ppm von d) durch schwach gekoppelte Partner außerhalb
    1. Ordnung aufspalten; Rückgabe (ppm, Höhe)."""
    ext = _lines(_merge([(n, J) for k, n, J in partners if n and k not in inside]))
    x, w = np.array(lines).T
    o, wo = np.array(ext).T
    xs, inv = np.unique(np.round(d + x[:, None] + o / mhz, 6), return_inverse=True)
    return list(zip(xs.tolist(), np.bincount(inv.ravel(), np.outer(w, wo).ravel(), len(xs)).tolist()))


def environments(mol: chem.Mol, mhz: float, exchange: bool = False) -> list[SimEnv]:
    """Simulierte Umgebungen (nach δ absteigend). ``exchange``: OH/NH/SH weglassen (D2O, CD3OD)."""
    delta, units, nh_of, cls, upairs, raw, env_of, info, rest = prepare(mol, exchange)
    glines: dict[int, list[tuple[float, float]]] = {}  # Klasse -> Linien (ppm, Summe 1) aus dem Spinsystem
    too_big: set[int] = set()
    gof: dict[int, set[int]] = {}
    for ks in _strong_groups(raw, delta, mhz):
        res = _group_lines(ks, units, nh_of, cls, upairs, delta, mhz)
        if res is None:
            too_big |= ks
        else:
            glines.update(res)
            gof.update({k: ks for k in ks})
    out = rest
    for k0, e in env_of.items():
        d = delta[k0]
        groups = _merge([(n, J) for _, n, J in raw[k0] if n])
        lines = [(d + x / mhz, w) for x, w in _lines(groups)]
        if k0 in glines:
            lines = outer_split(d, glines[k0], raw[k0], gof[k0], mhz)
        out.append(SimEnv(e.atoms, e.label, d, sum(nh_of[u] for u in units[k0]), _text(groups), groups, lines, False,
                          "höhere Ordnung, Darstellung ungefähr" if k0 in too_big else "", *info[k0]))
    return sorted(out, key=lambda x: -x.delta)


def simulate(mol: chem.Mol, mhz: float, fwhm_hz: float = 1.0, ppm: np.ndarray | None = None,
             exchange: bool = False) -> Simulation:
    """Spektrum auf der Achse ``ppm`` (Vorgabe: gesamter Bereich mit 0,2 Hz Schritt); Fläche je Umgebung = H-Zahl."""
    envs = environments(mol, mhz, exchange)
    if ppm is None:
        lo = min((e.span()[0] for e in envs), default=0.0) - 1.0
        hi = max((e.span()[1] for e in envs), default=10.0) + 1.0
        ppm = np.arange(hi, lo, -0.2 / mhz)
    hz = ppm * mhz
    y = np.zeros_like(hz)
    for e in envs:
        hw = (BREIT_HZ if e.exchangeable else fwhm_hz) / 2
        for x, w in e.lines:
            y += e.n * w * mhz * hw / np.pi / ((hz - x * mhz) ** 2 + hw ** 2)
    hints = sorted({f"{e.label}: {e.note}" for e in envs if e.note and not e.exchangeable})
    return Simulation(ppm, y, envs, mhz, hints)


def fit_scale(spec, mults=None) -> float:
    """Faktor, mit dem ``Simulation.y`` (H/ppm) auf die Einheit des gemessenen Spektrums passt: Integral je H aus den
    Multipletts (Median, robust gegen Überlagerung), ohne Multipletts zuerst automatisch ausgewertet; Einheit von
    ``core.integrate`` ist die Punktsumme, daher mal Punktabstand in ppm."""
    mults = mults or core.auto_analyse(spec)
    per_h = [m.integral / m.nh for m in mults if m.nh and m.integral > 0]
    return float(np.median(per_h)) * abs(float(spec.ppm[1] - spec.ppm[0])) if per_h else 1.0
