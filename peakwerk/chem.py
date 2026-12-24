"""Kleine Chemie-Bausteine ohne Fremdbibliothek: SMILES lesen, Summenformel, DBE, Äquivalenzklassen und
erwartete 1H-/13C-Verschiebungsbereiche je Umgebung. Gemeinsam für NMR (``nmr/structure.py``) und IR.

shortcut: eigener Parser (B C N O P S F Cl Br I, alle übrigen Elemente und H/D nur als Klammeratom, Ringe,
Verzweigungen, aromatische Kleinbuchstaben, koordinative Bindungen „->“ und „<-“); Stereo wird gelesen, aber nicht
ausgewertet, Ladungen werden gespeichert, aber nur für Hinweise genutzt; RDKit nur, wenn man mehr braucht (Stereozentren, Tautomere,
Hückel-Prüfung) und es im PyInstaller-Build läuft.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

from . import elemente
from .i18n import tr
from .nmr import bereiche

_VALENCE = {"B": (3,), "C": (4,), "N": (3, 5), "O": (2,), "P": (3, 5), "S": (2, 4, 6), "F": (1,), "Cl": (1,),
            "Br": (1,), "I": (1,), "Si": (4,), "Ge": (4,), "Sn": (4,), "Pb": (2, 4), "As": (3, 5), "Sb": (3, 5),
            "Se": (2, 4, 6), "Te": (2, 4, 6)}
# Alle übrigen Elemente (Metalle, Edelgase): keine Wertigkeit, keine implizite H-Auffüllung (nur als Klammeratom, z. B.
# [Na+], [Ag])
_METALS = frozenset(elemente.SYMBOLS) - set(_VALENCE) - {"H"}
# Isotope, die für H, C, N, O (Summenformel, Masse) verstanden werden; bei anderen Elementen wird die Angabe
# ignoriert (shortcut: natürliches Isotopengemisch, nachrüsten, wenn markierte Verbindungen mit z. B. 34S nötig sind)
_ISO_OK = {"H": (1, 2), "C": (12, 13), "N": (14, 15), "O": (16, 18)}
_ATOM = re.compile(r"\[(\d*)([A-Z][a-z]?|se|te|as|si|[bcnops])(@*(?:(?<=@)(?:TH|AL|SP|TB|OH)\d+)?)(?:H(\d*))?([+-]+\d*)?(?::\d+)?\]"
                   r"|Cl|Br|[BCNOPSFI]|[bcnops]|%\d\d|\d|->|<-|[-=#:/\\().]")
_HALOGEN = {"F": 3.3, "Cl": 2.2, "Br": 1.9, "I": 1.5}
# NMR-aktive Heterokerne (nur erkannt und benannt, ohne Satelliten)
_ACTIVE = {"Se": "77Se", "Si": "29Si", "Sn": "119Sn", "Te": "125Te", "Pb": "207Pb", "Ag": "109Ag", "Pt": "195Pt",
           "Cd": "113Cd", "Hg": "199Hg", "Rh": "103Rh", "Tl": "205Tl", "W": "183W", "Y": "89Y"}


@dataclass
class Atom:
    el: str
    arom: bool = False
    h: int = 0  # sichtbare H (Protium)
    explicit_h: int | None = None
    nbrs: list[tuple[int, float]] = field(default_factory=list)  # (Index, Bindungsordnung; aromatisch 1.5, koordinativ 0)
    charge: int = 0
    iso: int | None = None  # Massenzahl aus dem Klammeratom, z. B. 13 bei [13C]
    d: int = 0  # Zahl der Deuterium-Atome, die an diesem Atom hängen (zählen nicht als sichtbares H)
    stereo: bool = False  # „@“ im SMILES gelesen


@dataclass
class Mol:
    atoms: list[Atom]  # nur der organische Hauptteil (bei Salzen/Gemischen mit „.“)
    classes: list[int] = field(default_factory=list)  # Äquivalenzklasse je Atom
    extra: dict[str, int] = field(default_factory=dict)  # Elementzahlen der übrigen Teile (Gegenionen, Lösungsmittel)
    hints: list[str] = field(default_factory=list)  # Hinweise für die Oberfläche
    nuclei: list[str] = field(default_factory=list)  # NMR-aktive Heterokerne, z. B. "77Se"


def _charge(t: str | None) -> int:
    if not t:
        return 0
    n = int(t.lstrip("+-") or len(t))
    return n if t[0] == "+" else -n


def parse_smiles(smiles: str) -> Mol:
    """SMILES -> Mol (nur Schweratome, H als Zahl je Atom, Klassen gesetzt). ``ValueError`` bei Fehlern.
    Mit „.“ (Salz, Gemisch) enthält ``atoms`` nur den Hauptteil (meiste C); die übrigen Teile stehen in ``extra``
    (für die Summenformel) und in ``hints``."""
    s = smiles.strip()
    if not s or "".join(m.group(0) for m in _ATOM.finditer(s)) != s:
        raise ValueError(f"SMILES nicht lesbar: {smiles!r}")
    atoms: list[Atom] = []
    comp: list[int] = []  # Teil („.“-getrennt) je Atom
    stack: list[int] = []
    rings: dict[str, tuple[int, float | None]] = {}
    prev, bond, part = -1, None, 0

    def link(a: int, b: int, order: float | None) -> None:
        if a < 0 or a == b or any(j == b for j, _ in atoms[a].nbrs):
            raise ValueError("Ungültiger Ringschluss im SMILES.")
        o = order if order is not None else 1.5 if atoms[a].arom and atoms[b].arom else 1.0
        atoms[a].nbrs.append((b, o))
        atoms[b].nbrs.append((a, o))

    for m in _ATOM.finditer(s):
        t = m.group(0)
        if t in ("-", "=", "#", ":", "->", "<-"):
            if prev < 0 or bond is not None:
                raise ValueError("Ungültige Bindung im SMILES.")
            bond = {"-": 1.0, "=": 2.0, "#": 3.0, ":": 1.5, "->": 0.0, "<-": 0.0}[t]
        elif t in "/\\.":
            if t == ".":
                if stack or rings or bond is not None:
                    raise ValueError(f"SMILES nicht lesbar (Ring/Klammer offen): {smiles!r}")
                prev, part = -1, part + 1
        elif t == "(":
            if prev < 0 or bond is not None:
                raise ValueError("Ungültige Verzweigung im SMILES.")
            stack.append(prev)
        elif t == ")":
            if not stack or stack[-1] == prev or bond is not None:
                raise ValueError("Ungültige Klammer im SMILES.")
            prev = stack.pop()
        elif t[0] in "%0123456789":
            if prev < 0:
                raise ValueError("Ring ohne Atom im SMILES.")
            if t in rings:
                j, ob = rings.pop(t)
                link(prev, j, ob if bond is None else bond)
            else:
                rings[t] = (prev, bond)
            bond = None
        else:
            if t[0] == "[":
                sym = m.group(2)
                a = Atom(sym.capitalize(), sym.islower(), explicit_h=int(m.group(4) or 1) if m.group(4) is not None else 0,
                         charge=_charge(m.group(5)), iso=int(m.group(1)) if m.group(1) else None, stereo=bool(m.group(3)))
            else:
                a = Atom(t.capitalize(), t.islower())
            if a.el not in _VALENCE and a.el not in _METALS and a.el != "H":
                raise ValueError(f"Element nicht unterstützt: {a.el}")
            if a.iso and a.el in _ISO_OK and a.iso not in _ISO_OK[a.el]:
                raise ValueError(f"Isotop nicht unterstützt: {a.iso}{a.el}")
            atoms.append(a)
            comp.append(part)
            if prev >= 0:
                link(prev, len(atoms) - 1, bond)
            prev, bond = len(atoms) - 1, None
    if rings or stack or not atoms or bond is not None or prev < 0:
        raise ValueError(f"SMILES nicht lesbar (Ring/Klammer offen): {smiles!r}")
    for a in atoms:
        if a.explicit_h is not None:
            a.h = a.explicit_h
        elif a.arom and a.el != "C":
            a.h = 0  # aromatisches n, s, o, p trägt H nur als Klammeratom ([nH]); sonst bekämen Thiophen und Coffein H
        else:
            used = int(sum(o for _, o in a.nbrs))
            a.h = max(0, next((v for v in _VALENCE[a.el] if v >= used), _VALENCE[a.el][-1]) - used)
    hints: list[str] = []
    nuclei = list(dict.fromkeys(_ACTIVE[a.el] for a in atoms if a.el in _ACTIVE))
    if nuclei:
        hints.append("NMR-aktive Kerne: " + ", ".join(nuclei))
    if any(a.iso and a.el not in _ISO_OK for a in atoms):
        hints.append("Isotopenangabe außer H, C, N, O ignoriert (natürliches Isotopengemisch).")
    # [H] und [2H] an einem Schweratom: als H bzw. D an das Nachbaratom hängen (D ist im 1H-Spektrum unsichtbar)
    folded = {i for i, a in enumerate(atoms) if a.el == "H" and len(a.nbrs) == 1 and atoms[a.nbrs[0][0]].el != "H"}
    for i in folded:
        nb = atoms[atoms[i].nbrs[0][0]]
        if atoms[i].iso == 2:
            nb.d += 1
        else:
            nb.h += 1
    if any(a.stereo and a.h + a.d >= 2 for a in atoms):
        hints.append("Stereo-Angabe an einem Atom mit zwei oder mehr H hat keine Bedeutung und wird ignoriert.")
    parts: dict[int, list[int]] = {}
    for i in range(len(atoms)):
        if i not in folded:
            parts.setdefault(comp[i], []).append(i)
    # Hauptteil: meiste C, dann meiste Schweratome, dann der erste
    main = max(parts, key=lambda c: (sum(atoms[i].el == "C" for i in parts[c]), len(parts[c]), -c))
    extra: dict[str, int] = {}
    others = []
    for c, idx in parts.items():
        if c != main:
            sub = _sub(atoms, idx)
            for k, v in _counts(sub).items():
                extra[k] = extra.get(k, 0) + v
            others.append(_text(_counts(sub)) + _charge_text(sum(a.charge for a in sub)))
    if others:
        hints.append("Weitere Teile (nicht in der Zuordnung): " + ", ".join(others))
    net = sum(a.charge for a in atoms)
    if net:
        hints.append(f"Nettoladung {_charge_text(net)} ohne Gegenion, so übernommen.")
    keep = _sub(atoms, parts[main])
    return Mol(keep, _classes(keep), extra, hints, nuclei)


def _sub(atoms: list[Atom], idx: list[int]) -> list[Atom]:
    """Teilliste mit neu nummerierten Nachbarn (verworfene Nachbarn, z. B. angehängtes H/D, entfallen)."""
    new = {old: n for n, old in enumerate(idx)}
    return [Atom(atoms[i].el, atoms[i].arom, atoms[i].h, atoms[i].explicit_h,
                 [(new[j], o) for j, o in atoms[i].nbrs if j in new], atoms[i].charge, atoms[i].iso, atoms[i].d,
                 atoms[i].stereo) for i in idx]


def _charge_text(q: int) -> str:
    return "" if not q else ("+" if q > 0 else "−") if abs(q) == 1 else f"{abs(q)}{'+' if q > 0 else '−'}"


def _key(a: Atom) -> str:
    if a.el == "H" and a.iso == 2:
        return "D"
    return f"[{a.iso}{a.el}]" if (a.el, a.iso) in (("C", 13), ("N", 15), ("O", 18)) else a.el


def _counts(atoms: list[Atom]) -> dict[str, int]:
    n: dict[str, int] = {}
    for a in atoms:
        n[_key(a)] = n.get(_key(a), 0) + 1
        n["H"] = n.get("H", 0) + a.h
        n["D"] = n.get("D", 0) + a.d
    return {k: v for k, v in n.items() if v}


def _text(n: dict[str, int]) -> str:
    """Hill-Reihenfolge: C, H, D, dann alphabetisch (ohne C alles alphabetisch)."""
    first = [k for k in ("C", "[13C]", "H", "D") if k in n] if "C" in n or "[13C]" in n else []
    order = first + sorted(k for k in n if k not in first)
    return "".join(f"{k}{n[k] if n[k] > 1 else ''}" for k in order)


def _classes(atoms: list[Atom]) -> list[int]:
    """Morgan-artige Verfeinerung: gleiche Klasse = gleiche Umgebung (topologisch)."""
    key = [(a.el, a.arom, a.h, a.d, a.iso, a.charge, len(a.nbrs)) for a in atoms]
    cls = _relabel(key)
    while True:
        new = _relabel([(cls[i], tuple(sorted((o, cls[j]) for j, o in a.nbrs))) for i, a in enumerate(atoms)])
        if len(set(new)) == len(set(cls)):
            return cls
        cls = new


def _relabel(keys: list) -> list[int]:
    ids = {k: n for n, k in enumerate(sorted(set(keys), key=repr))}
    return [ids[k] for k in keys]


def formula(mol: Mol) -> str:
    """Summenformel nach Hill (C, H, D, dann alphabetisch), bei Salzen/Gemischen die Gesamtformel (Hauptteil + ``extra``)."""
    n = dict(_counts(mol.atoms))
    for k, v in mol.extra.items():
        n[k] = n.get(k, 0) + v
    return _text(n)


def formula_main(mol: Mol) -> str:
    """Summenformel nur des Hauptteils (ohne Gegenionen und Lösungsmittel)."""
    return _text(_counts(mol.atoms))


def count(mol: Mol, el: str) -> int:
    return sum(a.h + a.d if el == "H" else a.el == el for a in mol.atoms)


def visible_h(mol: Mol, exchange: bool) -> int:
    """H, die im 1H-Spektrum erscheinen: alle, oder bei ``exchange`` (D2O, CD3OD) nur die nicht an O, N, S
    gebundenen – OH, NH, SH tauschen dort gegen D aus."""
    return sum(a.h for a in mol.atoms if not (exchange and a.el in ("O", "N", "S")))


# Beitrag je Atom zu den Doppelbindungsäquivalenten: (Wertigkeit − 2) / 2; H, D, Halogene und Alkalimetalle −½,
# übrige Metalle nach ``elemente.VALENCE``
_DBE = {"C": 1.0, "Si": 1.0, "Ge": 1.0, "Sn": 1.0, "Pb": 1.0, "N": 0.5, "P": 0.5, "B": 0.5, "As": 0.5, "Sb": 0.5,
        "Li": -0.5, "Na": -0.5, "K": -0.5, **{x: v / 2 - 1 for x, v in elemente.VALENCE.items()}, **{x: -0.5 for x in _HALOGEN}}


def dbe(mol: Mol) -> float:
    """Doppelbindungsäquivalente des Hauptteils (1 + Σ (Wertigkeit − 2) / 2; O, S, Se, Te, Mg … zählen 0;
    eine Ladung zählt ±½, damit z. B. NH4+ und Acetat wie die neutralen Formeln gelten)."""
    return 1 + sum(_DBE.get(a.el, 0.0) - 0.5 * (a.h + a.d) + 0.5 * a.charge for a in mol.atoms)


# ----------------------------------------------------------------------------- Umgebungen und Bereiche

@dataclass
class Env:
    nucleus: str  # "1H" oder "13C"
    label: str  # z. B. "CH3 an CH"
    n: int  # H-Zahl der Klasse (1H) bzw. Zahl der Atome (13C)
    lo: float
    hi: float
    nb: int | None  # Zahl der Nachbar-H (nur 1H, None = austauschbar)
    exchangeable: bool
    atoms: tuple[int, ...]


def _label(mol: Mol, i: int, nbrs: bool = True) -> str:
    a = mol.atoms[i]
    if a.arom and a.el == "C":
        g = "ArCH" if a.h else "ArC"
    elif a.el == "C" and any(mol.atoms[j].el == "O" and o == 2 for j, o in a.nbrs):
        g = "C=O"
    else:
        g = a.el + (f"H{a.h if a.h > 1 else ''}" if a.h else "") + (f"D{a.d if a.d > 1 else ''}" if a.d else "")
    if not nbrs:
        return g
    others = sorted({_label(mol, j, False) for j, _ in a.nbrs})
    return tr("{g} an {o}").format(g=g, o=", ".join(others)) if others else g


def _klabel(mol: Mol, i: int) -> str:
    """Wie ``_label`` ohne Nachbarn, mit den Namen der Statistik (``data/bereiche.json``): dort heißt jeder
    pyrrolartige Ring-N „NH“ (auch substituiert) und jeder Ring-S „SH“. Bei einer neuen Ableitung entbehrlich."""
    a = mol.atoms[i]
    if a.arom and a.explicit_h is None and (a.el == "S" or a.el in ("N", "P") and len(a.nbrs) == 3):
        return a.el + "H"
    return _label(mol, i, False)


def _skey(mol: Mol, i: int) -> str:
    """Schlüssel für die Statistik: Atom und seine Nachbarn mit Bindungsordnung und Zahl (feiner als ``_label``,
    das z. B. Keton und Ester gleich benennt)."""
    nb = sorted(f"{o}{_klabel(mol, j)}" for j, o in mol.atoms[i].nbrs)
    return f"{_klabel(mol, i)}:{','.join(nb)}"


def _fkey(mol: Mol, i: int) -> str:
    """Feinerer Schlüssel für den Median der Simulation: ``_skey`` des Atoms plus je Nachbar dessen Einflüsse
    (Heteroatom, Ar, C=O, C=C; ohne Einfluss = Alkyl). So unterscheidet er z. B. CH2 an iPr von CH2 an CH–O,
    ohne dass die Gruppen so klein werden, dass Belege fehlen."""
    def tags(j: int) -> str:
        # am Aromaten zählt die Art des Substituenten (CH3, CH2, CH, C=O …), sonst nur der Einfluss
        return ",".join(sorted({t for k, _ in mol.atoms[j].nbrs if k != i for t in
                                ([_klabel(mol, k)] if mol.atoms[j].arom and not mol.atoms[k].arom else _tag(mol, k))}))
    return _skey(mol, i) + "|" + ";".join(sorted(f"{_klabel(mol, j)}{{{tags(j)}}}" for j, _ in mol.atoms[i].nbrs))


def _tag(mol: Mol, k: int) -> list[str]:
    a = mol.atoms[k]
    if a.el != "C":
        return [a.el]
    return ["Ar"] if a.arom else ["C=O"] if _is_carbonyl(mol, k) else ["C=C"] if any(o >= 2 for _, o in a.nbrs) else []


def _effects(mol: Mol, i: int) -> list[str]:
    """Einflüsse der Nachbarn auf Atom i: Heteroatom-Symbol, 'Ar', 'C=O', 'C=C', 'C#'."""
    out = []
    for j, _ in mol.atoms[i].nbrs:
        b = mol.atoms[j]
        if b.el != "C":
            out.append(b.el)
        elif b.arom:
            out.append("Ar")
        elif any(mol.atoms[k].el == "O" and o == 2 for k, o in b.nbrs):
            out.append("C=O")
        elif any(o >= 2 for _, o in b.nbrs):
            out.append("C=C")
    return out


def _is_carbonyl(mol: Mol, i: int) -> bool:
    return any(mol.atoms[j].el == "O" and o == 2 for j, o in mol.atoms[i].nbrs)


# Richtwerte (ppm) für CH3, CH2 und CH an genau einem dieser Elemente, gerundet nach Lehrbuch-Tabellen
# (Pretsch/Bühlmann/Badertscher, „Structure Determination of Organic Compounds“; Hesse/Meier/Zeeh, „Spektroskopische
# Methoden in der organischen Chemie“) und typischen Organometall-Beispielen (SiMe4 0, SnMe4 0, Me2Se, Bu3SnAr).
# Je Eintrag: (1H CH3, 1H CH2, 1H CH), (13C CH3, 13C CH2, 13C CH)
_HETERO = {
    "Si": (((-0.1, 0.3), (0.4, 1.1), (0.8, 1.5)), ((-5, 5), (0, 25), (5, 20))),  # R3Si–CH3 ca. 0; Et3Si, iPr3Si
    "Ge": (((0.0, 0.5), (0.6, 1.3), (1.0, 1.8)), ((-8, 5), (5, 25), (10, 30))),  # wie Si, etwas tiefer
    "Sn": (((0.0, 0.6), (0.5, 1.5), (1.0, 2.2)), ((-12, 0), (5, 20), (15, 30))),  # Me3Sn–Ar 0,3; Bu3Sn–CH2 ca. 1
    "Se": (((1.9, 2.5), (2.5, 3.1), (3.0, 3.7)), ((0, 15), (20, 35), (30, 48))),  # MeSePh 2,3; BuSePh 2,9
    "Te": (((1.7, 2.4), (2.4, 3.0), (3.0, 3.6)), ((-28, -5), (-5, 20), (10, 35))),  # wie Se, Te–CH3 13C stark negativ
}
# Elemente ohne eigene Tabelle am Nachbarn: breiter Bereich, in der Bezeichnung als „unsicher“ markiert
# (shortcut: As, Sb, Pb und Metalle ohne Tabellenwerte, nachrüsten bei Bedarf)
_UNSURE = {"As", "Sb", "Pb", *_METALS}


# Grobe Richtwerte (ppm) für Atome direkt am Metall, bewusst breit: sp²-C vom Cp-Ring (Ferrocen 68) über Aryl bis Vinyl,
# NHC (am Ag um 180), Fischer-Carben (über 300), CO, Hydrid
# shortcut: für alle Metalle gleich, nachrüsten bei Bedarf je Metall
_AM_METALL = {"sp2": (60, 230), "NHC": (150, 225), "carben": (150, 330), "acyl": (170, 260), "CO": (170, 240), "CN": (110, 170),
              "alkin": (60, 150), "H_sp2": (2.5, 10.0), "H_carben": (6.0, 22.0), "sp3": (-20, 60), "H_sp3": (-2.0, 4.0),
              "Hydrid": (-30.0, 8.0)}


def am_metall(mol: Mol, i: int) -> bool:
    """Atom direkt an einem Metall: Netz und Schalentabellen kennen solche Umgebungen nicht."""
    return any(mol.atoms[j].el in _METALS for j, _ in mol.atoms[i].nbrs)


def _unsure(mol: Mol, i: int) -> bool:
    return any(mol.atoms[j].el in _UNSURE for j, _ in mol.atoms[i].nbrs)


def _hetero(mol: Mol, i: int, eff: list[str], k: int) -> tuple[float, float] | None:
    """Tabellenbereich (k = 0: 1H, 1: 13C), wenn Atom i genau einen Einfluss hat und der aus ``_HETERO`` stammt."""
    if len(eff) == 1 and eff[0] in _HETERO:
        return _HETERO[eff[0]][k][{3: 0, 2: 1}.get(mol.atoms[i].h, 2)]
    return None


def _stat(mol: Mol, i: int, nucleus: str) -> tuple[float, float] | None:
    """Bereich aus der nmrshiftdb2-Statistik; nicht für Atome neben Elementen mit eigener Tabelle (``_HETERO``)."""
    if any(mol.atoms[j].el in _HETERO or mol.atoms[j].el in _UNSURE for j, _ in mol.atoms[i].nbrs):
        return None
    return bereiche.umgebung(nucleus, _skey(mol, i))


def _range_h(mol: Mol, i: int) -> tuple[float, float]:
    if t := _stat(mol, i, "1H"):  # Statistik aus nmrshiftdb2; sonst die Regeln unten
        return t
    a = mol.atoms[i]
    if am_metall(mol, i) and not _is_carbonyl(mol, i) and (a.arom or any(o == 2 for _, o in a.nbrs)):
        return _AM_METALL["H_carben" if any(o == 2 and mol.atoms[j].el in _METALS for j, o in a.nbrs) else "H_sp2"]
    hetero_ring = a.arom and any(mol.atoms[j].arom and mol.atoms[j].el != "C" for j, _ in a.nbrs)
    if a.arom:
        return (7.0, 9.2) if hetero_ring else (6.3, 8.4)
    if _is_carbonyl(mol, i):
        return 9.4, 10.2
    if any(o == 3 for _, o in a.nbrs):
        return 1.7, 3.1
    if any(o == 2 for _, o in a.nbrs):
        return 4.5, 7.2
    eff = _effects(mol, i)
    if _unsure(mol, i):
        return _AM_METALL["H_sp3"] if am_metall(mol, i) else (-1.0, 6.0)
    if t := _hetero(mol, i, eff, 0):
        return t
    inc = {"O": 2.5, "N": 1.5, "S": 1.2, "Ar": 1.3, "C=O": 1.0, "C=C": 0.8, "Si": -1.3, "Ge": -1.2, "Sn": -1.1,
           "Se": 1.0, "Te": 0.8} | _HALOGEN
    mid = {1: 1.0, 2: 1.3}.get(a.h, 1.6) + sum(inc.get(e, 0.5) for e in eff)
    tol = 0.7 + 0.2 * max(len(eff) - 1, 0)
    return mid - tol, mid + tol


def _range_c(mol: Mol, i: int) -> tuple[float, float]:
    if t := _stat(mol, i, "13C"):
        return t
    a = mol.atoms[i]
    if am_metall(mol, i):
        dreifach = {mol.atoms[j].el for j, o in a.nbrs if o == 3}
        carben = any(mol.atoms[j].el in _METALS and o == 2 for j, o in a.nbrs)
        n_nachbar = sum(mol.atoms[j].el == "N" for j, _ in a.nbrs)
        art = ("CO" if "O" in dreifach else "CN" if "N" in dreifach else "alkin" if dreifach else
               "acyl" if _is_carbonyl(mol, i) else "NHC" if n_nachbar >= 2 else "carben" if carben else
               "sp2" if a.arom or any(o == 2 for _, o in a.nbrs) else None)
        if art:
            return _AM_METALL[art]
    if a.arom:
        return (105, 160) if a.h else (118, 165)
    if _is_carbonyl(mol, i):
        if any(mol.atoms[j].el in "ON" and o == 1 for j, o in a.nbrs):
            return 155, 185  # Säure, Ester, Amid
        return (190, 205) if a.h else (195, 220)
    orders = [o for _, o in a.nbrs]
    if 3 in orders:
        return (112, 125) if any(mol.atoms[j].el == "N" for j, _ in a.nbrs) else (65, 95)
    if 2 in orders:
        return 100, 150
    eff = _effects(mol, i)
    if _unsure(mol, i):
        return _AM_METALL["sp3"] if am_metall(mol, i) else (-10, 70)
    if t := _hetero(mol, i, eff, 1):
        return t
    inc = {"O": 40, "N": 28, "S": 18, "F": 65, "Cl": 25, "Br": 12, "I": -10, "Ar": 10, "C=O": 5, "C=C": 5,
           "Si": -8, "Ge": -5, "Sn": -10, "Se": 8, "Te": -5}
    mid = 5 + 9 * sum(mol.atoms[j].el == "C" for j, _ in a.nbrs) + sum(inc.get(e, 0) for e in eff)
    tol = 12 + 3 * len(eff)
    return mid - tol, mid + tol


def _range_xh(mol: Mol, i: int) -> tuple[float, float]:
    """O-H / N-H / S-H (austauschbar, breit)."""
    a = mol.atoms[i]
    if a.el in _METALS:
        return _AM_METALL["Hydrid"]
    carbonyl = any(_is_carbonyl(mol, j) for j, _ in a.nbrs)
    arom = any(mol.atoms[j].arom for j, _ in a.nbrs)
    if a.el == "O":
        return (9.0, 13.5) if carbonyl else (4.0, 8.0) if arom else (0.5, 5.5)
    if a.el == "N":
        return (5.0, 9.5) if carbonyl or a.arom else (0.5, 5.0)
    # Se–H, Te–H, Si–H, Ge–H, Sn–H (Pretsch u. a., gerundet)
    return {"Se": (-1.0, 2.0), "Te": (-1.0, 2.0), "Si": (3.4, 5.0), "Ge": (3.5, 5.0), "Sn": (4.5, 6.5)}.get(a.el, (1.0, 4.0))


def _flag(mol: Mol, i: int) -> str:
    return " (unsicher)" if _unsure(mol, i) or mol.atoms[i].el in _METALS else ""


def environments(mol: Mol, nucleus: str) -> list[Env]:
    """Je Äquivalenzklasse eine Umgebung. 1H: C-H-Klassen und austauschbare X-H; 13C: alle C-Klassen."""
    groups: dict[int, list[int]] = {}
    for i, a in enumerate(mol.atoms):
        if (a.el == "C") if nucleus == "13C" else a.h > 0:
            groups.setdefault(mol.classes[i], []).append(i)
    out = []
    for idx in groups.values():
        i, a = idx[0], mol.atoms[idx[0]]
        if nucleus == "13C":
            lo, hi = _range_c(mol, i)
            out.append(Env("13C", _label(mol, i) + _flag(mol, i), len(idx), lo, hi, None, False, tuple(idx)))
        elif a.el == "C":
            lo, hi = _range_h(mol, i)
            nb = sum(mol.atoms[j].h for j, _ in a.nbrs if mol.atoms[j].el == "C" and mol.classes[j] != mol.classes[i])
            out.append(Env("1H", _label(mol, i) + _flag(mol, i), a.h * len(idx), lo, hi, nb, False, tuple(idx)))
        else:
            lo, hi = _range_xh(mol, i)
            out.append(Env("1H", _label(mol, i) + _flag(mol, i) * (a.el in _METALS), a.h * len(idx), lo, hi, None, True, tuple(idx)))
    return sorted(out, key=lambda e: -(e.lo + e.hi))
