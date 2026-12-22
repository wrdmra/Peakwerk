"""Funktionelle Gruppen aus 1H- und 13C-Listen (Regeln aus AILSA, ``vendor/groups.py``, unverändert) samt Übergabe
aus Peakwerk (Lösungsmittel/TMS/Wasser/Fremdsignale heraus, H-Zahlen, DEPT/APT) und deutschen Texten.

Hinweise, keine Beweise. Rechenkern ohne Oberfläche.
"""
from __future__ import annotations

import copy
import json
import re
import sys
import types
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .. import i18n
from . import core, fragments


# --- die zwei Funktionen, die groups.py aus ailsa.case.model erwartet (wörtlich übernommen, MIT, s. vendor/) ---
def parse_formula(formula: str) -> dict[str, int]:
    text = formula.strip()
    if not re.fullmatch(r"([A-Z][a-z]?\d*)+", text):
        raise ValueError(f"not a molecular formula: {formula!r}")
    counts: dict[str, int] = {}
    for element, number in re.findall(r"([A-Z][a-z]?)(\d*)", text):
        counts[element] = counts.get(element, 0) + (int(number) if number else 1)
    return counts


def dbe(counts: dict[str, int]) -> float:
    c = counts.get("C", 0) + counts.get("Si", 0)
    n = counts.get("N", 0) + counts.get("P", 0)
    h = counts.get("H", 0) + sum(counts.get(x, 0) for x in ("F", "Cl", "Br", "I"))
    return (2 * c + 2 + n - h) / 2


def _load():
    model = types.ModuleType("ailsa.case.model")
    model.dbe, model.parse_formula = dbe, parse_formula
    for name, mod in (("ailsa", types.ModuleType("ailsa")), ("ailsa.case", types.ModuleType("ailsa.case")),
                      ("ailsa.case.model", model)):
        sys.modules.setdefault(name, mod)  # ein installiertes AILSA behält Vorrang
    from .vendor import groups

    return groups


groups = _load()
_Base = groups._Finder


class _Finder(_Base):
    """Wie das Original, aber ein von DEPT/APT offengelassenes C (CH oder CH3, C oder CH2) passt nur zu den
    erlaubten H-Zahlen."""

    def carbon(self, lo, hi, h=None):
        used = {c for g in self.groups for c in g.c}
        fits = [i for i, c in enumerate(self.cs) if lo <= c.shift <= hi
                and (h is None or (c.h == h if c.h is not None else c.allowed is None or h in c.allowed))]
        mid = (lo + hi) / 2
        return min(fits, key=lambda i: (i in used, abs(self.cs[i].shift - mid)), default=None)


groups._Finder = _Finder
HPeak, CPeak = groups.HPeak, groups.CPeak


# --- Übergabe --------------------------------------------------------------
def h_peaks(mults: list, spec=None, calibrated: bool = True) -> tuple[list, list[int]]:
    """(HPeaks, Index des Multipletts je HPeak). Lösungsmittel, TMS, Wasser und kleine Fremdsignale fallen weg."""
    key = core.solvent_key(spec.solvent) if spec is not None else None
    table = core.SOLVENTS[key] if key else {}
    water = table.get("water", [])
    foreign = core.impurities(spec, mults) if spec is not None else {}
    top = max((m.integral for m in mults), default=0.0)
    out, index = [], []
    for k, m in enumerate(mults):
        c = m.center
        broad = fragments._broad(m, spec)
        if m.kind in ("s", "m") and m.hi - m.lo < 0.15:
            if abs(c) <= 0.05 or any(abs(c - x) <= 0.02 for x in table.get("1H", [])):
                continue
            if any(abs(c - x) <= 0.03 for x in water):
                continue
        # nur klar unterstöchiometrisch: ein echtes 1H neben 6H kann zufällig bei Ethanol oder THF liegen
        if k in foreign and (m.nh < 0.7 if m.nh is not None else m.integral < 0.05 * top):
            continue
        mult = "br s" if broad else m.kind
        nh = None if m.nh is None else float(round(m.nh)) if abs(m.nh - round(m.nh)) < 0.25 else float(m.nh)
        out.append(HPeak(round(float(c), 3), nh, mult, [round(float(j), 1) for j in m.js]))
        index.append(k)
    return out, index


def c_peaks(ppms: list[float], dept135=None, dept90=None, apt=None) -> tuple[list, str]:
    """13C-Signale mit H-Zahl aus DEPT-135 (+ DEPT-90), sonst APT/JMOD, sonst ohne. Zweiter Wert: benutzte Quelle.
    APT: die Phasenlage zeigt das Lösungsmittelsignal (deuteriert = wie quartäres C); ohne dieses keine Aussage."""
    from .assign2d import _sign_at as sign, align

    out = [CPeak(round(float(x), 2)) for x in ppms]
    if not out:
        return out, ""
    d135, d90 = copy.copy(dept135), copy.copy(dept90)  # align verschiebt: nicht die geöffneten Spektren ändern
    for d in (d135, d90):
        if d is not None:
            align(d, [c.shift for c in out])
    if d135 is not None:
        for c in out:
            s135 = sign(d135, c.shift, 0.03)
            s90 = sign(d90, c.shift, 0.2) if d90 is not None else 0
            if s135 < 0:
                c.h = 2
            elif s135 == 0:
                c.h = 0
            elif d90 is not None:
                c.h = 1 if s90 > 0 else 3
            else:
                c.allowed = (1, 3)
        return out, "DEPT"
    if apt is not None:
        key = core.solvent_key(apt.solvent)
        ref = core.SOLVENTS[key]["13C"][0] if key and key != "d2o" else None
        even = sign(apt, ref, 0.02) if ref is not None else 0
        if even:
            for c in out:
                s = sign(apt, c.shift, 0.03)
                if s:
                    c.allowed = (0, 2) if s == even else (1, 3)
            return out, "APT"
    return out, ""


@dataclass
class Result:
    hs: list
    cs: list
    found: list  # groups.Group
    counts: dict
    calibrated: bool = True
    budget: dict = field(default_factory=dict)  # dbe_left, h_open, c_open
    index: list = field(default_factory=list)  # Multiplett-Index je HPeak
    h_spec: object = None
    c_spec: object = None


def analyse(hs: list, cs: list, formula: str = "", calibrated: bool = True) -> Result:
    """Regeln anwenden; bei unkalibrierten H-Zahlen ist nichts „sicher“."""
    counts = parse_formula(formula) if formula else {}
    # Pyrrol/Indol entfällt: an 1000 Stoffen nur 15 % Präzision (docs/VALIDIERUNG.md)
    found = [g for g in groups.find(hs, cs, counts) if not g.name.startswith("pyrrole")]
    if not calibrated:
        for g in found:
            g.confidence = "likely" if g.confidence == "certain" else g.confidence
            g.pins, g.bonds = {}, []
    if not cs:  # ohne 13C entscheidet die Regel bei CH ab 3,4 ppm immer für O: nur „möglich“
        for g in found:
            if g.name.startswith("CH3-CH-O"):
                g.confidence = "possible"
    used_h = {i for g in found for i in g.h}
    used_c = {i for g in found for i in g.c}
    budget = {"c_open": [cs[i].label() for i in range(len(cs)) if i not in used_c],
              "h_open": [p.label() for i, p in enumerate(hs) if i not in used_h]}
    if counts:
        # Vinyl-X-Proton und sein cis/trans-Paar beschreiben dieselbe C=C
        budget["dbe_left"] = dbe(counts) - sum(g.dbe for g in found if not g.name.startswith("vinyl"))
        if calibrated and hs and all(p.n is not None for p in hs):
            budget["h_missing"] = round(counts.get("H", 0) - sum(p.n for p in hs), 1)
    return Result(hs, cs, found, counts, calibrated, budget)


# --- Ergänzung aus den alten 1H-Regeln (fragments.py) --------------------
# Nur wo sie an Testlisten (docs/VALIDIERUNG.md) Stoffe finden, die die Regeln oben übersehen, ohne viel
# Genauigkeit zu kosten. Ethyl, Phenyl, COOH, OH: die neuen Regeln sind genauer, die alten entfallen.
_OLD = {"para-disubstituierter Aromat": "1,4-disubstituted (para) benzene (AA'BB')",
        "Isopropyl": "isopropyl on C (C-CH(CH3)2)", "Isopropyl (diastereotope CH3)": "isopropyl on C (C-CH(CH3)2)",
        "Isobutyl": "isobutyl (CH2-CH(CH3)2)", "OCH3": "methoxy (OCH3)",
        "Acetyl/Ar-CH3": "acetyl or aryl methyl (CO-CH3 / Ar-CH3)"}


def supplement(res: Result, mults: list, spec=None) -> None:
    """Alte Treffer anhängen, deren Signale noch kein Baustein erklärt."""
    pos = {k: i for i, k in enumerate(res.index)}
    used = {i for g in res.found for i in g.h}
    for f in fragments.find_fragments(mults, spec):
        name = _OLD.get(f.name)
        hs = [pos[k] for k in f.mult_indices if k in pos]
        if not name or len(hs) != len(f.mult_indices) or used & set(hs):
            continue
        used |= set(hs)
        ring = "benzene" in name
        res.found.append(groups.Group(name, "likely", [f.evidence], hs, [], 4 if ring else 0))
        res.budget["h_open"] = [p.label() for i, p in enumerate(res.hs) if i not in used]
        if ring and "dbe_left" in res.budget:
            res.budget["dbe_left"] -= 4


# --- Heterokerne: Klassenverteilung je Bereich (nmrshiftdb2, data/QUELLEN.md) --
def hetero(nucleus: str, ppm: float) -> list[tuple[str, float]]:
    """Die zwei häufigsten Klassen in diesem Bereich als (Klasse, Anteil der Datenbankwerte); leer ohne Daten."""
    path = Path(__file__).with_name("data") / "hetero.json"
    table = json.loads(path.read_text(encoding="utf-8")).get(nucleus)
    counts = table and table["bins"].get(str(int(ppm // table["width"])))
    if not counts:
        return []
    total = sum(counts.values())
    return [(k, n / total) for k, n in list(counts.items())[:2]]


def hetero_signals(sets: list) -> list[tuple[str, float]]:
    """(Kern, ppm) der 31P-, 19F- und 11B-Signale einer Probe."""
    out = []
    for d in sets:
        nuc = d.spec.nucleus
        if hasattr(d, "mults") and nuc in ("31P", "19F", "11B"):
            out += [(nuc, p.ppm) for p in core.drop_solvent(d.spec, d.peaks or core.pick_peaks(d.spec, min_rel=0.1))]
    return out


def sample(sets: list, current=None, formula: str = "") -> Result | None:
    """Ergebnis aus den 1D-Datensätzen einer Probe (NMR-Reiter); ``None`` ohne 1H und 13C."""
    ones = [d for d in sets if hasattr(d, "mults")]

    def pick(test):
        found = [d for d in ones if test(d.spec.nucleus, d.spec.pulprog.lower(), d)]
        return next((d for d in found if d is current), found[0] if found else None)

    edited = core.EDITED
    h = pick(lambda n, pp, d: n == "1H" and (d is current or not d.spec.derived))
    c = pick(lambda n, pp, d: n == "13C" and not d.spec.derived and not pp.startswith(edited))
    if h is None and c is None:
        return None
    hs, index, mults = [], [], []
    if h is not None:
        mults = h.mults or core.auto_analyse(h.spec)
        hs, index = h_peaks(mults, h.spec, h.h_user)
    cs, source = [], ""
    if c is not None:
        dept = {k: pick(lambda n, pp, d, k=k: n == "13C" and pp.startswith("dept") and k in pp) for k in ("135", "90")}
        apt = pick(lambda n, pp, d: n == "13C" and pp.startswith(("apt", "jmod")))
        ppm = [p.ppm for p in core.drop_solvent(c.spec, c.peaks or core.pick_peaks(c.spec))]
        cs, source = c_peaks(ppm, *(d.spec if d else None for d in (dept["135"], dept["90"], apt)))
    res = analyse(hs, cs, formula, h.h_user if h is not None else True)
    res.index, res.h_spec, res.c_spec = index, h.spec if h else None, c.spec if c else None
    if h is not None:
        supplement(res, mults, h.spec)
    return res


# --- deutsche Texte (englische Oberfläche zeigt das Original) ---------------
_DE = {
    "ethyl ester (CO-O-CH2CH3)": "Ethylester (CO-O-CH2CH3)",
    "ethoxy (O-CH2CH3)": "Ethoxy (O-CH2CH3)",
    "N-ethyl or ethyl ether (X-CH2CH3)": "N-Ethyl oder Ethylether (X-CH2CH3)",
    "ethyl on C (C-CH2CH3; aryl, C=O or alkyl)": "Ethyl an C (C-CH2CH3; Aryl, C=O oder Alkyl)",
    "isopropyl ester (CO-O-CH(CH3)2)": "Isopropylester (CO-O-CH(CH3)2)",
    "isopropyl ether (O-CH(CH3)2)": "Isopropylether (O-CH(CH3)2)",
    "isopropyl on C (C-CH(CH3)2)": "Isopropyl an C (C-CH(CH3)2)",
    "isobutyl (CH2-CH(CH3)2)": "Isobutyl (CH2-CH(CH3)2)",
    "gem-dimethyl next to CH (CH(CH3)2), partner not resolved": "gem-Dimethyl an CH (CH(CH3)2), Partner nicht aufgelöst",
    "Boc (O-C(CH3)3 on carbamate)": "Boc (O-C(CH3)3 am Carbamat)",
    "tert-butoxy (O-C(CH3)3)": "tert-Butoxy (O-C(CH3)3)",
    "tert-butyl (C(CH3)3)": "tert-Butyl (C(CH3)3)",
    "gem-dimethyl on a quaternary carbon (C(CH3)2)": "gem-Dimethyl an quartärem C (C(CH3)2)",
    "CH3-CH-O (e.g. CH(OH)CH3, CH(OR)CH3)": "CH3-CH-O (z. B. CH(OH)CH3, CH(OR)CH3)",
    "CH3-CH between aryl and C=O or N (e.g. Ar-CH(CH3)-COOH)": "CH3-CH zwischen Aryl und C=O oder N (z. B. Ar-CH(CH3)-COOH)",
    "CH3-CH on C (e.g. Ar-CH(CH3)-, CH(CH3)-C=O)": "CH3-CH an C (z. B. Ar-CH(CH3)-, CH(CH3)-C=O)",
    "methyl ester (CO-OCH3)": "Methylester (CO-OCH3)",
    "aryl methyl ether (Ar-OCH3)": "Arylmethylether (Ar-OCH3)",
    "alkyl methyl ether (C-OCH3)": "Alkylmethylether (C-OCH3)",
    "acetyl on O or N (OAc / NHAc)": "Acetyl an O oder N (OAc / NHAc)",
    "acetate (O-CO-CH3)": "Acetat (O-CO-CH3)",
    "methyl ketone (CO-CH3)": "Methylketon (CO-CH3)",
    "aryl methyl (Ar-CH3)": "Arylmethyl (Ar-CH3)",
    "N-methyl (N-CH3)": "N-Methyl (N-CH3)",
    "methyl on C=C or quaternary C (vinyl/allyl CH3)": "Methyl an C=C oder quartärem C (Vinyl-/Allyl-CH3)",
    "aldehyde (CHO)": "Aldehyd (CHO)",
    "carboxylic acid (COOH)": "Carbonsäure (COOH)",
    "acidic OH/NH (COOH, phenol H-bonded, NH)": "acides OH/NH (COOH, H-verbrücktes Phenol, NH)",
    "OH or NH": "OH oder NH", "OH": "OH",
    "OH or NH (phenol or amide NH range)": "OH oder NH (Bereich Phenol bzw. Amid-NH)",
    "OH (phenol or amide NH range)": "OH (Bereich Phenol bzw. Amid-NH)",
    "monosubstituted benzene (C6H5)": "monosubstituiertes Benzol (C6H5)",
    "1,2-disubstituted (ortho) benzene": "1,2-disubstituiertes (ortho) Benzol",
    "1,3-disubstituted (meta) benzene": "1,3-disubstituiertes (meta) Benzol",
    "1,4-disubstituted (para) benzene (AA'BB')": "1,4-disubstituiertes (para) Benzol (AA'BB')",
    "1,2,3-trisubstituted benzene": "1,2,3-trisubstituiertes Benzol",
    "1,2,4-trisubstituted benzene": "1,2,4-trisubstituiertes Benzol",
    "1,3,5-trisubstituted benzene": "1,3,5-trisubstituiertes Benzol",
    "1,2,3,4-tetrasubstituted benzene (or two ortho H of a larger ring)":
        "1,2,3,4-tetrasubstituiertes Benzol (oder zwei ortho-H eines größeren Rings)",
    "1,2,4,5- or 1,2,3,5-tetrasubstituted benzene": "1,2,4,5- oder 1,2,3,5-tetrasubstituiertes Benzol",
    "ortho- or meta-disubstituted benzene": "ortho- oder meta-disubstituiertes Benzol",
    "trisubstituted benzene (or a heteroaromatic ring)": "trisubstituiertes Benzol (oder Heteroaromat)",
    "benzo-fused {0} (benzofuran/benzothiophene/indole)": "benzanelliert: {0} (Benzofuran/Benzothiophen/Indol)",
    "4-substituted pyridine ring": "4-substituierter Pyridinring",
    "3-substituted pyridine ring": "3-substituierter Pyridinring",
    "2-substituted pyridine ring": "2-substituierter Pyridinring",
    "pyridine ring": "Pyridinring", "furan ring": "Furanring", "thiophene ring": "Thiophenring",
    "pyrrole or indole ring (NH)": "Pyrrol- oder Indolring (NH)",
    "n-propyl (CH3-CH2-CH2-X)": "n-Propyl (CH3-CH2-CH2-X)",
    "n-butyl or longer chain (CH3-CH2-CH2-CH2-)": "n-Butyl oder längere Kette (CH3-CH2-CH2-CH2-)",
    "n-alkyl chain (CH3-CH2-CH2-...)": "n-Alkylkette (CH3-CH2-CH2-...)",
    "X-CH2-CH2-Y (isolated ethylene bridge)": "X-CH2-CH2-Y (isolierte Ethylenbrücke)",
    "ABX: diastereotopic CH2 next to a CH (stereocentre or ring)": "ABX: diastereotopes CH2 an einem CH (Stereozentrum oder Ring)",
    "AB system: diastereotopic CH2 (ring or next to a stereocentre)": "AB-System: diastereotopes CH2 (Ring oder neben Stereozentrum)",
    "(CH2)n chain, about {0} CH2": "(CH2)n-Kette, etwa {0} CH2",
    "trans (E) CH=CH": "trans-(E)-CH=CH", "trans (E) CH=CH conjugated with C=O": "trans-(E)-CH=CH, mit C=O konjugiert",
    "cis (Z) CH=CH or ring C=C": "cis-(Z)-CH=CH oder Ring-C=C",
    "cis (Z) CH=CH or ring C=C conjugated with C=O": "cis-(Z)-CH=CH oder Ring-C=C, mit C=O konjugiert",
    "vinyl group (CH=CH2): X proton of the ABX system": "Vinylgruppe (CH=CH2): X-Proton des ABX-Systems",
    "ketone C=O": "Keton-C=O",
    "ester, acid or lactone C=O": "Ester-, Säure- oder Lacton-C=O",
    "ester, acid or lactone C=O (or amide)": "Ester-, Säure- oder Lacton-C=O (oder Amid)",
    "ester, acid or lactone C=O, or C=O of a pyranone, flavone or quinone ring":
        "Ester-, Säure- oder Lacton-C=O, oder C=O eines Pyranon-, Flavon- oder Chinonrings",
    "ester, acid or lactone C=O (or amide), or C=O of a pyranone, flavone or quinone ring":
        "Ester-, Säure- oder Lacton-C=O (oder Amid), oder C=O eines Pyranon-, Flavon- oder Chinonrings",
    "carbamate, urea or carbonate C=O (or O/N-bearing aromatic C)":
        "Carbamat-, Harnstoff- oder Carbonat-C=O (oder aromatisches C an O/N)",
    "nitrile C≡N possible": "Nitril C≡N möglich", "acetal O-CH-O": "Acetal O-CH-O",
    "CH-O (secondary alcohol/ether/ester)": "CH-O (sekundärer Alkohol/Ether/Ester)", "CH2-O": "CH2-O",
    "alkyne carbon possible": "Alkin-C möglich", "CH2-S possible": "CH2-S möglich",
    "methoxy (OCH3)": "Methoxy (OCH3)",
    "acetyl or aryl methyl (CO-CH3 / Ar-CH3)": "Acetyl oder Arylmethyl (CO-CH3 / Ar-CH3)",
    # Belege
    "t 3H / q 2H share J={0} Hz": "t 3H / q 2H mit gemeinsamem J={0} Hz",
    "d 6H / {0} 1H share J={1} Hz": "d 6H / {0} 1H mit gemeinsamem J={1} Hz",
    "d 3H / {0} 1H share J={1} Hz": "d 3H / {0} 1H mit gemeinsamem J={1} Hz",
    "d 6H at 0.8-1.0 with a 1H multiplet at 1.5-2.3": "d 6H bei 0,8–1,0 mit 1H-Multiplett bei 1,5–2,3",
    "s 3H at 3.6-3.9, 13C 51-53": "s 3H bei 3,6–3,9, 13C 51–53",
    "s 3H at 3.7-4.0, 13C 55-56": "s 3H bei 3,7–4,0, 13C 55–56",
    "s 3H at 3.2-3.5, 13C 56-60": "s 3H bei 3,2–3,5, 13C 56–60",
    "s 3H at 2.0-2.2, C=O 168-172": "s 3H bei 2,0–2,2, C=O 168–172",
    "s 3H at 2.1-2.7, C=O 185-212 (conjugated from 185)": "s 3H bei 2,1–2,7, C=O 185–212 (konjugiert ab 185)",
    "s 3H at 2.2-2.5 with aromatic carbons": "s 3H bei 2,2–2,5 bei vorhandenen aromatischen C",
    "s 3H at 2.7-3.2, N in formula": "s 3H bei 2,7–3,2, N in der Formel",
    "s 3H at 1.5-2.0": "s 3H bei 1,5–2,0",
    "1H at 9.3-10.6": "1H bei 9,3–10,6",
    "exchangeable 1H at 10-13.8": "austauschbares 1H bei 10–13,8",
    "broad 1H, O/N in formula": "breites 1H, O/N in der Formel",
    "{0} next to N, 13C {1} CH": "{0} neben N, 13C {1} CH",
    "{0} ring H": "{0} Ring-H",
    "alpha-H {0}, beta-H {1}, small J only": "α-H {0}, β-H {1}, nur kleine J",
    "ring J={0} Hz (benzene: 7-9 Hz)": "Ring-J={0} Hz (Benzol: 7–9 Hz)",
    "NH {0} br, ring CH {1}, J <= 3.6 Hz": "NH {0} breit, Ring-CH {1}, J ≤ 3,6 Hz",
    "{0} ring H, {1} sp2 13C lines": "{0} Ring-H, {1} sp2-13C-Linien",
    "ortho neighbours per H (J 6-9.6 Hz): {0}": "ortho-Nachbarn je H (J 6–9,6 Hz): {0}",
    "t 3H / {0} 2H J={1} Hz, then 2H {2}": "t 3H / {0} 2H J={1} Hz, dann 2H {2}",
    "t 3H / {0} 2H J={1} Hz": "t 3H / {0} 2H J={1} Hz",
    "X at {0} ppm: {1}": "X bei {0} ppm: {1}",
    "two 2H t, J={0} Hz": "zwei 2H-t, J={0} Hz",
    "2 x 1H, J_gem={0} Hz, both coupled to {1}": "2 × 1H, J_gem={0} Hz, beide mit {1} gekoppelt",
    "2 x 1H d, J_gem={0} Hz": "2 × 1H d, J_gem={0} Hz",
    "{0}: large CH2 envelope": "{0}: großer CH2-Berg",
    "13C {0}, N in formula": "13C {0}, N in der Formel",
    "13C {0} C, no O": "13C {0} C, kein O",
    "13C {0} CH2, S in formula": "13C {0} CH2, S in der Formel",
    "O (ester/aryl ether)": "O (Ester/Arylether)", "O or N": "O oder N", "aryl, C=O, N or S": "Aryl, C=O, N oder S",
}
_PATTERNS = sorted(
    ((re.compile("".join(re.escape(part) if k % 2 == 0 else "(.+?)"
                         for k, part in enumerate(re.split(r"\{(\d)\}", en)))), de)
     for en, de in _DE.items() if "{" in en), key=lambda p: -len(p[0].pattern))


def short(name: str, possible: bool = False) -> str:
    """Kurzer Name für Beschriftungen im Spektrum: „para-Benzol“, „Isobutyl“; nur Mögliches mit Fragezeichen."""
    name = re.sub(r"^1,\d-disubstituiertes \((\w+)\) Benzol.*|^1,\d-disubstituted \((\w+)\) (benzene).*",
                  lambda m: f"{m[1]}-Benzol" if m[1] else f"{m[2]}-benzene", name)
    return re.split(r" \(| zwischen | between | an C| on C| next to |, ", name)[0] + ("?" if possible else "")


def text(s: str) -> str:
    """Name oder Beleg in der Oberflächensprache: deutsch, auf Englisch das Original."""
    if i18n.LANG == "en" or not s:
        return s
    if s in _DE:
        return _DE[s]
    for pattern, de in _PATTERNS:
        m = pattern.fullmatch(s)
        if m:
            return re.sub(r"\{(\d)\}", lambda k: text(m.group(int(k.group(1)) + 1)), de)
    return s
