"""Prüft einen fertigen SI-Text auf Unstimmigkeiten (ohne GUI).

Text → Verbindungen → erkannte Angaben (¹H, ¹³C, ¹⁹F, ³¹P, HRMS, EA, Schmp., Summenformel) mit Textposition → Befunde.
Alle Positionen beziehen sich auf den unveränderten Eingabetext (die Normalisierung ersetzt nur Zeichen 1:1).

shortcut: Regelbasierte Erkennung der üblichen ACS-/Angewandte-Schreibweisen (deutsch/englisch); Verbindungen werden an
Überschriften (Nummer „(3a)“ oder kurze Zeile mit Substanznamen) bzw. an wiederholten Angaben getrennt. Ohne jede
Überschrift lässt sich eine Angabe, die der vorigen Verbindung fehlt, nicht trennen; ungewöhnliche Satzformen werden
nicht erkannt und erzeugen dann keine Meldung.
"""
from __future__ import annotations

import re
import unicodedata
from dataclasses import dataclass, field

from .i18n import tr
from .ms import core as ms
from .nmr import literature
from .nmr.core import SOLVENTS

ERROR, HINT, UNCHECKED = "Widerspruch", "Hinweis", "nicht prüfbar"

J_TOL = 0.5  # Hz: Kopplungspartner gelten als gleich (Rundung auf 0,1 Hz und digitale Auflösung)
PPM_HINT, PPM_ERROR = 5.0, 10.0  # HRMS gefunden gegen berechnet; 5 ppm ist die übliche Zeitschriftenregel

_SPACES = "\u00a0\u2009\u202f\u2007\u2002\u2003\u2004\u2005\u2006\u2008\u200a\t\r"
_DASHES = "\u2010\u2011\u2012\u2013\u2014\u2212"
_DIGITS = {**{c: str(i) for i, c in enumerate("₀₁₂₃₄₅₆₇₈₉")}, **{c: str(i) for i, c in enumerate("⁰¹²³⁴⁵⁶⁷⁸⁹")}}
_TABLE = str.maketrans({**{c: " " for c in _SPACES}, **{c: "-" for c in _DASHES}, **_DIGITS, "⁺": "+", "⁻": "-"})


def normalize(text: str) -> str:
    """Gleich langer Text mit einfachen Leerzeichen, Strichen und Ziffern (Positionen bleiben gültig)."""
    s = text.translate(_TABLE)
    if not s.isascii():  # mathematische Kursivbuchstaben (𝐽, 𝑚) u. ä.
        s = "".join(n if ord(c) > 0x2100 and len(n := unicodedata.normalize("NFKC", c)) == 1 else c for c in s)
    return s


@dataclass
class Finding:
    stage: str
    start: int
    end: int
    text: str
    calc: str  # Rechenweg bzw. Grund
    compound: str = ""


@dataclass
class Nmr:
    nucleus: str
    start: int
    end: int
    mhz: float | None = None
    solvent: str | None = None  # Schlüssel wie in nmr.core.SOLVENTS oder roher Name
    signals: list[literature.LitSignal] = field(default_factory=list)  # span bezogen auf den ganzen Text


@dataclass
class Hrms:
    start: int
    end: int
    formula: dict[str, int] | None = None  # wie angegeben (Ion oder neutral)
    adduct: str = ""  # z. B. "[M+Na]+"
    charge: int = 0
    delta: dict[str, int] = field(default_factory=dict)
    nmol: int = 1
    calc: float | None = None
    found: float | None = None
    calc_digits: int = 4


@dataclass
class Ea:
    start: int
    end: int
    formula: dict[str, int] | None = None
    solvate: str = ""
    calc: dict[str, float] = field(default_factory=dict)
    found: dict[str, float] = field(default_factory=dict)


@dataclass
class Compound:
    label: str
    start: int
    end: int
    formula: dict[str, int] | None = None
    formula_span: tuple[int, int] = (0, 0)
    nmr: list[Nmr] = field(default_factory=list)
    hrms: list[Hrms] = field(default_factory=list)
    ea: list[Ea] = field(default_factory=list)
    mp: list[tuple[float, float, int, int]] = field(default_factory=list)


@dataclass
class Result:
    compounds: list[Compound]
    findings: list[Finding]


# ---------------------------------------------------------------- Erkennung

_NMR = re.compile(r"(?<![\w])(1H|13C|19F|31P)\s*(?:\{\s*1H\s*\})?[\s-]{0,3}(?:\{\s*1H\s*\}\s*)?NMR(?:\s+spectroscopy)?"
                  r"(?:[\s-]{0,3}\{\s*1H\s*\})?")
_ANCHORS = [
    ("HRMS", re.compile(r"(?<![\w])(?:(?:ESI|EI|FAB|APCI|MALDI)[- ]?)?(?:HR[- ]?(?:ESI[- ]?|EI[- ]?|FAB[- ]?|APCI[- ]?)?MS|HRESIMS|"
                        r"HREIMS|HRMALDI|[Hh]igh[- ][Rr]esolution [Mm]ass|[Hh]ochaufgelöste[sn]? Massen)")),
    ("EA", re.compile(r"(?<![\w])(?:Anal(?:ysis|\.)?\s*(?:[Cc]alc|[Bb]er)|Elemental [Aa]nalys[ie]s|Elementaranalyse|"
                      r"CHN(?:S)?[- ][Aa]nalys|EA\s*(?:[Cc]alc|[Bb]er))")),
    ("MP", re.compile(r"(?<![\w])(?:[Mm]\.\s?[Pp]\.|[Mm]p(?![a-z])|Schmp\.?|[Mm]elting [Pp]oint|Schmelz(?:punkt|bereich))")),
    ("OTHER", re.compile(r"(?<![\w])(?:(?:FT-?)?IR\s*[(:]|R[fF]\s*=|\[α\]|UV(?:[/-][Vv]is)?\s*[(:])")),
]
_HEAD = re.compile(r"(?:\(\s*\d{1,3}[a-z]{0,3}'?\s*\)|^\s*(?:Compound|Verbindung)\s+\d{1,3}[a-z]{0,3})\s*[.:]?\s*$")
# Überschrift ohne „(3a)“ am Zeilenende: kurze Zeile mit Substanznamen und ohne Messangaben oder Satzwörter
_NAME = re.compile(r"(?i)[a-zäöü]{3,}(?:yl|at|oate|ate|amide?|amine|one|ide|ene|ane|ol|säure|acid|ester|aldehyde?)(?![a-zäöü])")
_NO_TITLE = re.compile(r"[=%δ°/;]|[.,]$|NMR|MS\b|\bIR\b|m/z|Anal|[Cc]alc|[Ff]ound|\bgef|\bber\b|"
                       r"\b(?:was|were|is|are|of|and|the|with|from|using|wurden?|mit|aus)\b")
_NUMBER_LABEL = re.compile(r"\(\s*(\d{1,3}[a-z]{0,3}'?)\s*\)")

_SOLVENT = re.compile(
    r"CDCl3|chloroform-d1?|(?:DMSO|dimethyl ?sulfoxide)(?:[- ]?d6)?|\[D6\]\s*DMSO|\(CD3\)2SO|CD3OD|MeOD(?:-d4)?|methanol-d4|"
    r"\[D4\]\s*(?:MeOH|methanol)|(?:acetone|Aceton)[- ]d6|\[D6\]\s*acetone|\(CD3\)2CO|C6D6|benzene-d6|CD2Cl2|CD3CN|"
    r"acetonitrile-d3|D2O|THF-d8|\[D8\]\s*THF|pyridine-d5|C5D5N|CF3COOD|TFA-d1?|toluene-d8|1,4-dioxane-d8|DMF-d7", re.I)
_MHZ = re.compile(r"(\d{2,4}(?:[.,]\d+)?)\s*MHz")

_FORMULA = re.compile(r"(?<![A-Za-z0-9])(?:\[?(?:[A-Z][a-z]?\d{0,3}|\((?:[A-Z][a-z]?\d{0,3})+\)\d{1,2}){2,}\]?)(?![a-z0-9])")
_CALC = re.compile(r"(?i)(?<![a-z])(?:calcd\.?|calc'?d\.?|calculated|calc\.|ber(?:echnet|\.)|theoretical|requires)")
_FOUND = re.compile(r"(?i)(?<![a-z])(?:found|gefunden|gef\.|measured|observed|obsd\.?)")
_MZ = re.compile(r"(?<![\d.,])(\d{2,5}[.,]\d{3,6})(?![\d])")
_ADDUCT = re.compile(r"\[\s*(\d?)\s*M((?:\s*[+\-]\s*\d?\s*[A-Z][A-Za-z0-9]*)*)\s*\]\s*(\d?)\s*([+\-])?\s*([•·.]?)\s*([+\-])?")
_METHOD = re.compile(r"(?<![A-Za-z])(ESI|ES(?=[+\\-])|EI|FAB|APCI|APPI|MALDI|CI|FD)(?![a-z])")
_SOLVATE = re.compile(r"\s*[·•∙⋅*.×]\s*((?:\d+(?:[.,]\d+)?(?:/\d+)?)?\s*(?:\()?[A-Z][A-Za-z0-9]*(?:\))?)")
_EA_VALUE = re.compile(r"(?<![A-Za-z])(C|H|N|S|Cl|Br|F|P)\b\s*[,:;=]?\s*(\d{1,2}[.,]\d{1,3})(?![\d])")
_MP_VALUE = re.compile(r"\s*[:=]?\s*(\d{2,3}(?:[.,]\d)?)\s*(?:-\s*(\d{2,3}(?:[.,]\d)?))?\s*°\s*C")


def _f(x: str) -> float:
    return float(x.replace(",", "."))


def parse_formula(s: str) -> dict[str, int] | None:
    """Formel mit optionalen Klammergruppen, z. B. 'C10H12(NO2)2' oder '[C13H19O2]'; sonst None."""
    s = s.strip("[]")
    try:
        while "(" in s:
            m = re.search(r"\(([A-Za-z0-9]+)\)(\d+)", s)
            if not m:
                return None
            inner = ms.parse_formula(m.group(1))
            s = s[:m.start()] + "".join(f"{k}{v * int(m.group(2))}" for k, v in inner.items()) + s[m.end():]
        return ms.parse_formula(s)
    except ValueError:
        return None


def _organic(f: dict[str, int] | None) -> bool:
    return bool(f) and f.get("C", 0) > 0 and f.get("H", 0) > 0


def _formula_at(t: str, a: int, b: int):
    """Erste Summenformel mit C und H zwischen a und b: (dict, start, end) oder None."""
    for m in _FORMULA.finditer(t, a, b):
        f = parse_formula(m.group(0))
        if _organic(f) and re.search(r"C\d*H\d*", m.group(0)):
            return f, m.start(), m.end()
    return None


def _sentence_end(t: str, a: int, b: int) -> int:
    """Ende des ersten Satzes ab a (Punkt außerhalb von Klammern vor Großbuchstabe/Zeilenende), höchstens b."""
    depth = 0
    for m in re.compile(r"[()\[\]]|\.(?=\s+[A-ZÄÖÜ]|\s*\n|\s*$)|\n[ ]*\n").finditer(t, a, b):
        c = m.group(0)[0]
        if c in "([":
            depth += 1
        elif c in ")]":
            depth -= 1
        elif c == "\n" or depth <= 0:
            return m.start()
    return b


def _split(t: str, events: list) -> list[tuple[int, int]]:
    """Verbindungsgrenzen aus Überschriften und wiederholten Angaben (events: (pos, ende, art))."""
    cuts, seen, last = [0], set(), 0
    for start, end, kind in events:
        if kind == "HEAD":
            if seen:
                cuts.append(start)
                seen = set()
            continue
        if kind == "OTHER":
            last = end
            continue
        if kind in seen:
            # nach dem Satzende hinter der letzten Angabe beginnt die nächste Verbindung (umbrochene Zeilen bleiben zusammen)
            m = re.compile(r"\.[ )\]]*\n").search(t, last, start)
            cut = m.end() if m else t.rfind("\n", last, start) + 1 or start
            cuts.append(cut)
            seen = set()
        seen.add(kind)
        last = end
    cuts.append(len(t))
    return [(a, b) for a, b in zip(cuts, cuts[1:]) if b > a]


_HAS_DATA = {"NMR": re.compile(r"δ|\d\.\d{1,3}\s*(?:\(|,|-)"), "HRMS": _MZ, "EA": _EA_VALUE}


def _is_list(t: str, m: re.Match) -> bool:
    """Folgt der Kopfzeile eine Signalliste? („1H NMR spectra were recorded … (δ 0.00)“ ist keine.)"""
    if not _HAS_DATA["NMR"].search(t, m.end(), m.end() + 150):
        return False
    n = _parse_nmr(t, m, min(len(t), m.end() + 600))
    return len(n.signals) >= 2 or any(x.note for x in n.signals)


def _is_title(t: str, a: int, line: str) -> bool:
    """Name einer Verbindung nach Leerzeile oder Satzende: „2b: Methyl 4-nitrobenzoate“, „… (2b). Yield 50%.“"""
    numbered = re.match(r"(.{4,90}?\(\s*\d{1,3}[a-z]{0,3}'?\s*\))\s*[.:]\s", line)
    line = numbered.group(1) if numbered else line
    before = t[:a].rstrip(" ")
    return (len(line) <= 90 and (not before.strip() or before.endswith((".\n", "\n\n")))
            and bool(_NAME.search(line)) and not _NO_TITLE.search(line))


def _events(t: str) -> list[tuple[int, int, str]]:
    """Fundstellen der Angaben; nur solche mit Werten dahinter (nicht „HRMS wurden an … gemessen“)."""
    out = [(m.start(), m.end(), m.group(1)) for m in _NMR.finditer(t) if _is_list(t, m)]
    for kind, rx in _ANCHORS:
        out += [(m.start(), m.end(), kind) for m in rx.finditer(t)
                if (kind not in _HAS_DATA or _HAS_DATA[kind].search(t, m.end(), m.end() + 300))
                and (kind != "MP" or _MP_VALUE.match(t, m.end()) or re.match(r"[^.;]{0,30}?\d{2,3}[^.;]{0,20}°", t[m.end():m.end() + 60]))]
    for m in re.finditer(r"[^\n]+", t):
        line = m.group(0)
        if len(line) < 250 and _HEAD.search(line) and not (_NMR.search(line) or _CALC.search(line) or " δ" in line):
            out.append((m.start(), m.start(), "HEAD"))
        elif _is_title(t, m.start(), line.strip()):
            out.append((m.start(), m.start(), "HEAD"))
    return sorted(out)


_NEXT = re.compile(r"m/z|(?<![\w-])(?:(?:LR)?(?:ESI|EI|FAB|APCI|MALDI)[- ]?(?:TOF[- ]?)?MS|MS\s*[(:]|IR\s*[(:]|\[M)")


def _parse_nmr(t: str, m: re.Match, stop: int) -> Nmr:
    nuc = m.group(1)
    a = m.end()
    head = re.compile(r"\s*\(((?:[^()]|\([^()]*\))*)\)").match(t, a, stop)
    cond = head.group(0) if head else ""
    body = head.end() if head else a
    d = re.compile(r"δ|delta|ppm:").search(t, body, min(body + 80, stop))
    if not cond:  # Bedingungen ohne Klammer: „1H NMR, 400 MHz, CDCl3, δ“
        cond = t[a:d.start() if d else min(a + 60, stop)]
    elif d:  # „1H NMR (400 MHz, CDCl3): δ“ oder „1H NMR in CDCl3 (400 MHz)“
        cond += t[body:d.start()]
    mhz = _MHZ.search(cond)
    sol = _SOLVENT.search(cond)
    n = Nmr(nuc, m.start(), stop, _f(mhz.group(1)) if mhz else None, sol.group(0) if sol else None)
    end = _sentence_end(t, body, stop)
    other = _NEXT.search(t, body, end)  # „…, 16.28; ESI-MS m/z: 388.20“ gehört nicht zur Liste
    end = other.start() if other else end
    n.end = end
    start = d.end() if d else body
    for s in literature.parse(t[start:end]):
        s.span = (s.span[0] + start, s.span[1] + start)
        n.signals.append(s)
    return n


def _adduct(text: str, a: int, b: int):
    m = _ADDUCT.search(text, a, b)
    if not m:
        return None
    delta: dict[str, int] = {}
    for sign, k, f in re.findall(r"([+\-])\s*(\d?)\s*([A-Z][A-Za-z0-9]*)", m.group(2)):
        g = parse_formula(f)
        if g is None:
            return None
        for el, v in g.items():
            delta[el] = delta.get(el, 0) + (1 if sign == "+" else -1) * int(k or 1) * v
    sign = m.group(6) or m.group(4)
    z = int(m.group(3) or 1) * (1 if sign != "-" else -1)
    name = f"[{m.group(1)}M{re.sub(r'\s', '', m.group(2))}]{m.group(3) if abs(z) > 1 else ''}{'+' if z > 0 else '-'}"
    return name, z, delta, int(m.group(1) or 1)


def _parse_hrms(t: str, start: int, stop: int) -> Hrms:
    end = min(start + 500, stop)
    blank = t.find("\n\n", start, end)
    end = blank if blank > 0 else end
    h = Hrms(start, end)
    a = _adduct(t, start, end)
    if a:
        h.adduct, h.charge, h.delta, h.nmol = a
    calc = _CALC.search(t, start, end)
    found = _FOUND.search(t, calc.end() if calc else start, end)
    if calc:
        f = _formula_at(t, calc.end(), found.start() if found else end)
        if not f:  # „C13H18O2 [M]+ calcd 206.1301“
            f = _formula_at(t, start, calc.start())
        if f:
            h.formula = f[0]
            if not h.charge:
                sign = re.match(r"\]?\s*[•·]?([+\-])", t[f[2]:f[2] + 4])
                if sign:
                    h.charge = 1 if sign.group(1) == "+" else -1
        v = _MZ.search(t, calc.end(), found.start() if found else end)
        if v:
            h.calc = _f(v.group(1))
            h.calc_digits = len(re.split(r"[.,]", v.group(1))[1])
    if found:
        v = _MZ.search(t, found.end(), end)
        h.found = _f(v.group(1)) if v else None
    if not h.charge:
        meth = _METHOD.search(t, max(0, start - 8), end)
        if meth and meth.group(1) == "EI":
            h.charge = 1
            h.adduct = "[M]+"
    h.end = _sentence_end(t, start, end)
    return h


def _parse_ea(t: str, start: int, stop: int) -> Ea:
    end = min(start + 500, stop)
    blank = t.find("\n\n", start, end)
    end = blank if blank > 0 else end
    e = Ea(start, end)
    calc = _CALC.search(t, start, end)
    a = calc.end() if calc else start
    found = _FOUND.search(t, a, end)
    f = _formula_at(t, a, found.start() if found else end) or _formula_at(t, start, a)
    if f:
        e.formula = f[0]
        sol = []
        pos = f[2]
        while (m := _SOLVATE.match(t, pos, end)) and parse_formula(re.sub(r"^[\d.,/]+\s*|[()]", "", m.group(1))):
            sol.append(re.sub(r"[()]", "", m.group(1)))
            pos = m.end()
        e.solvate = " + ".join(sol)
    stop_found = _sentence_end(t, found.end(), end) if found else end
    e.calc = {m.group(1): _f(m.group(2)) for m in _EA_VALUE.finditer(t, a, found.start() if found else _sentence_end(t, a, end))}
    if found:
        e.found = {m.group(1): _f(m.group(2)) for m in _EA_VALUE.finditer(t, found.end(), stop_found)}
    e.end = stop_found if found else _sentence_end(t, a, end)
    return e


def _label(t: str, a: int, b: int, n: int) -> str:
    block = t[a:b]
    for line in block.strip().split("\n")[:3]:
        line = line.strip()
        if line and len(line) < 90 and not _NMR.search(line):
            return line
    m = _NUMBER_LABEL.search(block)
    return tr(f"Verbindung Nr. {n}") + (f" ({m.group(1)})" if m else "")


def parse(text: str) -> list[Compound]:
    t = normalize(text)
    events = _events(t)
    out = []
    for a, b in _split(t, events):
        inside = [e for e in events if a <= e[0] < b and e[2] != "HEAD"]
        if not any(e[2] in ("1H", "13C", "19F", "31P", "HRMS", "EA") for e in inside):
            continue
        c = Compound(_label(t, a, b, len(out) + 1), a, b)
        for i, (s, e, kind) in enumerate(inside):
            stop = next((x[0] for x in inside[i + 1:] if x[0] >= e), b)
            if kind in ("1H", "13C", "19F", "31P"):
                n = _parse_nmr(t, _NMR.match(t, s), stop)
                if n.signals:
                    c.nmr.append(n)
            elif kind == "HRMS":
                # „HRMS (ESI) … HRMS“ doppelt genannt: nur die erste mit Werten
                h = _parse_hrms(t, s, stop)
                if h.calc or h.found:
                    c.hrms.append(h)
            elif kind == "EA":
                x = _parse_ea(t, s, stop)
                if x.calc or x.found:
                    c.ea.append(x)
            elif kind == "MP":
                v = _MP_VALUE.match(t, e, stop)
                if v:
                    c.mp.append((_f(v.group(1)), _f(v.group(2) or v.group(1)), s, v.end()))
        _set_formula(t, c)
        out.append(c)
    return out


def _ion_formula(h: Hrms, m: dict[str, int]) -> dict[str, int]:
    out = {k: v * h.nmol for k, v in m.items()}
    for el, v in h.delta.items():
        out[el] = out.get(el, 0) + v
    return out


def _neutral(h: Hrms, m: dict[str, int] | None) -> dict[str, int] | None:
    """Neutrale Formel M aus der HRMS-Angabe; m = sonst bekannte Formel (entscheidet, ob schon neutral angegeben).
    Ohne sonstige Hinweise gilt die Elektronenparität: ein neutrales Molekül hat ein ganzzahliges DBÄ."""
    f = h.formula
    if not f:
        return None
    if m and f == m:
        return m

    def whole(g: dict[str, int]) -> bool:
        return all(v >= 0 for v in g.values()) and ms.dbe(g) % 1 == 0

    if h.adduct:
        out = dict(f)
        for el, v in h.delta.items():
            out[el] = out.get(el, 0) - v
        if whole(out) and not any(v % h.nmol for v in out.values()):
            return {k: v // h.nmol for k, v in out.items() if v}
        return f if whole(f) else None
    if whole(f):
        return f
    for el, step in (("Na", -1), ("K", -1), ("H", -1 if h.charge >= 0 else 1)):
        g = {**f, el: f.get(el, 0) + step}
        if f.get(el) or el == "H":
            if whole(g):
                return {k: v for k, v in g.items() if v}
    return None


def _set_formula(t: str, c: Compound) -> None:
    """Formel der Verbindung: aus der EA, sonst aus der HRMS, sonst aus der Überschrift (bzw. „Formel …“)."""
    for e in c.ea:
        if e.formula:
            c.formula, c.formula_span = e.formula, (e.start, e.end)
            return
    for h in c.hrms:
        n = _neutral(h, None)
        if n:
            c.formula, c.formula_span = n, (h.start, h.end)
            return
    head = t.find("\n", c.start + len(t[c.start:c.end]) - len(t[c.start:c.end].lstrip()), c.end)
    spans = [(c.start, head if head > 0 else min(c.start + 200, c.end))]
    spans += [(m.end(), min(m.end() + 40, c.end)) for m in
              re.compile(r"(?i)(?:molecular formula|formula|Summenformel)\s*[:=]?").finditer(t, c.start, c.end)]
    for a, b in spans:
        f = _formula_at(t, a, b)
        if f and f[0]["C"] >= 4:
            c.formula, c.formula_span = f[0], (f[1], f[2])
            return


# ---------------------------------------------------------------- Prüfungen

_MULT = {"quint": 1, "sext": 1, "sept": 1, "hept": 1}
_HETERO = ("F", "P", "Se", "Sn", "Si", "Pt", "Te", "D")
_MIXTURE = re.compile(r"(?i)rotamer|tautomer|diastereo|mixture of|isomer ratio|Gemisch|d\.r\.|\bdr\s*[=:>]|E/Z")


def _expected_js(kind: str) -> int | None:
    k = re.sub(r"(?i)\b(?:br|app(?:arent)?)\.?\s*", "", kind).strip().lower()
    if k in _MULT:
        return 1
    if k == "s":
        return 0
    if re.fullmatch(r"[dtq]{1,4}|p", k):
        return len(k)
    return None


def _residual(nuc: str, key: str | None) -> list[float]:
    if not key or key not in SOLVENTS:
        return []
    r = list(SOLVENTS[key].get(nuc, []))
    if key == "cdcl3" and nuc == "13C":
        r.append(77.0)
    return r


def solvent_key(name: str | None) -> str | None:
    if not name:
        return None
    n = re.sub(r"\[D\d\]\s*", "", name).lower().replace(" ", "")
    for key, pat in (("cdcl3", "cdcl3|chloroform"), ("dmso", "dmso|sulfoxide|\\(cd3\\)2so"), ("cd3od", "cd3od|meod|meoh|methanol"),
                     ("acetone", "aceton|\\(cd3\\)2co"), ("c6d6", "c6d6|benzene"), ("cd2cl2", "cd2cl2"),
                     ("cd3cn", "cd3cn|acetonitrile"), ("d2o", "d2o"), ("thf", "thf"), ("dioxane", "dioxane"),
                     ("pyridine", "pyridine|c5d5n"), ("tfa", "tfa|cf3cood")):
        if re.search(pat, n):
            return key
    return None


def _fmt(f: dict[str, int]) -> str:
    return ms.hill(f)


def _lonely(sig: list[literature.LitSignal]):
    """(J, Signal) ohne Signal mit passendem J innerhalb der Toleranz."""
    for i, s in enumerate(sig):
        for j in s.js:
            if j > 25 or re.search(r"(?i)J\s*\(?[HC][-,]?[FPD]|[FPD]\)", s.note) or s.js.count(j) > 1:
                continue
            if not any(abs(j - k) <= J_TOL + 1e-9 for x, o in enumerate(sig) if x != i for k in o.js):
                yield j, s


def _split_lines(sig: list[literature.LitSignal], mhz: float | None) -> int:
    """Überzählige Einträge, wenn die Linien eines C–F/C–P-Multipletts einzeln dastehen und J erst an der letzten:
    „164.0, 161.5 (d, J = 250 Hz)“ ist ein C. Nur bei passendem Linienabstand J/ν.
    shortcut: nur d, t, q mit einem J und bekannter Messfrequenz; dd und „(C–F)“ ohne J bleiben gezählt."""
    if not mhz:
        return 0
    nu = mhz if mhz < 260 else mhz * 0.25145  # manche nennen die ¹H-Frequenz des Geräts
    extra = 0
    for i, s in enumerate(sig):
        k = {"d": 1, "t": 2, "q": 3}.get(s.kind, 0)
        if not k or len(s.js) != 1 or s.js[0] < 100 / k or i < k:  # nur große ¹J: kleine lägen zufällig nah
            continue
        lines = sig[i - k:i + 1]
        if all(not x.note and x.n is None for x in lines[:-1]) and all(
                abs(abs(a.center - b.center) - s.js[0] / nu) < 0.15 for a, b in zip(lines, lines[1:])):
            extra += k
    return extra


def _check_nmr(c: Compound, n: Nmr, t: str, general: bool, out: list[Finding]) -> None:
    def add(stage: str, span, text: str, calc: str) -> None:
        out.append(Finding(stage, span[0], span[1], text, calc, c.label))

    head = (n.start, min(n.start + 60, n.end))
    nuc = {"1H": "¹H", "13C": "¹³C", "19F": "¹⁹F", "31P": "³¹P"}[n.nucleus]
    if not general:
        if n.mhz is None:
            add(HINT, head, tr(f"{nuc}-NMR: Messfrequenz (MHz) fehlt"), tr("Im Kopf der Signalliste und im allgemeinen Teil keine MHz-Angabe."))
        if n.solvent is None:
            add(HINT, head, tr(f"{nuc}-NMR: Lösungsmittel fehlt"), tr("Im Kopf der Signalliste und im allgemeinen Teil kein Lösungsmittel."))
    sig = n.signals
    key = solvent_key(n.solvent)
    mixture = bool(_MIXTURE.search(t, c.start, c.end))

    # Restlösungsmittel in der Liste
    solvent = set()
    for s in sig:
        res = _residual(n.nucleus, key)
        hit = None
        named = re.search(r"(?i)CHCl3|CDCl3|DMSO|solvent|Lösungsmittel|\bH2O\b|\bHDO\b|CD2HOD|CHD2", s.note)
        if n.nucleus == "1H" and s.lo == s.hi:
            if named and re.fullmatch(r"(?i)\s*(?:br\.?\s*)?(?:s\s*,\s*)?(?:residual\s+)?(?:CHCl3|CDCl3|DMSO|solvent|H2O|HDO|CD2HOD|CHD2\w*)\s*", s.note):
                hit = named.group(0)
            elif s.n is None and any(abs(s.center - r) < 0.011 for r in res):
                hit = f"δ {res[0]:.2f}"
        elif n.nucleus == "13C" and s.lo == s.hi and not s.note.strip():
            r = next((r for r in res if abs(s.center - r) < 0.11), None)
            if r is not None:
                hit = f"δ {r:.2f}"
        if hit:
            solvent.add(id(s))
            add(HINT, s.span, tr(f"{nuc}-NMR: Restlösungsmittelsignal {s.center:g} in der Liste"),
                tr(f"{s.center:g} ppm liegt beim Lösungsmittelsignal {hit} ({n.solvent})."))

    # Reihenfolge
    if len(sig) > 2:
        cs = [s.center for s in sig]
        down = sum(a > b for a, b in zip(cs, cs[1:]))
        up = sum(a < b for a, b in zip(cs, cs[1:]))
        falling = down >= up
        bad = [i for i, (a, b) in enumerate(zip(cs, cs[1:])) if (a < b if falling else a > b) and abs(a - b) > 1e-9]
        if bad:
            i = bad[0]
            add(HINT, sig[i + 1].span, tr(f"{nuc}-NMR: Reihenfolge der Signale unterbrochen"),
                tr(f"{cs[i]:g} → {cs[i + 1]:g}; die Liste läuft sonst {tr('abwärts') if falling else tr('aufwärts')} ({len(bad)} Stellen)."))

    # Multiplizität gegen Zahl der J
    f = c.formula or {}
    if n.nucleus == "1H":
        for s in sig:
            exp = _expected_js(s.kind) if s.kind else None
            if exp is None:
                continue
            if s.js and len(s.js) > exp:
                add(ERROR, s.span, tr(f"{nuc}-NMR: {s.center:g}: Multiplett „{s.kind}“ passt nicht zu {len(s.js)} J"),
                    tr(f"„{s.kind}“ erwartet {exp} Kopplungskonstanten, angegeben: {', '.join(f'{j:g}' for j in s.js)}."))
            elif s.js and len(s.js) < exp:
                add(HINT, s.span, tr(f"{nuc}-NMR: {s.center:g}: Multiplett „{s.kind}“ mit nur {len(s.js)} J"),
                    tr(f"„{s.kind}“ erwartet {exp} Kopplungskonstanten, angegeben: {', '.join(f'{j:g}' for j in s.js)}."))
            elif not s.js and exp and not re.search(r"(?i)br", s.kind):
                add(HINT, s.span, tr(f"{nuc}-NMR: {s.center:g}: J fehlt beim „{s.kind}“"),
                    tr(f"„{s.kind}“ erwartet {exp} Kopplungskonstanten, angegeben: keine."))
        # J ohne Partner: bei Kopplung zu F/P nicht beurteilbar; neben Multipletts kann der Partner verborgen sein
        overlap = any(s.kind.lower().endswith("m") or "br" in s.kind.lower() or s.lo != s.hi for s in sig)
        if overlap or any(f.get(e) for e in _HETERO):
            lonely = []
        else:
            lonely = list(_lonely(sig))
        if lonely:
            first = lonely[0][1]
            add(HINT, first.span, tr(f"¹H-NMR: {len(lonely)} Kopplungskonstanten ohne Partner"),
                tr(f"Toleranz {J_TOL:g} Hz, ohne Partner: ") +
                ", ".join(f"J = {j:g} Hz ({s.center:g} ppm)" for j, s in lonely) + ".")

    if not c.formula or n.nucleus not in ("1H", "13C"):
        return
    counted = [s for s in sig if id(s) not in solvent]
    span = (n.start, n.end)
    if n.nucleus == "1H":
        if any(s.n is None for s in counted):
            add(UNCHECKED, span, tr("¹H-NMR: Zahl der H nicht prüfbar, nicht jedes Signal hat ein Integral"),
                tr(f"{sum(s.n is None for s in counted)} von {len(counted)} Signalen ohne „nH“."))
            return
        total = sum(s.n for s in counted)
        h = c.formula.get("H", 0)
        written = sum(float(x) for x in re.findall(r"(?<![\w.\-])(\d{1,2})\s*H(?![\w\-])",
                                                   t[_NMR.match(t, n.start).end():n.end]))
        if total < h - 0.5 and written > sum(s.n or 0 for s in sig) + 0.5:
            add(UNCHECKED, span, tr("¹H-NMR: Zahl der H nicht prüfbar, nicht alle Signale sind lesbar"),
                tr(f"Im Text stehen {written:g} H, in den erkannten Signalen {sum(s.n or 0 for s in sig):g}."))
            return
        exch = 2 * c.formula.get("N", 0) + c.formula.get("O", 0) + c.formula.get("S", 0)
        calc = tr(f"Summe der Integrale {' + '.join(f'{s.n:g}' for s in counted)} = {total:g}, Formel {_fmt(c.formula)} hat {h} H.")
        if total > h + 0.5:
            stage = HINT if mixture else ERROR
            add(stage, span, tr(f"¹H-NMR: {total - h:g} H mehr als in {_fmt(c.formula)}"), calc)
        elif total < h - 0.5:
            miss = h - total
            if miss <= exch:
                add(HINT, span, tr(f"¹H-NMR: {miss:g} H fehlen (möglicherweise austauschbare OH/NH/SH)"),
                    calc + " " + tr(f"Austauschbar höchstens {exch} (aus N, O, S)."))
            else:
                add(ERROR, span, tr(f"¹H-NMR: {miss:g} H fehlen gegenüber {_fmt(c.formula)}"), calc)
    else:
        total = sum(s.n or 1 for s in counted)
        nc = c.formula.get("C", 0)
        if total > nc + 0.5 and (c.formula.get("F", 0) or c.formula.get("P", 0)):
            total -= _split_lines(counted, n.mhz)
        if total > nc + 0.5:
            coupled = c.formula.get("F", 0) or c.formula.get("P", 0)
            add(HINT if coupled or mixture else ERROR, span,
                tr(f"¹³C-NMR: {total:g} C-Signale, {_fmt(c.formula)} hat nur {nc} C"),
                tr(f"Gezählte Signale (mit „nC“): {total:g} > {nc}.") +
                (" " + tr("C–F/C–P-Kopplung kann Signale aufspalten.") if coupled else "") +
                (" " + tr("Im Text ist von einem Gemisch/Rotameren die Rede.") if mixture else ""))


def _check_hrms(c: Compound, h: Hrms, out: list[Finding]) -> None:
    def add(stage: str, text: str, calc: str) -> None:
        out.append(Finding(stage, h.start, h.end, text, calc, c.label))

    if h.calc is None and h.found is None:
        return
    computed = None
    if h.formula and h.calc is not None:
        z = h.charge or 1
        e = ms.ELECTRON
        options: list[tuple[str, float, float]] = []  # Bezeichnung, m/z, m/z ohne Elektronenkorrektur

        def option(label: str, f: dict[str, int], zz: int) -> None:
            if all(v >= 0 for v in f.values()):
                m = ms.mass(f)
                options.append((label, (m - zz * e) / abs(zz), m / abs(zz)))

        if h.adduct:
            option(tr(f"{_fmt(h.formula)} als Ion {h.adduct}"), h.formula, z)
            option(tr(f"{_fmt(h.formula)} als neutrales M, {h.adduct}"), _ion_formula(h, h.formula), z)
        else:
            option(tr(f"{_fmt(h.formula)} als Ion, Ladung {z:+d}"), h.formula, z)
            option(tr(f"{_fmt(h.formula)} als Anion"), h.formula, -1)
            for name, d, zz in ms.ADDUCTS:
                g = {k: h.formula.get(k, 0) + d.get(k, 0) for k in {*h.formula, *d}}
                option(tr(f"{_fmt(h.formula)} als neutrales M, {name}"), g, zz)
        if not options:
            return
        label, computed, no_e = min(options, key=lambda o: min(abs(o[1] - h.calc), abs(o[2] - h.calc)))
        if min(abs(computed - h.calc), abs(no_e - h.calc)) > 0.005:
            label, computed, no_e = options[0]
        half = 0.5 * 10 ** -h.calc_digits
        diff = h.calc - computed
        way = tr(f"{label}: berechnet {computed:.5f}, im Text {h.calc:.{h.calc_digits}f} (Δ {diff:+.4f} u; Elektron {e:.5f} u).")
        if abs(diff) <= half + 0.0002:
            pass
        elif abs(h.calc - no_e) <= half + 0.0001:
            add(HINT, tr("HRMS: berechneter Wert ohne Elektronenmasse"), way)
        elif abs(diff) <= 0.0015:
            add(HINT, tr("HRMS: berechneter Wert weicht leicht ab"), way)
        else:
            add(ERROR, tr("HRMS: berechneter Wert stimmt nicht"), way)
    ref = h.calc
    if h.found is not None and computed is not None and (abs(computed - h.calc) < 0.005 or
                                                          abs(h.found - computed) < abs(h.found - h.calc) < 0.5):
        ref = computed  # gegen den nachgerechneten Wert, wenn „gefunden“ zu ihm passt
    if h.found is not None and ref:
        p = ms.ppm(h.found, ref)
        way = tr(f"({h.found} − {ref:.5f}) / {ref:.5f} · 10⁶ = {p:+.1f} ppm")
        if abs(p) > PPM_ERROR:
            add(ERROR, tr(f"HRMS: gefunden weicht {p:+.1f} ppm ab"), way)
        elif abs(p) > PPM_HINT:
            add(HINT, tr(f"HRMS: gefunden weicht {p:+.1f} ppm ab (über {PPM_HINT:g} ppm)"), way)


def _check_ea(c: Compound, e: Ea, t: str, out: list[Finding]) -> None:
    def add(stage: str, text: str, calc: str) -> None:
        out.append(Finding(stage, e.start, e.end, text, calc, c.label))

    if not e.formula:
        add(UNCHECKED, tr("Elementaranalyse: keine Summenformel erkannt"), tr("Nach „calcd“ steht keine Formel mit C und H."))
        return
    name = _fmt(e.formula) + (f" · {e.solvate}" if e.solvate else "")
    try:
        g = dict(e.formula)
        for part in filter(None, e.solvate.split(" + ")):
            s = chem_solvate(part)
            for el, v in s.items():
                g[el] = g.get(el, 0) + v
        comp = ms.composition(g)
    except (ValueError, KeyError, ZeroDivisionError):
        add(UNCHECKED, tr("Elementaranalyse: Solvat nicht lesbar"), e.solvate)
        return
    for el, v in e.calc.items():
        d = v - comp.get(el, 0.0)
        if abs(d) > 0.05:
            add(ERROR if abs(d) > 0.15 else HINT, tr(f"EA: berechnetes {el} {v:.2f} % stimmt nicht"),
                tr(f"{name}: {el} = {comp.get(el, 0.0):.2f} % (Δ {d:+.2f})."))
    for el, v in e.found.items():
        d = v - comp.get(el, 0.0)
        if abs(d) > ms.EA_TOL + 1e-9:
            hint = _solvate_fit(e, t[c.start:c.end])
            add(ERROR, tr(f"EA: gefundenes {el} weicht {d:+.2f} % ab (erlaubt ± {ms.EA_TOL:g})"),
                tr(f"{name}: {el} berechnet {comp.get(el, 0.0):.2f} %, gefunden {v:.2f} %.") + hint)


def chem_solvate(part: str) -> dict[str, float]:
    """„0.5 H2O“ → {'H': 1.0, 'O': 0.5} (über ms.with_solvate, ohne Grundformel)."""
    return ms.with_solvate({}, part)


def _solvate_fit(e: Ea, block: str) -> str:
    """Nennt ein im Text erwähntes Solvat, mit dem alle gefundenen Werte passen würden."""
    for m in re.finditer(r"(\d+(?:\.\d+)?|1/[234])\s*(?:equiv\.?\s*(?:of\s*)?)?(H2O|CH2Cl2|CHCl3|MeOH|EtOH|EtOAc)", block):
        f = {"MeOH": "CH4O", "EtOH": "C2H6O", "EtOAc": "C4H8O2"}.get(m.group(2), m.group(2))
        comp = ms.composition(ms.with_solvate(e.formula, f"{m.group(1)} {f}"))
        if all(abs(v - comp.get(el, 0)) <= ms.EA_TOL for el, v in e.found.items()):
            return " " + tr(f"Mit {m.group(1)} {m.group(2)} (im Text genannt) passten die Werte.")
    return ""


_COUNTER = ({"H": 1, "Cl": 1}, {"H": 1, "Br": 1}, {"H": 1, "I": 1}, {"C": 2, "H": 1, "F": 3, "O": 2}, {"H": 2, "O": 1},
            {"C": 4, "H": 4, "O": 4}, {"C": 2, "H": 2, "O": 4}, {"Na": 1, "H": -1})


def _same_but_counterion(a: dict[str, int], b: dict[str, int]) -> bool:
    """Unterscheiden sich die Formeln nur um Gegenion/Solvat (HCl-Salz, TFA, Hydrat …)?"""
    diff = {k: b.get(k, 0) - a.get(k, 0) for k in {*a, *b}}
    diff = {k: v for k, v in diff.items() if v}
    return any(diff in ({k: n * v for k, v in x.items()}, {k: -n * v for k, v in x.items()}) for x in _COUNTER for n in (1, 2, 3))


def check(text: str) -> Result:
    t = normalize(text)
    compounds = parse(text)
    # allgemeiner Teil („All NMR spectra were recorded at 400 MHz in CDCl3“): MHz/Lösungsmittel dort gelten für alle
    general = bool(re.search(r"(?i)(?:NMR[^.]{0,80}(?:recorded|measured|acquired|obtained|aufgenommen|gemessen)|"
                             r"(?:recorded|measured|acquired|aufgenommen|gemessen)[^.]{0,80}NMR|chemical shifts|chemische Verschiebungen)", t))
    out: list[Finding] = []
    for c in compounds:
        if not c.formula and any(n.nucleus in ("1H", "13C") for n in c.nmr):
            out.append(Finding(UNCHECKED, c.nmr[0].start, c.nmr[0].end,
                               tr("Keine Summenformel erkannt: Zahl der H und C nicht prüfbar"),
                               tr("Keine eindeutige Formel aus EA, HRMS oder Überschrift."), c.label))
        for n in c.nmr:
            _check_nmr(c, n, t, general, out)
        for h in c.hrms:
            _check_hrms(c, h, out)
        for e in c.ea:
            _check_ea(c, e, t, out)
        # Formel aus HRMS gegen Formel aus EA/Text
        for h in c.hrms:
            n = _neutral(h, c.formula)
            if c.formula and h.formula and n and n != c.formula and _ion_formula(h, c.formula) != h.formula \
                    and not _same_but_counterion(n, c.formula):
                out.append(Finding(ERROR, h.start, h.end, tr("Summenformel in HRMS passt nicht zur Formel der Verbindung"),
                                   tr(f"HRMS ergibt M = {_fmt(n)}, sonst {_fmt(c.formula)}."), c.label))
        for lo, hi, a, b in c.mp:
            if hi < lo:
                out.append(Finding(ERROR, a, b, tr("Schmelzbereich verkehrt herum"), tr(f"{lo:g} > {hi:g} °C"), c.label))
    out.sort(key=lambda f: (f.start, f.end))
    return Result(compounds, out)


# ---------------------------------------------------------------- Abgleich mit Messung

def against_spectrum(c: Compound, n: Nmr, spec) -> list[Finding]:
    """Signale, die im Text fehlen oder im Spektrum nicht zu sehen sind (über literature.match)."""
    import copy

    r = literature.match(spec, [copy.copy(s) for s in n.signals])
    out = [Finding(HINT, s.span[0], s.span[1], tr(f"{s.center:g} ppm steht im Text, ist im Spektrum nicht zu sehen"),
                   tr("Kein Peak mit ausreichendem S/N im Bereich (Toleranz wie beim Literaturvergleich)."), c.label)
           for s in r.signals if not s.found]
    for x in r.extra:
        out.append(Finding(HINT, n.start, n.end, tr(f"Signal bei {x:.2f} ppm im Spektrum fehlt im Text"),
                           tr("Peak über 10 % der höchsten Linie, kein Literatursignal dort."), c.label))
    return out

