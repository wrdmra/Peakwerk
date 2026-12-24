"""Strukturhypothesen anhand der gemessenen Probe vergleichen. Keine Identitätswahrscheinlichkeit."""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from itertools import combinations_with_replacement

from . import chem
from .i18n import tr
from .ir import structure as ir
from .ms import core as ms
from .nmr import structure
from .nmr.assign2d import C_TOL_HMBC, C_TOL_HSQC, H_TOL

# Kleine Startauswahl mit Konstitutionsisomeren. Eigene Bibliotheken und Eingaben ergänzen sie.
EXAMPLES = {
    "CCO": "Ethanol", "COC": "Dimethylether", "CC(C)=O": "Aceton", "CCC=O": "Propanal",
    "CCCO": "1-Propanol", "CC(C)O": "2-Propanol", "CCOC": "Methoxyethan",
    "CC(=O)O": "Essigsäure", "COC=O": "Methylformiat", "CCC(=O)O": "Propionsäure",
    "CC(=O)OC": "Methylacetat", "CCOC=O": "Ethylformiat", "CCOC(=O)C": "Ethylacetat",
    "CCCC(=O)O": "Buttersäure", "CCC(=O)OC": "Methylpropionat", "CC(C)C(=O)O": "Isobuttersäure",
    "c1ccccc1": "Benzol", "Cc1ccccc1": "Toluol", "Oc1ccccc1": "Phenol", "COc1ccccc1": "Anisol",
    "OCc1ccccc1": "Benzylalkohol", "N#Cc1ccccc1": "Benzonitril", "O=Cc1ccccc1": "Benzaldehyd",
    "O=C(O)c1ccccc1": "Benzoesäure", "CC(=O)c1ccccc1": "Acetophenon", "CC(C)Cc1ccc(cc1)C(C)C(=O)O": "Ibuprofen",
}


@dataclass
class Measurements:
    spectra: dict = field(default_factory=dict, kw_only=True)
    h: list = field(default_factory=list)
    c: list = field(default_factory=list)
    groups: list = field(default_factory=list)
    contacts: list = field(default_factory=list)  # (Art, F2, F1)
    formula: str = ""
    found: float | None = None
    adduct: str = "[M+H]+"
    tolerance: float = 5.0
    crystal: list | None = None  # Moleküle der zugeordneten Kristallstruktur (cif.molecules.components)


def _branches(parts):
    return "".join(f"({p})" for p in parts[:-1]) + (parts[-1] if parts else "")


def generate(data):
    """Offenkettige gesättigte Alkohole/Ether, Aldehyde/Ketone und Säuren/Ester bis C6."""
    if not data.formula and data.found is None:
        return {}
    alkyl = {0: [""]}
    out = {}
    for n in range(1, 7):
        smaller = [s for k in range(1, n) for s in alkyl[k]]
        alkyl[n] = ["C" + _branches(parts) for size in range(4)
                    for parts in combinations_with_replacement(smaller, size)
                    if sum(s.count("C") for s in parts) == n - 1]
        for prefix, total, oxygens, extra in (("O", n, 1, 2), ("O=C", n - 1, 1, 0), ("O=C", n - 1, 2, 0)):
            f = {"C": n, "H": 2*n + extra, "O": oxygens}
            if data.formula:
                if ms.hill(f) != data.formula:
                    continue
            elif abs(ms.ppm(data.found, ms.mz(f, data.adduct))) > data.tolerance:
                continue
            for i in range(total + 1):
                for a in alkyl[i]:
                    for b in alkyl[total - i]:
                        if oxygens == 1 and a > b:
                            continue
                        parts = [s for s in (a, ("O" if oxygens == 2 else "") + b) if s]
                        smi = prefix + _branches(parts)
                        out[smi] = f"{smi} (berechnet)"
    return out


def _tree_key(mol):
    """Gleiche offenkettige Struktur trotz verschiedener SMILES nur einmal vorschlagen."""
    if sum(len(a.nbrs) for a in mol.atoms) != 2 * (len(mol.atoms) - 1):
        return None
    oxygen = [i for i, a in enumerate(mol.atoms) if a.el == "O"]
    if not oxygen:
        return None

    def branch(i, parent):
        atom = mol.atoms[i]
        return (atom.el, atom.h, tuple(sorted((order, branch(j, i)) for j, order in atom.nbrs if j != parent)))

    return min(branch(i, -1) for i in oxygen)


@dataclass
class Comparison:
    name: str
    smiles: str
    formula: str
    cells: dict = field(default_factory=dict)
    details: list = field(default_factory=list)
    ratios: list = field(default_factory=list)
    conflicts: dict = field(default_factory=dict)
    findings: list = field(default_factory=list)  # Befund: passt / widerspricht / offen, mit Sprungziel
    twod: float | None = None  # Anteil vereinbarer 2D-Kontakte; zählt nur, wenn ausdrücklich eingeschaltet
    cross: dict = field(default_factory=dict)  # matched/unexplained/missing: [{"type","f2","f1","text"}]
    cross_score: float | None = None  # 0..1, None ohne 2D-Daten
    position: int = 0  # Platz in der bisherigen Reihenfolge ohne 2D (1 = vorn), zum Vergleich

    def find(self, status, method, text, target=None):
        """``target``: (Kern, ppm) für ein 1D-Signal, (Art, F2, F1) für einen Kreuzpeak, sonst None."""
        self.findings.append({"status": status, "method": method, "text": text, "target": target})

    def evidence(self, key, hits, total):
        if total:
            self.cells[key] = f"{hits}/{total}"
            self.ratios.append(hits / total)

    @property
    def rank(self):
        return len(self.conflicts), -sum(self.ratios) / max(1, len(self.ratios))

    @property
    def rank_2d(self):
        """Wie ``rank``, 2D als weiteres Kriterium; ohne zuordenbare Kontakte bleibt es offen (zählt nicht)."""
        ratios = self.ratios + ([self.twod] if self.twod is not None else [])
        return len(self.conflicts), -sum(ratios) / max(1, len(ratios))

    def report(self):
        return "\n".join([f"{self.name}   ·   {self.formula}   ·   {self.smiles}",
                          *self.conflicts.values(), *self.details])


def _nmr(result, match):
    good = 0
    expected = 0
    assigned = []
    for row in match.rows:
        e = row.env
        if row.ppm is None and e.exchangeable:
            continue
        expected += 1
        obs = tr("offen")
        status = "offen"
        if row.ppm is not None:
            inside = e.lo <= row.ppm <= e.hi
            fits = inside and row.ok and not row.note
            good += int(fits)
            status = "passt" if fits else "widerspricht"
            obs = f"{row.ppm:.2f} ppm" + ("" if inside else " " + tr("außerhalb"))
            assigned.append((row.ppm, e.atoms))
        text = f"{e.label} ({e.lo:g}–{e.hi:g} ppm) → {obs} {row.note} {row.info}".strip()
        result.details.append(f"{match.nucleus}  {text}")
        result.find(status, match.nucleus, text, (match.nucleus, row.ppm) if row.ppm is not None else None)
    if match.extra:
        result.details.append(tr("{n} nicht zugeordnet: {x} ppm").format(n=match.nucleus, x=", ".join(f"{x:.2f}" for x in match.extra)))
        for x in match.extra:
            result.find("widerspricht", match.nucleus, tr("Signal {x} ppm ohne Gegenstück im Kandidaten").format(x=f"{x:.2f}"),
                        (match.nucleus, x))
    result.evidence(match.nucleus, good, expected + len(match.extra))
    return assigned


def assigned_contacts(mol, contacts, h, c):
    def locate(signals, ppm, tol):
        matches = [atoms for x, atoms in signals if abs(x - ppm) <= tol]
        return set(matches[0]) if len(matches) == 1 else set()

    for kind, x, y in contacts:
        if kind == "COSY" and abs(x - y) <= H_TOL:
            continue
        a = locate(h, x, H_TOL)
        b = locate(h, y, H_TOL) if kind == "COSY" else locate(c, y, C_TOL_HSQC if kind == "HSQC" else C_TOL_HMBC)
        if not a or not b:
            continue
        neighbors = {j for i in a for j, _ in mol.atoms[i].nbrs}
        possible = a if kind == "HSQC" else neighbors
        if kind == "HMBC":
            possible = neighbors | ({j for i in neighbors for j, _ in mol.atoms[i].nbrs} - a)
        yield kind, x, y, a, b, bool(possible & b)


def _contacts(result, mol, contacts, h, c):
    hits = total = 0
    used = set()
    for kind, x, y, _, _, fits in assigned_contacts(mol, contacts, h, c):
        hits += fits
        used.add((kind, x, y))
        if total < 20:
            result.details.append(f"{kind}  {x:.3f} / {y:.3f} ppm – " + tr("vereinbar" if fits else "Zuordnung prüfen"))
        total += 1
        result.find("passt" if fits else "widerspricht", kind, f"{x:.3f} / {y:.3f} ppm – "
                    + tr("vereinbar" if fits else "Zuordnung prüfen"), (kind, x, y))
    for kind, x, y in contacts:
        if (kind, x, y) not in used and not (kind == "COSY" and abs(x - y) <= H_TOL):
            result.find("offen", kind, f"{x:.3f} / {y:.3f} ppm – " + tr("Signal nicht eindeutig zugeordnet"), (kind, x, y))
    if contacts:
        # Nur Zusatzhinweis: Mehrdeutige Zuordnungen und Fernkopplungen können den Vergleich verzerren.
        result.cells["2D"] = f"{hits}/{total}" if total else "offen"
        result.twod = hits / total if total else None
        result.details.append(tr("2D  {h} von {t} zuordenbaren Kontakten vereinbar, {r} nicht bewertet. "
                                 "Zählt für die Reihenfolge nur mit „2D bewerten“.").format(h=hits, t=total, r=len(contacts) - total))


def _dist(mol, i, limit):
    """Bindungsabstände (Schweratome) von Atom i bis ``limit``."""
    d = {i: 0}
    todo = [i]
    while todo:
        k = todo.pop(0)
        if d[k] < limit:
            for j, _ in mol.atoms[k].nbrs:
                if j not in d:
                    d[j] = d[k] + 1
                    todo.append(j)
    return d


def expected_cross(mol, h, c):
    """Erwartete Kreuzpeaks (Art, F2, F1, Text) aus den zugeordneten 1H-/13C-Signalen ``[(ppm, Atome)]``.
    # shortcut: nur Signale, die schon einem Atom zugeordnet sind; 4J und W-Kopplungen fehlen, wann nachrüsten: bei Bedarf."""
    out = []
    protonated = lambda i: mol.atoms[i].h > 0
    for k, (x, a) in enumerate(h):
        for y, b in c:
            if any(i in b and protonated(i) and mol.atoms[i].el == "C" for i in a):
                out.append(("HSQC", x, y, f"1J C–H {x:.2f}/{y:.1f}"))
            for i in (i for i in a if protonated(i)):
                dist = _dist(mol, i, 2)
                if any(1 <= dist.get(j, 9) <= 2 for j in b):
                    out.append(("HMBC", x, y, f"2–3J H–C {x:.2f}/{y:.1f}"))
                    break
        for x2, a2 in h[k + 1:]:
            if abs(x - x2) > H_TOL and any(protonated(i) and protonated(j) and any(n == j for n, _ in mol.atoms[i].nbrs)
                                           for i in a for j in a2):
                out.append(("COSY", x, x2, f"3J H–H {x:.2f}/{x2:.2f}"))
    return out


def _cross(result, mol, contacts, h, c):
    """Erwartete gegen gepickte Kreuzpeaks; füllt ``result.cross`` und ``cross_score``."""
    tol = {"HSQC": (H_TOL, C_TOL_HSQC), "HMBC": (H_TOL, C_TOL_HMBC), "COSY": (H_TOL, H_TOL)}
    observed = [(k, x, y) for k, x, y in contacts if k in tol and not (k == "COSY" and abs(x - y) <= H_TOL)]

    def hit(exp, obs):
        (k, x, y, _), (k2, ox, oy) = exp, obs
        if k != k2:
            return False
        t2, t1 = tol[k]
        return (abs(x - ox) <= t2 and abs(y - oy) <= t1) or (k == "COSY" and abs(x - oy) <= t2 and abs(y - ox) <= t1)

    expected = expected_cross(mol, h, c)
    entry = lambda k, x, y, text: {"type": k, "f2": x, "f1": y, "text": text}
    matched = []
    for e in expected:
        for o in observed:
            if hit(e, o):
                matched.append(entry(e[0], o[1], o[2], e[3] + " " + tr("gefunden")))
                break
    result.cross = {
        "matched": matched,
        "unexplained": [entry(k, x, y, f"{k} {x:.2f}/{y:.2f} " + tr("nicht erklärt")) for k, x, y in observed
                        if not any(hit(e, (k, x, y)) for e in expected)],
        "missing": [entry(e[0], e[1], e[2], e[3] + " " + tr("fehlt")) for e in expected
                    if not any(hit(e, o) for o in observed)],
    }
    # shortcut: fehlende HMBC zählen nicht (oft zu schwach), wann nachrüsten: bei Messungen mit langer Mischzeit
    miss = sum(m["type"] != "HMBC" for m in result.cross["missing"])
    total = len(matched) + len(result.cross["unexplained"]) + miss
    result.cross_score = len(matched) / total if contacts and total else None


def parse_candidate(smiles):
    # Klammeratome (Stereo wie ChemDraw sie schreibt, explizite H, Ladungen) liest chem.parse_smiles selbst
    if len(smiles) > 300:
        raise ValueError("SMILES zu lang (bis 300 Zeichen).")
    mol = chem.parse_smiles(smiles)  # bei Salzen/Gemischen („.“) nur der Hauptteil, der Rest steht in mol.hints
    # Metalle haben keine Wertigkeit, und Bindungen an ein Metall zählen nicht (Ligand, z. B. H2O, CO, verbrückendes Cl);
    # eine Ladung erlaubt eine Bindung mehr (z. B. [N+], [O+])
    if any(a.el in chem._VALENCE and sum(o for j, o in a.nbrs if mol.atoms[j].el not in chem._METALS) > max(chem._VALENCE[a.el]) + abs(a.charge)
           for a in mol.atoms if not a.arom):
        raise ValueError("Unzulässige Bindungszahl.")
    return mol


def compare(smiles, name, data, mol):
    formula = chem.formula(mol)
    r = Comparison(name or smiles, smiles, formula)
    if data.formula and formula != data.formula:
        r.conflicts["Formel"] = tr("Abweichung von der vorgegebenen Summenformel {f}.").format(f=data.formula)
        r.find("widerspricht", "Formel", tr("{a} statt {b}").format(a=formula, b=data.formula))
    elif data.formula:
        r.find("passt", "Formel", tr("{a} wie vorgegeben").format(a=formula))
    if data.found is not None:
        calc = ms.mz(ms.parse_formula(formula), data.adduct)
        delta = ms.ppm(data.found, calc)
        r.cells["HRMS"] = f"{delta:+.2f} ppm"
        r.details.append(tr("HRMS  {i} berechnet {c}, gemessen {g} ({d} ppm)").format(i=data.adduct, c=f"{calc:.6f}", g=f"{data.found:.6f}", d=f"{delta:+.2f}"))
        if abs(delta) > data.tolerance:
            r.conflicts["HRMS"] = tr("HRMS außerhalb der Toleranz von ±{t} ppm.").format(t=f"{data.tolerance:g}")
        r.find("widerspricht" if abs(delta) > data.tolerance else "passt", "HRMS",
               f"{data.adduct} {delta:+.2f} ppm (±{data.tolerance:g})")
    else:
        r.find("offen", "HRMS", tr("kein gemessenes m/z"))
    h = _nmr(r, structure.match_h(mol, data.h, data.spectra.get("1H"), later=False)) if data.h else []
    c = _nmr(r, structure.match_c(mol, data.c)) if data.c else []
    _contacts(r, mol, data.contacts, h, c)
    if data.contacts:
        _cross(r, mol, data.contacts, h, c)
    if data.groups:
        rows = ir.compare(smiles, data.groups, 0.5)
        sure = [row for row in rows if row["status"] != "erwartet, nicht entscheidbar"]
        r.evidence("IR", sum(row["status"] == "erwartet + gefunden" for row in sure), len(sure))
        r.details.extend(f"IR  {tr(row['group'])} – {tr(row['status'])}" for row in rows)
        for row in rows:
            r.find("passt" if row["status"] == "erwartet + gefunden" else "offen"
                   if row["status"] == "erwartet, nicht entscheidbar" else "widerspricht", "IR",
                   f"{tr(row['group'])} – {tr(row['status'])}")
    if data.crystal is not None:
        from .cif import molecules
        found = molecules.compare(mol, data.crystal)
        for status, text in found:
            r.find(status, "Kristall", text)
        # nur Anzeige, keine Wertung: die Kristallstruktur muss nicht die Spezies in Lösung sein
        r.cells["Kristall"] = "abweichend" if any(st == "widerspricht" for st, _ in found) else \
            "passt" if any(st == "passt" for st, _ in found) else "offen"
    for missing, label in ((not data.h, "1H"), (not data.c, "13C"), (not data.contacts, "2D"), (not data.groups, "IR")):
        if missing:
            r.find("offen", label, tr("nicht gemessen oder nicht aktiviert"))
    return r


def rank(entries, data, *, generate_isomers=False, use_2d=False):
    """Reihenfolge nach Abweichungen, dann mittlerem Trefferanteil. ``use_2d``: 2D-Kontakte als eigenes
    Kriterium; ``position`` hält den Platz ohne 2D fest."""
    if data.found is not None and (not math.isfinite(data.found) or data.found <= 0):
        raise ValueError("Positives, endliches m/z im MS-Reiter eintragen.")
    if data.formula:
        data.formula = ms.hill(ms.parse_formula(data.formula))
    if not (data.h or data.c or data.groups or data.found is not None or data.formula or data.crystal):
        raise ValueError("Zuerst NMR laden, IR analysieren, m/z bzw. Summenformel im MS-Reiter eintragen "
                         "oder eine Kristallstruktur zuordnen.")
    results, errors = [], []
    generated = generate(data) if generate_isomers else {}
    seen = set()
    for smiles, name in (entries | {s: generated[s] for s in generated if s not in entries}).items():
        try:
            mol = parse_candidate(smiles)
            if generated:
                key = _tree_key(mol)
                if key is not None and key in seen:
                    continue
                seen.add(key)
            results.append(compare(smiles, name, data, mol))
        except (ValueError, KeyError, IndexError, ZeroDivisionError, OverflowError) as exc:
            errors.append(tr("{s} – nicht ausgewertet ({e})").format(s=smiles, e=tr(str(exc))))
    results.sort(key=lambda x: x.rank)
    for k, r in enumerate(results, 1):
        r.position = k
    if use_2d:
        results.sort(key=lambda x: x.rank_2d)  # stabil: Gleichstände behalten die bisherige Reihenfolge
    return results, errors
