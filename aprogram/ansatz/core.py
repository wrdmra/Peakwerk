"""Ansatzrechner (Stöchiometrie): je Reagenz aus Äquivalenten, Molmasse, Gehalt, Dichte bzw. Konzentration die
Stoffmenge, Einwaage und das Volumen; theoretische Ausbeute des Produkts; Zeile für den Experimentalteil.
Rechenkern ohne Oberfläche."""

from __future__ import annotations

import re
from dataclasses import asdict, dataclass

from .. import chem

# Standard-Atomgewichte (IUPAC, konventionelle Werte) für Reagenzien – mehr Elemente als ms.core (nur Organik/HRMS)
WEIGHTS = {
    "H": 1.008, "D": 2.014, "Li": 6.94, "B": 10.81, "C": 12.011, "N": 14.007, "O": 15.999, "F": 18.998,
    "Na": 22.990, "Mg": 24.305, "Al": 26.982, "Si": 28.085, "P": 30.974, "S": 32.06, "Cl": 35.45, "K": 39.098,
    "Ca": 40.078, "Sc": 44.956, "Ti": 47.867, "Cr": 51.996, "Mn": 54.938, "Fe": 55.845, "Co": 58.933, "Ni": 58.693,
    "Cu": 63.546, "Zn": 65.38, "Ga": 69.723, "Ge": 72.630, "As": 74.922, "Se": 78.971, "Br": 79.904, "Rb": 85.468,
    "Sr": 87.62, "Zr": 91.224, "Mo": 95.95, "Ru": 101.07, "Rh": 102.906, "Pd": 106.42, "Ag": 107.868,
    "Cd": 112.414, "In": 114.818, "Sn": 118.710, "Sb": 121.760, "Te": 127.60, "I": 126.904, "Cs": 132.905,
    "Ba": 137.327, "La": 138.905, "Ce": 140.116, "Sm": 150.36, "Yb": 173.045, "W": 183.84, "Os": 190.23,
    "Ir": 192.217, "Pt": 195.084, "Au": 196.967, "Hg": 200.592, "Tl": 204.38, "Pb": 207.2, "Bi": 208.980,
}


def formula_mass(text: str) -> float:
    """Molmasse einer Summenformel mit Klammern, Kristallwasser und Kürzeln (ABBR): 'Pd(PPh3)4', 'Et3N',
    'Pd(OAc)2', '[Cu(NH3)4]SO4', 'CuSO4·5H2O'. ValueError, wenn nicht lesbar."""
    total = 0.0
    for part in re.split(r"[·*•]", text.replace(" ", "")):
        m = re.match(r"(\d+(?:\.\d+)?)?(.+)$", part)
        if not m:
            raise ValueError(f"Summenformel nicht lesbar: {text!r}")
        total += float(m.group(1) or 1) * _group_mass(m.group(2), text)
    return total


def _group_mass(s: str, text: str) -> float:
    stack, pos = [0.0], 0
    for m in re.finditer(r"([A-Z][a-z]?|[(\[]|[)\]])(\d*)", s):
        if m.start() != pos:
            break
        tok, k = m.group(1), int(m.group(2) or 1)
        if tok in "([":
            if m.group(2):
                break
            stack.append(0.0)
        elif tok in ")]":
            if len(stack) < 2:
                break
            inner = stack.pop()
            stack[-1] += inner * k
        elif tok in WEIGHTS or tok in ABBR:
            stack[-1] += WEIGHTS.get(tok, 0.0) * k or ABBR[tok] * k
        else:
            break
        pos = m.end()
    if pos != len(s) or len(stack) != 1 or not stack[0]:
        raise ValueError(f"Summenformel nicht lesbar: {text!r}")
    return stack[0]


# zweibuchstabige Kürzel, die mit keinem Element in WEIGHTS kollidieren (Pr = Praseodym bleibt daher draußen)
ABBR = {k: _group_mass(v, v) for k, v in {"Me": "CH3", "Et": "C2H5", "Bu": "C4H9", "Ph": "C6H5", "Bn": "C7H7",
                                          "Cy": "C6H11", "Ac": "C2H3O", "Ts": "C7H7SO2", "Tf": "CF3SO2"}.items()}


def molar_mass(text: str) -> float | None:
    """Molmasse aus Zahl (g/mol), Summenformel oder SMILES; None, wenn nichts davon lesbar ist."""
    t = text.strip()
    if not t:
        return None
    try:
        return float(t.replace(",", ".")) or None
    except ValueError:
        pass
    for f in (lambda: formula_mass(t), lambda: formula_mass(chem.formula(chem.parse_smiles(t)))):
        try:
            return f()
        except (ValueError, KeyError):
            continue
    return None


@dataclass
class Reagent:
    name: str = ""
    what: str = ""  # Molmasse, Summenformel oder SMILES
    eq: float = 1.0
    density: float = 0.0  # g/mL; Flüssigkeit → Volumen
    conc: float = 0.0  # mol/L; Lösung (z. B. n-BuLi 2.5 M) → Volumen, Einwaage entfällt
    purity: float = 100.0  # Gew.-%
    mass_mg: float = 0.0  # Vorgabe: legt die Bezugsstoffmenge fest (erste Zeile mit Vorgabe)

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class Amount:
    mw: float | None
    mmol: float
    mass_mg: float | None  # Einwaage (mit Gehalt); None bei Lösungen oder ohne Molmasse
    volume_ml: float | None


def reference_mmol(rows: list[Reagent], ref_mmol: float = 0.0) -> float:
    """Bezugsstoffmenge (1 Äq.): aus der ersten Zeile mit Einwaage-Vorgabe, sonst ``ref_mmol``."""
    for r in rows:
        mw = molar_mass(r.what)
        if r.mass_mg > 0 and mw and r.eq > 0:
            return r.mass_mg * r.purity / 100 / mw / r.eq
    return ref_mmol


def compute(rows: list[Reagent], ref_mmol: float = 0.0) -> tuple[float, list[Amount]]:
    ref = reference_mmol(rows, ref_mmol)
    out = []
    for r in rows:
        mw = molar_mass(r.what)
        mmol = ref * r.eq
        if r.conc > 0:  # mmol / (mol/L) = mL
            out.append(Amount(mw, mmol, None, mmol / r.conc))
            continue
        mass = mmol * mw / (r.purity / 100) if mw and r.purity > 0 else None  # mmol · g/mol = mg
        out.append(Amount(mw, mmol, mass, mass / 1000 / r.density if mass and r.density > 0 else None))
    return ref, out


def theoretical_yield_mg(ref_mmol: float, product: str) -> float | None:
    mw = molar_mass(product)
    return ref_mmol * mw if mw else None


def _vol(ml: float) -> str:
    return f"{ml:.2f} mL" if ml >= 0.1 else f"{ml * 1000:.0f} µL"


def exp_line(rows: list[Reagent], amounts: list[Amount]) -> str:
    """'4-Iodphenol (220 mg, 1.00 mmol, 1.0 equiv), K2CO3 (276 mg, 2.00 mmol, 2.0 equiv) and n-BuLi (2.5 M, 0.80 mL,
    2.00 mmol, 2.0 equiv)'. Flüssigkeiten mit Masse und Volumen."""
    parts = []
    for r, a in zip(rows, amounts):
        if not r.name.strip() or a.mmol <= 0:
            continue
        q = []
        if r.conc > 0:
            q.append(f"{r.conc:g} M")
        if a.mass_mg is not None:
            q.append(f"{a.mass_mg / 1000:.2f} g" if a.mass_mg >= 1000 else f"{a.mass_mg:.0f} mg" if a.mass_mg >= 10 else f"{a.mass_mg:.1f} mg")
        if a.volume_ml is not None:
            q.append(_vol(a.volume_ml))
        q += [f"{a.mmol:.2f} mmol", f"{r.eq:.1f} equiv" if round(r.eq, 1) == round(r.eq, 3) else f"{r.eq:.3g} equiv"]
        parts.append(f"{r.name.strip()} ({', '.join(q)})")
    return ", ".join(parts[:-1]) + " and " + parts[-1] if len(parts) > 1 else "".join(parts)
