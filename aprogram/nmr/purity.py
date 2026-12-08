"""Restlösungsmittel im 1H-Spektrum quantifizieren: Fremdsignale (core.impurities) gegen das Produkt in mol-%
und Gew.-%. Rechenkern ohne Oberfläche.

shortcut: nur die Lösungsmittel aus core.IMPURITIES und je Fremdsignal eine Leitlinie; überlappt sie mit dem Produkt, ist der
Wert zu hoch – dann die Linienzerlegung nutzen.
"""

from __future__ import annotations

from dataclasses import dataclass

from . import core

# je Fremdsignal: H-Zahl der Leitlinie (erste Linie in core.IMPURITIES) und Summenformel
LEAD: dict[str, tuple[int, str]] = {
    "Wasser": (2, "H2O"), "Aceton": (6, "C3H6O"), "Dichlormethan": (2, "CH2Cl2"), "DMSO": (6, "C2H6OS"),
    "Methanol": (3, "CH4O"), "Benzol": (6, "C6H6"), "Acetonitril": (3, "C2H3N"), "Diethylether": (4, "C4H10O"),
    "Ethanol": (2, "C2H6O"), "Ethylacetat": (2, "C4H8O2"), "n-Hexan/Fett": (6, "C6H14"), "THF": (4, "C4H8O"),
    "Toluol": (3, "C7H8"), "Triethylamin": (6, "C6H15N"), "DMF": (1, "C3H7NO"), "2-Propanol": (1, "C3H8O"),
}


@dataclass
class Residual:
    name: str
    ppm: float
    mol_ratio: float  # mol Lösungsmittel je mol Produkt
    mol_pct: float
    wt_pct: float | None  # nur mit Molmasse des Produkts
    doubtful: bool = False  # Leitlinie so groß wie ≥ 1 Produkt-H: eher ein eigenes Signal (z. B. CH3-Triplett ≠ Hexan)


def quantify(spec: core.Spectrum, mults: list[core.Multiplet], product_mw: float | None = None) -> list[Residual]:
    """Integral pro H des Produkts aus allen Multipletts ohne Fremdsignal (mit H-Zahl); je erkanntem Lösungsmittel
    Leitlinien-Integral / H-Zahl / Einheit = Stoffmengenverhältnis."""
    from ..ms import core as ms

    foreign = core.impurities(spec, mults)
    table = core.IMPURITIES.get(core.solvent_key(spec.solvent) or "", {})
    lead = {n: table[n][0][0] for n in LEAD if n in table}
    own = [m for i, m in enumerate(mults) if i not in foreign and m.nh and m.integral > 0]
    if not own:
        return []
    unit = sum(m.integral for m in own) / sum(m.nh for m in own)
    found: dict[str, float] = {}
    big: set[str] = set()
    for i, names in foreign.items():
        for n in names:
            # enger als core.impurities (Verdacht): sonst zählt z. B. das Ibuprofen-CH bei 3.71 als THF (3.76)
            if n in lead and abs(mults[i].center - lead[n]) < (0.2 if n == "Wasser" else 0.03):
                found[n] = max(found.get(n, 0.0), mults[i].integral / LEAD[n][0] / unit)
                if mults[i].integral / unit >= 0.75:
                    big.add(n)
    out = []
    sure = {n: r for n, r in found.items() if n not in big}
    tot = 1 + sum(sure.values())
    mass = (product_mw or 0) + sum(r * ms.average_mass(ms.parse_formula(LEAD[n][1])) for n, r in sure.items())
    for n, r in sorted(found.items(), key=lambda kv: (kv[0] in big, -kv[1])):
        mw = ms.average_mass(ms.parse_formula(LEAD[n][1]))
        if n in big:  # nicht mitgerechnet; Werte als wäre es das Lösungsmittel
            out.append(Residual(n, lead[n], r, 100 * r / (1 + r), None, True))
            continue
        out.append(Residual(n, lead[n], r, 100 * r / tot, 100 * r * mw / mass if product_mw else None))
    return out


def report(res: list[Residual]) -> str:
    if not res:
        return "Keine Restlösungsmittel erkannt (CDCl3, DMSO-d6, CD3OD, Aceton-d6, C6D6; Signale aus der automatischen Auswertung)."
    sure = [r for r in res if not r.doubtful]
    lines = [f"{r.name} ({r.ppm:.2f} ppm): {r.mol_ratio:.3f} mol/mol Produkt, {r.mol_pct:.1f} mol-%"
             + (f", {r.wt_pct:.1f} Gew.-%" if r.wt_pct is not None else "") for r in sure]
    lines += [f"unsicher – {r.name} ({r.ppm:.2f} ppm) könnte ein Produktsignal sein (≥ 1 H groß); "
              f"falls doch Lösungsmittel: {r.mol_ratio:.3f} mol/mol" for r in res if r.doubtful]
    if sure and all(r.wt_pct is not None for r in sure):
        lines.append(f"Produktgehalt ≈ {100 - sum(r.wt_pct for r in sure):.1f} Gew.-% (nur erkannte Lösungsmittel)")
    return "\n".join(lines)
