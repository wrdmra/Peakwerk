"""Restlösungsmittel im 1H-Spektrum quantifizieren: Fremdsignale (core.impurities) gegen das Produkt in mol-%
und Gew.-%. Rechenkern ohne Oberfläche.

shortcut: nur CDCl3 (wie core.impurities) und je Lösungsmittel eine Leitlinie; überlappt sie mit dem Produkt, ist der
Wert zu hoch – dann die Linienzerlegung nutzen.
"""

from __future__ import annotations

from dataclasses import dataclass

from . import core

# Leitlinie je Fremdsignal (ppm in CDCl3 wie IMPURITIES_CDCL3), H-Zahl dieser Linie, Summenformel
LEAD: dict[str, tuple[float, int, str]] = {
    "Wasser": (1.56, 2, "H2O"), "Aceton": (2.17, 6, "C3H6O"), "Dichlormethan": (5.30, 2, "CH2Cl2"),
    "DMSO": (2.62, 6, "C2H6OS"), "Methanol": (3.49, 3, "CH4O"), "Benzol": (7.36, 6, "C6H6"),
    "Diethylether": (3.48, 4, "C4H10O"), "Ethanol": (3.72, 2, "C2H6O"), "Ethylacetat": (4.12, 2, "C4H8O2"),
    "n-Hexan/Fett": (0.88, 6, "C6H14"), "THF": (3.76, 4, "C4H8O"), "Toluol": (2.36, 3, "C7H8"),
    "Triethylamin": (2.53, 6, "C6H15N"), "DMF": (8.02, 1, "C3H7NO"), "2-Propanol": (4.04, 1, "C3H8O"),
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
    own = [m for i, m in enumerate(mults) if i not in foreign and m.nh and m.integral > 0]
    if not own:
        return []
    unit = sum(m.integral for m in own) / sum(m.nh for m in own)
    found: dict[str, float] = {}
    big: set[str] = set()
    for i, names in foreign.items():
        for n in names:
            # enger als core.impurities (Verdacht): sonst zählt z. B. das Ibuprofen-CH bei 3.71 als THF (3.76)
            if n in LEAD and abs(mults[i].center - LEAD[n][0]) < (0.2 if n == "Wasser" else 0.03):
                found[n] = max(found.get(n, 0.0), mults[i].integral / LEAD[n][1] / unit)
                if mults[i].integral / unit >= 0.75:
                    big.add(n)
    out = []
    sure = {n: r for n, r in found.items() if n not in big}
    tot = 1 + sum(sure.values())
    mass = (product_mw or 0) + sum(r * ms.average_mass(ms.parse_formula(LEAD[n][2])) for n, r in sure.items())
    for n, r in sorted(found.items(), key=lambda kv: (kv[0] in big, -kv[1])):
        mw = ms.average_mass(ms.parse_formula(LEAD[n][2]))
        if n in big:  # nicht mitgerechnet; Werte als wäre es das Lösungsmittel
            out.append(Residual(n, LEAD[n][0], r, 100 * r / (1 + r), None, True))
            continue
        out.append(Residual(n, LEAD[n][0], r, 100 * r / tot, 100 * r * mw / mass if product_mw else None))
    return out


def report(res: list[Residual]) -> str:
    if not res:
        return "Keine Restlösungsmittel erkannt (nur CDCl3, Signale aus der automatischen Auswertung)."
    sure = [r for r in res if not r.doubtful]
    lines = [f"{r.name} ({r.ppm:.2f} ppm): {r.mol_ratio:.3f} mol/mol Produkt, {r.mol_pct:.1f} mol-%"
             + (f", {r.wt_pct:.1f} Gew.-%" if r.wt_pct is not None else "") for r in sure]
    lines += [f"unsicher – {r.name} ({r.ppm:.2f} ppm) könnte ein Produktsignal sein (≥ 1 H groß); "
              f"falls doch Lösungsmittel: {r.mol_ratio:.3f} mol/mol" for r in res if r.doubtful]
    if sure and all(r.wt_pct is not None for r in sure):
        lines.append(f"Produktgehalt ≈ {100 - sum(r.wt_pct for r in sure):.1f} Gew.-% (nur erkannte Lösungsmittel)")
    return "\n".join(lines)
