"""Charakterisierung einer Verbindung für den Experimentalteil: alle fertigen Zeilen (1H, 13C, 19F, 31P, IR, UV/Vis, HRMS, Elementaranalyse, HPLC/GC, TGA/DSC, PXRD, CV)
in der üblichen Reihenfolge zu einem Absatz. Rechenkern ohne Oberfläche."""

from __future__ import annotations

from .nmr import core

ORDER = ["1H", "13C", "19F", "31P"]


def nmr_lines(sets: list, prefer=None) -> list[str]:
    """Je Kern eine Zeile: 1H aus Multipletts, sonst aus der Peakliste; DEPT/APT/JMOD und berechnete Spektren
    zählen nicht. ``prefer`` (gewählter Datensatz) hat Vorrang vor anderen Spektren desselben Kerns."""
    best: dict[str, str] = {}
    for d in sorted((d for d in sets if hasattr(d, "mults")), key=lambda d: d is not prefer):
        s = d.spec
        if s.derived or s.pulprog.lower().startswith(("dept", "apt", "jmod")) or s.nucleus in best:
            continue
        line = core.report(s, d.mults) if s.nucleus == "1H" and d.mults else (
            core.peak_report(s, d.peaks) if s.nucleus != "1H" and d.peaks else "")
        if line:
            best[s.nucleus] = line
    return [best[k] for k in sorted(best, key=lambda k: ORDER.index(k) if k in ORDER else len(ORDER))]


def sample_line(mass_mg: float = 0.0, molar_mass: float | None = None, theo_mmol: float = 0.0, appearance: str = "",
                mp: str = "", rf: str = "", eluent: str = "", rotation: str = "") -> str:
    """Kopf des Absatzes: 'Yield: 85% (175 mg, 0.85 mmol); colourless solid; mp 75–77 °C; Rf = 0.30 (PE/EtOAc 4:1)'.
    Ausbeute nur mit Masse und Molmasse; Prozent nur mit theoretischer Stoffmenge."""
    parts = []
    if mass_mg and molar_mass:
        mmol = mass_mg / molar_mass
        pct = f"{100 * mmol / theo_mmol:.0f}% " if theo_mmol else ""
        parts.append(f"Yield: {pct}({mass_mg:g} mg, {mmol:.2f} mmol)")
    if appearance.strip():
        parts.append(appearance.strip())
    if mp.strip():
        parts.append(f"mp {mp.strip().replace('-', '–')} °C")
    if rf.strip():
        parts.append(f"Rf = {rf.strip().replace(',', '.')}" + (f" ({eluent.strip()})" if eluent.strip() else ""))
    if rotation:
        parts.append(rotation)
    return "; ".join(parts)


def rotation_line(alpha: str, c: str, l_dm: str = "1", solvent: str = "", temp: str = "20") -> str:
    """Spezifischer Drehwert [α] = 100·α / (l·c), c in g/100 mL, l in dm:
    '[α]D²⁰ = +12.3 (c 1.00, CHCl3)'. Leer, wenn α oder c fehlen oder nicht lesbar sind."""
    try:
        a, conc, length = (float(v.strip().replace(",", ".")) for v in (alpha, c, l_dm or "1"))
    except ValueError:
        return ""
    if not conc or not length:
        return ""
    t = (temp or "").strip().translate(str.maketrans("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻"))
    sol = f", {solvent.strip()}" if solvent.strip() else ""
    return f"[α]D{t} = {100 * a / (length * conc):+.1f} (c {conc:.2f}{sol})"


def paragraph(nmr: list[str], ir: str = "", hrms: str = "", uv: str = "", ea: str = "", chrom: str = "",
              thermal: str = "", xrd: str = "", cv: str = "") -> str:
    """Ein Absatz, Zeilen mit „; “ verbunden, wie in den meisten Zeitschriften; Punkt am Ende."""
    parts = [p.strip().rstrip(".;") for p in [*nmr, ir, uv, hrms, ea, chrom, thermal, xrd, cv] if p and p.strip()]
    return "; ".join(parts) + "." if parts else ""
