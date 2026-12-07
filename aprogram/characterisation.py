"""Charakterisierung einer Verbindung für den Experimentalteil: alle fertigen Zeilen (1H, 13C, 19F, 31P, IR, UV/Vis, HRMS)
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


def paragraph(nmr: list[str], ir: str = "", hrms: str = "", uv: str = "") -> str:
    """Ein Absatz, Zeilen mit „; “ verbunden, wie in den meisten Zeitschriften; Punkt am Ende."""
    parts = [p.strip().rstrip(".;") for p in [*nmr, ir, uv, hrms] if p and p.strip()]
    return "; ".join(parts) + "." if parts else ""
