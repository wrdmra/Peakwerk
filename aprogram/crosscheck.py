"""Probe gesamt prüfen: NMR (1H-Multipletts, 13C-Peaks) und IR-Gruppen gegeneinander (und gegen ein SMILES).

Hinweise, keine Beweise. Rechenkern ohne Oberfläche.

shortcut: feste Verschiebungsbereiche, Befund „Hinweis“ statt Widerspruch, wo die Messung schweigen darf
(austauschbare H, Aromat im IR); mit Lösungsmittel-/Substanzklassen-Regeln verfeinern, wenn nötig.
"""
from __future__ import annotations

from dataclasses import dataclass

from . import chem
from .ir import structure as irs
from .nmr import fragments, structure

OK, BAD, HINT = "stimmt überein", "Widerspruch", "Hinweis"
P_SURE = 0.9  # ab dieser Modell-Wahrscheinlichkeit gilt eine unerwartete IR-Gruppe als Widerspruch


@dataclass
class Finding:
    topic: str
    status: str  # OK, BAD oder HINT
    text: str


def check(mults: list | None = None, c_ppms: list[float] | None = None, ir_groups: list[dict] | None = None,
          smiles: str = "", pmin: float = 0.5, hrms: tuple[str, str, float | None] | None = None,
          ea: tuple[str, dict[str, float], str] | None = None) -> list[Finding]:
    """Befunde aus den vorhandenen Daten (``None`` = nicht gemessen, die Prüfung entfällt).
    ``hrms``: (Summenformel aus dem MS-Reiter oder "", Ion, gemessenes m/z).
    ``ea``: (Summenformel oder "", gefundene Massenanteile in %, Solvat)."""
    out: list[Finding] = []
    add = lambda t, ok, text: out.append(Finding(t, OK if ok is True else BAD if ok is False else HINT, text))  # noqa: E731
    found = {k for g in ir_groups or [] if g["p"] >= pmin for k in irs._FOUND.get(g["group"], [])}
    h = [m.center for m in mults] if mults is not None else None

    if ir_groups is not None and c_ppms is not None:
        co = any(160 <= x <= 220 for x in c_ppms)
        if "C=O" in found:
            add("C=O", co, "IR C=O und 13C 160–220 ppm" if co else "IR zeigt C=O, aber 13C hat nichts bei 160–220 ppm")
        elif co:
            add("C=O", False, "13C hat ein Signal bei 160–220 ppm, aber IR zeigt keine C=O-Bande")
        if "C≡N" in found:
            cn = any(115 <= x <= 125 for x in c_ppms)
            add("C≡N", cn, "IR C≡N und 13C 115–125 ppm" if cn else "IR zeigt C≡N, aber 13C hat nichts bei 115–125 ppm")
    if ir_groups is not None and mults is not None:
        if found & {"O–H", "N–H", "X–H"}:
            ex = [f for f in fragments.find_fragments(mults) if f.name in ("COOH", "OH/NH (breit)")]
            add("O–H/N–H", True if ex else None, "IR O–H/N–H-Bande und breites 1H-Signal" if ex else
                "IR O–H/N–H-Bande, aber kein breites austauschbares 1H-Signal (kann im Lösungsmittel fehlen)")
        ar = any(6.5 <= x <= 8.5 for x in h)
        if "Aromat" in found:
            add("Aromat", ar, "IR Aromat und 1H 6,5–8,5 ppm" if ar else "IR zeigt Aromat, aber 1H hat nichts bei 6,5–8,5 ppm")
        elif ar:
            add("Aromat", None, "1H hat Signale bei 6,5–8,5 ppm, IR erkennt keinen Aromaten (Banden schwach oder nicht erfasst)")

    if smiles.strip():
        try:
            mol = chem.parse_smiles(smiles)
        except ValueError as e:
            return out + [Finding("SMILES", BAD, str(e))]
        out.append(Finding("Formel", HINT, f"{chem.formula(mol)}, DBE {chem.dbe(mol):g}"))
        if mults is not None:
            r = structure.match_h(mol, mults)
            ok = r.h_visible - 1.5 <= r.h_measured <= r.h_expected + 1.5
            add("H-Bilanz", ok, f"1H gemessen {r.h_measured:.1f}, erwartet {r.h_visible} sichtbar + "
                f"{r.h_expected - r.h_visible} austauschbar" + ("" if ok else " – passt nicht"))
        if ir_groups is not None:
            pmax: dict[str, float] = {}
            for g in ir_groups:
                for k in irs._FOUND.get(g["group"], []):
                    pmax[k] = max(pmax.get(k, 0.0), g["p"])
            for r in irs.compare(smiles, ir_groups, pmin):
                if r["status"] != "erwartet + gefunden":
                    # fehlende Bande: Hinweis (schwach/verdeckt); unerwartete Gruppe: das Modell schätzt nur
                    # Wahrscheinlichkeiten, Widerspruch erst ab p ≥ 0,9
                    p = pmax.get(r["group"], 0.0)
                    bad = "fehlt" not in r["status"] and p >= P_SURE
                    add(f"IR {r['group']}", False if bad else None,
                        f"IR {r['group']} {r['status']}" + (f" (p = {p:.2f})" if "fehlt" not in r["status"] else ""))
    if hrms:
        out += _hrms(*hrms, smiles)
    if ea and ea[1]:
        out += _ea(*ea, smiles)
    return out


def _ea(text: str, found: dict[str, float], solvate: str, smiles: str) -> list[Finding]:
    """Elementaranalyse gegen die Formel (MS-Reiter, sonst SMILES): jedes Element innerhalb ± 0,4 %."""
    from .ms import core as ms

    try:
        f = ms.parse_formula(text) if text.strip() else (
            ms.parse_formula(chem.formula(chem.parse_smiles(smiles))) if smiles.strip() else None)
        chk = ms.ea_check(f, found, solvate) if f else {}
    except ValueError:
        return []
    if not chk:
        return []
    bad = [f"{e} {d:+.2f}" for e, (_c, d, ok) in chk.items() if not ok]
    name = ms.hill(f) + (f"·{solvate.strip()}" if solvate.strip() else "")
    return [Finding("Elementaranalyse", BAD if bad else OK,
                    f"{name}: " + (f"außerhalb ± 0,4 %: {', '.join(bad)}" if bad else
                                   ", ".join(f"{e} {d:+.2f}" for e, (_c, d, _ok) in chk.items())))]


def _hrms(text: str, name: str, found: float | None, smiles: str) -> list[Finding]:
    """HRMS: gemessenes m/z gegen die Formel (MS-Reiter, sonst aus dem SMILES); MS-Formel gegen SMILES-Formel."""
    from .ms import core as ms

    out = []
    try:
        f_smi = ms.parse_formula(chem.formula(chem.parse_smiles(smiles))) if smiles.strip() else None
        f_ms = ms.parse_formula(text) if text.strip() else None
    except ValueError:
        return out
    if f_ms and f_smi and ms.hill(f_ms) != ms.hill(f_smi):
        out.append(Finding("HRMS-Formel", BAD, f"MS-Reiter {ms.hill(f_ms)}, SMILES ergibt {ms.hill(f_smi)}"))
    f = f_ms or f_smi
    if f and found:
        try:
            d = ms.ppm(found, ms.mz(f, name))
        except ValueError:
            return out
        out.append(Finding("HRMS", OK if abs(d) <= 5 else BAD,
                           f"{name} {found:.4f} für {ms.hill(f)}: {d:+.1f} ppm" + ("" if abs(d) <= 5 else " (> 5 ppm)")))
    return out


def report(findings: list[Finding]) -> str:
    """Klartext, ein Befund je Zeile, Zusammenfassung zuletzt."""
    if not findings:
        return "Keine Daten zum Prüfen (NMR- und IR-Auswertung nötig)."
    n = sum(f.status == BAD for f in findings)
    return "\n".join(f"[{f.status}] {f.topic}: {f.text}" for f in findings) + f"\n\n{n} Widerspruch/Widersprüche."
