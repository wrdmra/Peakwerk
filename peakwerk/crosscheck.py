"""Probe gesamt prüfen: NMR (1H-Multipletts, 13C-Peaks), IR-Gruppen, HRMS, Elementaranalyse und TGA/DSC
gegeneinander (und gegen ein SMILES).

Hinweise, keine Beweise. Rechenkern ohne Oberfläche.

shortcut: feste Verschiebungsbereiche, Befund „Hinweis“ statt Widerspruch, wo die Messung schweigen darf
(austauschbare H, Aromat im IR); mit Lösungsmittel-/Substanzklassen-Regeln verfeinern, wenn nötig.
"""
from __future__ import annotations

from dataclasses import dataclass

from . import chem
from .i18n import tr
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
          ea: tuple[str, dict[str, float], str] | None = None, tga: list[tuple[float, float]] | None = None,
          dsc_melt: float | None = None, mp: str = "", hrms_tol: float = 5.0) -> list[Finding]:
    """Befunde aus den vorhandenen Daten (``None`` = nicht gemessen, die Prüfung entfällt).
    ``hrms``: (Summenformel aus dem MS-Reiter oder "", Ion, gemessenes m/z).
    ``ea``: (Summenformel oder "", gefundene Massenanteile in %, Solvat).
    ``tga``: Stufen (Onset °C, Massenverlust %); ``dsc_melt``: Onset des ersten Endotherms; ``mp``: Smp. „75-77“."""
    out: list[Finding] = []
    add = lambda t, ok, text: out.append(Finding(t, OK if ok is True else BAD if ok is False else HINT, text))  # noqa: E731
    seen = [g for g in ir_groups or [] if (irs.state(g) == irs.YES if "status" in g else g["p"] >= pmin)]
    found = {k for g in seen for k in irs._FOUND.get(g["group"], [])}
    unsure = {k for g in ir_groups or [] if irs.state(g) == irs.OPEN for k in irs._FOUND.get(g["group"], [])}
    h = [m.center for m in mults] if mults is not None else None

    if ir_groups is not None and c_ppms is not None:
        co = any(160 <= x <= 220 for x in c_ppms)
        if "C=O" in found:
            add("C=O", co, tr("IR C=O und 13C 160–220 ppm") if co else tr("IR zeigt C=O, aber 13C hat nichts bei 160–220 ppm"))
        elif co and "C=O" not in unsure:
            add("C=O", False, tr("13C hat ein Signal bei 160–220 ppm, aber IR zeigt keine C=O-Bande"))
        if "C≡N" in found:
            cn = any(115 <= x <= 125 for x in c_ppms)
            add("C≡N", cn, tr("IR C≡N und 13C 115–125 ppm") if cn else tr("IR zeigt C≡N, aber 13C hat nichts bei 115–125 ppm"))
    if ir_groups is not None and mults is not None:
        if found & {"O–H", "N–H", "X–H"}:
            ex = [f for f in fragments.find_fragments(mults) if f.name in ("COOH", "OH/NH (breit)")]
            add("O–H/N–H", True if ex else None, tr("IR O–H/N–H-Bande und breites 1H-Signal") if ex else
                tr("IR O–H/N–H-Bande, aber kein breites austauschbares 1H-Signal (kann im Lösungsmittel fehlen)"))
        ar = any(6.5 <= x <= 8.5 for x in h)
        if "Aromat" in found:
            add(tr("Aromat"), ar, tr("IR Aromat und 1H 6,5–8,5 ppm") if ar else tr("IR zeigt Aromat, aber 1H hat nichts bei 6,5–8,5 ppm"))
        elif ar and "Aromat" not in unsure:
            add(tr("Aromat"), None, tr("1H hat Signale bei 6,5–8,5 ppm, IR erkennt keinen Aromaten (Banden schwach oder nicht erfasst)"))

    if smiles.strip():
        try:
            mol = chem.parse_smiles(smiles)
        except ValueError as e:
            return out + [Finding("SMILES", BAD, str(e))]
        out.append(Finding(tr("Formel"), HINT, f"{chem.formula(mol)}, DBE {chem.dbe(mol):g}"))
        if mults is not None:
            r = structure.match_h(mol, mults)
            ok = r.h_visible - 1.5 <= r.h_measured <= r.h_expected + 1.5
            add(tr("H-Bilanz"), ok, tr("1H gemessen {m}, erwartet {v} sichtbar + {a} austauschbar").format(
                m=f"{r.h_measured:.1f}", v=r.h_visible, a=r.h_expected - r.h_visible)
                + ("" if ok else " – " + tr("passt nicht")))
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
                    extra = r["status"] == "unerwartet"
                    add(f"IR {tr(r['group'])}", False if extra and p >= P_SURE else None,
                        f"IR {tr(r['group'])} {tr(r['status'])}" + (f" (p = {p:.2f})" if extra else ""))
    if hrms:
        out += _hrms(*hrms, smiles, hrms_tol)
    if ea and ea[1]:
        out += _ea(*ea, smiles)
    if tga is not None:
        out += _tga(tga, ea[0] if ea else "", ea[2] if ea else "", smiles)
    if dsc_melt is not None:
        out += _dsc(dsc_melt, mp)
    return out


def _formula(text: str, smiles: str) -> dict[str, int] | None:
    from .ms import core as ms

    try:
        return ms.parse_formula(text) if text.strip() else (
            ms.parse_formula(chem.formula(chem.parse_smiles(smiles))) if smiles.strip() else None)
    except ValueError:
        return None


def _tga(steps: list[tuple[float, float]], text: str, solvate: str, smiles: str) -> list[Finding]:
    """Erste TGA-Stufe unter 250 °C gegen das Solvat der Elementaranalyse (± 1,5 Gew.-%); ohne Solvat Hinweis
    mit der Wassermenge, die der Verlust bedeuten würde."""
    from .ms import core as ms

    low = [(t, loss) for t, loss in steps if t < 250 and loss >= 1.0]
    f = _formula(text, smiles)
    if f is None:
        return [Finding("TGA", HINT, tr("Verlust {l} % ab {t} °C (für den Vergleich Formel oder SMILES eintragen)").format(
            l=f"{low[0][1]:.1f}", t=f"{low[0][0]:.0f}"))] if low else []
    m = ms.average_mass(f)
    if solvate.strip():
        try:
            m_solv = ms.average_mass(ms.with_solvate(f, solvate)) - m
        except ValueError:
            return []
        expect = 100 * m_solv / (m + m_solv)
        got = low[0][1] if low else 0.0
        ok = abs(got - expect) <= 1.5
        return [Finding("TGA/Solvat", OK if ok else BAD, tr("{s} erwartet {e} % Verlust, TGA {g} %").format(s=solvate.strip(), e=f"{expect:.1f}", g=f"{got:.1f}")
                        + ("" if low else " " + tr("(keine Stufe unter 250 °C)")))]
    if not low:
        return [Finding("TGA", OK, tr("kein Massenverlust unter 250 °C – lösungsmittelfrei"))]
    t, loss = low[0]
    n = loss / 100 * m / ((1 - loss / 100) * ms.average_mass({"H": 2, "O": 1}))
    return [Finding("TGA", HINT, tr("Verlust {l} % ab {t} °C ≙ {n} H2O je Formeleinheit – Solvat in der Elementaranalyse angeben?").format(
        l=f"{loss:.1f}", t=f"{t:.0f}", n=f"{n:.2f}"))]


def _dsc(onset: float, mp: str) -> list[Finding]:
    """DSC-Schmelzonset gegen den angegebenen Schmelzpunkt (± 3 °C um den Bereich)."""
    import re

    nums = [float(x) for x in re.findall(r"(?<![\d.])-?\d+(?:\.\d+)?", mp.replace(",", ".").replace("−", "-"))]
    if not nums:
        return [Finding("DSC", HINT, tr("erstes Endotherm (Schmelzen?) Onset {o} °C – Smp. in der Charakterisierung eintragen").format(o=f"{onset:.1f}"))]
    lo, hi = min(nums), max(nums)
    ok = lo - 3 <= onset <= hi + 3
    return [Finding("DSC/Smp.", OK if ok else BAD, tr("DSC-Onset {o} °C, Smp. {m} °C").format(o=f"{onset:.1f}", m=mp.strip())
                    + ("" if ok else " – " + tr("weicht ab (Polymorph, Zersetzung, Reinheit?)")))]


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
    return [Finding(tr("Elementaranalyse"), BAD if bad else OK,
                    f"{name}: " + (tr("außerhalb ± 0,4 %: {x}").format(x=", ".join(bad)) if bad else
                                   ", ".join(f"{e} {d:+.2f}" for e, (_c, d, _ok) in chk.items())))]


def _hrms(text: str, name: str, found: float | None, smiles: str, tolerance: float) -> list[Finding]:
    """HRMS: gemessenes m/z gegen die Formel (MS-Reiter, sonst aus dem SMILES); MS-Formel gegen SMILES-Formel."""
    from .ms import core as ms

    out = []
    try:
        f_smi = ms.parse_formula(chem.formula(chem.parse_smiles(smiles))) if smiles.strip() else None
        try:
            f_ms = ms.parse_formula(text) if text.strip() else None
        except ValueError:
            f_ms = ms.parse_formula(chem.formula(chem.parse_smiles(text.strip())))
    except ValueError:
        return out
    if f_ms and f_smi and ms.hill(f_ms) != ms.hill(f_smi):
        out.append(Finding(tr("HRMS-Formel"), BAD, tr("MS-Reiter {a}, SMILES ergibt {b}").format(a=ms.hill(f_ms), b=ms.hill(f_smi))))
    f = f_ms or f_smi
    if f and found:
        try:
            d = ms.ppm(found, ms.mz(f, name))
        except ValueError:
            return out
        out.append(Finding("HRMS", OK if abs(d) <= tolerance else BAD,
                           tr("{i} {f} für {m}: {d} ppm (Toleranz ±{t} ppm)").format(i=name, f=f"{found:.4f}", m=ms.hill(f), d=f"{d:+.2f}",
                                                                    t=f"{tolerance:g}")))
    return out


def report(findings: list[Finding]) -> str:
    """Klartext, ein Befund je Zeile, Zusammenfassung zuletzt."""
    if not findings:
        return tr("Keine Daten zum Prüfen (NMR, IR, HRMS, Elementaranalyse oder TGA/DSC auswerten).")
    n = sum(f.status == BAD for f in findings)
    return "\n".join(f"[{tr(f.status)}] {f.topic}: {f.text}" for f in findings) + "\n\n" + tr("{n} Widerspruch/Widersprüche.").format(n=n)
