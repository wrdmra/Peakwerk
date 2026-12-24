"""Strukturprüfung eines Moleküls gegen alle Messungen der Probe (ohne Oberfläche). Befunde „widerspricht“, „offen“,
„passt“ mit Zahlen; bewusst keine Prozentzahl „Struktur richtig“.

¹H und ¹³C: Vorhersage (``spectra``) gegen Messsignale mit gemeinsam optimierter Zuordnung. Bis zur Toleranz ``NMR_TOL``
passt ein Paar, bis zur doppelten Toleranz bleibt es offen, darüber zählt ein Signal ohne Partner als Widerspruch –
außer die Vorhersage ist selbst zu unsicher (kein Tabellenwert, Streuung über der Toleranz), das H ist austauschbar oder
das Signal vermutlich überlagert. Formel, HRMS, IR, 2D und Kristall kommen aus ``candidates.compare``."""
from __future__ import annotations

from .. import candidates
from ..i18n import tr
from ..ir import structure as irs
from ..ms import core as ms
from ..nmr.assign2d import C_TOL_HMBC, C_TOL_HSQC, H_TOL
from ..nmr.core import solvent_key
from . import spectra, twod

NMR_TOL = {"1H": 0.3, "13C": 5.0}  # ppm, wie beim Überlagern der Vorhersage
ORDER = {"widerspricht": 0, "offen": 1, "passt": 2}


def _finding(status, method, text, target=None) -> dict:
    return {"status": status, "method": method, "text": text, "target": target}


def nmr_findings(m, mol, nucleus: str, peaks: list[float], integrals: list, mhz: float | None = None,
                 solvent: str | None = None) -> list[dict]:
    """Befunde eines Kerns. ``peaks``: gemessene δ; ``integrals``: H-Zahl je Peak oder ``None``. Jedem Befund hängt
    ``diff`` (gemessen − vorhergesagt, sonst ``None``) und ``predicted`` (True: vorhergesagtes Signal) an."""
    signals = spectra.predict_1h(m, mhz or 400.0) if nucleus == "1H" else spectra.predict_13c(m, solvent)
    tol, digits = NMR_TOL[nucleus], 2 if nucleus == "1H" else 1
    fmt = lambda x: f"{x:.{digits}f}"  # noqa: E731
    free = list(peaks)
    got: dict[int, tuple[float, bool]] = {}  # Signal → (Peak, innerhalb der einfachen Toleranz)
    for factor in (1, 2):
        rest = [i for i in range(len(signals)) if i not in got]
        for i, r in zip(rest, spectra.compare([signals[i] for i in rest], free, factor * tol)):
            if r["peak"] is not None:
                got[i] = r["peak"], factor == 1
        for peak, _ in [got[i] for i in rest if i in got]:
            free.remove(peak)
    out = []
    open_exchange = False
    for i, s in enumerate(signals):
        exchange = nucleus == "1H" and any(mol.atoms[a].el != "C" for a in s.atoms)
        sd = s.sd
        if nucleus == "1H":
            unsure = sd is not None and sd > tol
        else:
            unsure = sd is None or sd > tol
        spread = tr("Streuung ±{sd}").format(sd=fmt(sd)) if sd is not None else tr("ohne Streuungsangabe")
        expected = tr("erwartet {x} ppm ({spread}, Toleranz ±{tol})").format(x=fmt(s.delta), spread=spread, tol=fmt(tol))
        if i in got:
            peak, close = got[i]
            diff = peak - s.delta
            text = tr("{label}: gemessen {x} ppm, {expected}, Δ {d} ppm").format(
                label=s.label, x=fmt(peak), expected=expected, d=f"{diff:+.{digits}f}")
            status = "passt" if close else "offen"
            if not close:
                text += " – " + tr("außerhalb der Toleranz")
            nh = integrals[peaks.index(peak)] if nucleus == "1H" else None
            # =CH2 liefert zwei Signale desselben Atoms: liegen sie in einem gemessenen Peak, zählt die Summe
            both = sum(o.n for j, o in enumerate(signals) if o.atoms == s.atoms and (j == i or j not in got))
            if nh is not None and not exchange and min(abs(nh - s.n), abs(nh - both)) > 0.6:
                status = "widerspricht"
                text += " – " + tr("Integral {a} H statt {b} H").format(a=f"{nh:.1f}", b=s.n)
            out.append(_finding(status, nucleus, text, (nucleus, peak)) | {"diff": diff, "predicted": True})
            continue
        if exchange:
            status, why, open_exchange = "offen", tr("kein Signal; austauschbar, evtl. nicht sichtbar"), True
        elif any(abs(p - s.delta) <= tol for p in peaks):
            status, why = "offen", tr("kein eigenes Signal; vermutlich überlagert")
        elif unsure:
            status, why = "offen", tr("kein Signal; Vorhersage zu unsicher für einen Widerspruch")
        else:
            status, why = "widerspricht", tr("kein Signal gefunden")
        out.append(_finding(status, nucleus, f"{s.label}: {why}, {expected}") | {"diff": None, "predicted": True})
    for peak in free:
        near = min((s.delta for s in signals), key=lambda d: abs(d - peak), default=None)
        if near is not None and abs(near - peak) <= tol:
            status, why = "offen", tr("zweites Signal zu {x} ppm (z. B. diastereotope H, Verunreinigung)").format(x=fmt(near))
        elif open_exchange:
            status, why = "offen", tr("evtl. das austauschbare H")
        else:
            status, why = "widerspricht", tr("ohne Gegenstück in der Vorhersage")
        hint = "" if near is None else tr(", nächstes erwartetes {x} ppm (Toleranz ±{tol})").format(x=fmt(near), tol=fmt(tol))
        text = tr("Signal {x} ppm: {why}{hint}").format(x=fmt(peak), why=why, hint=hint)
        out.append(_finding(status, nucleus, text, (nucleus, peak)) | {"diff": None, "predicted": False})
    return out


def _ir_text(row, m, groups) -> str:
    exp = sorted({(b["lo"], b["hi"]) for b in spectra.ir_bands(m) if b["group"] == row["group"]})
    seen = [str(e["cm-1"]) for g in groups if row["group"] in irs._FOUND.get(g["group"], []) for e in g.get("evidence", [])]
    text = f"{tr(row['group'])} – {tr(row['status'])}"
    if exp:
        text += "; " + tr("erwartet {x} cm⁻¹").format(x=", ".join(f"{lo}–{hi}" for lo, hi in exp))
    if seen:
        text += "; " + tr("gemessen {x} cm⁻¹").format(x=", ".join(seen))
    return text


def check(m, data: candidates.Measurements) -> list[dict]:
    """Alle Befunde zu Molekül ``m`` (``core.Molecule``), sortiert: widerspricht, offen, passt. ``data.formula`` darf nur
    eine unabhängig bestimmte Formel enthalten, nicht die aus dem Molekül selbst vorbelegte."""
    mol = candidates.parse_candidate(m.smiles)
    base = candidates.compare(m.smiles, m.name, data, mol)
    out = []
    ir_rows = irs.compare(m.smiles, data.groups, 0.5) if data.groups else []
    for f in base.findings:
        method, target = f["method"], f["target"]
        if method in ("1H", "13C") and (data.h if method == "1H" else data.c):
            continue  # ersetzt durch die Prüfung gegen die Vorhersage
        if method == "IR" and data.groups:
            continue
        if method == "HRMS" and data.found is not None:
            calc = ms.mz(ms.parse_formula(base.formula), data.adduct)
            f = f | {"text": f["text"] + "; " + tr("gemessen {a}, berechnet {b}").format(a=f"{data.found:.5f}", b=f"{calc:.5f}")}
        if target and method in ("HSQC", "HMBC", "COSY"):
            c_tol = {"HSQC": C_TOL_HSQC, "HMBC": C_TOL_HMBC, "COSY": H_TOL}[method]
            f = f | {"text": f["text"] + " " + tr("(Toleranz F2 ±{a}, F1 ±{b} ppm)").format(a=H_TOL, b=c_tol)}
        out.append(f)
    for e in base.cross.get("missing", []):
        out.append(_finding("offen", e["type"], e["text"], (e["type"], e["f2"], e["f1"])))
    if data.h:
        nh = [x.nh for x in data.h]
        mhz = getattr(data.spectra.get("1H"), "mhz", None)
        out += nmr_findings(m, mol, "1H", [x.center for x in data.h], nh, mhz)
    if data.c:
        solvent = solvent_key(getattr(data.spectra.get("13C"), "solvent", None))
        out += nmr_findings(m, mol, "13C", list(data.c), [None] * len(data.c), solvent=solvent)
    for row in ir_rows:
        status = "passt" if row["status"] == "erwartet + gefunden" else "widerspricht"
        out.append(_finding(status, "IR", _ir_text(row, m, data.groups)))
    return sorted(out, key=lambda f: ORDER[f["status"]])
