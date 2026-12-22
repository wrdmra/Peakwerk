"""Eine Fragmentliste je Probe: Bausteine aus dem NMR (``nmr/gruppen.py``), Gruppen aus dem IR und die Summenformel
nebeneinander. Keine gemeinsame Wahrscheinlichkeit: jede Quelle bleibt für sich sichtbar.

Hinweise, keine Beweise. Rechenkern ohne Oberfläche.
"""
from __future__ import annotations

import html
import re
from dataclasses import dataclass

from .i18n import tr
from .ir import status
from .nmr import gruppen

AGREE, NMR, IR, CONTRA, OPEN = "NMR und IR stimmen überein", "nur NMR", "nur IR", "widerspricht", "offen"
# gesehen ist eine Gruppe mit der Antwort „vorhanden“ (ir/status.py); „nicht entscheidbar“ zählt weder so noch als fehlend
P_ABSENT, RECALL_SURE = 0.1, 0.85  # IR-Fehlen widerspricht nur, wenn das Modell die Gruppe sonst fast immer findet

_CO = ("Keton", "Aldehyd", "Ester/Lacton", "Carbonsäure", "Amid", "Anhydrid", "Säurehalogenid", "Carbonat",
       "Aldehyd/Keton/Ester/Säure (C=O)")
_OH = ("Alkohol (O-H)", "Phenol (O-H)", "Carbonsäure", "O-H oder N-H", "Amin primär (NH2)", "Amin sekundär (NH)", "Amid")
_AR, _HET = ("Benzolring",), ("Heteroaromat",)
_ETHER = ("Ether aliphatisch", "Aryl-Ether", "Alkohol (O-H)", "Ester/Lacton")

# Anfang des Bausteinnamens (englisch, wie in vendor/groups.py) → Formel, IR-Gruppen, streng (Fehlen im IR kann
# widersprechen: die Gruppe müsste dort sicher zu sehen sein). Reihenfolge zählt: erster Treffer.
_BLOCKS: list[tuple[str, str, tuple[str, ...], bool]] = [
    ("ethyl ester", "C3H5O2", ("Ester/Lacton",), True), ("ethoxy", "C2H5O", _ETHER, False),
    ("N-ethyl or ethyl ether", "C2H5", ("Ether aliphatisch", "Amin tertiär", "Amin sekundär (NH)"), False),
    ("ethyl on C", "C2H5", ("CH3",), False),
    ("isopropyl ester", "C4H7O2", ("Ester/Lacton",), True), ("isopropyl ether", "C3H7O", ("Ether aliphatisch",), False),
    ("isopropyl", "C3H7", ("CH3",), False), ("isobutyl", "C4H9", ("CH3",), False),
    ("gem-dimethyl on a", "C3H6", ("CH3",), False), ("gem-dimethyl", "C3H7", ("CH3",), False),
    ("Boc", "C5H9O2", ("Amid", "Ester/Lacton"), False), ("tert-butoxy", "C4H9O", _ETHER, False),
    ("tert-butyl", "C4H9", ("CH3",), False),
    ("CH3-CH-O", "C2H4O", _ETHER, False), ("CH3-CH", "C2H4", ("CH3",), False),
    ("methyl ester", "C2H3O2", ("Ester/Lacton",), True), ("aryl methyl ether", "CH3O", ("Aryl-Ether",), True),
    ("alkyl methyl ether", "CH3O", ("Ether aliphatisch",), True), ("methoxy", "CH3O", _ETHER + ("Aryl-Ether",), False),
    ("acetyl on O or N", "C2H3O", ("Ester/Lacton", "Amid"), True), ("acetate", "C2H3O2", ("Ester/Lacton",), True),
    ("methyl ketone", "C2H3O", ("Keton",), True),
    ("aryl methyl (", "CH3", _AR + _HET, False), ("acetyl or aryl methyl", "CH3", _CO + _AR, False),
    ("N-methyl", "CH3N", (), False), ("methyl on C=C", "CH3", ("Alken (C=C)",), False),
    ("aldehyde", "CHO", ("Aldehyd", "Aldehyd/Keton/Ester/Säure (C=O)"), True),
    ("carboxylic acid", "CHO2", ("Carbonsäure",), True),
    ("acidic OH/NH", "H", _OH, False), ("OH or NH", "H", _OH, False), ("OH", "HO", _OH, False),
    ("monosubstituted benzene", "C6H5", _AR, True), ("1,2-disubstituted", "C6H4", _AR, True),
    ("1,3-disubstituted", "C6H4", _AR, True), ("1,4-disubstituted", "C6H4", _AR, True),
    ("ortho- or meta-", "C6H4", _AR, True), ("1,2,3-tri", "C6H3", _AR, True), ("1,2,4-tri", "C6H3", _AR, True),
    ("1,3,5-tri", "C6H3", _AR, True), ("trisubstituted", "C6H3", _AR + _HET, False),
    ("1,2,3,4-tetra", "C6H2", _AR, True), ("1,2,4,5-", "C6H2", _AR, True),
    ("benzo-fused", "", _AR + _HET, False),
    ("4-substituted pyridine", "C5N", _HET, True), ("3-substituted pyridine", "C5N", _HET, True),
    ("2-substituted pyridine", "C5N", _HET, True), ("pyridine", "C5N", _HET, False),
    ("furan", "C4O", _HET, False), ("thiophene", "C4S", _HET, False), ("pyrrole", "C4N", _HET, False),
    ("n-propyl", "C3H7", ("CH3",), False), ("n-butyl", "C4H9", ("CH3",), False), ("n-alkyl", "C3H7", ("CH3",), False),
    ("X-CH2-CH2-Y", "C2H4", (), False), ("ABX", "C2H3", (), False), ("AB system", "CH2", (), False),
    ("(CH2)n", "CH2", (), False),
    ("trans", "C2H2", ("Alken (C=C)",), False), ("cis", "C2H2", ("Alken (C=C)",), False),
    ("vinyl group", "C2H3", ("Alken (C=C)",), False),
    ("ketone C=O", "CO", ("Keton", "Aldehyd/Keton/Ester/Säure (C=O)"), True),
    ("ester, acid or lactone", "CO2", _CO, True), ("carbamate", "CO", ("Carbonat", "Amid", "Ester/Lacton"), False),
    ("nitrile", "CN", ("Nitril",), False), ("acetal", "CHO2", ("Ether aliphatisch",), False),
    ("CH-O", "CHO", _ETHER, False), ("CH2-O", "CH2O", _ETHER, False),
    ("alkyne", "C2", ("Alkin (C≡C)",), False), ("CH2-S", "CH2S", (), False),
]


@dataclass
class Row:
    name: str  # übersetzt
    nmr: str
    ir: str
    formula: str
    verdict: str  # AGREE, NMR, IR, CONTRA, OPEN (deutsch; Anzeige über tr)
    nmr_target: tuple | None = None  # ("1H"|"13C", ppm) wie NmrView.goto
    ir_target: float | None = None  # cm⁻¹
    confidence: str = ""  # certain | likely | possible


def ir_entries(result: dict | None) -> dict[str, dict]:
    """Gruppe → {p, bands (cm⁻¹), precision, recall} aus dem IR-Ergebnis; ``fragment_entries`` (ir/core.py), sonst
    ``result["groups"]`` (ohne Trefferquote: dann widerspricht das Fehlen nie)."""
    if not result:
        return {}
    out = {}
    for g in result.get("groups", []):
        out[g["group"]] = {"p": g["p"], "bands": [e["cm-1"] for e in g.get("evidence", [])],
                           "precision": None, "recall": None, "status": status.state(g)}
    from .ir import core as ircore

    fragment_entries = getattr(ircore, "fragment_entries", None)
    for e in fragment_entries(result) if fragment_entries else []:
        bands = [b["cm-1"] if isinstance(b, dict) else b for b in e.get("bands") or []]
        out[e["group"]] = {"p": e["p"], "bands": bands, "precision": e.get("precision"), "recall": e.get("recall"),
                           "status": status.state(e)}
    return out


def _ir_text(found: list[tuple[str, dict]]) -> str:
    out = []
    for group, e in found:
        bands = ", ".join(f"{b:g}" for b in e["bands"][:3])
        extra = f", {tr('Treffer')} {e['recall']:.2f}" if e["recall"] is not None else ""
        out.append(f"{tr(group)}: p {e['p']:.2f}{extra}" + (f" ({bands} cm⁻¹)" if bands else ""))
    return "; ".join(out)


def _elements(formula: str) -> dict[str, int]:
    return {el: int(n or 1) for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", formula)}


def _block(name: str) -> tuple[str, tuple[str, ...], bool]:
    for prefix, formula, ir, strict in _BLOCKS:
        if name.startswith(prefix) or (prefix == "furan" and name.startswith("benzo-fused furan")):
            return formula, ir, strict
    return "", (), False


def _target(res: gruppen.Result, g) -> tuple | None:
    if g.h:
        return "1H", res.hs[g.h[0]].shift
    if g.c:
        return "13C", res.cs[g.c[0]].shift
    return None


def _absent_in_nmr(group: str, res: gruppen.Result) -> str:
    """Grund, warum das NMR die IR-Gruppe ausschließt; leer, wenn es dazu nichts sagen kann."""
    h = [p.shift for p in res.hs]
    c = [p.shift for p in res.cs]
    if group == "Aldehyd" and h and not any(9.0 <= x <= 11.0 for x in h):
        return tr("kein 1H bei 9–11 ppm")
    if group in ("Benzolring", "Heteroaromat") and h and c and not any(5.5 <= x <= 9.5 for x in h) \
            and not any(105 <= x <= 165 for x in c):
        return tr("weder 1H bei 5,5–9,5 noch 13C bei 105–165 ppm")
    if group == "Nitril" and c and not any(105 <= x <= 130 for x in c):
        return tr("kein 13C bei 105–130 ppm")
    return ""


def build(res: gruppen.Result | None, ir_result: dict | None = None, formula: str = "") -> list[Row]:
    """``formula``: Summenformel für die Elementprüfung (kann auch ohne NMR gesetzt sein)."""
    ir = ir_entries(ir_result)
    counts = res.counts if res else (gruppen.parse_formula(formula) if formula else {})
    rows: list[Row] = []
    covered: set[str] = set()
    for g in res.found if res else []:
        block, ir_names, strict = _block(g.name)
        labels = [res.hs[i].label() for i in g.h] + [res.cs[i].label() + " ¹³C" for i in g.c]
        nmr = " · ".join(dict.fromkeys(labels)) + " — " + "; ".join(gruppen.text(e) for e in g.evidence)
        level = {"certain": tr("sicher"), "likely": tr("wahrscheinlich"), "possible": tr("möglich")}[g.confidence]
        seen = [(n, ir[n]) for n in ir_names if n in ir and ir[n]["status"] == status.YES]
        row = Row(gruppen.text(g.name), f"{level}: {nmr}", _ir_text(seen), block, NMR, _target(res, g),
                  next((b for _, e in seen for b in e["bands"]), None), g.confidence)
        missing = [el for el, n in _elements(block).items() if counts and n > counts.get(el, 0)]
        if missing:
            row.verdict = CONTRA
            row.formula += " – " + tr("passt nicht zur Summenformel")
        elif seen:
            row.verdict = AGREE
            covered.update(n for n, _ in seen)
        elif strict and g.confidence == "certain" and ir_names and all(
                n in ir and ir[n]["status"] == status.NO and ir[n]["p"] < P_ABSENT
                and (ir[n]["recall"] or 0) >= RECALL_SURE for n in ir_names):
            row.verdict = CONTRA
            row.ir = tr("fehlt") + ": " + _ir_text([(n, ir[n]) for n in ir_names])
        elif ir and g.name.startswith("nitrile"):  # im Bereich der Aromaten: allein nur 15 % Präzision, zählt nur mit IR
            continue
        elif g.confidence == "possible":
            row.verdict = OPEN
        rows.append(row)

    specific_co = any(n in _CO[:-1] for n, e in ir.items() if e["status"] == status.YES)
    specific_oh = any(n in _OH and n != "O-H oder N-H" for n, e in ir.items() if e["status"] == status.YES)
    nmr_co = any(set(_block(g.name)[1]) & set(_CO) for g in res.found) if res else False
    for group, e in sorted(ir.items(), key=lambda kv: -kv[1]["p"]):
        if e["status"] != status.YES or group in covered:
            continue
        if group == "Aldehyd/Keton/Ester/Säure (C=O)" and (specific_co or nmr_co):
            continue
        if group == "O-H oder N-H" and specific_oh:
            continue
        why = _absent_in_nmr(group, res) if res else ""
        rows.append(Row(tr(group), why, _ir_text([(group, e)]), "", CONTRA if why else IR, None,
                        e["bands"][0] if e["bands"] else None))
    return rows


def hetero_rows(signals: list[tuple[str, float]]) -> list[Row]:
    """Je 31P-/19F-/11B-Signal eine Zeile mit den häufigsten Klassen des Bereichs (nur ein Hinweis)."""
    rows = []
    for nucleus, ppm in signals:
        top = gruppen.hetero(nucleus, ppm)
        if top:
            share = " · ".join(f"{tr(k)} {100 * p:.0f} %" for k, p in top)
            rows.append(Row(f"{nucleus}: {tr(top[0][0])}", f"{ppm:.1f} ppm — " + tr("Anteil der Datenbankwerte") + f": {share}",
                            "", "", OPEN, (nucleus, ppm), confidence="possible"))
    return rows


def open_text(res: gruppen.Result | None) -> str:
    """Was noch keinem Baustein zugeordnet ist."""
    if res is None:
        return ""
    ring = any(_block(g.name)[1] in (_AR, _HET, _AR + _HET) for g in res.found)
    c_open = [x for x in res.budget["c_open"] if not (ring and 105 <= float(x.split()[0]) <= 165)]
    parts = []
    if res.budget["h_open"]:
        parts.append(tr("1H ohne Baustein") + ": " + ", ".join(res.budget["h_open"]))
    if c_open:
        parts.append(tr("13C ohne Baustein") + ": " + ", ".join(c_open))
    if res.budget.get("h_missing"):
        parts.append(tr("H laut Formel minus Integrale") + f": {res.budget['h_missing']:g}")
    if "dbe_left" in res.budget:
        parts.append(tr("noch offene Doppelbindungsäquivalente") + f": {res.budget['dbe_left']:g}")
    if res.hs and not res.calibrated:
        parts.append(tr("H-Zahlen nicht kalibriert: kein NMR-Baustein gilt als sicher"))
    return " · ".join(parts)


HEADERS = ["Baustein", "Beleg ¹H/¹³C", "Beleg IR", "Formel", "Urteil"]


def to_html(rows: list[Row], rest: str) -> str:
    head = "".join(f"<th align='left'>{html.escape(tr(h))}</th>" for h in HEADERS)
    body = "".join("<tr>" + "".join(f"<td>{html.escape(x)}</td>" for x in (r.name, r.nmr, r.ir, r.formula,
                                                                          tr(r.verdict))) + "</tr>" for r in rows)
    note = tr("Hinweise aus festen Regeln, keine Beweise; die Quellen werden nicht verrechnet.")
    return (f"<table border='1' cellspacing='0' cellpadding='3' width='100%'><tr>{head}</tr>{body}</table>"
            f"<p>{html.escape(rest)}</p><p>{html.escape(note)}</p>")
