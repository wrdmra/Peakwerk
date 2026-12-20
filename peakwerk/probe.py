"""Probenmolekül: Kennungen sowie bekannte und vorhergesagte Werte als Zeilen für Bericht, Publikationsexport und
Substanzbibliothek. Ohne RDKit und Qt; die Werte kommen aus dem Molekül-Reiter (PubChem-Stoffdaten, Vorhersage)."""
from __future__ import annotations

from html import escape

from .i18n import tr

KNOWN = (("melting_point", "Schmelzpunkt"), ("boiling_point", "Siedepunkt"), ("flash_point", "Flammpunkt"))
IDENTIFIERS = (("name", "Name"), ("formula", "Summenformel"), ("mass", "Molare Masse"), ("smiles", "SMILES"),
               ("inchikey", "InChIKey"), ("inchi", "InChI"), ("cid", "PubChem-CID"), ("cas", "CAS-Nummer"))
PREDICTION_SOURCE = "Joback und Reid, Stein und Brown (berechnet)"


def label(m) -> str:
    """Kurzform für die Statuszeile: Name · Formel."""
    return " · ".join(x for x in (m.name, m.formula) if x)


def identifiers(m) -> list[tuple[str, str]]:
    return [(tr(name), f"{v:.2f} g/mol" if key == "mass" else str(v))
            for key, name in IDENTIFIERS if (v := getattr(m, key, None)) not in (None, "")]


def known(props) -> dict[str, dict[str, str]]:
    """Gemessene Werte aus PubChem: {Schlüssel: {"value": Text, "source": Quelle}}; Temperaturen als Median."""
    out: dict[str, dict[str, str]] = {}
    if props is None:
        return out
    for key, _ in KNOWN:
        s = props.summary(key)
        if s:
            span = f", {s.low:.0f}…{s.high:.0f} °C" if s.spread else ""
            out[key] = {"value": f"{s.median:.1f} °C", "source": f"PubChem, Median aus {s.n} Werten{span}"}
    for e in props.entries.get("density") or []:
        out["density"] = {"value": e.text, "source": f"PubChem, {e.source}".rstrip(", ")}
        break
    return out


def rows(m, props=None, prediction=None) -> list[tuple[str, str, str, str]]:
    """(Größe, Wert, Art, Quelle): erst die bekannten, dann die vorhergesagten Werte."""
    names = dict(KNOWN, density="Dichte")
    out = [(tr(names[k]), v["value"], tr("bekannt"), v["source"]) for k, v in known(props).items()]
    p = prediction
    if p is not None:
        src = tr(PREDICTION_SOURCE)
        if p.ok and p.tb_c is not None:
            out.append((tr("Siedepunkt"), f"{p.tb_c:.0f} °C", tr("vorhergesagt"), src))
        if p.ok and p.tm_c is not None:
            out.append((tr("Schmelzpunkt"), f"{p.tm_c:.0f} °C", tr("vorhergesagt"), src))
        if p.logp is not None:
            out.append(("logP", f"{p.logp:.2f}", tr("vorhergesagt"), "RDKit (Crippen)"))
        if p.tpsa is not None:
            out.append(("TPSA", f"{p.tpsa:.1f} Å²", tr("vorhergesagt"), "RDKit"))
    return out


def text(m, props=None, prediction=None) -> str:
    """Klartext für Experimentalteil und Supporting Information."""
    lines = [f"{k}: {v}" for k, v in identifiers(m)]
    lines += [f"{g}: {w} ({a}; {q})" for g, w, a, q in rows(m, props, prediction)]
    return "\n".join(lines)


def html(m, props=None, prediction=None) -> str:
    """Tabellen für den PDF-Bericht."""
    cell = "<td style='padding-right:10px'>{}</td>"
    ident = "".join("<tr>" + cell.format(escape(k)) + cell.format(escape(v)) + "</tr>" for k, v in identifiers(m))
    values = "".join("<tr>" + "".join(cell.format(escape(x)) for x in r) + "</tr>" for r in rows(m, props, prediction))
    return (f"<table>{ident}</table>"
            + (f"<h4>{escape(tr('Bekannte und vorhergesagte Werte'))}</h4><table>{values}</table>" if values else ""))


def fill_record(record, m, props=None) -> None:
    """Molekül mit Kennungen und bekannten Werten in einen Substanz-Record eintragen (``substances.Record``)."""
    record.smiles = record.smiles or m.smiles
    record.inchikey, record.cas, record.cid = m.inchikey, m.cas, m.cid
    record.mol_name = m.name
    record.known = known(props)
