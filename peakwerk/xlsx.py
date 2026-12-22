"""Kleiner .xlsx-Schreiber (ZIP/XML ohne Abhängigkeit) und die Zahlenerkennung für Tabellenkopien. Ohne GUI."""

from __future__ import annotations

import io
import math
import os
import re
import zipfile
from pathlib import Path
from xml.sax.saxutils import escape, quoteattr

_NUM = r"[+\-−]?(?:0|[1-9]\d*)(?:[.,]\d+)?(?:[eE][+\-−]?\d+)?"
_PM = re.compile(rf"\s*({_NUM})\s*±\s*({_NUM})\s*(?:\(\s*n\s*=\s*(\d+)\s*\))?\s*")


def zahl(text: str) -> tuple[str, int, bool] | None:
    """(Zahl in Punktschreibweise, Nachkommastellen, mit Exponent) oder None, wenn der Text keine reine Zahl ist.
    Führende Nullen („007“), CAS-Nummern, „1-2“ und mehr als 15 Stellen bleiben Text."""
    t = text.strip()
    if not re.fullmatch(_NUM, t):
        return None
    mantisse, _, exp = t.lower().partition("e")
    frac = re.split(r"[.,]", mantisse)[1:]
    if len(re.sub(r"\D", "", mantisse).lstrip("0")) > 15:
        return None
    return t.replace("−", "-").replace(",", "."), len(frac[0]) if frac else 0, bool(exp)


def zahlformat(nachkomma: int, exponent: bool) -> str:
    """Excel-Zahlenformat, das die angezeigten Stellen behält („1.50“ bleibt 1,50)."""
    return ("0." + "0" * nachkomma if nachkomma else "0") + ("E+00" if exponent else "")


def split_pm(head: list[str] | None, rows: list[list[str]]) -> tuple[list[str] | None, list[list[str]]]:
    """Spalten mit „3,1 ± 0,3 (n = 3)“ in Wert, ±, n teilen; andere Zellen solcher Spalten stehen unter Wert."""
    breite = max((len(r) for r in rows), default=0)
    spalten = []  # je Spalte: (geteilt, mit n)
    for c in range(breite):
        treffer = [m for r in rows if c < len(r) and (m := _PM.fullmatch(str(r[c])))]
        spalten.append((bool(treffer), any(m[3] for m in treffer)))

    def zeile(r):
        out = []
        for c, v in enumerate(r):
            geteilt, mit_n = spalten[c]
            if not geteilt:
                out.append(v)
                continue
            m = _PM.fullmatch(str(v))
            out += [m[1], m[2]] if m else [v, ""]
            if mit_n:
                out.append((m[3] or "") if m else "")
        return out

    if head is not None:
        neu = []
        for c, h in enumerate(head):
            geteilt, mit_n = spalten[c] if c < breite else (False, False)
            neu += [h, f"± {h}", *([f"n ({h})"] if mit_n else [])] if geteilt else [h]
        head = neu
    return head, [zeile(r) for r in rows]


def kurvenblatt(kurven: list[tuple[str, str, str, object, object]]) -> tuple[list[str], list[list]]:
    """Kurven nebeneinander (eigene x-Werte je Kurve): ``kurven`` = (Name, x-Titel, y-Titel, x, y), Rohgenauigkeit."""
    head, spalten = [], []
    for name, xt, yt, x, y in kurven:
        head += [f"{name} · {xt}", f"{name} · {yt}"]
        spalten += [[float(v) for v in x], [float(v) for v in y]]
    laenge = max((len(s) for s in spalten), default=0)
    return head, [[s[i] if i < len(s) else None for s in spalten] for i in range(laenge)]


def _spalte(i: int) -> str:
    s = ""
    i += 1
    while i:
        i, rest = divmod(i - 1, 26)
        s = chr(65 + rest) + s
    return s


def _text(v: str) -> str:
    return escape(re.sub(r"[^\x09\x0a\x0d\x20-\ud7ff\ue000-\ufffd\U00010000-\U0010ffff]", "", v))


def write(path, sheets: list[tuple[str, list[str], list[list]]]) -> None:
    """``sheets``: (Blattname, Kopfzeile, Zeilen). Zahlen (auch als Text erkannte) werden echte Zahlen, alles andere
    Text (inlineStr, nie Formel)."""
    sheets = [s for s in sheets if s[1] or s[2]]
    if not sheets:
        raise ValueError("Nichts zu exportieren")
    formate: list[str] = []  # eigene Zahlenformate; Stil 3 + Index (0 Standard, 1 Kopf, 2 Text mit Formelschutz)

    def zelle(ref: str, v, stil: int = 0) -> str:
        if v is None or (isinstance(v, str) and not v) or (isinstance(v, float) and not math.isfinite(v)):
            return ""
        if not isinstance(v, str):
            return f'<c r="{ref}"><v>{float(v)!r}</v></c>'
        if not stil and (z := zahl(v)):
            f = zahlformat(z[1], z[2])
            if f not in formate:
                formate.append(f)
            return f'<c r="{ref}" s="{3 + formate.index(f)}"><v>{z[0]}</v></c>'
        if not stil and v.startswith(("=", "+", "-", "@")):
            stil = 2
        return f'<c r="{ref}" s="{stil}" t="inlineStr"><is><t xml:space="preserve">{_text(v[:32767])}</t></is></c>'

    namen: list[str] = []
    xml: list[str] = []
    for name, head, rows in sheets:
        name = re.sub(r"[\[\]:*?/\\]", " ", name).strip()[:31] or "Blatt"
        basis, i = name, 2
        while name.lower() in (n.lower() for n in namen):
            name, i = f"{basis[:27]} {i}", i + 1
        namen.append(name)
        if len(rows) + 1 > 1_048_576 or max([len(head), *map(len, rows)]) > 16_384:
            raise ValueError("Zu viele Zeilen oder Spalten für Excel")
        alle = [(head, 1)] + [(r, 0) for r in rows]
        laengen = [max(len(str(r[c])) for r in [head, *rows[:200]] if c < len(r)) for c in range(len(head))]
        breite = "".join(f'<col min="{c + 1}" max="{c + 1}" width="{min(max(n + 3, 12), 45)}" customWidth="1"/>'
                         for c, n in enumerate(laengen))
        daten = "".join(
            f'<row r="{n}">' + "".join(zelle(f"{_spalte(c)}{n}", v, stil) for c, v in enumerate(r)) + "</row>"
            for n, (r, stil) in enumerate(alle, 1))
        xml.append('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                   '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
                   '<sheetViews><sheetView workbookViewId="0"><pane ySplit="1" topLeftCell="A2" state="frozen"/>'
                   '</sheetView></sheetViews>'
                   + (f"<cols>{breite}</cols>" if breite else "") + f"<sheetData>{daten}</sheetData></worksheet>")

    ct = "application/vnd.openxmlformats-officedocument.spreadsheetml."
    rel = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
    kopf = '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
    n = len(xml)
    teile = {
        "[Content_Types].xml": kopf + '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
            '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
            '<Default Extension="xml" ContentType="application/xml"/>'
            f'<Override PartName="/xl/workbook.xml" ContentType="{ct}sheet.main+xml"/>'
            f'<Override PartName="/xl/styles.xml" ContentType="{ct}styles+xml"/>'
            + "".join(f'<Override PartName="/xl/worksheets/sheet{i}.xml" ContentType="{ct}worksheet+xml"/>'
                      for i in range(1, n + 1)) + "</Types>",
        "_rels/.rels": kopf + '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            f'<Relationship Id="rId1" Type="{rel}/officeDocument" Target="xl/workbook.xml"/></Relationships>',
        "xl/workbook.xml": kopf + '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
            f'xmlns:r="{rel}"><sheets>'
            + "".join(f'<sheet name={quoteattr(_raw(name))} sheetId="{i}" r:id="rId{i}"/>'
                      for i, name in enumerate(namen, 1)) + "</sheets></workbook>",
        "xl/_rels/workbook.xml.rels": kopf
            + '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            + "".join(f'<Relationship Id="rId{i}" Type="{rel}/worksheet" Target="worksheets/sheet{i}.xml"/>'
                      for i in range(1, n + 1))
            + f'<Relationship Id="rId{n + 1}" Type="{rel}/styles" Target="styles.xml"/></Relationships>',
        "xl/styles.xml": kopf + '<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
            + (f'<numFmts count="{len(formate)}">' + "".join(
                f'<numFmt numFmtId="{164 + i}" formatCode={quoteattr(f)}/>' for i, f in enumerate(formate))
               + "</numFmts>" if formate else "")
            + '<fonts count="2"><font><sz val="11"/><name val="Calibri"/></font>'
            '<font><b/><sz val="11"/><name val="Calibri"/></font></fonts>'
            '<fills count="2"><fill><patternFill patternType="none"/></fill>'
            '<fill><patternFill patternType="gray125"/></fill></fills>'
            '<borders count="1"><border><left/><right/><top/><bottom/><diagonal/></border></borders>'
            '<cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>'
            f'<cellXfs count="{3 + len(formate)}"><xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>'
            '<xf numFmtId="0" fontId="1" fillId="0" borderId="0" xfId="0" applyFont="1"/>'
            '<xf numFmtId="49" fontId="0" fillId="0" borderId="0" xfId="0" quotePrefix="1" applyNumberFormat="1"/>'
            + "".join(f'<xf numFmtId="{164 + i}" fontId="0" fillId="0" borderId="0" xfId="0" applyNumberFormat="1"/>'
                      for i in range(len(formate)))
            + '</cellXfs><cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles>'
            "</styleSheet>",
        **{f"xl/worksheets/sheet{i}.xml": s for i, s in enumerate(xml, 1)},
    }
    puffer = io.BytesIO()
    with zipfile.ZipFile(puffer, "w", zipfile.ZIP_DEFLATED) as z:
        for name, inhalt in teile.items():
            z.writestr(name, inhalt.encode("utf-8"))
    path = Path(path)
    tmp = path.with_name(path.name + ".tmp")  # erst vollständig schreiben, dann ersetzen
    try:
        tmp.write_bytes(puffer.getvalue())
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


def _raw(v: str) -> str:
    """Für Attribute: ungültige XML-Zeichen entfernen (quoteattr maskiert selbst)."""
    return re.sub(r"[\x00-\x1f]", " ", v)
