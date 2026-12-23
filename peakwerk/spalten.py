"""Eigene Spalten je Probe (Synthesebedingungen, Roadmap Y3) ohne Oberfläche: Zahl mit Einheit, Text oder Datum.

Die Spalten stehen in ``series["fields"]`` (``{"name", "kind", "unit"}``), die Werte je Messprobe in
``sample["extra"]`` (Zahl als float, Datum als „JJJJ-MM-TT“); beides geht mit der Sitzung und dem Rückgängig mit.
Alte Sitzungen haben beides nicht. Eine Probe aus mehreren Messproben (Gruppe) wird beim Schreiben ganz belegt."""
from __future__ import annotations

import csv
import io
import re
from datetime import date

from . import wiederholung
from .series import tr

NUMBER, TEXT, DATE = "number", "text", "date"
_NUM = r"[+-]?(?:\d+(?:[.,]\d*)?|[.,]\d+)(?:[eE][+-]?\d+)?"


def fields(ser: dict) -> list[dict]:
    return ser.get("fields") or []


def field(ser: dict, name: str) -> dict | None:
    return next((f for f in fields(ser) if f["name"] == name), None)


def label(f: dict) -> str:
    return f"{f['name']} ({f['unit']})" if f.get("unit") else f["name"]


def add_field(ser: dict, name: str, kind: str, unit: str = "") -> dict:
    """Spalte anlegen (oder die gleichnamige nehmen); neu angelegte erscheinen auch in einer eigenen Spaltenwahl."""
    name, unit = name.strip(), unit.strip() if kind == NUMBER else ""
    if not name:
        raise ValueError(tr("Die Spalte braucht einen Namen."))
    if found := field(ser, name):
        if (found["kind"], found.get("unit", "")) != (kind, unit):
            raise ValueError(tr(f"Spalte {name} gibt es schon mit anderem Typ oder anderer Einheit."))
        return found
    f = {"name": name, "kind": kind, "unit": unit}
    ser.setdefault("fields", []).append(f)
    if ser.get("columns") is not None:
        ser["columns"].append("syn:" + name)
    return f


def remove_field(ser: dict, name: str) -> None:
    ser["fields"] = [f for f in fields(ser) if f["name"] != name]
    for s in ser["samples"]:
        s.get("extra", {}).pop(name, None)
    if ser.get("columns") is not None:
        ser["columns"] = [k for k in ser["columns"] if k != "syn:" + name]


def parse(f: dict, text: str):
    """Eingabe → gespeicherter Wert; leer → None. ValueError mit Meldung, wenn es nicht passt (nie geraten)."""
    text = text.strip()
    if not text:
        return None
    if f["kind"] == TEXT:
        return text
    if f["kind"] == DATE:
        if m := re.fullmatch(r"(\d{4})-(\d{1,2})-(\d{1,2})(?:[ T]00:00(?::00)?)?", text):
            y, mo, d = map(int, m.groups())
        elif m := re.fullmatch(r"(\d{1,2})\.(\d{1,2})\.(\d{2}|\d{4})", text):
            d, mo, y = map(int, m.groups())
            y += 2000 if y < 100 else 0
        else:
            raise ValueError(tr(f"„{text}“ ist kein Datum (TT.MM.JJJJ)."))
        try:
            return date(y, mo, d).isoformat()
        except ValueError:
            raise ValueError(tr(f"„{text}“ ist kein Datum (TT.MM.JJJJ).")) from None
    unit = f.get("unit", "")
    bare = text[: -len(unit)].strip() if unit and text.endswith(unit) else text
    # „1.234,5“ und „1,234.5“ sind mehrdeutig und werden abgelehnt
    if not re.fullmatch(_NUM, bare):
        raise ValueError(tr(f"„{text}“ ist keine Zahl in {unit or '–'}."))
    value = float(bare.replace(",", "."))
    if value != value or value in (float("inf"), float("-inf")):
        raise ValueError(tr(f"„{text}“ ist keine Zahl in {unit or '–'}."))
    return value


def show(f: dict, value) -> str:
    if value is None:
        return ""
    if f["kind"] == NUMBER:
        return f"{value:.10g}"
    if f["kind"] == DATE:
        return date.fromisoformat(value).strftime("%d.%m.%Y")
    return value


def probes(ser: dict) -> dict[str, list[dict]]:
    out: dict[str, list[dict]] = {}
    for s in ser["samples"]:
        out.setdefault(s.get("group") or s["name"], []).append(s)
    return out


def set_value(ser: dict, names: list[str], name: str, value) -> None:
    """Wert an allen Messproben der genannten Proben setzen; None löscht."""
    found = probes(ser)
    for probe in names:
        for s in found.get(probe, []):
            if value is None:
                s.get("extra", {}).pop(name, None)
            else:
                s.setdefault("extra", {})[name] = value


def summary(f: dict, members: list[dict]) -> tuple[str, float | None, float | None, int, str]:
    """(Text, Zahlenwert, Streuung, n, Hinweis) der Messproben einer Probe. Verschiedene Zahlen: Mittelwert ± s;
    verschiedene Texte oder Daten stehen nebeneinander."""
    have = [(s["name"], s["extra"][f["name"]]) for s in members if f["name"] in s.get("extra", {})]
    if not have:
        return "", None, None, 0, ""
    distinct = list(dict.fromkeys(v for _, v in have))
    note = "" if len(distinct) == 1 else tr("Einzelwerte") + ": " + "; ".join(f"{n}: {show(f, v)}" for n, v in have)
    if f["kind"] == NUMBER:
        if len(distinct) == 1:
            return show(f, distinct[0]), distinct[0], None, len(have), note
        stat = wiederholung.stats([v for _, v in have])
        return wiederholung.fmt(stat, ".4g"), stat.mean, stat.sd, stat.n, note
    text = " | ".join(show(f, v) for v in distinct)
    value = float(date.fromisoformat(distinct[0]).toordinal()) if f["kind"] == DATE and len(distinct) == 1 else None
    return text, value, None, len(have), note


def _head(text: str) -> tuple[str, str]:
    """„Name (Einheit)“ oder „Name [Einheit]“ → (Name, Einheit)."""
    if m := re.fullmatch(r"(.*\S)\s*[\[(]([^\[\]()]{1,12})[\])]", text.strip()):
        return m[1], m[2].strip()
    return text.strip(), ""


def _guess(values: list[str], unit: str) -> str:
    # Einheit in der Überschrift und mindestens eine Zahl: Zahlenspalte, unlesbare Zellen werden einzeln gemeldet
    if unit and any(re.fullmatch(_NUM, v.removesuffix(unit).strip()) for v in values):
        return NUMBER
    for kind in (NUMBER, DATE):
        try:
            for v in values:
                parse({"kind": kind, "unit": unit}, v)
        except ValueError:
            continue
        if values:
            return kind
    return TEXT


def paste(ser: dict, text: str) -> tuple[int, list[str]]:
    """Aus Excel kopierten Bereich (Tab-getrennt, erste Zeile Überschriften, erste Spalte Probenname) übernehmen.
    (Zahl der gesetzten Zellen, Meldungen). Zugeordnet wird nur über den Probennamen; unbekannte oder doppelte Namen,
    Zeilen mit zu vielen Zellen, leere und unlesbare Zellen werden gemeldet und ändern nichts."""
    rows = [r for r in csv.reader(io.StringIO(text), delimiter="\t") if any(c.strip() for c in r)]
    if len(rows) < 2 or len(rows[0]) < 2:
        return 0, [tr("Erwartet: eine Kopfzeile (Probe, dann Spaltennamen) und darunter je Probe eine Zeile.")]
    head, body = rows[0], rows[1:]
    messages = []
    known = probes(ser)
    folded: dict[str, list[str]] = {}
    for name in known:
        folded.setdefault(name.casefold(), []).append(name)
    seen: dict[str, int] = {}
    for r in body:
        seen[r[0].strip().casefold()] = seen.get(r[0].strip().casefold(), 0) + 1
    usable = []
    for line, r in enumerate(body, 2):
        name = r[0].strip()
        match = name if name in known else (folded.get(name.casefold(), [None])[0]
                                            if len(folded.get(name.casefold(), [])) == 1 else None)
        if not name:
            messages.append(tr(f"Zeile {line}: kein Probenname, übersprungen."))
        elif seen[name.casefold()] > 1:
            messages.append(tr(f"Zeile {line}: Probe {name} steht mehrfach da, übersprungen."))
        elif match is None:
            messages.append(tr(f"Zeile {line}: Probe {name} ist unbekannt, übersprungen."))
        elif len(r) > len(head):
            messages.append(tr(f"Zeile {line}: mehr Zellen als Überschriften, übersprungen."))
        else:
            usable.append((match, r + [""] * (len(head) - len(r))))
    count = 0
    used: set[str] = set()
    for c in range(1, len(head)):
        title, unit = _head(head[c])
        if not title:
            messages.append(tr(f"Spalte {c + 1}: ohne Überschrift, übersprungen."))
            continue
        f = next((f for f in fields(ser) if head[c].strip() in (label(f), f["name"])), None)
        if f is None and title and field(ser, title):
            messages.append(tr(f"Spalte {head[c].strip()}: Einheit passt nicht zur vorhandenen Spalte, übersprungen."))
            continue
        if not usable:
            continue
        if f is None:
            kind = _guess([r[c].strip() for _, r in usable if r[c].strip()], unit)
            if kind != NUMBER:
                title, unit = head[c].strip(), ""
            f = add_field(ser, title, kind, unit)
            messages.append(tr(f"Neue Spalte: {label(f)}"))
        if f["name"] in used:
            messages.append(tr(f"Spalte {head[c].strip()} steht mehrfach da, übersprungen."))
            continue
        used.add(f["name"])
        for probe, r in usable:
            try:
                value = parse(f, r[c])
            except ValueError as e:
                messages.append(f"{probe}, {f['name']}: {e}")
                continue
            if value is None:
                messages.append(tr(f"Lücke: {probe}, {f['name']} (nicht geändert)."))
                continue
            set_value(ser, [probe], f["name"], value)
            count += 1
    if missing := [n for n in known if n not in {p for p, _ in usable}]:
        messages.append(tr(f"Proben ohne Zeile: {', '.join(missing)}"))
    return count, messages


# ------------------------------------------------------------------ Mengen aus Laborjournal und Ansatzrechner
def amounts(items: list[dict]) -> dict[str, tuple[str, str, object]]:
    """Stoffe eines Ansatzes → {Spaltenname: (Typ, Einheit, Wert)}. ``items``: ``{"role": "S"|"R"|"P", "name",
    "mass_mg", "n_mmol", "eq", "volume_ml", "yield_pct"}``; fehlende Angaben entfallen (nie 0)."""
    out: dict[str, tuple[str, str, object]] = {}
    seen: dict[str, int] = {}

    def put(column: str, unit: str, value) -> None:
        if value is not None:
            out[column] = (TEXT if isinstance(value, str) else NUMBER, unit, value)

    for item in items:
        role = item["role"]
        base = {"S": "Edukt", "P": "Produkt"}.get(role) or item["name"]
        seen[base] = seen.get(base, 0) + 1
        key = base if seen[base] == 1 else f"{base} {seen[base]}"
        if role != "R":
            put(key, "", item["name"] or None)
        put(f"m {key}", "mg", item.get("mass_mg"))
        put(f"n {key}", "mmol", item.get("n_mmol"))
        put(f"V {key}", "mL", item.get("volume_ml"))
        if role == "P":
            put("Ausbeute" if seen[base] == 1 else f"Ausbeute {seen[base]}", "%", item.get("yield_pct"))
        else:
            put(f"Äq {key}", "", item.get("eq"))
    return out


def take(ser: dict, probe: str, values: dict[str, tuple[str, str, object]]) -> list[str]:
    """Werte in die Spalten der Probe schreiben (Spalten bei Bedarf anlegen); Meldungen zu Typkonflikten."""
    messages = []
    for name, (kind, unit, value) in values.items():
        try:
            add_field(ser, name, kind, unit)
        except ValueError as e:
            messages.append(str(e))
            continue
        set_value(ser, [probe], name, value)
    return messages


def new_sample(name: str) -> dict:
    """Probe ohne Messung (z. B. aus dem Laborjournal); Dateien kommen später dazu."""
    return {"name": name, "files": {}, "excluded": False, "note": "", "status": {}, "results": {}, "stamp": {},
            "temperature": None, "k": None, "group": ""}
