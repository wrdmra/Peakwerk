"""Word-Export eines elektronischen Laborjournals („ELN_Reaction_*.docx“) lesen, ohne Oberfläche und ohne neues Paket.

Aufbau: Kopfabsatz „Code  Reaction: Titel“, „Collections: …“, Kopftabelle, je Stoff ein Absatz „Name  (Code|reactant)“
mit einer einzeiligen Tabelle (Rolle S/R/P, Formel, Molmasse, Masse, Volumen, Dichte, Stoffmenge, Äquivalente bzw.
Ausbeute), „Solvent(s): Name (10.0ml)“, „Description:“ als Freitext.

Übernommen wird nur, was in den Tabellen steht; „0.00“ heißt dort „nicht angegeben“. Unstimmigkeiten werden
gemeldet, nie korrigiert. Temperatur und Zeit aus dem Freitext sind nur Vorschläge."""
from __future__ import annotations

import re
import zipfile
from dataclasses import dataclass, field
from pathlib import Path
from xml.etree import ElementTree as ET

from . import spalten
from .series import tr

W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
MAX_FILE, MAX_XML = 30_000_000, 5_000_000  # Bytes; die echten Exporte haben wenige 10 kB
ROLES = ("S", "R", "P")
_UNITS = {"mass_mg": {"µg": 1e-3, "ug": 1e-3, "mg": 1.0, "g": 1e3, "kg": 1e6},
          "volume_ml": {"µl": 1e-3, "ul": 1e-3, "ml": 1.0, "l": 1e3},
          "n_mmol": {"µmol": 1e-3, "umol": 1e-3, "mmol": 1.0, "mol": 1e3}}


@dataclass
class Item:
    role: str
    name: str
    code: str  # Probencode, "" bei „reactant“
    formula: str
    m: float | None = None
    mass_mg: float | None = None
    volume_ml: float | None = None
    density: float | None = None
    n_mmol: float | None = None
    eq: float | None = None
    yield_pct: float | None = None
    half: dict = field(default_factory=dict)  # halbe letzte Stelle je Wert (Rundung der Anzeige)


@dataclass
class Reaction:
    path: Path
    code: str = ""
    title: str = ""
    collection: str = ""
    items: list = field(default_factory=list)
    solvents: list = field(default_factory=list)  # (Name, mL | None)
    description: str = ""
    warnings: list = field(default_factory=list)

    @property
    def product(self) -> Item | None:
        return next((i for i in self.items if i.role == "P"), None)


def _text(e) -> str:
    return "".join((x.text or "") if x.tag == W + "t" else "\t" if x.tag == W + "tab" else "\n" if x.tag == W + "br"
                   else "" for x in e.iter())


def _body(path: Path):
    bad = ValueError(f"Kein lesbarer Word-Export: {path.name}")
    try:
        if path.stat().st_size > MAX_FILE:
            raise bad
        with zipfile.ZipFile(path) as z:
            if z.getinfo("word/document.xml").file_size > MAX_XML:
                raise bad
            with z.open("word/document.xml") as f:
                data = f.read(MAX_XML + 1)  # die Angabe im Archiv kann lügen
        # Word schreibt keine DTD; Entitäten wären der Weg zur Speicherbombe
        if len(data) > MAX_XML or b"<!DOCTYPE" in data or b"<!ENTITY" in data:
            raise bad
        body = ET.fromstring(data).find(W + "body")
    except (OSError, KeyError, zipfile.BadZipFile, ET.ParseError, RuntimeError, NotImplementedError, EOFError):
        raise bad from None
    except Exception as e:  # zlib.error u. ä. bei beschädigtem Archiv
        raise bad from e
    if body is None:
        raise bad
    return body


def _number(text: str) -> tuple[float | None, float]:
    """(Wert, halbe letzte Stelle) einer Zahl wie „19.0“; nicht lesbar → (None, 0)."""
    text = text.strip().replace(",", ".")
    if not re.fullmatch(r"\d+(\.\d+)?", text):
        return None, 0.0
    decimals = len(text.partition(".")[2])
    return float(text), 0.5 * 10.0 ** -decimals


def _quantity(cell: str, key: str, warnings: list, where: str) -> tuple[float | None, float]:
    """„2.40 ml“ in der Einheit des Schlüssels; „0.00 …“ und leer = nicht angegeben."""
    text = cell.strip()
    if not text:
        return None, 0.0
    m = re.fullmatch(r"([\d.,]+)\s*([^\d\s.,]+)", text)
    value, half = _number(m[1]) if m else (None, 0.0)
    factor = _UNITS[key].get(m[2].lower().replace("μ", "µ")) if m else None
    if value is None or factor is None:
        warnings.append(tr(f"{where}: „{text}“ nicht lesbar, nicht übernommen."))
        return None, 0.0
    return (value * factor, half * factor) if value else (None, 0.0)


def _plain(cell: str) -> tuple[float | None, float]:
    value, half = _number(cell)
    return (value, half) if value else (None, 0.0)


def _item(cells: list[str], name: str, code: str, warnings: list) -> Item:
    cells = [c.strip() for c in cells] + [""] * 8
    item = Item(cells[0], name, code, cells[1])
    where = name
    for key, value in (("m", _plain(cells[2])), ("mass_mg", _quantity(cells[3], "mass_mg", warnings, where)),
                       ("volume_ml", _quantity(cells[4], "volume_ml", warnings, where)), ("density", _plain(cells[5])),
                       ("n_mmol", _quantity(cells[6], "n_mmol", warnings, where))):
        setattr(item, key, value[0])
        item.half[key] = value[1]
    last = cells[7]
    key = "yield_pct" if item.role == "P" else "eq"
    value, half = _plain(last.removesuffix("%"))
    if last and value is None and _number(last.removesuffix("%"))[0] != 0:
        warnings.append(tr(f"{where}: „{last}“ nicht lesbar, nicht übernommen."))
    setattr(item, key, value)
    item.half[key] = half
    return item


def read(path) -> Reaction:
    path = Path(path)
    r = Reaction(path)
    name, code, pending, described = "", "", False, False
    text: list[str] = []
    for e in _body(path):
        if e.tag == W + "p":
            line = _text(e).strip()
            if not line:
                continue
            if described:
                text.append(line)
            elif m := re.fullmatch(r"(\S+)\s+Reaction:\s*(.*)", line, re.S):
                r.code, r.title = m[1], m[2].strip()
            elif line.startswith("Collections:"):
                r.collection = line.partition(":")[2].strip()
            elif line.startswith("Solvent(s):"):
                rest = line.partition(":")[2]
                found = re.findall(r"\s*[,;]?\s*(.+?)\s*\(([\d.]+)\s*ml\)", rest)
                r.solvents = [(n, _number(v)[0] or None) for n, v in found] or [(rest.strip(), None)]
            elif line.startswith("Description:"):
                described = True
                if tail := line.partition(":")[2].strip():
                    text.append(tail)
            elif m := re.fullmatch(r"(.+?)\s+\(([^()\s]+)\)", line):
                name, code, pending = m[1], "" if m[2] == "reactant" else m[2], True
        elif e.tag == W + "tbl":
            for row in e.findall(W + "tr"):
                cells = [_text(c) for c in row.findall(W + "tc")]
                if cells and cells[0].strip() in ROLES:
                    if not pending:
                        r.warnings.append(tr("Stofftabelle ohne Namensabsatz."))
                    r.items.append(_item(cells, name if pending else "?", code if pending else "", r.warnings))
                    pending = False
    if not r.code or not r.items:
        raise ValueError(f"Kein Reaktionsexport erkannt: {path.name}")
    r.description = "\n".join(text)
    _check(r)
    return r


def _relative(item: Item, key: str) -> float:
    value = getattr(item, key)
    return item.half.get(key, 0.0) / value if value else 0.0


def _check(r: Reaction) -> None:
    """Nachrechnen mit der Rundung der angezeigten Stellen als Toleranz; nur melden."""
    from .ansatz import formula_mass

    ref = next((i for i in r.items if i.eq == 1.0 and i.role == "S"), None) or next(
        (i for i in r.items if i.eq == 1.0 and i.role != "P"), None)
    for i in r.items:
        if i.mass_mg and i.m and i.n_mmol:
            calc = i.mass_mg / i.m
            tol = _relative(i, "mass_mg") + _relative(i, "m") + _relative(i, "n_mmol")
            if abs(calc / i.n_mmol - 1) > tol:
                r.warnings.append(tr(f"{i.name}: Masse/Molmasse = {calc:.4g} mmol, angegeben {i.n_mmol:.4g} mmol."))
        if i.mass_mg and i.volume_ml and i.density:
            calc = i.volume_ml * i.density * 1000
            tol = _relative(i, "volume_ml") + _relative(i, "density") + _relative(i, "mass_mg")
            if abs(calc / i.mass_mg - 1) > tol:
                r.warnings.append(tr(f"{i.name}: Volumen × Dichte = {calc:.4g} mg, angegeben {i.mass_mg:.4g} mg."))
        if ref and ref.n_mmol and i.n_mmol and i is not ref:
            shown = i.yield_pct if i.role == "P" else i.eq
            key = "yield_pct" if i.role == "P" else "eq"
            if shown:
                calc = i.n_mmol / ref.n_mmol * (100 if i.role == "P" else 1)
                tol = _relative(i, "n_mmol") + _relative(ref, "n_mmol") + _relative(i, key)
                if abs(calc / shown - 1) > tol:
                    what = tr("Ausbeute") if i.role == "P" else tr("Äquivalente")
                    r.warnings.append(tr(f"{i.name}: {what} aus den Stoffmengen {calc:.4g}, angegeben {shown:.4g}."))
        if i.m and i.formula:
            try:
                calc = formula_mass(i.formula)
            except (ValueError, ImportError):
                continue
            # Molmasse ist auf drei Stellen gerundet; 0,5 für die verschiedenen Atomgewichtstabellen
            if abs(calc - i.m) > i.half.get("m", 0.0) + 0.5:
                r.warnings.append(tr(f"{i.name}: Formel {i.formula} ergibt {calc:.2f} g/mol, angegeben {i.m:g}."))
    if not ref and any(i.eq for i in r.items):
        r.warnings.append(tr("Kein Bezugsstoff mit 1,00 Äquivalenten."))
    if not r.product:
        r.warnings.append(tr("Kein Produkt eingetragen."))


# ------------------------------------------------------------------ Vorschläge aus dem Freitext
_NUM = r"(?:-\s?|−\s?)?\d+(?:[.,]\d+)?"
_TEMP = re.compile(rf"(?<![\w.,])({_NUM}(?:\s?(?:-|–|bis)\s?{_NUM})?)\s?(?:°|º|˚)\s?C\b"
                   r"|\b(Raumtemperatur|Raumtemp\.?|RT|rt|r\.t\.)(?![\w])")
_TIME = re.compile(r"(?<![\w.,-])(\d+(?:[.,]\d+)?(?:\s?(?:-|–|bis)\s?\d+(?:[.,]\d+)?)?)\s?"
                   r"(h|Stunden?|Std\.?|min|Min\.?|Minuten?|d|Tage?n?)(?![\w])"
                   r"|\b([Üü]ber ?[Nn]acht|[Üü]bers? (?:das )?(?:Wochenende|WE))\b")
_HOURS = {"h": 1.0, "s": 1.0, "m": 1 / 60, "d": 24.0, "t": 24.0}


@dataclass
class Hint:
    value: float | None  # °C bzw. h; None: kein einzelner Zahlenwert (RT, Bereich, „über Nacht“)
    shown: str
    context: str  # Textstelle


def _context(text: str, m: re.Match) -> str:
    a, b = max(m.start() - 40, 0), min(m.end() + 40, len(text))
    return ("…" if a else "") + " ".join(text[a:b].split()) + ("…" if b < len(text) else "")


def suggestions(r: Reaction) -> tuple[list[Hint], list[Hint]]:
    """(Temperaturen, Zeiten) aus Titel und Beschreibung, jede Fundstelle einzeln, nichts ausgewählt."""
    temps, times = [], []
    for source in (r.title, r.description):
        for m in _TEMP.finditer(source):
            number = m[1] and re.fullmatch(_NUM, m[1])
            value = float(m[1].replace("−", "-").replace(" ", "").replace(",", ".")) if number else None
            temps.append(Hint(value, " ".join(m[0].split()), _context(source, m)))
        for m in _TIME.finditer(source):
            value = None
            if m[1] and re.fullmatch(r"\d+(?:[.,]\d+)?", m[1]):
                unit = m[2].lower()
                key = "s" if unit.startswith(("std", "stunde")) else unit[0]
                value = float(m[1].replace(",", ".")) * _HOURS[key]
            times.append(Hint(value, " ".join(m[0].split()), _context(source, m)))
    return temps, times


# ------------------------------------------------------------------ Zuordnung und Spalten
def match(r: Reaction, names: list[str]) -> str | None:
    """Vorschlag Reaktion → Probe über Produktcode oder Reaktionscode; nur eindeutig, sonst None."""
    plain = lambda s: re.sub(r"[^a-z0-9]+", "", s.casefold())  # noqa: E731
    codes = [c for c in ((r.product.code if r.product else ""), r.code) if c]
    tokens = {name: {plain(t) for t in re.split(r"[\s_]+", name) if t} | {plain(name)} for name in names}
    # erst der ganze Code, dann ohne Kürzel davor („R40-A“ für „xyz-R40-A“)
    for wanted in ([plain(c) for c in codes], [plain(c.partition("-")[2]) for c in codes]):
        for code in wanted:
            found = [n for n in names if code and len(code) >= 2 and code in tokens[n]]
            if len(found) == 1:
                return found[0]
    return None


def columns_of(r: Reaction, temperature: float | None = None, hours: float | None = None) -> dict:
    """Spaltenwerte der Reaktion: ``{Name: (Typ, Einheit, Wert)}``. Temperatur und Zeit nur, wenn bestätigt."""
    out: dict = {"Reaktion": (spalten.TEXT, "", r.code)}
    for key, value in (("Titel", r.title), ("Collection", r.collection)):
        if value:
            out[key] = (spalten.TEXT, "", value)
    out |= spalten.amounts([{"role": i.role, "name": i.name, "mass_mg": i.mass_mg, "n_mmol": i.n_mmol, "eq": i.eq,
                             "volume_ml": i.volume_ml, "yield_pct": i.yield_pct} for i in r.items])
    for k, (name, ml) in enumerate(r.solvents, 1):
        suffix = "" if k == 1 else f" {k}"
        out["Lösungsmittel" + suffix] = (spalten.TEXT, "", name)
        if ml is not None:
            out["V Lösungsmittel" + suffix] = (spalten.NUMBER, "mL", ml)
    if temperature is not None:
        out["Temperatur"] = (spalten.NUMBER, "°C", temperature)
    if hours is not None:
        out["Zeit"] = (spalten.NUMBER, "h", hours)
    if r.warnings:
        out["ELN-Hinweise"] = (spalten.TEXT, "", " ".join(r.warnings))
    return out
