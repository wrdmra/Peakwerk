"""Bekannte Stoffdaten aus PubChem PUG View (Schmelz-/Siedepunkt, Dichte, Dampfdruck, Löslichkeit, Flammpunkt,
Beschreibung, GHS). PubChem liefert Freitext aus vielen Quellen; hier wird je Angabe Originaltext, Quelle und, wo
lesbar, ein Zahlenwert (°C bei Temperaturen) festgehalten. Der Netzabruf ist austauschbar (``fetch``), die Tests laufen
ohne Netz. Keine RDKit-/scipy-Importe."""

from __future__ import annotations

import hashlib
import json
import re
import statistics
import time
import urllib.parse
from collections.abc import Callable
from dataclasses import asdict, dataclass, field
from datetime import date, datetime
from pathlib import Path

from ..lookup import fetch_text

PUG_VIEW = "https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound/{cid}/JSON?heading={h}"
HEADINGS = {"melting_point": "Melting Point", "boiling_point": "Boiling Point", "density": "Density",
            "vapor_pressure": "Vapor Pressure", "solubility": "Solubility", "flash_point": "Flash Point",
            "physical_description": "Physical Description"}
TEMPERATURE = ("melting_point", "boiling_point", "flash_point")
GHS_HEADING = "GHS Classification"
LICENSE = ("Daten: PubChem (NCBI/NLM). Quelle und Lizenz gelten je Einzelwert (siehe Quellenangabe); es gelten die "
           "PubChem-Nutzungsbedingungen (https://pubchem.ncbi.nlm.nih.gov/docs/programmatic-access).")
MIN_GAP = 0.2  # s zwischen zwei Anfragen (PubChem: höchstens 5 pro Sekunde)
MAX_AGE_DAYS = 30
_last = [0.0]


@dataclass
class Entry:
    text: str  # Originaltext
    source: str = ""  # Quelle laut PubChem
    value: float | None = None  # Temperatur in °C (Mitte bei Bereich) bzw. Zahl bei Dichte
    low: float | None = None  # Bereichsgrenzen (°C), sonst gleich ``value``
    high: float | None = None
    unit: str = ""  # nur bei Dichte: Einheit wie angegeben
    decomposes: bool = False
    sublimes: bool = False
    pressure_mmhg: float | None = None  # Druck der Angabe, ``None`` = nicht genannt (Normaldruck)
    reduced: bool = False  # Druck weicht von ~760 mmHg ab

    @property
    def span(self) -> float:
        return 0.0 if self.low is None or self.high is None else self.high - self.low

    @property
    def normal(self) -> bool:
        """Zählt für den Median: Zahl gelesen, Normaldruck, weder Zersetzung noch Sublimation."""
        return self.value is not None and not (self.reduced or self.decomposes or self.sublimes)


@dataclass
class Summary:
    median: float
    low: float  # kleinster / größter Einzelwert (Mitte), Spannweite = high - low
    high: float
    n: int  # Werte im Median
    excluded: int  # gelesene Werte ohne Median-Beitrag (vermindeter Druck, Zersetzung, Sublimation)

    @property
    def spread(self) -> float:
        return self.high - self.low


@dataclass
class Ghs:
    signal: str = ""  # „Danger“, „Warning“ oder leer
    pictograms: list[str] = field(default_factory=list)  # z. B. „GHS07 Irritant“
    statements: dict[str, str] = field(default_factory=dict)  # H-Code → Text


@dataclass
class Props:
    cid: int
    fetched: str = ""  # Abrufdatum (ISO)
    from_cache: bool = False  # Stand aus dem Speicher (offline oder noch frisch)
    entries: dict[str, list[Entry]] = field(default_factory=dict)
    ghs: Ghs = field(default_factory=Ghs)

    def summary(self, key: str) -> Summary | None:
        """Median und Spannweite über die Normaldruck-Werte (``None`` ohne solche)."""
        es = self.entries.get(key, [])
        vals = [e.value for e in es if e.normal]
        if not vals:
            return None
        return Summary(statistics.median(vals), min(vals), max(vals), len(vals),
                       sum(1 for e in es if e.value is not None) - len(vals))

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: dict) -> "Props":
        return cls(cid=int(d["cid"]), fetched=d.get("fetched", ""), from_cache=bool(d.get("from_cache", False)),
                   entries={k: [Entry(**e) for e in v] for k, v in d.get("entries", {}).items()},
                   ghs=Ghs(**d.get("ghs", {})))


# ---------------------------------------------------------------- Freitext

_NUM = r"-?\d+(?:\.\d+)?"


def _unit(n: str) -> str:
    return (rf"(?:\s*[°º˚]\s*(?P<c{n}>[CFK])\b|\s*deg(?:rees?)?\.?\s*(?P<d{n}>[CF])\b|\s?(?P<e{n}>[CFK])\b)")


_TEMP = re.compile(rf"(?<![\w.])(?P<a>{_NUM})(?:{_unit('1')})?(?:\s*(?:to|-|or)\s*(?P<b>{_NUM})(?:{_unit('2')})?)?",
                   re.I)
_PRESS = re.compile(r"(?:\bat|@|under|/|\()\s*(?P<p>\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)(?:\s*(?:-|to)\s*\d+(?:\.\d+)?)?\s*\[?\s*"
                    r"(?P<u>mm\s*Hg|mmHg|torr|kPa|hPa|mbar|Pa|bar|atm|mm)(?![a-z])", re.I)
_TO_MMHG = {"mmhg": 1.0, "mm": 1.0, "torr": 1.0, "kpa": 7.50062, "hpa": 0.750062, "mbar": 0.750062,
            "pa": 0.00750062, "bar": 750.062, "atm": 760.0}


def _to_c(v: float, u: str) -> float:
    u = u.upper()
    return v if u == "C" else (v - 32) * 5 / 9 if u == "F" else v - 273.15


def pressure(text: str) -> tuple[float | None, str]:
    """Erster Druck im Text in mmHg und der Text ohne diese Druckangabe."""
    m = _PRESS.search(text)
    if not m:
        return None, text
    u = re.sub(r"\s", "", m["u"]).lower()
    return float(m["p"]) * _TO_MMHG[u], text[:m.start()] + " " + text[m.end():]


def parse_temperature(text: str) -> Entry:
    """Freitext → ``Entry`` mit °C (Bereich → Mitte, ``low``/``high`` bleiben). Erkennt °C, °F, K, Druckangaben
    („at 15 mm Hg“, kPa, Torr …), „decomposes“/„dec.“ und „sublimes“. Unlesbares: ``value`` bleibt ``None``."""
    t = text.replace("−", "-").replace("–", "-").replace("—", "-").replace("\u00a0", " ")
    t = re.sub(r"(?<=\d),(?=\d{1,2}(?!\d))", ".", t)  # Dezimalkomma („121,5 - 123,5 °C“)
    e = Entry(text=text)
    e.decomposes = bool(re.search(r"decompos|\bdec\b\.?|with decomp", t, re.I))
    e.sublimes = bool(re.search(r"sublim", t, re.I))
    p, rest = pressure(t)
    e.pressure_mmhg = p
    e.reduced = p is not None and not 700 <= p <= 800
    for m in _TEMP.finditer(rest):
        u1 = m["c1"] or m["d1"] or m["e1"]
        u2 = m["c2"] or m["d2"] or m["e2"]
        u = u1 or u2
        if not u:
            continue
        a = _to_c(float(m["a"]), u1 or u)
        b = _to_c(float(m["b"]), u2 or u) if m["b"] else a
        lo, hi = sorted((a, b))
        if lo < -273.15 or hi > 3000:
            continue
        e.low, e.high, e.value = round(lo, 2), round(hi, 2), round((lo + hi) / 2, 2)
        break
    return e


def parse_density(text: str) -> Entry:
    """„1.23 g/cu cm at 20 °C“ → Zahl und Einheit wie angegeben (ohne Temperaturzusatz)."""
    e = Entry(text=text)
    m =re.search(rf"(?<![\w.])(?P<v>-?\d+(?:\.\d+)?)\s*(?P<u>(?:g|kg|mg)\s*/\s*(?:cu\s*cm|ml|cm³|cm3|l|m³|m3|cc))",
                  text, re.I)
    if m:
        e.value, e.unit = float(m["v"]), re.sub(r"\s+", " ", m["u"])
    return e


# ---------------------------------------------------------------- PUG View

def _sections(sec: list[dict], heading: str):
    for s in sec:
        if s.get("TOCHeading") == heading:
            yield s
        yield from _sections(s.get("Section", []), heading)


def _infos(record: dict, heading: str) -> list[tuple[dict, str]]:
    """Alle Einträge unter ``heading`` mit Quellenname (aus ``Record.Reference``)."""
    src = {r["ReferenceNumber"]: r.get("SourceName", "") for r in record.get("Reference", [])}
    out = []
    for s in _sections(record.get("Section", []), heading):
        for i in s.get("Information", []):
            out.append((i, src.get(i.get("ReferenceNumber"), "")))
    return out


def _texts(info: dict) -> list[str]:
    v = info.get("Value", {})
    if "StringWithMarkup" in v:
        return [s["String"].strip() for s in v["StringWithMarkup"] if s.get("String", "").strip()]
    if "Number" in v:  # ohne Einheit gilt °C (PubChem lässt sie bei Temperaturen oft weg)
        return [f"{n} {v.get('Unit', '')}".strip() for n in v["Number"]]
    return []


def _entries(record: dict, key: str) -> list[Entry]:
    out, seen = [], set()
    for info, source in _infos(record, HEADINGS[key]):
        for t in _texts(info):
            if (t, source) in seen:
                continue
            seen.add((t, source))
            if key in TEMPERATURE:
                e = parse_temperature(t if re.search(r"[A-Za-z°º˚]", t) else t + " °C")
                e.text = t
            elif key == "density":
                e = parse_density(t)
            else:
                e = Entry(text=t)
            e.source = source
            out.append(e)
    return out


def _ghs(record: dict) -> Ghs:
    g = Ghs()
    for info, _ in _infos(record, GHS_HEADING):
        name = info.get("Name", "")
        for s in info.get("Value", {}).get("StringWithMarkup", []):
            text = s.get("String", "")
            if name == "Signal":
                if text == "Danger" or (text == "Warning" and g.signal != "Danger"):
                    g.signal = text
            elif name.startswith("Pictogram"):
                for mk in s.get("Markup", []):
                    code = re.search(r"GHS\d+", mk.get("URL", ""))
                    label = f"{code[0]} {mk.get('Extra', '')}".strip() if code else ""
                    if label and label not in g.pictograms:
                        g.pictograms.append(label)
            elif name == "GHS Hazard Statements":
                m = re.match(r"(H\d{3}[A-Za-z]*)(?:\s*\([\d.]+%\))?:\s*(.*?)\s*(?:\[.*\])?\s*$", text)
                if m:
                    g.statements.setdefault(m[1], m[2])
    g.pictograms.sort()
    g.statements = dict(sorted(g.statements.items()))
    return g


def _get(fetch: Callable[[str], str], cid: int, heading: str) -> dict | None:
    wait = _last[0] + MIN_GAP - time.monotonic()
    if wait > 0:
        time.sleep(wait)
    _last[0] = time.monotonic()
    try:
        text = fetch(PUG_VIEW.format(cid=cid, h=urllib.parse.quote_plus(heading)))
    except LookupError:
        return None  # Abschnitt fehlt = keine Angabe
    try:
        return json.loads(text)["Record"]
    except (ValueError, KeyError, TypeError):
        return None


def _read(file: Path | None) -> Props | None:
    if file and file.is_file():
        try:
            return Props.from_dict(json.loads(file.read_text(encoding="utf-8")))
        except (OSError, ValueError, TypeError, KeyError):
            pass  # beschädigt: neu abrufen
    return None


def fetch_props(cid: int, fetch: Callable[[str], str] = fetch_text, cache: Path | None = None,
                max_age_days: int = MAX_AGE_DAYS) -> Props:
    """Stoffdaten zur PubChem-CID. Fehlende Abschnitte sind leer (kein Fehler). Zwischenspeicher ``cache`` (Ordner,
    JSON mit Abrufdatum): ein jüngerer Stand als ``max_age_days`` wird ohne Abruf genutzt, ein älterer nur, wenn kein
    Netz da ist (beide mit ``from_cache=True``). Kein Netz und kein Speicherstand: ``ConnectionError``."""
    cid = int(cid)
    file = cache / (hashlib.sha1(f"props:{cid}".encode()).hexdigest()[:16] + ".json") if cache else None
    old = _read(file)
    if old and old.fetched:
        try:
            if (date.today() - datetime.fromisoformat(old.fetched).date()).days <= max_age_days:
                old.from_cache = True
                return old
        except ValueError:
            pass
    p = Props(cid=cid, fetched=date.today().isoformat())
    try:
        for key, heading in HEADINGS.items():
            rec = _get(fetch, cid, heading)
            p.entries[key] = _entries(rec, key) if rec else []
        rec = _get(fetch, cid, GHS_HEADING)
        if rec:
            p.ghs = _ghs(rec)
    except ConnectionError:
        if old:
            old.from_cache = True
            return old
        raise
    if file:
        try:
            file.parent.mkdir(parents=True, exist_ok=True)
            file.write_text(json.dumps(p.to_dict()), encoding="utf-8")
        except OSError:
            pass  # ohne Zwischenspeicher weiter
    return p
