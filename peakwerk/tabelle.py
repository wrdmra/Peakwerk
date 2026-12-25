"""Beliebige Messtabellen ohne GUI: Trennzeichen, Dezimalzeichen, Kopfzeilen und Spalten raten und die Datei in die
Form bringen, die die Methodenleser verstehen. Das Original bleibt unverändert: Je Datei wird nur die Leseregel
gemerkt (``REGELN``), alle Textleser holen den Inhalt über ``read_text``. So wirken Neuladen, „Zuletzt geöffnet“ und
Sitzungen ohne umgeschriebene Kopie."""

from __future__ import annotations

import csv
import io
import math
import re
import zipfile
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np

SUFFIXES = (".csv", ".txt", ".dat", ".asc", ".xy", ".dpt", ".xlsx")
METHODS = ("ir", "raman", "uv", "pl", "cd", "ms", "xrd", "chrom", "thermal", "cv", "decay", "epr", "dls")
MULTI = ("uv", "chrom", "dls")  # Methoden, die mehrere y-Spalten auf einmal anzeigen
# Einheiten zur Auswahl (erste = Vorgabe); ohne Eintrag gibt es nichts zu wählen
X_UNITS = {"ir": ("cm⁻¹", "µm", "nm"), "uv": ("nm", "cm⁻¹", "eV"), "chrom": ("min", "s"), "epr": ("mT", "G"), "cv": ("V", "mV")}
Y_UNITS = {"ir": ("auto", "%T", "Extinktion"), "uv": ("auto", "Extinktion", "%T"), "thermal": ("TGA", "DSC"),
           "dls": ("Intensity", "Volume", "Number")}
SEPS = ("\t", ";", None, ",")  # None = Leerraum; Reihenfolge entscheidet bei Gleichstand
LIMIT = 50_000_000  # Bytes; größere Dateien werden nicht als Tabelle geraten

REGELN: dict[str, dict] = {}  # aufgelöster Pfad → Leseregel


def decode(raw: bytes) -> str:
    if raw[:2] in (b"\xff\xfe", b"\xfe\xff"):
        return raw.decode("utf-16", errors="replace")
    try:
        return raw.decode("utf-8-sig")
    except UnicodeDecodeError:
        return raw.decode("cp1252", errors="replace")


def _xlsx(path: Path) -> str:
    """Werte des ersten Blatts als Tab-Text (nur zipfile und xml; Formeln mit dem gespeicherten Ergebnis)."""
    import xml.etree.ElementTree as ET

    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    with zipfile.ZipFile(path) as z:
        if sum(i.file_size for i in z.infolist()) > 4 * LIMIT:
            raise ValueError(f"{path.name}: Arbeitsmappe zu groß")
        names = z.namelist()
        shared = []
        if "xl/sharedStrings.xml" in names:
            shared = ["".join(t.text or "" for t in si.iter(ns + "t"))
                      for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall(ns + "si")]
        sheet = ET.fromstring(z.read("xl/workbook.xml")).find(f"{ns}sheets/{ns}sheet")
        rid = sheet.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")
        target = next(r.get("Target") for r in ET.fromstring(z.read("xl/_rels/workbook.xml.rels")) if r.get("Id") == rid)
        target = target.lstrip("/") if target.startswith("/") else "xl/" + target
        out = []
        for row in ET.fromstring(z.read(target)).iter(ns + "row"):
            cells: list[str] = []
            for c in row.findall(ns + "c"):
                ref = re.match(r"[A-Z]*", c.get("r", "")).group()
                col = 0
                for ch in ref:
                    col = col * 26 + ord(ch) - 64
                cells += [""] * (col - 1 - len(cells))
                v = c.findtext(ns + "v") or ""
                if c.get("t") == "s":
                    v = shared[int(v)]
                elif c.get("t") == "inlineStr":
                    v = "".join(t.text or "" for t in c.iter(ns + "t"))
                cells.append(re.sub(r"[\t\r\n]+", " ", v))
            out.append("\t".join(cells))
    return "\n".join(out)


def lines(path: Path) -> list[str]:
    path = Path(path)
    if path.stat().st_size > LIMIT:
        raise ValueError(f"{path.name}: Datei zu groß")
    if path.suffix.lower() == ".xlsx":
        try:
            return _xlsx(path).splitlines()
        except (zipfile.BadZipFile, KeyError, IndexError, StopIteration, AttributeError, SyntaxError) as e:
            raise ValueError(f"{path.name}: keine lesbare .xlsx-Datei") from e
    return decode(path.read_bytes()).splitlines()


def split(line: str, sep: str | None) -> list[str]:
    if sep is None:
        return line.split()
    if '"' not in line:  # ohne Anführungszeichen dasselbe Ergebnis, viermal so schnell
        return [c.strip() for c in line.split(sep)] if line else []
    try:
        return [c.strip() for c in next(csv.reader([line], delimiter=sep), [])]
    except csv.Error:
        return [c.strip() for c in line.split(sep)]


def number(cell: str, dec: str = ".") -> float:
    try:
        v = float(cell.replace(",", ".") if dec == "," else cell)
    except ValueError:
        return np.nan
    return v if math.isfinite(v) else np.nan


# ------------------------------------------------------------ Reine Zahlentabellen am Stück


@dataclass(frozen=True, eq=False)
class Block:
    head: tuple[str, ...]  # Zeilen davor; die Leser werten sie wie bisher einzeln aus
    sep: str | None  # Trennzeichen, das jede Zeile des Blocks bekäme: Tab, ";", "," oder Leerraum (None)
    komma: bool  # der Block hat Dezimalkommas
    a: np.ndarray  # Zahlen (Zeilen × Spalten ≥ 2), alle endlich, schreibgeschützt
    lines: int  # Textzeilen des Blocks samt Leerzeilen


_FREMD = {"\t": r"[^0-9eE+\-.,\t \n]", ";": r"[^0-9eE+\-.,; \n]", ",": r"[^0-9eE+\-., \n]", None: r"[^0-9eE+\-. \n]"}


def _cut(line: str) -> tuple[str | None, int]:
    """(Trennzeichen, Zellenzahl) einer Zeile, wenn alle Zellen Zahlen sind, sonst Zellenzahl 0."""
    sep = "\t" if "\t" in line else ";" if ";" in line else "," if "," in line else None
    cells = line.split(sep)
    try:
        for c in cells:
            float(c if sep == "," else c.replace(",", "."))
    except ValueError:
        return sep, 0
    return sep, len(cells)


@lru_cache(maxsize=4)  # Schlüssel ist der Inhalt selbst: nie veraltet; ein Öffnen fragt dieselbe Datei oft
def block(text: str) -> Block | None:
    """Zahlenblock vom ersten Datenzeilenpaar bis zum Dateiende, sonst None (dann liest der Leser Zeile für Zeile).
    shortcut: Fußzeilen, nan/inf, leere Zellen oder wechselnde Spaltenzahl nehmen den ganzen Weg zurück; bei Bedarf
    nur bis zur ersten solchen Zeile am Stück lesen."""
    lines = text.splitlines()
    for i, line in enumerate(lines[:300]):
        sep, n = _cut(line)
        if n >= 2 and _cut(next((ln for ln in lines[i + 1:] if ln.strip()), "")) == (sep, n):
            break
    else:
        return None
    body = "\n".join(lines[i:])
    if re.search(_FREMD[sep], body):
        return None
    komma = sep in ("\t", ";") and "," in body
    try:
        a = np.loadtxt(io.StringIO(body.replace(",", ".") if komma else body), delimiter=sep, comments=None, ndmin=2)
    except ValueError:
        return None
    if a.shape[1] != n or not np.isfinite(a).all():
        return None
    a.setflags(write=False)
    return Block(tuple(lines[:i]), sep, komma, a, len(lines) - i)


def _block(text: list[str], sep: str | None) -> Block | None:
    """``block`` für die Zeilenliste der Tabellenerkennung, wenn deren Trennzeichen dasselbe ist."""
    b = block("\n".join(text))
    return b if b is not None and b.sep == sep else None


def _decimal(rows: list[list[str]], sep: str | None) -> str:
    if sep == ",":
        return "."
    return "," if any(re.fullmatch(r"[-+]?\d*,\d+([eE][-+]?\d+)?", c) for r in rows[:300] for c in r) else "."


def _start(rows: list[list[str]], dec: str) -> int:
    """Erste Datenzeile: zwei Zahlen, und die nächste nicht leere Zeile hat auch zwei (sonst Kopf wie „Scan 1 2“)."""
    before = None  # vorige nicht leere Zeile, wenn sie zwei Zahlen hat
    for i, r in enumerate(rows):
        if any(r):
            ok = sum(math.isfinite(number(c, dec)) for c in r) >= 2
            if ok and before is not None:
                return before
            before = i if ok else None
    return len(rows) if before is None else before


def _data(rows: list[list[str]], start: int, x: int, dec: str) -> list[list[str]]:
    """Datenzeilen ab ``start`` bis zum ersten Text in der x-Spalte (Fußtext, Methodenblock)."""
    out = []
    for r in rows[start:]:
        cell = r[x] if x < len(r) else ""
        if not cell:
            continue
        if not math.isfinite(number(cell, dec)):
            if out and cell.lower() not in ("nan", "inf", "-inf"):
                break
            continue
        out.append(r)
    return out


def _numeric(data: list[list[str]], dec: str) -> list[int]:
    """Spalten, die überwiegend Zahlen enthalten (leere und Textspalten fallen weg)."""
    width = max(map(len, data), default=0)
    count = [sum(j < len(r) and math.isfinite(number(r[j], dec)) for r in data) for j in range(width)]
    return [j for j, n in enumerate(count) if n > 0.2 * len(data) and n >= 2]


def names(rows: list[list[str]], start: int, width: int) -> list[str]:
    """Spaltennamen aus den bis zu zwei Kopfzeilen mit mehreren Zellen direkt über den Daten."""
    head = [r for r in rows[:start] if sum(map(bool, r)) >= 2][-2:]
    return [" ".join(h[j] for h in head if j < len(h) and h[j]) for j in range(width)]


def signature(rows: list[list[str]], rez: dict) -> str:
    """Trennzeichen, Dezimalzeichen, Spaltenzahl und letzte Kopfzeile: daran erkennt eine Vorlage gleiche Dateien."""
    data = _data(rows, rez["skip"], rez["x"], rez["dec"])
    head = next((r for r in reversed(rows[:rez["skip"]]) if any(r)), [])
    return "|".join([repr(rez["sep"]), rez["dec"], str(max(map(len, data[:50]), default=0)),
                     ";".join(head).strip("; ").lower()])


def has_header(sig: str) -> bool:
    return bool(sig.split("|", 3)[3])


def _rows(text: list[str], sep: str | None) -> list[list[str]]:
    return [split(ln, sep) for ln in text]


def _best_sep(text: list[str]) -> str | None:
    def score(sep):
        rows = _rows(text[:400], sep)
        dec = _decimal(rows, sep)
        return sum(sum(np.isfinite(number(c, dec)) for c in r) >= 2 for r in rows)

    return max(SEPS, key=score)  # max behält bei Gleichstand das erste


X_NAMES = (r"wavelength|wellenl|wavenumber|wellenzahl|cm-1|cm⁻¹|shift|m/z|2\s*-?theta|2θ|time|zeit|temp|potential|"
           r"volt|field|feld|d\.nm|size|größe|\bnm\b|^x\b")


def _is_index(v: np.ndarray) -> bool:
    """Laufende Nummer (0, 1, 2 … oder 1, 2, 3 …)."""
    return len(v) > 2 and v[0] in (0, 1) and bool(np.all(np.diff(v) == 1))


def _x_column(head: list[str], data: list[list[str]], cols: list[int], dec: str, a: np.ndarray | None = None) -> int:
    """Spalte mit passender Überschrift, sonst die erste monotone (laufende Nummern zuletzt)."""
    named = [j for j in cols if re.search(X_NAMES, head[j].lower())]
    if named:
        return named[0]
    mono, index = [], []
    for j in cols:
        v = a[:, j] if a is not None else np.array([number(r[j], dec) for r in data if j < len(r)])
        d = np.diff(v[np.isfinite(v)])
        if len(d) and ((d > 0).all() or (d < 0).all()):
            (index if _is_index(v) else mono).append(j)
    return (mono or index or cols or [0])[0]


# ------------------------------------------------------------ Kopfzeile: Größe und Einheit je Spalte

@dataclass(frozen=True)
class Spalte:
    label: str  # wie in der Datei
    q: str = ""  # Größe ("wavelength", "trans", …); "" = nicht erkannt
    unit: str = ""  # "" = Kopf nennt keine


def _norm(s: str) -> str:
    s = s.strip().strip('"').strip().lower()
    return s.replace("μ", "u").replace("µ", "u").replace("⁻¹", "-1").replace("^-1", "-1").replace("℃", "°c")


def _token(s: str, pattern: str) -> str:
    """Einheit als eigenes Wort („s“ in „t / s“, nicht in „signal“); "" wenn keine."""
    m = re.search(rf"(?<![a-zäöü])(?:{pattern})(?![a-zäöü])", s)
    return m.group(0) if m else ""


def quantity(label: str) -> tuple[str, str]:
    """(Größe, Einheit) eines Spaltenkopfs, deutsch oder englisch; ("", "") wenn unklar (dann zählt die Methode)."""
    s = _norm(label)
    if not s:
        return "", ""
    if re.search(r"d\.nm|(size|größe|durchmesser|diameter).*\bnm\b", s):
        return "size", "nm"
    if "raman" in s and re.search(r"shift|verschiebung|cm-1|1/cm", s):
        return "raman_shift", "cm-1"
    if re.match(r"q\b", s) and (u := _token(s, r"1/å|å-1|1/a|a-1|1/nm|nm-1")):
        return "q", "1/nm" if "nm" in u else "1/å"
    if re.search(r"d[ -]?spacing|netzebenenabstand|^d[- ]?wert", s):
        return "d", "nm" if _token(s, "nm") else "å"
    if re.match(r"d\s*[\[(/]\s*(å|angstrom)", s):
        return "d", "å"
    if re.search(r"2\s*-?\s*(theta|θ)", s):
        return "twotheta", "°"
    if "m/z" in s:
        return "mz", ""
    if re.search(r"wave ?number|wellenzahl", s) or _token(s, r"cm-1|1/cm"):
        return ("", "") if "shift" in s else ("wavenumber", "cm-1")
    if re.search(r"wave ?length|wellenl|^lambda\b|^λ", s):
        u = _token(s, r"nm|um|å|angstrom")
        return "wavelength", "å" if u == "angstrom" else u
    if re.fullmatch(r"(x\s*[\[(/]?\s*)?[\[(]?nm[\])]?", s):
        return "wavelength", "nm"
    if re.fullmatch(r"[\[(]?ev[\])]?", s) or re.search(r"energy|energie|photon", s) and _token(s, "ev"):
        return "energy", "ev"
    if re.search(r"%\s*t\b|transmi|^t\s*[\[(/]\s*%", s):
        return "trans", "%" if "%" in s else ""
    if re.search(r"%\s*r\b|reflect|reflexion|remission", s):
        return "refl", "%" if "%" in s else ""
    if not re.search(r"coeff|koeff|intens|count", s) and re.search(
            r"\babs\b|absorban[cz]|\babsorption\b|\bextinktion\b|optical density|^od\b", s):
        return "abs", "mau" if _token(s, "mau") else ""
    if re.search(r"mdeg|millideg|ellipt", s):
        return "cd", "mdeg"
    if re.search(r"δε|delta ?eps", s):
        return "cd", "Δε"
    if re.search(r"δa\b|delta ?a\b", s):
        return "cd", "ΔA"
    if re.search(r"heat ?flow|wärme(strom|fluss)|\bdsc\b", s):
        return "heatflow", "W/g" if re.search(r"w\s*/\s*g|mw\s*/\s*mg", s) else "mW" if _token(s, "mw") else ""
    if re.search(r"temp(?!late)", s) and not re.search(r"/\s*min|rate", s):
        return "temperature", "K" if _token(s, "k|kelvin") else "C" if _token(s, "°c|c|celsius") or "°c" in s else ""
    if re.search(r"\bmass\b|\bmasse\b|weight|gewicht|\btg\b", s):
        return "mass", "%" if "%" in s else "mg" if _token(s, "mg") else ""
    times = {"s": "s", "sec": "s", "sek": "s", "seconds": "s", "ms": "ms", "us": "us", "ns": "ns", "ps": "ps",
             "min": "min", "minutes": "min"}
    u = times.get(_token(s, "|".join(times)), "")
    if re.search(r"\btime[s]?\b|\bzeit\b|retention|\bdelay\b|^rt\b", s) or u and re.match(r"t\s*[\[(/]", s):
        return "time", u
    if re.search(r"\bcounts?\b|impulse|\bcps\b", s):
        return "counts", ""
    if re.search(r"field|feld\b|^b\s*[\[(/]", s):
        u = _token(s, "mt|g|gauss|gauß|t|tesla")
        return "field", {"mt": "mT", "g": "G", "gauss": "G", "gauß": "G", "t": "T", "tesla": "T"}.get(u, "")
    if re.search(r"potential|voltage|spannung|^e\s*[\[(/]", s):
        return "potential", {"mv": "mV", "v": "V"}.get(_token(s, "mv|v"), "")
    if re.search(r"current|\bstrom\b|^i\s*[\[(/]", s):
        return "current", {"a": "A", "ma": "mA", "ua": "uA", "na": "nA", "pa": "pA"}.get(_token(s, "a|ma|ua|na|pa"), "")
    if _token(s, "mau"):
        return "signal", "mau"
    if re.search(r"(number|intensity|volume|anzahl)\s*[\[(]?\s*(%|percent)", s):
        return "dist", "%"
    return "", ""


_UNIT_ONLY = r"[\[(]?\s*(nm|um|ev|cm-1|1/cm|k|°c|s|sec|ms|us|ns|ps|min|mg|%|mw|w/g|au|a\.u\.|mau|mdeg|mt|g|v|mv|a|ma|å)\s*[\])]?"
_VALUE = r"[-+]?\d+([.,]\d+)?\s*[a-zA-ZµμÅ°%å]{0,5}"  # Zelle mit Messwert: Angabe im Kopf, kein Spaltenname


def header(text: list[str]) -> list[Spalte]:
    """Je Datenspalte Größe und Einheit aus den bis zu zwei Kopfzeilen direkt über den Daten; [] ohne Kopf."""
    text = text[:2000]
    sep = _best_sep(text)
    rows = _rows(text, sep)
    start = _start(rows, _decimal(rows, sep))
    if not 0 < start < len(rows):
        return []
    width = sum(map(bool, rows[start])) if sep is None else len(rows[start])
    head = []
    for ln in [ln for ln in text[:start] if ln.strip()][-3:]:
        ln = re.sub(r"^ *(#+|//|;(?= )|%(?!\s*[TtRr]\b)(?= )) *", "", ln)
        cells = split(ln, sep)
        if sep is None and len(cells) != width:
            cells = re.split(r"\s{2,}|\t", ln.strip())
        if sum(map(bool, cells)) >= 2 and not any(re.fullmatch(_VALUE, c.strip()) for c in cells):
            head.append(cells)
    head = head[-2:]
    if not head:
        return []
    out = []
    for j in range(max(width, len(head[-1]))):
        last = head[-1][j].strip() if j < len(head[-1]) else ""
        above = head[0][j].strip() if len(head) > 1 and j < len(head[0]) else ""
        both = f"{above} {last}".strip()
        if above and (not last or re.fullmatch(_UNIT_ONLY, _norm(last))) and quantity(both)[0]:
            out.append(Spalte(both, *quantity(both)))
        else:
            out.append(Spalte(last, *quantity(last)))
    return out


def kopf(path) -> list[Spalte]:
    """``header`` der Datei; [] bei Gerätedateien. Mit Leseregel zählt nur die x-Spalte der erzeugten Tabelle (die
    y-Werte hat die Regel schon umgerechnet, die Spaltennamen sind dort Probennamen)."""
    path = Path(path)
    if path.suffix.lower() not in SUFFIXES:
        return []
    try:
        rez = lookup(path)
        out = header(normalized(lines(path), rez).splitlines() if rez else lines(path))
    except (OSError, ValueError):
        return []
    return out[:1] if rez else out


def column(spalten: list[Spalte], j: int) -> Spalte:
    return spalten[j] if j < len(spalten) else Spalte("")


def axes(method: str, spalten: list[Spalte]) -> tuple[str | None, str | None]:
    """Vorzuwählende Achsen (Schlüssel der Auswahlfelder) passend zur Datei; None = Vorgabe der Methode."""
    x, y = column(spalten, 0), column(spalten, 1)
    xkey = {("uv", "energy"): "eV", ("uv", "wavenumber"): "cm-1", ("pl", "energy"): "eV", ("pl", "wavenumber"): "cm-1",
            ("raman", "wavelength"): "nm", ("xrd", "d"): "d", ("xrd", "q"): "Q"}.get((method, x.q))
    xkey = xkey or {("ir", "um"): "um", ("thermal", "K"): "K", ("epr", "G"): "G", ("cv", "mV"): "mV",
                    ("chrom", "s"): "s"}.get((method, x.unit))
    ykey = {("uv", "trans"): "T", ("ir", "trans"): "T", ("ir", "abs"): "A"}.get((method, y.q))
    if method == "cd" and y.q == "cd":
        ykey = {"mdeg": "mdeg", "Δε": "delta_eps"}.get(y.unit)
    return xkey, ykey


def guess_method(head: list[str], x: np.ndarray, y: np.ndarray, header_text: str = "") -> tuple[str | None, str | None]:
    """(Methode aus der Überschrift, Vorschlag aus dem Zahlenbereich); beides kann None sein. Nur ein Vorschlag."""
    t = (" ".join(head) + " " + header_text).lower()
    named = None
    for key, pattern in (("raman", r"raman"), ("ms", r"m/z"), ("xrd", r"2\s*-?theta|2θ"), ("cv", r"potential|ewe|\be\s*[/(\[]\s*m?v\b|\bvs\.?\s*(ag|sce|fc|nhe|she|rhe)"),
                         ("thermal", r"temp.*(mass|weight|gewicht|dsc|heat)|\bdsc\b|\btga\b"), ("dls", r"d\.nm"),
                         ("chrom", r"retention|\bmau\b|(time|zeit)\W*min\b"), ("epr", r"\[m?t\]|\(m?t\)|gauss"),
                         ("cd", r"mdeg|ellipt|delta ?eps|Δε"), ("decay", r"counts.*\bns\b|\bns\b.*counts|lifetime|(time|zeit)\W*(ns|ps|µs)\b"),
                         ("pl", r"emission|fluores|excitation"),
                         ("ir", r"(wavenumber|wellenzahl|cm-1|cm⁻¹).*(%t|transm|absorb|extink)|transmittance"),
                         ("uv", r"(wavelength|wellenl|\bnm\b|\bev\b).*(abs|extink|%t|transm)")):
        if re.search(pattern, t):
            named = key
            break
    if len(x) < 2:
        return named, None
    lo, hi = float(x.min()), float(x.max())
    step = np.abs(np.diff(x))
    med = float(np.median(step))
    even = med > 0 and float(np.percentile(step, 95) - np.percentile(step, 5)) < 0.2 * med
    top = float(np.nanmax(y)) if np.isfinite(y).any() else 0.0
    mid = float(np.nanmedian(y)) if np.isfinite(y).any() else 0.0
    guess = None
    if not even and lo >= 10 and hi <= 20000:
        guess = "ms"
    elif hi <= 180 and lo >= 0 and med <= 0.1:
        guess = "xrd"
    elif 180 <= lo and hi <= 1200 and med <= 5:
        guess = "uv" if top <= 10 else "pl"
    elif 0 <= lo < 4500 and 1000 < hi <= 8000:
        # IR (Extinktion oder %T) gegen Raman: IR beginnt bei 350–800 cm⁻¹ und reicht bis etwa 4000, Werte sind
        # Extinktion (≤ 6) oder %T mit Banden nach unten; Raman beginnt oft tiefer und zählt Intensitäten.
        ir_range = 300 <= lo <= 800 and hi >= 3500
        guess = "ir" if ir_range and (top <= 6 or (top <= 150 and mid > 0.5 * top)) else "raman"
    return named, guess


def guess(text: list[str], method: str | None = None, **fixed) -> dict:
    """Vorbelegte Leseregel. ``fixed`` (sep, dec, skip) gewinnt über das Geratene. Methode: Überschrift, sonst
    ``method`` (passender offener Reiter), sonst Vorschlag aus dem Zahlenbereich."""
    sep = fixed["sep"] if "sep" in fixed else _best_sep(text)
    b = _block(text, sep)
    rows = _rows(text if b is None else text[:len(b.head) + 300], sep)  # Block: Anfang genügt zum Raten
    dec = fixed.get("dec") or _decimal(rows, sep)
    start = fixed["skip"] if "skip" in fixed else _start(rows, dec)
    if b is not None and not (start == len(b.head) and (dec == "," or not b.komma)):
        b, rows = None, _rows(text, sep)
    if b is None:
        first = next((r for r in rows[start:] if any(r)), [])
        lead = next((j for j, c in enumerate(first) if np.isfinite(number(c, dec))), 0)
        data = _data(rows, start, lead, dec)
        cols = _numeric(data, dec)
        width = max(map(len, data), default=0)
    else:
        data, width = b.a, b.a.shape[1]
        cols = list(range(width))
    head = names(rows, start, width)
    x = _x_column(head, data, cols, dec, b and b.a)
    if b is None:
        data = _data(rows, start, x, dec)

    def column(j):
        if b is not None:
            return b.a[:, j]
        return np.array([number(r[j], dec) if j < len(r) else np.nan for r in data])

    ys = [j for j in cols if j != x]
    xv = column(x) if len(data) else np.empty(0)
    # Paare „x | y | x | y“: wiederholte x-Spalten sind keine Messwerte
    ys = [j for j in ys if not (len(ys) > 1 and np.array_equal(column(j), xv, equal_nan=True))] or ys
    ys = [j for j in ys if not _is_index(column(j))] or ys
    after = [j for j in ys if j > x] or ys
    y0 = after[0] if after else x
    finite = np.isfinite(xv)
    named, ranged = guess_method([head[x], head[y0]] if head else [], xv[finite], column(y0)[finite] if len(data) else xv,
                                 " ".join(text[:start]))
    m = named or method or ranged or "ir"  # die Überschrift zählt mehr als der offene Reiter, der mehr als der Bereich
    rez = {"method": m, "sep": sep, "dec": dec, "skip": start, "x": x, "y": ys if m in MULTI else after[:1],
           "named": named, "width": len({x, *ys}), "xunit": "", "yunit": ""}
    return units(rez, head, xv)


def units(rez: dict, head: list[str], x: np.ndarray) -> dict:
    """Einheiten der gewählten Methode aus Überschrift bzw. Zahlenbereich vorbelegen."""
    m = rez["method"]
    xh = head[rez["x"]].lower() if rez["x"] < len(head) else ""
    yh = " ".join(head[j] for j in rez["y"] if j < len(head)).lower()
    xu = X_UNITS.get(m, ("",))[0]
    top = float(np.nanmax(x)) if np.isfinite(x).any() else 0.0
    q = quantity(xh)
    if m == "uv" and q[0] == "energy":
        xu = "eV"
    elif m == "uv" and q[0] == "wavelength":
        xu = "nm"
    elif m == "ir":
        xu = "µm" if "µm" in xh or "micro" in xh or 0 < top < 30 else "nm" if "(nm)" in xh else xu
    elif m == "uv" and (re.search(r"cm-1|cm⁻¹|wavenumber|wellenzahl", xh) or top > 5000):
        xu = "cm⁻¹"
    elif m == "chrom" and (re.search(r"\b(s|sec|sek)\b", xh) or (not re.search("min", xh) and top > 200)):
        xu = "s"
    elif m == "epr" and (re.search(r"\b(g|gauss)\b", xh) or top > 1000):
        xu = "G"
    elif m == "cv" and ("mv" in xh or top > 50):
        xu = "mV"
    yu = Y_UNITS.get(m, ("",))[0]
    if m in ("ir", "uv"):
        kinds = {quantity(head[j])[0] for j in rez["y"] if j < len(head)}
        yu = "%T" if "%t" in yh or "trans" in kinds else "Extinktion" if "abs" in kinds else "auto"
    elif m == "thermal":
        yu = "DSC" if re.search(r"dsc|heat|wärme|mw|w/g", yh) else "TGA"
    elif m == "dls":
        yu = "Number" if re.search(r"number|anzahl", yh) else "Volume" if "vol" in yh else "Intensity"
    return dict(rez, xunit=xu, yunit=yu)


def columns(text: list[str], rez: dict) -> tuple[list[str], np.ndarray, list[np.ndarray]]:
    """(Spaltennamen, x, y-Spalten) in Dateireihenfolge, umgerechnet nach der gewählten Einheit."""
    b = _block(text, rez["sep"])
    if b is not None and not (rez["skip"] == len(b.head) and (rez["dec"] == "," or not b.komma)
                              and all(0 <= j < b.a.shape[1] for j in (rez["x"], *rez["y"]))):
        b = None
    if b is None:
        rows = _rows(text, rez["sep"])
        data = _data(rows, rez["skip"], rez["x"], rez["dec"])
        head = names(rows, rez["skip"], max(map(len, data), default=0))
    else:
        head = names(_rows(b.head, rez["sep"]), rez["skip"], b.a.shape[1])

    def column(j):
        if b is not None:
            return b.a[:, j]
        return np.array([number(r[j], rez["dec"]) if j < len(r) else np.nan for r in data], dtype=float)

    x = column(rez["x"])
    ys = [column(j) for j in rez["y"]]
    keep = np.isfinite(x) & np.any([np.isfinite(y) for y in ys], axis=0) if ys else np.zeros(len(x), bool)
    x, ys = x[keep], [y[keep] for y in ys]
    out = []
    for j in rez["y"]:
        name = head[j] if j < len(head) else ""
        if not name and 0 < j - 1 < len(head):
            name = head[j - 1]  # Name steht über der x-Spalte des Paars
        out.append(name)
    m, xu = rez["method"], rez["xunit"]
    with np.errstate(divide="ignore", invalid="ignore"):
        if m == "ir" and xu in ("µm", "nm"):
            x = (1e4 if xu == "µm" else 1e7) / x
        elif m == "uv" and xu == "cm⁻¹":
            x = 1e7 / x
        elif m == "uv" and xu == "eV":
            x = 1239.84198 / x
        if m == "uv" and rez["yunit"] == "%T":
            ys = [-np.log10(np.clip(y / 100, 1e-4, None)) for y in ys]
    return out, x, ys


def normalized(text: list[str], rez: dict) -> str:
    """Tab-Text mit Dezimalpunkt und einer Kopfzeile, die der Leser der Methode versteht."""
    found, x, ys = columns(text, rez)
    if len(x) < 2:
        raise ValueError("Mit dieser Wahl gibt es keine zwei Datenpunkte.")
    m, xu, yu = rez["method"], rez["xunit"], rez["yunit"]
    head = [{"ir": "Wavenumber (cm-1)", "raman": "Raman shift (cm-1)", "uv": "Wavelength (nm)", "pl": "Wavelength (nm)",
             "cd": "Wavelength (nm)", "ms": "m/z", "xrd": "2Theta", "chrom": f"Time ({xu})",
             "thermal": "Temperature (°C)", "cv": f"Potential ({xu})", "decay": "Time", "epr": f"Field ({xu})",
             "dls": "Size (d.nm)"}[m]]
    text_head = header(text)
    own = column(text_head, rez["x"])
    if m in ("pl", "cd", "raman", "decay", "xrd", "thermal"):  # diese Leser rechnen nach dem Kopf um
        head[0] = {"energy": "Energy (eV)", "wavenumber": "Wavenumber (cm-1)" if m != "raman" else head[0],
                   "wavelength": f"Wavelength ({own.unit or 'nm'})" if m != "xrd" else head[0],
                   "temperature": "Temperature (K)" if own.unit == "K" else head[0],
                   "time": f"Time ({own.unit})" if own.unit and m == "decay" else head[0],
                   "d": f"d-spacing ({own.unit})", "q": f"Q ({own.unit})"}.get(own.q, head[0])
    for i, name in enumerate(found):
        name = re.sub(r"[\t\r\n;]+", " ", name).strip()
        if m in ("uv", "chrom"):
            name = name if name and not np.isfinite(number(name, ",")) else f"Spalte {rez['y'][i] + 1}"
        elif m == "ir":
            name = {"%T": "Transmittance %T", "Extinktion": "Absorbance"}.get(yu, "Intensity")
        elif m == "thermal":
            u = column(text_head, rez["y"][i]).unit
            name = "Mass (%)" if yu == "TGA" else f"DSC ({u})" if u in ("mW", "W/g") else "DSC"
        elif m == "dls":
            known = next((w for w in ("Intensity", "Volume", "Number") if w.lower()[:3] in name.lower()), None)
            name = f"{(known if len(found) > 1 and known else yu)} (Percent)"
        else:
            name = {"ms": "Intensity", "cv": "Current", "cd": "CD (mdeg)", "xrd": "Counts", "decay": "Counts",
                    "epr": "Signal"}.get(m, "Intensity")
        head.append(name)

    def cell(v):
        return repr(float(v)) if np.isfinite(v) else ""

    body = ["\t".join([cell(v), *(cell(y[i]) for y in ys)]) for i, v in enumerate(x) if np.isfinite(v)]
    return "\n".join(["\t".join(head), *body]) + "\n"


def key(path) -> str:
    return str(Path(path).resolve())


def lookup(path) -> dict | None:
    """Gemerkte Leseregel der Datei, solange ihr Aufbau noch passt."""
    rez = REGELN.get(key(path)) if REGELN else None
    if rez is None:
        return None
    try:
        return rez if signature(_rows(lines(path), rez["sep"]), rez) == rez["sig"] else None
    except (OSError, ValueError, KeyError, TypeError):
        return None


def remember(path, rez: dict) -> dict:
    rez = dict(rez, sig=signature(_rows(lines(path), rez["sep"]), rez))
    REGELN[key(path)] = rez
    return rez


def from_template(text: list[str], template: dict) -> dict | None:
    """Leseregel aus einer Vorlage, wenn Kopfzeile und Spaltenstruktur übereinstimmen, sonst None."""
    try:
        rows = _rows(text, template["sep"])
        rez = dict(template, skip=_start(rows, template["dec"]) + template.get("offset", 0))
        rez.pop("offset", None)
        return rez if signature(rows, rez) == template["sig"] else None
    except (KeyError, TypeError, ValueError):
        return None


def template(text: list[str], rez: dict) -> dict:
    """Vorlage aus einer Leseregel: Kopfzeilenzahl nur als Abweichung von der erkannten ersten Datenzeile."""
    rows = _rows(text, rez["sep"])
    out = dict(rez, offset=rez["skip"] - _start(rows, rez["dec"]), sig=signature(rows, rez))
    out.pop("skip")
    return out


def read_text(path, encoding: str = "utf-8-sig", errors: str = "replace") -> str:
    """Wie ``Path.read_text``, aber für Dateien mit Leseregel die daraus erzeugte Tabelle, für .xlsx das erste Blatt
    als Tab-Text und bei UTF-16-Kennung (Geräteexporte) entsprechend dekodiert."""
    rez = lookup(path)
    if rez is not None:
        return normalized(lines(path), rez)
    if Path(path).suffix.lower() == ".xlsx":
        return "\n".join(lines(path))
    raw = Path(path).read_bytes()
    return decode(raw) if raw[:2] in (b"\xff\xfe", b"\xfe\xff") else raw.decode(encoding, errors)
