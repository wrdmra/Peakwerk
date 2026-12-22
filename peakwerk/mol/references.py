"""Bekannte Referenzspektren zu einem Molekül: gemessene NMR-Signale aus NMRShiftDB2 (lokal über den InChIKey),
IR-/Massenspektrum und Phasenübergänge des NIST Chemistry WebBook (Einzelabruf über die CAS-Nummer) und MS/MS-Spektren
von MassBank Europe (Einzelabruf über den InChIKey, Lizenz je Spektrum). Der Netzabruf ist austauschbar (``fetch``),
die Tests laufen ohne Netz. Zwischenspeicher: JSON-Datei mit Abrufdatum je Anfrage im übergebenen Ordner. Keine
RDKit-/scipy-Importe auf Modulebene (JCAMP-Leser aus IR/MS werden erst beim Gebrauch geladen)."""

from __future__ import annotations

import gzip
import hashlib
import json
import re
import statistics
import tempfile
import time
import urllib.parse
from collections.abc import Callable
from dataclasses import dataclass, field
from datetime import date, datetime
from pathlib import Path

from ..lookup import fetch_text

NMR_FILE = Path(__file__).resolve().parents[1] / "nmr" / "data" / "nmrshiftdb_ref.json.gz"
NIST_JCAMP = "https://webbook.nist.gov/cgi/cbook.cgi?JCAMP=C{cas}&Index={index}&Type={type}"
NIST_PHASE = "https://webbook.nist.gov/cgi/cbook.cgi?ID=C{cas}&Units=SI&Mask=4"
NIST_PAGE = "https://webbook.nist.gov/cgi/cbook.cgi?ID=C{cas}"
MB_API = "https://massbank.eu/MassBank-api"
MB_PAGE = "https://massbank.eu/MassBank/RecordDisplay?id={acc}"
NMR_LICENSE = ("NMRShiftDB2, offene Daten („open content license“; Name der Lizenz nicht geprüft), "
               "https://nmrshiftdb.nmr.uni-koeln.de/")
NIST_LICENSE = ("NIST Standard Reference Data, © U.S. Secretary of Commerce, alle Rechte vorbehalten; nur Einzelabruf, "
                "nicht weitergeben (https://www.nist.gov/oism/copyrights)")
GAP = {"nist": 1.0, "massbank": 0.2}  # s zwischen zwei Anfragen je Dienst
MAX_AGE = {"nist": 180, "massbank": 30}  # Tage, danach wird neu abgerufen (ohne Netz bleibt der alte Stand)
MAX_HITS = 20
_last: dict[str, float] = {}


@dataclass
class Reference:
    kind: str  # „ir“, „ms“, „msms“, „nmr1h“, „nmr13c“
    title: str
    source: str
    license: str
    x: list[float] = field(default_factory=list)  # IR: cm⁻¹; MS: m/z; NMR: δ (ppm)
    y: list[float] = field(default_factory=list)  # IR: wie in der Quelle; MS: relativ (max = 100); NMR: Zahl der Atome
    labels: list[str] = field(default_factory=list)  # NMR: Multiplizität je Signal (13C: S/D/T/Q), sonst leer
    info: str = ""  # Lösungsmittel, Feldstärke, Phase, Gerät …
    url: str = ""
    fetched: str = ""  # Abrufdatum (ISO); lokale Daten: leer
    from_cache: bool = False
    meta: dict = field(default_factory=dict)  # MassBank: accession, instrument, ionization, collision_energy, …


@dataclass
class Phase:
    """Phasenübergänge laut NIST (K). Unsicherheit ``None``, wenn NIST keine nennt."""
    tboil: float | None = None
    tboil_unc: float | None = None
    tfus: float | None = None
    tfus_unc: float | None = None
    url: str = ""
    fetched: str = ""
    from_cache: bool = False
    license: str = NIST_LICENSE


@dataclass
class Nist:
    ir: Reference | None = None
    ms: Reference | None = None
    phase: Phase | None = None
    notes: dict[str, str] = field(default_factory=dict)  # ir/ms/phase → Meldung, wenn nichts da ist


@dataclass
class Hits:
    total: int  # Treffer bei MassBank insgesamt
    refs: list[Reference] = field(default_factory=list)  # davon geladen (höchstens ``limit``)


# ---------------------------------------------------------------- Abruf mit Zwischenspeicher und Drossel

def _get(url: str, host: str, fetch: Callable[[str], str], cache: Path | None) -> tuple[str, str, bool]:
    """(Text, Abrufdatum, aus Speicher?). Jüngerer Stand als ``MAX_AGE`` ohne Abruf; älterer nur ohne Netz. Kein Netz
    und kein Stand: ``ConnectionError``; HTTP 404: ``LookupError`` (vom ``fetch``)."""
    file = cache / (hashlib.sha1(url.encode()).hexdigest()[:20] + ".json") if cache else None
    old = None
    if file and file.is_file():
        try:
            old = json.loads(file.read_text(encoding="utf-8"))
            if not isinstance(old.get("text"), str):
                old = None
        except (OSError, ValueError, AttributeError):
            old = None  # beschädigt: neu abrufen
    if old:
        try:
            if (date.today() - datetime.fromisoformat(old["fetched"]).date()).days <= MAX_AGE[host]:
                return old["text"], old["fetched"], True
        except (ValueError, KeyError):
            pass
    wait = _last.get(host, 0.0) + GAP[host] - time.monotonic()
    if wait > 0:
        time.sleep(wait)
    _last[host] = time.monotonic()
    try:
        text = fetch(url)
    except ConnectionError as e:
        if old:
            return old["text"], old.get("fetched", ""), True
        raise ConnectionError(f"Kein Netz und kein gespeicherter Stand ({host}): {e}") from e
    finally:
        _last[host] = time.monotonic()
    today = date.today().isoformat()
    if file:
        try:
            file.parent.mkdir(parents=True, exist_ok=True)
            file.write_text(json.dumps({"fetched": today, "text": text}), encoding="utf-8")
        except OSError:
            pass  # ohne Zwischenspeicher weiter
    return text, today, False


# ---------------------------------------------------------------- NMRShiftDB2 (lokal)

_nmr: dict | None = None


def _nmr_table() -> dict:
    global _nmr
    if _nmr is None:
        try:
            with gzip.open(NMR_FILE, "rt", encoding="utf-8") as fh:
                _nmr = json.load(fh)
        except (OSError, ValueError):
            _nmr = {}  # Datei fehlt: keine lokalen Treffer, kein Fehler
    return _nmr


def _nmr_refs(kind: str, spectra: list, ident: int, note: str) -> list[Reference]:
    nuc = "1H" if kind == "nmr1h" else "13C"
    out = []
    for i, (solvent, mhz, signals) in enumerate(spectra, 1):
        groups: dict[float, list] = {}
        for s in signals:
            g = groups.setdefault(s[0], [0, ""])
            g[0] += 1
            if len(s) > 1 and s[1]:
                g[1] = s[1]
        ds = sorted(groups, reverse=True)
        info = ", ".join(p for p in (solvent if solvent and solvent != "Unreported" else "",
                                     f"{mhz:g} MHz" if mhz else "", note) if p)
        out.append(Reference(kind=kind, title=f"{nuc} NMR {i}", source=f"NMRShiftDB2 {ident}", license=NMR_LICENSE,
                             x=ds, y=[float(groups[d][0]) for d in ds], labels=[groups[d][1] for d in ds], info=info,
                             url="https://nmrshiftdb.nmr.uni-koeln.de/", meta={"id": ident}))
    return out


def nmr_local(inchikey: str) -> list[Reference]:
    """Gemessene ¹H-/¹³C-Signallisten aus NMRShiftDB2 (höchstens 3 je Kern), ohne Netz. Gleicher InChIKey; sonst
    gleiche Verbindung ohne Stereochemie (erster Block) mit Hinweis.

    shortcut: bei fehlendem Volltreffer nur der erste Treffer mit gleichem ersten Block, nicht alle Stereoisomere;
    nachrüsten, wenn Isomerenvergleich gebraucht wird."""
    t = _nmr_table()
    key = (inchikey or "").strip()
    note = ""
    rec = t.get(key)
    if rec is None and len(key) >= 14:
        pre = key[:14]
        key2 = next((k for k in t if k.startswith(pre)), None)
        if key2:
            rec, note = t[key2], "ohne Stereochemie (anderer InChIKey-Block 2)"
    if rec is None:
        return []
    ident, h1, c13 = rec
    return _nmr_refs("nmr1h", h1, ident, note) + _nmr_refs("nmr13c", c13, ident, note)


# ---------------------------------------------------------------- NIST Chemistry WebBook

def _cas_digits(cas: str) -> str:
    if not re.fullmatch(r"\d{2,7}-\d{2}-\d", (cas or "").strip()):
        raise ValueError("Keine gültige CAS-Nummer.")
    return cas.strip().replace("-", "")


def _jcamp_text(cas: str, typ: str, index: int, fetch: Callable[[str], str], cache: Path | None) -> tuple[str, str, bool]:
    text, fetched, cached = _get(NIST_JCAMP.format(cas=_cas_digits(cas), index=index, type=typ), "nist", fetch, cache)
    if not text.lstrip().startswith("##") or "##TITLE" not in text[:500].upper():
        raise LookupError(f"NIST liefert kein {typ}-Spektrum")  # HTML-Fehlerseite statt JCAMP
    if re.search(r"^##NPOINTS=\s*0\s*$", text, re.M):
        raise LookupError("NIST führt dazu nur ein gescanntes Bild, keine Daten")  # z. B. Coblentz-Spektren
    return text, fetched, cached


def _jcamp_head(text: str, key: str) -> str:
    m = re.search(rf"^##{key}=\s*([^\r\n]*)", text, re.M | re.I)
    return m.group(1).strip() if m else ""


def _with_file(text: str, reader: Callable[[Path], tuple]):
    """Die vorhandenen JCAMP-Leser lesen Dateien: Text kurz in eine Temp-Datei (außerhalb von Messdatenordnern)."""
    with tempfile.TemporaryDirectory(prefix="peakwerk_") as d:
        p = Path(d) / "nist.jdx"
        p.write_text(text, encoding="utf-8")
        return reader(p)


def nist_ir(cas: str, fetch: Callable[[str], str] = fetch_text, cache: Path | None = None, index: int = 0) -> Reference:
    """IR-Spektrum (JCAMP) des WebBook zur CAS-Nummer, ``index`` 0 = erstes (meist Gasphase). Fehlt es oder ist es
    gesperrt: ``LookupError``; kein Netz: ``ConnectionError``."""
    text, fetched, cached = _jcamp_text(cas, "IR", index, fetch, cache)
    from ..ir import core as ir_core

    try:
        x, y, trans, _ = _with_file(text, ir_core.read_jcamp)
    except ValueError as e:
        raise LookupError(f"NIST-IR nicht lesbar: {e}") from e
    state = _jcamp_head(text, "STATE")
    unit = "Transmission" if trans else "Absorption"
    return Reference(kind="ir", title=f"{_jcamp_head(text, 'TITLE')} IR", source="NIST Chemistry WebBook",
                     license=NIST_LICENSE, x=[float(v) for v in x], y=[float(v) for v in y],
                     info=", ".join(p for p in (state, unit, f"Index {index}") if p),
                     url=NIST_PAGE.format(cas=_cas_digits(cas)) + "#IR-SPEC", fetched=fetched, from_cache=cached)


def nist_ms(cas: str, fetch: Callable[[str], str] = fetch_text, cache: Path | None = None) -> Reference:
    """EI-Massenspektrum (JCAMP-Peaktabelle) des WebBook, relative Intensität auf 100 normiert. Fehler wie ``nist_ir``."""
    text, fetched, cached = _jcamp_text(cas, "Mass", 0, fetch, cache)
    from ..ms import core as ms_core

    try:
        x, y = _with_file(text, ms_core.read_jcamp_ms)
    except ValueError as e:
        raise LookupError(f"NIST-MS nicht lesbar: {e}") from e
    top = float(max(y)) or 1.0
    return Reference(kind="ms", title=f"{_jcamp_head(text, 'TITLE')} MS (EI)", source="NIST Chemistry WebBook",
                     license=NIST_LICENSE, x=[float(v) for v in x], y=[round(float(v) / top * 100, 2) for v in y],
                     info="EI, 70 eV (NIST-Standard)", url=NIST_PAGE.format(cas=_cas_digits(cas)) + "#Mass-Spec",
                     fetched=fetched, from_cache=cached)


_PHASE_ROW = re.compile(r'<tr class="(cal|exp)">\s*<td[^>]*>\s*T<sub>(boil|fus)</sub>\s*</td>\s*'
                        r'<td[^>]*>\s*([\d.]+)(?:\s*&plusmn;\s*([\d.]+))?\s*</td>\s*<td[^>]*>\s*([^<]*?)\s*</td>', re.S)


def parse_phase(html: str) -> dict[str, tuple[float, float | None]]:
    """Tboil/Tfus (K) aus der WebBook-Seite (Mask=4): ``{"boil": (Wert, Unsicherheit), "fus": …}``. Bevorzugt den
    NIST-Mittelwert („AVG“-Zeile), sonst den Median der Einzelangaben. Andere Einheiten als K werden übergangen.

    shortcut: Tfus steht auf der Seite nur, wenn NIST einen Schmelzpunkt führt; Tboil unter Normaldruck, keine
    Drücke/Quellen je Einzelwert; nachrüsten, wenn die Einzelwerte angezeigt werden sollen."""
    rows: dict[str, list[tuple[str, float, float | None]]] = {}
    for cls, kind, val, unc, unit in _PHASE_ROW.findall(html):
        if unit.strip() != "K":
            continue
        rows.setdefault(kind, []).append((cls, float(val), float(unc) if unc else None))
    out = {}
    for kind, rs in rows.items():
        cal = [r for r in rs if r[0] == "cal"]
        out[kind] = (cal[0][1], cal[0][2]) if cal else (statistics.median(r[1] for r in rs), None)
    return out


def nist_phase(cas: str, fetch: Callable[[str], str] = fetch_text, cache: Path | None = None) -> Phase:
    """Siede- und Schmelztemperatur (K) aus der WebBook-Seite. Keine Angaben: ``LookupError``."""
    url = NIST_PHASE.format(cas=_cas_digits(cas))
    text, fetched, cached = _get(url, "nist", fetch, cache)
    found = parse_phase(text)
    if not found:
        raise LookupError("NIST führt keine Phasenübergangsdaten (Tboil/Tfus) zu dieser CAS-Nummer")
    b, f = found.get("boil"), found.get("fus")
    return Phase(tboil=b[0] if b else None, tboil_unc=b[1] if b else None, tfus=f[0] if f else None,
                 tfus_unc=f[1] if f else None, url=url, fetched=fetched, from_cache=cached)


def nist_all(cas: str, fetch: Callable[[str], str] = fetch_text, cache: Path | None = None) -> Nist:
    """IR, MS und Phasendaten auf einmal (drei bis vier Einzelabrufe, je ≥ 1 s Abstand). Fehlendes steht in
    ``notes`` (gesperrt oder nicht geführt), kein Netz: ``ConnectionError`` (schon beim ersten Abruf)."""
    out = Nist()
    for key, fn in (("ir", nist_ir), ("ms", nist_ms), ("phase", nist_phase)):
        try:
            setattr(out, key, fn(cas, fetch, cache))
        except LookupError as e:
            name = {"ir": "IR-Spektrum", "ms": "Massenspektrum", "phase": "Siede-/Schmelzpunkt"}[key]
            out.notes[key] = (f"NIST hat kein {name} zu {cas} (nicht geführt oder aus Lizenzgründen gesperrt): {e}")
    return out


# ---------------------------------------------------------------- MassBank Europe

def _subtag(rec: dict, name: str) -> str:
    for block in (rec.get("acquisition", {}).get("mass_spectrometry", {}).get("subtags", []),
                  rec.get("mass_spectrometry", {}).get("focused_ion", []),
                  rec.get("mass_spectrometry", {}).get("data_processing", [])):
        for t in block or []:
            if t.get("subtag") == name:
                return str(t.get("value", ""))
    return ""


def parse_massbank(text: str, fetched: str = "", cached: bool = False) -> Reference:
    """Ein MassBank-Datensatz (JSON von ``/records/<Accession>``) als ``Reference`` mit Peaks (auf 100 normiert).
    Kein gültiger Datensatz: ``ValueError``."""
    try:
        rec = json.loads(text)
        acc = rec["accession"]
        vals = rec["peak"]["peak"]["values"]
    except (ValueError, KeyError, TypeError) as e:
        raise ValueError("Ungültige MassBank-Antwort.") from e
    acq = rec.get("acquisition", {})
    ms = acq.get("mass_spectrometry", {})
    peaks = sorted((float(v["mz"]), float(v["intensity"])) for v in vals)
    top = max((p[1] for p in peaks), default=0.0) or 1.0
    ms_type = ms.get("ms_type", "MS")
    meta = {"accession": acc, "instrument": " ".join(p for p in (acq.get("instrument", ""),) if p),
            "instrument_type": acq.get("instrument_type", ""), "ionization": _subtag(rec, "IONIZATION"),
            "ion_mode": ms.get("ion_mode", ""), "collision_energy": _subtag(rec, "COLLISION_ENERGY"),
            "precursor_mz": _subtag(rec, "PRECURSOR_M/Z"), "precursor_type": _subtag(rec, "PRECURSOR_TYPE")
            or _subtag(rec, "ION_TYPE"), "ms_type": ms_type, "splash": rec.get("peak", {}).get("splash", "")}
    info = ", ".join(p for p in (meta["instrument_type"], meta["instrument"], meta["ionization"], meta["ion_mode"].lower(),
                                 f"CE {meta['collision_energy']}" if meta["collision_energy"] else "",
                                 f"Vorläufer {meta['precursor_type']} {meta['precursor_mz']}".strip()
                                 if meta["precursor_mz"] else "") if p)
    return Reference(kind="ms" if ms_type == "MS" else "msms", title=rec.get("title", acc), source=f"MassBank {acc}",
                     license=rec.get("license", "") or "Lizenz nicht angegeben", x=[p[0] for p in peaks],
                     y=[round(p[1] / top * 100, 2) for p in peaks], info=info, url=MB_PAGE.format(acc=acc),
                     fetched=fetched, from_cache=cached, meta=meta)


def massbank_search(inchikey: str, fetch: Callable[[str], str] = fetch_text, cache: Path | None = None,
                    limit: int = MAX_HITS) -> Hits:
    """MassBank-Spektren zum InChIKey (volle Übereinstimmung). Je Treffer ein Abruf (≥ 0,2 s Abstand), höchstens
    ``limit``; ``total`` nennt alle. Keine Treffer: leere Liste. Kein Netz: ``ConnectionError``.

    shortcut: nur voller InChIKey (mit Stereoblock); nachrüsten, wenn Stereoisomere mitgesucht werden sollen."""
    key = (inchikey or "").strip()
    if not re.fullmatch(r"[A-Z]{14}-[A-Z]{10}-[A-Z]", key):
        raise ValueError("Kein gültiger InChIKey.")
    try:
        text, _, _ = _get(f"{MB_API}/records/search?inchi_key={urllib.parse.quote(key)}", "massbank", fetch, cache)
        accs = [d["accession"] for d in json.loads(text).get("data", [])]
    except LookupError:
        return Hits(0)
    except (ValueError, KeyError, TypeError, AttributeError) as e:
        raise ValueError("Ungültige MassBank-Antwort.") from e
    hits = Hits(len(accs))
    for acc in accs[:limit]:
        try:
            rec, fetched, cached = _get(f"{MB_API}/records/{urllib.parse.quote(acc)}", "massbank", fetch, cache)
            hits.refs.append(parse_massbank(rec, fetched, cached))
        except (LookupError, ValueError):
            continue  # einzelner Datensatz fehlt oder ist unlesbar: übergehen
    return hits
