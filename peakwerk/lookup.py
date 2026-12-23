"""Substanz- und Strukturabfrage bei PubChem (Name → Formel, Masse, SMILES) und der Crystallography Open Database (COD).
Der Netzabruf ist austauschbar (``fetch``), die Tests laufen ohne Netz."""

from __future__ import annotations

import json
import re
import urllib.error
import urllib.parse
import urllib.request
from collections.abc import Callable
from dataclasses import dataclass

PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{q}/property/MolecularFormula,MolecularWeight,SMILES,ConnectivitySMILES,CanonicalSMILES,IUPACName/JSON"
PUBCHEM_KEY = PUBCHEM.replace("compound/name/{q}", "compound/inchikey/{q}").replace("IUPACName", "IUPACName,Title")
COD_SEARCH = "https://www.crystallography.net/cod/result?text={q}&format=json"
COD_CIF = "https://www.crystallography.net/cod/{code}.cif"


@dataclass
class Compound:
    cid: int
    formula: str
    mass: float  # g/mol
    smiles: str
    name: str  # IUPAC-Name, leer wenn nicht angegeben


@dataclass
class CodEntry:
    code: str  # 7-stellige COD-Nummer
    formula: str
    title: str  # Name, sonst leer


def fetch_text(url: str, timeout: float = 10.0) -> str:
    """Standard-Abruf: GET mit allgemeinem User-Agent. HTTP 404 → ``LookupError``, sonstige Netzfehler → ``ConnectionError``."""
    req = urllib.request.Request(url, headers={"User-Agent": "Peakwerk"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.read().decode("utf-8", "replace")
    except urllib.error.HTTPError as e:
        if e.code == 404:
            raise LookupError("nicht gefunden") from e
        raise ConnectionError(f"HTTP {e.code}") from e
    except OSError as e:
        raise ConnectionError(str(e)) from e


def parse_pubchem(text: str) -> list[Compound]:
    """Antwort der PubChem-PUG-REST-Eigenschaftsabfrage (JSON: ``PropertyTable.Properties``). SMILES steht je nach
    Antwort unter ``SMILES``, ``ConnectivitySMILES`` oder ``CanonicalSMILES`` (in dieser Reihenfolge nehmen);
    ``MolecularWeight`` kommt als Text. Einträge ohne SMILES entfallen. Kein JSON oder ohne ``PropertyTable``: ``ValueError``."""
    try:
        payload = json.loads(text)
    except (TypeError, json.JSONDecodeError) as exc:
        raise ValueError("Ungültige PubChem-Antwort") from exc
    table = payload.get("PropertyTable") if isinstance(payload, dict) else None
    if not isinstance(table, dict):
        raise ValueError("PubChem-Antwort enthält keine PropertyTable")
    properties = table.get("Properties")
    if not isinstance(properties, list):
        raise ValueError("PubChem-Antwort enthält keine Eigenschaften")

    compounds = []
    for item in properties:
        if not isinstance(item, dict):
            continue
        smiles = item.get("SMILES") or item.get("ConnectivitySMILES") or item.get("CanonicalSMILES")
        if not smiles:
            continue
        try:
            compounds.append(Compound(
                cid=int(item["CID"]),
                formula=str(item["MolecularFormula"]),
                mass=float(item["MolecularWeight"]),
                smiles=str(smiles),
                name=str(item.get("Title") or item.get("IUPACName") or ""),
            ))
        except (KeyError, TypeError, ValueError):
            continue
    return compounds


def lookup_name(query: str, fetch: Callable[[str], str] = fetch_text) -> list[Compound]:
    """Sucht einen Namen oder CAS bei PubChem. Leere Eingabe: ``ValueError``. Der Text wird für die URL kodiert
    (``urllib.parse.quote``, auch „/“). Nicht gefunden (``LookupError`` aus ``fetch``): leere Liste."""
    query = query.strip()
    if not query:
        raise ValueError("Suchbegriff darf nicht leer sein")
    url = PUBCHEM.format(q=urllib.parse.quote(query, safe=""))
    try:
        return parse_pubchem(fetch(url))
    except LookupError:
        return []


def lookup_inchikey(key: str, fetch: Callable[[str], str] = fetch_text) -> list[Compound]:
    """Name, Summenformel und SMILES zu einem InChIKey; gesendet wird nur dieser Schlüssel. Unbekannt: leere Liste."""
    if not re.fullmatch(r"[A-Z]{14}-[A-Z]{10}-[A-Z]", key or ""):
        raise ValueError("Kein gültiger InChIKey.")
    try:
        return parse_pubchem(fetch(PUBCHEM_KEY.format(q=key)))
    except LookupError:
        return []


def parse_cod(text: str) -> list[CodEntry]:
    """Antwort der COD-Suche (JSON-Liste von Objekten mit ``file`` = COD-Nummer, ``formula``, optional ``commonname``
    oder ``chemname`` als Titel). Einträge ohne ``file`` entfallen. Kein JSON oder keine Liste: ``ValueError``."""
    try:
        payload = json.loads(text)
    except (TypeError, json.JSONDecodeError) as exc:
        raise ValueError("Ungültige COD-Antwort") from exc
    if not isinstance(payload, list):
        raise ValueError("COD-Antwort ist keine Liste")
    entries = []
    for item in payload:
        if not isinstance(item, dict) or not item.get("file"):
            continue
        entries.append(CodEntry(
            code=str(item["file"]),
            formula=str(item.get("formula") or ""),
            title=str(item.get("commonname") or item.get("chemname") or ""),
        ))
    return entries


def search_cod(text: str, fetch: Callable[[str], str] = fetch_text) -> list[CodEntry]:
    """Textsuche in der COD; leere Eingabe ``ValueError``; ``LookupError`` aus ``fetch`` → leere Liste."""
    text = text.strip()
    if not text:
        raise ValueError("Suchbegriff darf nicht leer sein")
    url = COD_SEARCH.format(q=urllib.parse.quote(text, safe=""))
    try:
        return parse_cod(fetch(url))
    except LookupError:
        return []


def fetch_cod_cif(code: str, fetch: Callable[[str], str] = fetch_text) -> str:
    """CIF-Text zu einer COD-Nummer (genau 7 Ziffern, sonst ``ValueError``). Ergebnis ohne Zeile mit ``data_``: ``ValueError``."""
    if not isinstance(code, str) or len(code) != 7 or not code.isdigit():
        raise ValueError("COD-Nummer muss aus sieben Ziffern bestehen")
    text = fetch(COD_CIF.format(code=code))
    # echte COD-Dateien beginnen mit Kommentarzeilen (#…) vor „data_“
    if not isinstance(text, str) or not any(l.startswith("data_") for l in text.splitlines()):
        raise ValueError("Ungültiger CIF-Inhalt")
    return text
