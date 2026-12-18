"""Substanz- und Strukturabfrage bei PubChem (Name → Formel, Masse, SMILES) und der Crystallography Open Database (COD).
Der Netzabruf ist austauschbar (``fetch``), die Tests laufen ohne Netz."""

from __future__ import annotations

import json
import urllib.error
import urllib.parse
import urllib.request
from collections.abc import Callable
from dataclasses import dataclass

PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{q}/property/MolecularFormula,MolecularWeight,SMILES,ConnectivitySMILES,CanonicalSMILES,IUPACName/JSON"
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
    raise NotImplementedError


def lookup_name(query: str, fetch: Callable[[str], str] = fetch_text) -> list[Compound]:
    """Sucht einen Namen oder CAS bei PubChem. Leere Eingabe: ``ValueError``. Der Text wird für die URL kodiert
    (``urllib.parse.quote``, auch „/“). Nicht gefunden (``LookupError`` aus ``fetch``): leere Liste."""
    raise NotImplementedError


def parse_cod(text: str) -> list[CodEntry]:
    """Antwort der COD-Suche (JSON-Liste von Objekten mit ``file`` = COD-Nummer, ``formula``, optional ``commonname``
    oder ``chemname`` als Titel). Einträge ohne ``file`` entfallen. Kein JSON oder keine Liste: ``ValueError``."""
    raise NotImplementedError


def search_cod(text: str, fetch: Callable[[str], str] = fetch_text) -> list[CodEntry]:
    """Textsuche in der COD; leere Eingabe ``ValueError``; ``LookupError`` aus ``fetch`` → leere Liste."""
    raise NotImplementedError


def fetch_cod_cif(code: str, fetch: Callable[[str], str] = fetch_text) -> str:
    """CIF-Text zu einer COD-Nummer (genau 7 Ziffern, sonst ``ValueError``). Ergebnis ohne ``data_`` am Anfang
    (nach Entfernen von Leerraum): ``ValueError``."""
    raise NotImplementedError
