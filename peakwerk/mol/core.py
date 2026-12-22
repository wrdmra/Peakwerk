"""Molekül aus SMILES, InChI oder Molfile (lokal) bzw. CAS-Nummer, Name, PubChem-CID oder InChIKey (PubChem PUG REST):
Kennungen, Formel, Massen und 2D-Strukturbild. RDKit wird erst beim ersten Gebrauch importiert (Startzeit)."""

from __future__ import annotations

import hashlib
import json
import re
import urllib.parse
from collections.abc import Callable
from dataclasses import asdict, dataclass, fields
from pathlib import Path

from ..lookup import fetch_text

PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/{ns}/{q}/property/SMILES,ConnectivitySMILES,IUPACName,Title/JSON"
SYNONYMS = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cids}/synonyms/JSON"
MAX_HITS = 10
_CAS = re.compile(r"^(\d{2,7})-(\d{2})-(\d)$")
_INCHIKEY = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")
# Eingabearten, die PubChem auflöst, und ihr PUG-Namensraum (CAS-Nummern sucht PubChem über die Synonyme)
REMOTE = {"cas": "name", "name": "name", "cid": "cid", "inchikey": "inchikey"}


@dataclass
class Molecule:
    smiles: str  # kanonisch (RDKit), mit Stereochemie
    formula: str
    mass: float  # mittlere molare Masse, g/mol
    exact: float  # monoisotopische Masse
    inchi: str
    inchikey: str
    name: str = ""
    cid: int | None = None
    cas: str = ""
    source: str = ""  # „SMILES“, „InChI“, „Molfile“ oder „PubChem“

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: dict) -> "Molecule":
        names = {f.name for f in fields(cls)}
        return cls(**{k: v for k, v in d.items() if k in names})


def _rdkit():
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors, rdMolDescriptors  # noqa: F401 – hier laden: der erste numpy-Import hing im Hintergrund-Thread

    RDLogger.DisableLog("rdApp.*")  # Fehlversuche (Name als SMILES) nicht auf die Konsole
    return Chem


def cas_valid(text: str) -> bool:
    """Prüfziffer der CAS-Nummer: Ziffern von rechts mit 1, 2, 3 … gewichtet, Summe mod 10."""
    m = _CAS.match(text.strip())
    if not m:
        return False
    digits = (m[1] + m[2])[::-1]
    return sum((i + 1) * int(d) for i, d in enumerate(digits)) % 10 == int(m[3])


def kind(text: str) -> str:
    """Art der Eingabe: molfile, inchi, inchikey, cas, cid, smiles oder name. Was RDKit als SMILES liest, gilt als SMILES
    (also „CO“ = Methanol); alles andere als Name."""
    t = text.strip()
    if "M  END" in t or "V2000" in t or "V3000" in t:
        return "molfile"
    if t.startswith("InChI="):
        return "inchi"
    if _INCHIKEY.match(t):
        return "inchikey"
    if _CAS.match(t):
        return "cas"
    if re.fullmatch(r"(?i)(cid\s*:?\s*)?\d+", t):
        return "cid"
    if t and not re.search(r"\s", t) and _rdkit().MolFromSmiles(t) is not None:
        return "smiles"
    return "name"


def from_rdkit(mol, **extra) -> Molecule:
    from rdkit.Chem import Descriptors, rdMolDescriptors

    Chem = _rdkit()
    return Molecule(smiles=Chem.MolToSmiles(mol), formula=rdMolDescriptors.CalcMolFormula(mol),
                    mass=round(Descriptors.MolWt(mol), 4), exact=round(Descriptors.ExactMolWt(mol), 6),
                    inchi=Chem.MolToInchi(mol) or "", inchikey=Chem.MolToInchiKey(mol) or "", **extra)


def parse_local(text: str, how: str) -> Molecule:
    Chem = _rdkit()
    t = text.lstrip("\ufeff") if how == "molfile" else text.strip()  # Molfile: leere Titelzeile gehört zum Kopf
    mol = (Chem.MolFromMolBlock(t if "\n" in t else t.replace("\\n", "\n")) if how == "molfile"
           else Chem.MolFromInchi(t) if how == "inchi" else Chem.MolFromSmiles(t))
    if mol is None:
        raise ValueError({"molfile": "Molfile nicht lesbar.", "inchi": "InChI nicht lesbar."}.get(how, "SMILES nicht lesbar."))
    name = t.splitlines()[0].strip() if how == "molfile" else ""
    return from_rdkit(mol, name=name, source={"molfile": "Molfile", "inchi": "InChI"}.get(how, "SMILES"))


def mol(m: Molecule):
    """RDKit-Molekül zum gespeicherten SMILES."""
    return _rdkit().MolFromSmiles(m.smiles)


def _properties(text: str) -> list[dict]:
    try:
        items = json.loads(text)["PropertyTable"]["Properties"]
    except (TypeError, KeyError, json.JSONDecodeError) as e:
        raise ValueError("Ungültige PubChem-Antwort.") from e
    return [i for i in items if isinstance(i, dict) and (i.get("SMILES") or i.get("ConnectivitySMILES"))]


def _cas_numbers(text: str) -> dict[int, str]:
    """CID → erste gültige CAS-Nummer unter den Synonymen."""
    try:
        infos = json.loads(text)["InformationList"]["Information"]
    except (TypeError, KeyError, json.JSONDecodeError):
        return {}
    return {int(i["CID"]): next((s for s in i.get("Synonym", []) if cas_valid(s)), "")
            for i in infos if isinstance(i, dict) and "CID" in i}


def resolve(text: str, fetch: Callable[[str], str] = fetch_text, cache: Path | None = None) -> list[Molecule]:
    """Eingabe → Treffer (lokal genau einer, bei PubChem bis ``MAX_HITS``). Ungültige Eingabe: ``ValueError``;
    kein Netz: ``ConnectionError``; nichts gefunden: leere Liste. PubChem-Ergebnisse landen im Zwischenspeicher
    ``cache`` (Ordner) und werden von dort gelesen, Strukturen ändern sich nicht."""
    t = text.strip()
    if not t:
        raise ValueError("Eingabe ist leer.")
    how = kind(t)
    if how not in REMOTE:
        return [parse_local(text, how)]
    if how == "cas" and not cas_valid(t):
        raise ValueError("CAS-Nummer ungültig (Prüfziffer).")
    if how == "cid":
        t = re.sub(r"\D", "", t)
    file = cache / (hashlib.sha1(f"{how}:{t.lower()}".encode()).hexdigest()[:16] + ".json") if cache else None
    if file and file.is_file():
        try:
            return [Molecule.from_dict(d) for d in json.loads(file.read_text(encoding="utf-8"))]
        except (OSError, ValueError, TypeError):
            pass  # beschädigt: neu abrufen
    try:
        items = _properties(fetch(PUG.format(ns=REMOTE[how], q=urllib.parse.quote(t, safe=""))))[:MAX_HITS]
    except LookupError:
        return []
    cas = {}
    if items:
        try:
            cas = _cas_numbers(fetch(SYNONYMS.format(cids=",".join(str(i["CID"]) for i in items))))
        except (LookupError, ConnectionError):
            pass  # CAS ist eine Zugabe, die Struktur reicht
    Chem = _rdkit()
    hits = []
    for i in items:
        m = Chem.MolFromSmiles(i.get("SMILES") or i["ConnectivitySMILES"])
        if m is None:
            continue
        cid = int(i["CID"])
        hits.append(from_rdkit(m, name=str(i.get("Title") or i.get("IUPACName") or ""), cid=cid,
                               cas=t if how == "cas" else cas.get(cid, ""), source="PubChem"))
    if file and hits:
        try:
            file.parent.mkdir(parents=True, exist_ok=True)
            file.write_text(json.dumps([h.to_dict() for h in hits]), encoding="utf-8")
        except OSError:
            pass  # ohne Zwischenspeicher weiter
    return hits


def svg(m: Molecule, width: int = 420, height: int = 320, numbers: bool = False) -> str:
    """2D-Strukturbild als SVG (RDKit-Koordinaten)."""
    from rdkit.Chem import rdDepictor
    from rdkit.Chem.Draw import rdMolDraw2D

    rd = mol(m)
    if numbers:  # Atome ab 1 zählen; RDKit-Indizes beginnen bei 0
        from .depict import labelled

        return labelled(rd, {i: str(i + 1) for i in range(rd.GetNumAtoms())})
    rdDepictor.Compute2DCoords(rd)
    d = rdMolDraw2D.MolDraw2DSVG(width, height)
    opts = d.drawOptions()
    opts.clearBackground = False
    rdMolDraw2D.PrepareAndDrawMolecule(d, rd)
    d.FinishDrawing()
    return d.GetDrawingText()


def molblock(m: Molecule) -> str:
    from rdkit.Chem import rdDepictor

    rd = mol(m)
    rdDepictor.Compute2DCoords(rd)
    rd.SetProp("_Name", m.name)
    return _rdkit().MolToMolBlock(rd)


def sniff(path: Path) -> bool:
    """Molfile/SDF am Inhalt erkennen."""
    p = Path(path)
    if p.suffix.lower() not in (".mol", ".sdf") or not p.is_file():
        return False
    with open(p, "rb") as f:
        head = f.read(65536)
    return b"M  END" in head or b"V2000" in head or b"V3000" in head
