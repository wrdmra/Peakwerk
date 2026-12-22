"""Bekannte Proben: eigene Spektren mit bekannter Struktur und die Trefferquoten darauf. Das Modell bleibt, wie es ist.

Rechenkern ohne Oberfläche; gespeichert wird eine JSON-Liste im Benutzerdatenordner."""

from __future__ import annotations

import json
from pathlib import Path

from .. import fileio
from . import AUSWERTUNG, analyze, status

STAND = AUSWERTUNG + " · Antworten 1"  # andere Auswertung: Eintrag beim Öffnen neu rechnen
SPECTRA = (".jdx", ".dx", ".jcamp")

# Gruppe -> SMARTS, wortgleich aus wrdmra/ir tools/fg_train.py (c267124): dieselben Lernziele wie beim Modell
GROUPS = {
    "Alkohol (O-H)": "[OX2H][CX4]",
    "Phenol (O-H)": "[OX2H]c",
    "Carbonsäure": "[CX3](=O)[OX2H1]",
    "Ester/Lacton": "[$([#6X3;$([#6][#6]),$([#6H1])](=[OX1])[#8X2][#6;!$([#6]=[OX1])])]",
    "Keton": "[#6][#6X3](=[OX1])[#6]",
    "Aldehyd": "[$([CX3H1](=O)[#6]),$([CX3H2]=O)]",
    "Amid": "[#7X3][#6X3](=[OX1])",
    "Amin primär (NH2)": "[NX3;H2;!$(NC=[O,S]);!$(NS=O)]",
    "Amin sekundär (NH)": "[NX3;H1;!$(N[#6]=[O,S]);!$(NS=O);!$(N=*);!a]([#6])[#6]",
    "Amin tertiär": "[NX3;H0;!$(NC=[O,S]);!$(NS=O);!$(N=*);!$([N+]);!a]([#6])([#6])[#6]",
    "Nitril": "[NX1]#[CX2]",
    "Nitro": "[$([NX3](=O)=O),$([NX3+](=O)[O-])]",
    "Alken (C=C)": "[CX3;!a]=[CX3;!a]",
    "Alkin (C≡C)": "[CX2]#[CX2]",
    "Benzolring": "c1ccccc1",
    "Heteroaromat": "[n,o,s;a]",
    "Ether aliphatisch": "[CX4][OX2][CX4]",
    "Aryl-Ether": "c[OX2][#6;!$(C=O)]",
    "Anhydrid": "[CX3](=O)[OX2][CX3](=O)",
    "Säurehalogenid": "[CX3](=O)[Cl,Br,F]",
    "Isocyanat/Isothiocyanat": "N=C=[O,S]",
    "Thiol (S-H)": "[SX2H]",
    "Sulfonyl (SO2)": "[SX4](=O)(=O)",
    "Sulfoxid": "[SX3](=O)",
    "Carbonat": "[OX2][CX3](=O)[OX2]",
    "Imin/Oxim (C=N)": "[CX3;!a]=[NX2;!a]",
    "C-F": "[CX4]F",
    "C-Cl": "[#6]Cl",
    "C-Br": "[#6]Br",
    "C-I": "[#6]I",
    "Ammoniumsalz (Amin·HX)": "[Cl,Br,I;D0]",
    "Epoxid": "C1OC1",
    "CH3": "[CH3]",
    "Aldehyd/Keton/Ester/Säure (C=O)": "[#6X3]=[OX1]",
    "O-H oder N-H": "[O,N;!H0]",
}
SALT_N = "[#7;!$([#7]C=[O,S]);!$([#7]S=O);!$([#7]=O);!$([#7+][O-])]"


def truth(smiles: str) -> dict[str, bool]:
    """Gruppe → laut Struktur vorhanden. ``ValueError`` bei unlesbarem SMILES."""
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    mol = Chem.MolFromSmiles(smiles.strip()) if smiles.strip() else None
    if mol is None:
        raise ValueError("SMILES nicht lesbar")
    y = {g: mol.HasSubstructMatch(Chem.MolFromSmarts(s)) for g, s in GROUPS.items()}
    # Salz nur, wenn neben dem Halogenid-Ion ein basisches N steht; dann ist das Amin protoniert
    salt = y["Ammoniumsalz (Amin·HX)"] = y["Ammoniumsalz (Amin·HX)"] and mol.HasSubstructMatch(Chem.MolFromSmarts(SALT_N))
    if salt:
        for g in ("Amin primär (NH2)", "Amin sekundär (NH)", "Amin tertiär"):
            y[g] = False
    return y


def load(store: Path) -> list[dict]:
    return json.loads(Path(store).read_text(encoding="utf-8")) if Path(store).exists() else []


def save(store: Path, entries: list[dict]) -> None:
    Path(store).parent.mkdir(parents=True, exist_ok=True)
    fileio.write_text(store, json.dumps(entries, ensure_ascii=False))


def entry(path: Path, smiles: str) -> dict:
    """Spektrum mit den Grundeinstellungen und ohne Summenformel auswerten."""
    truth(smiles)
    res = analyze(str(path))
    return {"name": Path(path).stem, "path": str(path), "smiles": smiles.strip(), "stand": STAND,
            "groups": [[g["group"], g["p"], g["status"]] for g in res["groups"]]}


def add(entries: list[dict], new: dict) -> list[dict]:
    """Dieselbe Datei ersetzt ihren Eintrag."""
    return [e for e in entries if e["path"] != new["path"]] + [new]


def folder_pairs(folder: Path) -> list[tuple[Path, Path]]:
    """JCAMP-Dateien mit Molfile gleichen Namens, auch in Unterordnern."""
    return [(p, m) for p in sorted(Path(folder).rglob("*")) if p.suffix.lower() in SPECTRA
            and (m := p.with_suffix(".mol")).is_file()]


def smiles_of_molfile(path: Path) -> str:
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    # als Text lesen: RDKit öffnet unter Windows keine Pfade mit Umlauten
    mol = Chem.MolFromMolBlock(Path(path).read_text(encoding="utf-8", errors="replace"))
    if mol is None:
        raise ValueError("Molfile nicht lesbar")
    return Chem.MolToSmiles(mol)


def refresh(entries: list[dict]) -> tuple[list[dict], int]:
    """Veraltete Einträge neu rechnen; Zahl derer, deren Datei fehlt oder nicht mehr lesbar ist (zählen nicht mit)."""
    out, missing = [], 0
    for e in entries:
        if e["stand"] != STAND:
            try:
                e = entry(Path(e["path"]), e["smiles"])
            except (OSError, ValueError, SystemExit):
                missing += 1
        out.append(e)
    return out, missing


def stats(entries: list[dict]) -> list[dict]:
    """Je Gruppe auf den gültigen Einträgen: n (laut Struktur vorhanden), richtig/falsch gemeldet, übersehen
    („nein“), nicht entscheidbar; Präzision = richtig/gemeldet, Trefferquote = richtig/n (``None``: ohne Nenner)."""
    count: dict[str, dict] = {}
    for e in entries:
        if e["stand"] != STAND:
            continue
        y = truth(e["smiles"])
        for name, _p, s in e["groups"]:
            c = count.setdefault(name, {"group": name, "n": 0, "tp": 0, "fp": 0, "fn": 0, "open": 0})
            c["n"] += y[name]
            if s == status.OPEN:
                c["open"] += 1
            elif s == status.YES:
                c["tp" if y[name] else "fp"] += 1
            elif y[name]:
                c["fn"] += 1
    rows = [c for c in count.values() if c["n"] or c["fp"]]
    for c in rows:
        c["precision"] = c["tp"] / (c["tp"] + c["fp"]) if c["tp"] + c["fp"] else None
        c["recall"] = c["tp"] / c["n"] if c["n"] else None
    return sorted(rows, key=lambda c: (-c["n"], c["group"]))
