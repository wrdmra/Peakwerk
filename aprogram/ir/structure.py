"""IR-Strukturabgleich: aus einem SMILES erwartete funktionelle Gruppen bestimmen und mit den im Spektrum
gefundenen Gruppen (``res["groups"]``) vergleichen."""
from __future__ import annotations

import os

from ..chem import parse_smiles

# Gruppen in der Reihenfolge der Tabelle
KEYS = ["C=O", "O–H", "N–H", "C≡N", "C≡C", "Aromat", "C–O", "NO2"]

# Modellgruppe (irlib) -> grobe Gruppen, die sie belegt
# shortcut: Zuordnung nach Namen der Modellgruppen von Hand, bei neuem Modell prüfen
_FOUND = {
    "Aldehyd/Keton/Ester/Säure (C=O)": ["C=O"], "Aldehyd": ["C=O"], "Keton": ["C=O"], "Amid": ["C=O", "N–H"],
    "Carbonsäure": ["C=O", "O–H", "C–O"], "Ester/Lacton": ["C=O", "C–O"], "Anhydrid": ["C=O", "C–O"],
    "Säurehalogenid": ["C=O"], "Carbonat": ["C=O", "C–O"], "Alkohol (O-H)": ["O–H", "C–O"],
    "Phenol (O-H)": ["O–H", "C–O"], "O-H oder N-H": ["X–H"], "Amin primär (NH2)": ["N–H"],
    "Amin sekundär (NH)": ["N–H"], "Ammoniumsalz (Amin·HX)": ["N–H"], "Nitril": ["C≡N"], "Alkin (C≡C)": ["C≡C"],
    "Benzolring": ["Aromat"], "Heteroaromat": ["Aromat"], "Ether aliphatisch": ["C–O"], "Aryl-Ether": ["C–O"],
    "Epoxid": ["C–O"], "Nitro": ["NO2"],
}


def expected(smiles: str) -> dict[str, str]:
    """Erwartete grobe Gruppen -> Beschreibung (z. B. ``"C=O": "Säure"``). ``ValueError`` bei unlesbarem SMILES."""
    mol = parse_smiles(smiles)
    at = mol.atoms
    out: dict[str, str] = {}
    for i, a in enumerate(at):
        nb = [(at[j], o) for j, o in a.nbrs]
        if a.arom:
            out["Aromat"] = "Aromat"
        if a.el == "C":
            if any(b.el == "O" and o == 2 for b, o in nb):
                oh = [b for b, o in nb if b.el == "O" and o == 1]
                out["C=O"] = ("Säure" if any(b.h for b in oh) else "Ester" if oh else "Amid"
                              if any(b.el == "N" for b, _ in nb) else "Aldehyd" if a.h else "Keton")
            if any(b.el == "N" and o == 3 for b, o in nb):
                out["C≡N"] = "Nitril"
            if any(b.el == "C" and o == 3 for b, o in nb):
                out["C≡C"] = "Alkin"
            if any(b.el == "O" and o == 1 for b, o in nb):
                out["C–O"] = "Alkohol/Ether/Ester"
        elif a.el == "O" and a.h:
            out["O–H"] = "Alkohol/Säure/Phenol"
        elif a.el == "N":
            if sum(b.el == "O" for b, _ in nb) >= 2:
                out["NO2"] = "Nitro"
            elif a.h:
                out["N–H"] = "Amin/Amid"
    return out


def compare(smiles: str, groups: list[dict], pmin: float = 0.5) -> list[dict]:
    """Je grobe Gruppe: ``{"group", "detail", "status"}`` mit Status ``erwartet + gefunden``,
    ``erwartet, aber fehlt`` oder ``unerwartet`` (gefunden, aber nicht im SMILES). Gruppen ohne Erwartung
    und ohne Fund fehlen in der Liste."""
    exp = expected(smiles)
    found = {k for g in groups if g["p"] >= pmin for k in _FOUND.get(g["group"], [])}
    xh = "X–H" in found  # unspezifische O–H/N–H-Bande: belegt eine erwartete O–H oder N–H, meldet aber nichts Unerwartetes
    rows = []
    for k in KEYS:
        if k in exp:
            rows.append({"group": k, "detail": exp[k], "status": "erwartet + gefunden" if k in found or (xh and k in ("O–H", "N–H")) else "erwartet, aber fehlt"})
        elif k in found:
            # C≡N und C≡C liegen beide bei 2100–2260 cm⁻¹: das Modell meldet bei Nitrilen oft auch ein Alkin
            # (echtes Benzonitril-Spektrum: Alkin p = 0,98); ist der Partner erwartet und gefunden, ist das kein Befund
            twin = _TWINS.get(k)
            if twin and twin in exp and twin in found:
                continue
            rows.append({"group": k, "detail": "", "status": "unerwartet"})
    return rows


_TWINS = {"C≡C": "C≡N", "C≡N": "C≡C"}


# Rust-Port aus rust/ir-rs (alle aufgezeichneten Fälle gleich, ADR-006); ohne Build gelten die Fassungen oben.
try:  # APROGRAM_PYTHON_ONLY=1: nur Python, z. B. zum Aufzeichnen des Originals für rust-anything
    import ir_rs as _rs
except ImportError:
    _rs = None
if _rs is not None and not os.environ.get("APROGRAM_PYTHON_ONLY"):
    expected = _rs.expected  # noqa: F811
    compare = _rs.compare  # noqa: F811
