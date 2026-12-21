"""Erwartete HSQC-, HMBC- (2J/3J) und COSY-Kreuzpeaks aus der Struktur (ohne Oberfläche): δ aus ``spectra.predict_1h`` /
``predict_13c``, Konnektivität aus dem Graphen über ``candidates.expected_cross``. Chemisch äquivalente Atome bilden ein
Signal (Äquivalenzklassen von ``chem``), H an O/N/S bleiben außen vor.

shortcut: keine geminale COSY (diastereotope CH2), keine 4J/W-Kopplungen, bei Bedarf nachrüsten."""
from __future__ import annotations

from .. import chem
from ..candidates import expected_cross
from ..nmr import hose
from . import spectra

SD_DEFAULT = {"1H": 0.3, "13C": 5.0}  # ppm, ohne Tabellenwert (wie die Zuordnungstoleranz der Vorhersage)
SD_MIN = {"1H": 0.05, "13C": 1.0}  # ppm, damit die Marke sichtbar bleibt


def sd_1h(mol: chem.Mol, atoms) -> float | None:
    """Streuung der ¹H-Schalentabelle für die C-Atome eines Signals (größter Wert)."""
    values = [p["sd"] for p in hose.predict_h(mol) if p["atom"] in atoms and p.get("sd") is not None]
    return max(values, default=None)


def cross_peaks(m) -> list[dict]:
    """Je Kreuzpeak ``{"type", "f2", "f1", "sd2", "sd1", "text"}``; COSY in beiden Richtungen. ``sd``: Streuung (ppm)."""
    mol = chem.parse_smiles(m.smiles)
    carbon = lambda s: all(mol.atoms[i].el == "C" for i in s.atoms)  # noqa: E731
    h = [s for s in spectra.predict_1h(m) if carbon(s)]
    c = spectra.predict_13c(m)
    clamp = lambda sd, nuc: SD_DEFAULT[nuc] if sd is None else max(sd, SD_MIN[nuc])  # noqa: E731
    # Streuung je Verschiebungswert; bei zufällig gleichem δ die größere
    sds = {"1H": {}, "13C": {}}
    for nuc, signals in (("1H", h), ("13C", c)):
        for s in signals:
            sd = clamp(sd_1h(mol, s.atoms) if nuc == "1H" else s.sd, nuc)
            sds[nuc][s.delta] = max(sd, sds[nuc].get(s.delta, 0))
    out = []
    for kind, x, y, text in expected_cross(mol, [(s.delta, s.atoms) for s in h], [(s.delta, s.atoms) for s in c]):
        n1 = "1H" if kind == "COSY" else "13C"
        out.append({"type": kind, "f2": x, "f1": y, "sd2": sds["1H"][x], "sd1": sds[n1][y], "text": text})
        if kind == "COSY":
            out.append({"type": kind, "f2": y, "f1": x, "sd2": sds["1H"][y], "sd1": sds["1H"][x], "text": text})
    return out
