"""Messart und Phase eines IR-Spektrums; konkurrierende Deutungen breiter O–H/N–H-Banden (Roadmap 1.11.0).

Lage und Form von O–H, N–H und C=O hängen stark von der Phase ab: in der Gasphase ist O–H schmal (~3650 cm⁻¹),
in kondensierter Phase über Wasserstoffbrücken breit und tiefer. Referenzen werden deshalb nach Phase getrennt."""
import re
from pathlib import Path

from . import irlib

MODES = ["ATR", "KBr", "Flüssigfilm", "Lösung", "Gas"]
_KEYS = [("ATR", ("ATR", "ATTENUATED")), ("KBr", ("KBR", "PELLET", "DISC", "DISK")), ("Gas", ("GAS", "GASPHASE", "VAPOR", "VAPOUR")),
         ("Lösung", ("SOLUTION", "CCL4", "CS2", "CHCL3")), ("Flüssigfilm", ("LIQUID", "NEAT", "FILM", "CAPILLARY"))]


def mode(path: Path | None, atr: bool = False) -> str:
    """Messart aus dem JCAMP-Kopf (STATE, SAMPLING PROCEDURE, TITLE); ATR-Korrektur gewählt → ATR; sonst ''."""
    if atr:
        return "ATR"
    try:
        text = Path(path).read_text(encoding="utf-8", errors="replace")[:4000] if path else ""
    except OSError:
        return ""
    h = irlib._header(text) if "##" in text else {}
    words = " ".join(h.get(k, "") for k in ("SAMPLINGPROCEDURE", "STATE", "TITLE")).upper()
    # ganze Wörter: „ATR“ steckt sonst auch in „Natriumsulfat“
    return next((m for m, keys in _KEYS if any(re.search(rf"\b{k}S?\b", words) for k in keys)), "")


def phase(m: str) -> str:
    return "Gas" if m == "Gas" else "kondensiert" if m else ""


def comparable(a: str, b: str) -> bool | None:
    """Gleiche Phase? None, wenn eine Messart unbekannt ist."""
    return None if not (a and b) else phase(a) == phase(b)


def _band(peaks, lo, hi, broad=False):
    return [p for p in peaks if lo <= p["cm-1"] <= hi and (not broad or p["shape"] == "broad")]


def xh_readings(peaks: list[dict], m: str = "") -> list[dict]:
    """Breite Bande zwischen 2300 und 3650 cm⁻¹: alle passenden Deutungen mit Für und Wider,
    ohne eine davon auszuwählen. ``peaks`` wie aus ``irlib.analyze``."""
    broad = _band(peaks, 2300, 3650, broad=True)
    if not broad:
        return []
    co, c_o = _band(peaks, 1650, 1760), _band(peaks, 1000, 1260)
    bend, water = _band(peaks, 1550, 1650), _band(peaks, 1620, 1660)
    xh = _band(peaks, 3200, 3550)
    wide = max(p["fwhm"] for p in broad)
    out = []

    def add(name, lo, hi, support, against):
        if _band(broad, lo, hi):
            out.append({"reading": name, "range": f"{lo}–{hi} cm⁻¹",
                        "support": [s for ok, s in support if ok], "against": [s for ok, s in against if ok]})

    add("Carbonsäure (O–H, Dimer)", 2500, 3300,
        [(bool(_band(co, 1680, 1725)), "C=O bei 1680–1725 cm⁻¹"), (wide > 400, "sehr breite Bande")],
        [(not co, "keine C=O-Bande 1650–1760 cm⁻¹")])
    add("Alkohol/Phenol (O–H, Wasserstoffbrücken)", 3200, 3550,
        [(bool(c_o), "C–O bei 1000–1260 cm⁻¹")],
        [(not c_o, "keine C–O-Bande 1000–1260 cm⁻¹")])
    add("Amin/Amid (N–H)", 3250, 3500,
        [(bool(bend), "Deformationsbande 1550–1650 cm⁻¹"), (len(xh) >= 2, "zwei Banden (NH₂)")],
        [(wide > 250, "für N–H ungewöhnlich breit")])
    add("Wasser/Feuchte", 3300, 3500,
        [(bool(water), "Bande bei 1620–1660 cm⁻¹"), (m == "KBr", "KBr-Pressling nimmt Feuchte auf")],
        [(not water, "keine H–O–H-Deformation 1620–1660 cm⁻¹")])
    add("Ammoniumsalz (N–H⁺)", 2400, 3200,
        [(bool(_band(peaks, 1500, 1620)), "Deformationsbande 1500–1620 cm⁻¹")], [])
    return out


def phase_note(sample: str, reference: str) -> str:
    if comparable(sample, reference) is False:
        return (f"Probe {sample or 'unbekannt'} ({phase(sample)}), Referenz {reference} ({phase(reference)}): "
                "Lage und Breite von O–H, N–H und C=O sind nicht direkt vergleichbar.")
    if not (sample and reference):
        return "Messart von Probe oder Referenz unbekannt: Vergleich breiter O–H/N–H-Banden nicht geprüft."
    return ""
