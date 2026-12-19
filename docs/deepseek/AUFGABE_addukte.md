# Aufgabe für DeepSeek: ESI-Addukte (m/z und neutrale Masse) (`peakwerk/ms/adducts.py`)

Du arbeitest direkt im Projektordner `D:\claude\aprogram` (Git-Repository, Python 3.14 in `.venv`). Gerüst und Tests stehen unten und liegen schon als Dateien dort.

## Kontext
Peakwerk ist ein Python-Desktopprogramm (PySide6) zur Auswertung von NMR, IR, MS, UV/Vis und Kristallstrukturen. In der ESI-Massenspektrometrie erscheint dieselbe Substanz als [M+H]⁺, [M+Na]⁺, [M−H]⁻ und weitere Addukte.
Gesucht ist ein kleines reines Rechenmodul ohne Oberfläche.

## Was du tun sollst
Ändere die Datei `peakwerk/ms/adducts.py`: das unten stehende Gerüst, aber mit echten Funktionsrümpfen statt
`raise NotImplementedError`. Es sind 3 Funktionen. Die Tests unten sind die Vorgabe; alle 13 müssen bestehen.

## Regeln
- Nur die Standardbibliothek, dazu `dataclasses` (im Gerüst schon importiert), keine weiteren Importe, kein numpy.
- Signaturen, Namen, Konstanten, Datenklassen und Docstrings **unverändert** lassen; nur die Rümpfe ersetzen.
- Ungültige Eingaben lösen `ValueError` aus (genau die Fälle, die der Docstring nennt), mit kurzer deutscher Meldung.
- Kommentare auf Deutsch, kurz. Keine zusätzlichen Funktionen, Klassen, Dateien oder Beispiele.
- Ändere **nur** `peakwerk/ms/adducts.py`. Die Tests nicht ändern, keine neuen Dateien anlegen, **nicht committen und nicht pushen**.
- Speichere die Datei selbst und führe danach die Tests aus (siehe „Prüfen“). Sind sie nicht alle grün, behebe es, bis sie es sind.

## Gerüst (`peakwerk/ms/adducts.py`)
```python
"""Addukt-Rechner für die ESI-Massenspektrometrie: m/z aus der neutralen Masse und umgekehrt."""

from __future__ import annotations

from dataclasses import dataclass

# Name → (Zahl der Moleküle n, Massenzuwachs in u, Ladung z mit Vorzeichen); m/z = (n·M + Zuwachs)/|z|
ADDUCTS: dict[str, tuple[int, float, int]] = {
    "[M+H]+": (1, 1.007276, 1),
    "[M+Na]+": (1, 22.989218, 1),
    "[M+K]+": (1, 38.963158, 1),
    "[M+NH4]+": (1, 18.033823, 1),
    "[M+H-H2O]+": (1, -17.003289, 1),
    "[2M+H]+": (2, 1.007276, 1),
    "[M+2H]2+": (1, 2.014552, 2),
    "[M-H]-": (1, -1.007276, -1),
    "[M+Cl]-": (1, 34.969402, -1),
    "[M+HCOO]-": (1, 44.998204, -1),
}


@dataclass
class Explanation:
    neutral: float  # neutrale Masse aus der Liste, u
    adduct: str
    ppm: float  # (gemessen − berechnet)/berechnet · 10⁶


def mz(neutral_mass: float, adduct: str) -> float:
    """m/z des Addukts. Neutrale Masse ≤ 0 oder unbekannter Adduktname: ``ValueError``."""
    raise NotImplementedError


def neutral_mass(mz_value: float, adduct: str) -> float:
    """Neutrale Masse aus dem gemessenen m/z: (m/z·|z| − Zuwachs)/n. m/z ≤ 0 oder unbekannter Adduktname: ``ValueError``."""
    raise NotImplementedError


def explain(mz_value: float, neutral_masses: list[float], tol_ppm: float = 5.0) -> list[Explanation]:
    """Alle (neutrale Masse, Addukt)-Paare, deren berechnetes m/z höchstens ``tol_ppm`` vom gemessenen abweicht.
    Sortiert nach dem Betrag der Abweichung, bei Gleichstand nach der Reihenfolge der Masse in der Liste und dann der
    Reihenfolge in ``ADDUCTS``. Neutrale Massen ≤ 0 in der Liste: ``ValueError``; m/z ≤ 0 oder tol_ppm < 0: ``ValueError``."""
    raise NotImplementedError
```

## Tests (`tests/test_ms_adducts.py`), nicht ändern
```python
"""Addukte: Vorgabe für ``peakwerk.ms.adducts`` (Tests zuerst)."""
import pytest

from peakwerk.ms import adducts as ad

M = 46.041865  # Ethanol, C2H6O


@pytest.mark.parametrize("name, soll", [
    ("[M+H]+", 47.049141), ("[M+Na]+", 69.031083), ("[M+K]+", 85.005023), ("[M+NH4]+", 64.075688),
    ("[M+H-H2O]+", 29.038576), ("[2M+H]+", 93.091006), ("[M+2H]2+", 24.028209), ("[M-H]-", 45.034589),
    ("[M+Cl]-", 81.011267), ("[M+HCOO]-", 91.040069),
])
def test_mz(name, soll):
    assert ad.mz(M, name) == pytest.approx(soll, abs=1e-6)


def test_umkehrung_fuer_alle_addukte():
    for name in ad.ADDUCTS:
        assert ad.neutral_mass(ad.mz(M, name), name) == pytest.approx(M, abs=1e-9)


def test_explain_findet_addukt_und_sortiert():
    r = ad.explain(47.0491, [100.0, M, 200.0])
    assert [(e.neutral, e.adduct) for e in r] == [(M, "[M+H]+")]
    assert abs(r[0].ppm) < 1 and r[0].ppm == pytest.approx((47.0491 - 47.049141) / 47.049141 * 1e6)
    # zwei Massen erklären denselben Peak: der kleinere Fehler zuerst
    m1, m2 = 300.000000, 300.000600
    r = ad.explain(ad.mz(m1, "[M+Na]+") + 0.0001, [m2, m1], tol_ppm=50)
    assert [e.neutral for e in r][:2] == [m1, m2] and abs(r[0].ppm) < abs(r[1].ppm)
    assert all(abs(e.ppm) <= 50 for e in r)
    assert ad.explain(47.0491, [M], tol_ppm=0.1) == []


def test_fehlerfaelle():
    with pytest.raises(ValueError):
        ad.mz(M, "[M+Xx]+")
    with pytest.raises(ValueError):
        ad.mz(0, "[M+H]+")
    with pytest.raises(ValueError):
        ad.neutral_mass(-1.0, "[M+H]+")
    with pytest.raises(ValueError):
        ad.neutral_mass(50.0, "unbekannt")
    with pytest.raises(ValueError):
        ad.explain(0.0, [M])
    with pytest.raises(ValueError):
        ad.explain(47.0, [M, -1.0])
    with pytest.raises(ValueError):
        ad.explain(47.0, [M], tol_ppm=-1)
```

## Prüfen
```powershell
D:\claude\aprogram\.venv\Scripts\python -m pytest tests/test_ms_adducts.py -q
```
Alle Tests müssen grün sein. Antworte danach kurz: welche Datei geändert wurde und das Testergebnis. Mehr nicht.
