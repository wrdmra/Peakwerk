# Aufgabe für DeepSeek: Karplus-Beziehung (³J aus Diederwinkel) (`peakwerk/nmr/karplus.py`)

Du arbeitest direkt im Projektordner `D:\claude\aprogram` (Git-Repository, Python 3.14 in `.venv`). Gerüst und Tests stehen unten und liegen schon als Dateien dort.

## Kontext
Peakwerk ist ein Python-Desktopprogramm (PySide6) zur Auswertung von NMR, IR, MS, UV/Vis und Kristallstrukturen. Aus der vicinalen ¹H-¹H-Kopplung lassen sich Diederwinkel abschätzen.
Gesucht ist ein kleines reines Rechenmodul ohne Oberfläche.

## Was du tun sollst
Ändere die Datei `peakwerk/nmr/karplus.py`: das unten stehende Gerüst, aber mit echten Funktionsrümpfen statt
`raise NotImplementedError`. Es sind 3 Funktionen. Die Tests unten sind die Vorgabe; alle 5 müssen bestehen.

## Regeln
- Nur die Standardbibliothek(`math`), keine weiteren Importe, kein numpy.
- Signaturen, Namen, Konstanten, Datenklassen und Docstrings **unverändert** lassen; nur die Rümpfe ersetzen.
- Ungültige Eingaben lösen `ValueError` aus (genau die Fälle, die der Docstring nennt), mit kurzer deutscher Meldung.
- Kommentare auf Deutsch, kurz. Keine zusätzlichen Funktionen, Klassen, Dateien oder Beispiele.
- Ändere **nur** `peakwerk/nmr/karplus.py`. Die Tests nicht ändern, keine neuen Dateien anlegen, **nicht committen und nicht pushen**.
- Speichere die Datei selbst und führe danach die Tests aus (siehe „Prüfen“). Sind sie nicht alle grün, behebe es, bis sie es sind.

## Gerüst (`peakwerk/nmr/karplus.py`)
```python
"""Karplus-Beziehung: vicinale ¹H-¹H-Kopplung ³J aus dem Diederwinkel und umgekehrt."""

from __future__ import annotations

import math

# Standardwerte (Hz) für H–C–C–H: ³J = A·cos²φ + B·cosφ + C
A, B, C = 7.76, -1.10, 1.40


def karplus(phi_deg: float, a: float = A, b: float = B, c: float = C) -> float:
    """³J in Hz für den Diederwinkel φ in Grad: a·cos²φ + b·cosφ + c. Jeder Winkel ist erlaubt (Periode 360°)."""
    raise NotImplementedError


def dihedral_from_j(j: float, a: float = A, b: float = B, c: float = C) -> list[float]:
    """Diederwinkel φ im Bereich 0° bis 180° (Grad), die zu ³J = j passen: mit x = cos φ die Gleichung a·x² + b·x + (c − j) = 0
    lösen, nur Lösungen mit −1 ≤ x ≤ 1 (kleine Rundung bis 1e-9 darüber oder darunter auf ±1 setzen), φ = arccos(x).
    Ergebnis aufsteigend sortiert, doppelte Winkel (Differenz < 1e-6°) nur einmal. Gibt es keine Lösung: leere Liste.
    ``a`` = 0 oder Diskriminante < 0: leere Liste (a = 0 ist hier kein Sonderfall, einfach leere Liste)."""
    raise NotImplementedError


def j_range(a: float = A, b: float = B, c: float = C) -> tuple[float, float]:
    """(kleinster, größter) Wert von ³J über alle Winkel (nur für a > 0): Minimum an x = −b/(2a), falls |x| ≤ 1,
    sonst am Rand; Maximum am Rand x = ±1 (bzw. am größeren der beiden Randwerte). a ≤ 0: ``ValueError``."""
    raise NotImplementedError
```

## Tests (`tests/test_nmr_karplus.py`), nicht ändern
```python
"""Karplus: Vorgabe für ``peakwerk.nmr.karplus`` (Tests zuerst)."""
import pytest

from peakwerk.nmr import karplus as k


def test_karplus_werte():
    assert k.karplus(0) == pytest.approx(8.06)
    assert k.karplus(180) == pytest.approx(10.26)
    assert k.karplus(90) == pytest.approx(1.40)
    assert k.karplus(60) == pytest.approx(2.79)
    assert k.karplus(-60) == pytest.approx(k.karplus(60)) and k.karplus(420) == pytest.approx(k.karplus(60))
    assert k.karplus(0, a=10.0, b=0.0, c=0.0) == pytest.approx(10.0)


def test_dihedral_zwei_loesungen():
    w = k.dihedral_from_j(2.79)
    assert len(w) == 2 and w == sorted(w)
    assert w[0] == pytest.approx(60.0, abs=1e-4) and w[1] == pytest.approx(110.99, abs=0.01)
    assert all(k.karplus(x) == pytest.approx(2.79) for x in w)


def test_dihedral_rand_und_eine_loesung():
    assert k.dihedral_from_j(10.26) == pytest.approx([180.0], abs=1e-3)  # x = −1; die andere Wurzel liegt über 1
    assert k.dihedral_from_j(8.06) == pytest.approx([0.0, 149.12], abs=0.01)  # x = 1 und x ≈ −0,858
    w = k.dihedral_from_j(1.40)
    assert w == pytest.approx([81.84, 90.0], abs=0.02)


def test_dihedral_keine_loesung():
    assert k.dihedral_from_j(1.0) == []  # unter dem Minimum
    assert k.dihedral_from_j(12.0) == []  # über dem Maximum
    assert k.dihedral_from_j(3.0, a=0.0) == []


def test_j_bereich():
    lo, hi = k.j_range()
    assert lo == pytest.approx(1.40 - 1.10**2 / (4 * 7.76))
    assert hi == pytest.approx(10.26)
    with pytest.raises(ValueError):
        k.j_range(a=0.0)
    with pytest.raises(ValueError):
        k.j_range(a=-1.0)
    assert k.j_range(a=1.0, b=4.0, c=0.0) == pytest.approx((-3.0, 5.0))  # Minimum x = −2 liegt außerhalb → Rand x = −1
```

## Prüfen
```powershell
D:\claude\aprogram\.venv\Scripts\python -m pytest tests/test_nmr_karplus.py -q
```
Alle Tests müssen grün sein. Antworte danach kurz: welche Datei geändert wurde und das Testergebnis. Mehr nicht.
