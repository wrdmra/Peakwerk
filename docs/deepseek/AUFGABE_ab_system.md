# Aufgabe für DeepSeek: AB-Spinsystem (`peakwerk/nmr/ab_system.py`)

Du arbeitest direkt im Projektordner `D:\claude\aprogram` (Git-Repository, Python 3.14 in `.venv`). Gerüst und Tests stehen unten und liegen schon als Dateien dort.

## Kontext
Peakwerk ist ein Python-Desktopprogramm (PySide6) zur Auswertung von NMR, IR, MS, UV/Vis, Thermoanalyse, Chromatographie, CV, PXRD und Kristallstrukturen. Zwei eng benachbarte, gekoppelte ¹H-Kerne zeigen ein AB-Quartett mit Dacheffekt; daraus lassen sich J und Δν berechnen.
Gesucht ist ein kleines reines Rechenmodul ohne Oberfläche.

## Was du tun sollst
Ändere die Datei `peakwerk/nmr/ab_system.py`: das unten stehende Gerüst, aber mit echten Funktionsrümpfen statt `raise NotImplementedError`.
Es sind 3 Funktionen. Die Tests unten sind die Vorgabe; alle 11 müssen bestehen.

## Regeln
- Nur die Standardbibliothek(`math`), keine weiteren Importe außer den im Gerüst schon vorhandenen, kein numpy.
- Signaturen, Namen, Konstanten, Datenklassen und Docstrings **unverändert** lassen; nur die Rümpfe ersetzen. Kleine private Hilfsfunktionen in derselben Datei sind erlaubt.
- Ungültige Eingaben lösen `ValueError` aus (genau die Fälle, die der Docstring nennt), mit kurzer deutscher Meldung.
- Kommentare auf Deutsch, kurz. Keine zusätzlichen öffentlichen Funktionen, Klassen, Dateien oder Beispiele.
- Ändere **nur** `peakwerk/nmr/ab_system.py`. Die Tests nicht ändern, keine neuen Dateien anlegen, **nicht committen und nicht pushen**.
- Speichere die Datei selbst und führe danach die Tests aus (siehe „Prüfen“). Sind sie nicht alle grün, behebe es, bis sie es sind.

## Gerüst (`peakwerk/nmr/ab_system.py`)
```python
"""AB-Spinsystem (¹H, zwei gekoppelte Kerne ähnlicher Verschiebung): J und Δν aus vier Linien und umgekehrt."""

from __future__ import annotations

import math
from dataclasses import dataclass


@dataclass
class ABParameters:
    j: float  # Kopplungskonstante, Hz
    delta_nu: float  # Verschiebungsunterschied der beiden Kerne, Hz
    center: float  # Mitte des AB-Quartetts, Hz


def ab_parameters(f1: float, f2: float, f3: float, f4: float) -> ABParameters:
    """Aus den vier Linienlagen (Hz, beliebige Reihenfolge) eines AB-Quartetts: nach dem Sortieren absteigend f1 > f2 > f3 > f4
    ist J = ((f1 − f2) + (f3 − f4))/2, Δν = √((f1 − f4)·(f2 − f3)) und center = (f1 + f2 + f3 + f4)/4.
    Zwei gleiche Linien oder |(f1 − f2) − (f3 − f4)| > 0,1·J (kein AB-Quartett): ``ValueError``."""
    raise NotImplementedError


def ab_lines(center: float, j: float, delta_nu: float) -> list[tuple[float, float]]:
    """Die vier Linien (Lage in Hz, relative Intensität) eines AB-Systems, absteigend nach der Lage. Mit C = √(Δν² + J²)/2:
    Lagen center ± (C + J/2) (äußere Linien, Intensität 1 − J/(2C)) und center ± (C − J/2) (innere Linien, Intensität 1 + J/(2C)).
    J ≤ 0 oder Δν < 0: ``ValueError``. Bei Δν = 0 fallen die inneren Linien zusammen (zwei Einträge mit gleicher Lage) und die
    äußeren haben Intensität 0."""
    raise NotImplementedError


def is_first_order(delta_nu_hz: float, j_hz: float, ratio: float = 10.0) -> bool:
    """True, wenn |Δν|/|J| ≥ ratio (Spektrum erster Ordnung). J = 0: True. ratio ≤ 0: ``ValueError``."""
    raise NotImplementedError
```

## Tests (`tests/test_nmr_ab_system.py`), nicht ändern
```python
"""AB-System: Vorgabe für ``peakwerk.nmr.ab_system`` (Tests zuerst)."""
import math

import pytest

from peakwerk.nmr import ab_system as ab

C = math.sqrt(30.0**2 + 10.0**2) / 2  # 15,8114


def test_linien_eines_ab_systems():
    lines = ab.ab_lines(1000.0, 10.0, 30.0)
    assert [x for x, _ in lines] == pytest.approx([1000 + C + 5, 1000 + C - 5, 1000 - C + 5, 1000 - C - 5])
    ints = [i for _, i in lines]
    assert ints == pytest.approx([1 - 10 / (2 * C), 1 + 10 / (2 * C), 1 + 10 / (2 * C), 1 - 10 / (2 * C)])
    assert sum(ints) == pytest.approx(4.0)


def test_parameter_und_umkehrung():
    freqs = [x for x, _ in ab.ab_lines(1000.0, 10.0, 30.0)]
    p = ab.ab_parameters(*freqs)
    assert p.j == pytest.approx(10.0) and p.delta_nu == pytest.approx(30.0) and p.center == pytest.approx(1000.0)
    q = ab.ab_parameters(freqs[2], freqs[0], freqs[3], freqs[1])  # beliebige Reihenfolge
    assert (q.j, q.delta_nu, q.center) == pytest.approx((p.j, p.delta_nu, p.center))


def test_grenzfall_ohne_verschiebungsunterschied():
    lines = ab.ab_lines(500.0, 8.0, 0.0)
    assert [x for x, _ in lines] == pytest.approx([508.0, 500.0, 500.0, 492.0])
    assert [i for _, i in lines] == pytest.approx([0.0, 2.0, 2.0, 0.0])


def test_erste_ordnung():
    assert ab.is_first_order(100.0, 7.0) is True
    assert ab.is_first_order(50.0, 7.0) is False
    assert ab.is_first_order(70.0, 7.0) is True  # Grenze: Verhältnis genau 10
    assert ab.is_first_order(-100.0, 7.0) is True  # Betrag
    assert ab.is_first_order(0.0, 0.0) is True


@pytest.mark.parametrize("call", [
    lambda: ab.ab_parameters(10, 10, 5, 0), lambda: ab.ab_parameters(10, 8, 6, 5),  # J-Abstände 2 und 1: > 10 %
    lambda: ab.ab_lines(0, 0, 10), lambda: ab.ab_lines(0, -3, 10), lambda: ab.ab_lines(0, 5, -1),
    lambda: ab.is_first_order(10, 1, ratio=0), lambda: ab.is_first_order(10, 1, ratio=-2),
])
def test_ungueltige_eingaben(call):
    with pytest.raises(ValueError):
        call()
```

## Prüfen
```powershell
D:\claude\aprogram\.venv\Scripts\python -m pytest tests/test_nmr_ab_system.py -q
```
Alle 11 Tests müssen grün sein. Antworte danach kurz: welche Datei geändert wurde und das Testergebnis. Mehr nicht.
