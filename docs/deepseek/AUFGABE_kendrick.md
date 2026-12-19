# Aufgabe für DeepSeek: Kendrick-Massendefekt (`peakwerk/ms/kendrick.py`)

Du arbeitest direkt im Projektordner `D:\claude\aprogram` (Git-Repository, Python 3.14 in `.venv`). Gerüst und Tests stehen unten und liegen schon als Dateien dort.

## Kontext
Peakwerk ist ein Python-Desktopprogramm (PySide6) zur Auswertung von NMR, IR, MS, UV/Vis, Thermoanalyse, Chromatographie, CV, PXRD und Kristallstrukturen. Peaks einer homologen Reihe (z. B. CH₂-Wiederholung) haben denselben Kendrick-Massendefekt.
Gesucht ist ein kleines reines Rechenmodul ohne Oberfläche.

## Was du tun sollst
Ändere die Datei `peakwerk/ms/kendrick.py`: das unten stehende Gerüst, aber mit echten Funktionsrümpfen statt `raise NotImplementedError`.
Es sind 3 Funktionen. Die Tests unten sind die Vorgabe; alle 11 müssen bestehen.

## Regeln
- Nur die Standardbibliothek, keine weiteren Importe außer den im Gerüst schon vorhandenen, kein numpy.
- Signaturen, Namen, Konstanten, Datenklassen und Docstrings **unverändert** lassen; nur die Rümpfe ersetzen. Kleine private Hilfsfunktionen in derselben Datei sind erlaubt.
- Ungültige Eingaben lösen `ValueError` aus (genau die Fälle, die der Docstring nennt), mit kurzer deutscher Meldung.
- Kommentare auf Deutsch, kurz. Keine zusätzlichen öffentlichen Funktionen, Klassen, Dateien oder Beispiele.
- Ändere **nur** `peakwerk/ms/kendrick.py`. Die Tests nicht ändern, keine neuen Dateien anlegen, **nicht committen und nicht pushen**.
- Speichere die Datei selbst und führe danach die Tests aus (siehe „Prüfen“). Sind sie nicht alle grün, behebe es, bis sie es sind.

## Gerüst (`peakwerk/ms/kendrick.py`)
```python
"""Kendrick-Massendefekt: homologe Reihen (Wiederholeinheit, z. B. CH₂) in Massenspektren erkennen."""

from __future__ import annotations

CH2 = 14.01565  # exakte Masse von CH₂ in u


def kendrick_mass(mz: float, base: float = CH2, nominal: int = 14) -> float:
    """Kendrick-Masse = m/z·nominal/base. mz ≤ 0, base ≤ 0 oder nominal ≤ 0: ``ValueError``."""
    raise NotImplementedError


def kendrick_defect(mz: float, base: float = CH2, nominal: int = 14) -> float:
    """Kendrick-Massendefekt KMD = round(Kendrick-Masse) − Kendrick-Masse (``round`` wie Python, auf die nächste ganze Zahl).
    Dieselben Fehlerfälle wie ``kendrick_mass``."""
    raise NotImplementedError


def homologous_series(mz_values: list[float], base: float = CH2, nominal: int = 14, tol: float = 0.005,
                      min_size: int = 3) -> list[list[int]]:
    """Gruppiert Peaks (Indizes in ``mz_values``) mit gleichem Kendrick-Massendefekt: nach KMD sortieren und eine neue Gruppe
    beginnen, sobald der Abstand zum Vorgänger größer als ``tol`` ist (Kettengruppierung). Nur Gruppen mit mindestens ``min_size``
    Peaks bleiben. Innerhalb jeder Gruppe nach m/z aufsteigend sortieren; die Gruppen nach ihrem kleinsten m/z aufsteigend.
    # shortcut: KMD-Werte nahe 0 und 1 werden nicht zusammengelegt (kein Umbruch), bei Bedarf nachrüsten.
    Ungültige Werte (m/z ≤ 0, tol < 0, min_size < 2): ``ValueError``."""
    raise NotImplementedError
```

## Tests (`tests/test_ms_kendrick.py`), nicht ändern
```python
"""Kendrick-Defekt: Vorgabe für ``peakwerk.ms.kendrick`` (Tests zuerst)."""
import pytest

from peakwerk.ms import kendrick as kd


def test_kendrick_masse_und_defekt():
    assert kd.kendrick_mass(14.01565) == pytest.approx(14.0)
    assert kd.kendrick_mass(100.0) == pytest.approx(100.0 * 14 / 14.01565)
    assert kd.kendrick_defect(14.01565) == pytest.approx(0.0, abs=1e-9)
    km = 200.1234 * 14 / 14.01565
    assert kd.kendrick_defect(200.1234) == pytest.approx(round(km) - km)
    assert kd.kendrick_mass(100.0, base=2.01565, nominal=2) == pytest.approx(100.0 * 2 / 2.01565)


def test_reihe_hat_konstanten_defekt():
    reihe = [200.1234 + n * kd.CH2 for n in range(6)]
    d0 = kd.kendrick_defect(reihe[0])
    assert all(kd.kendrick_defect(m) == pytest.approx(d0, abs=1e-9) for m in reihe)


def test_zwei_reihen_und_ausreisser():
    a = [150.0800 + n * kd.CH2 for n in range(5)]  # KMD ≈ +0,088; Reihe b ≈ −0,028
    b = [333.4000 + n * kd.CH2 for n in range(4)]
    assert abs(kd.kendrick_defect(a[0]) - kd.kendrick_defect(b[0])) > 0.05
    mixed = [a[0], b[0], 411.9, a[1], b[1], a[2], 77.7, b[2], a[3], a[4], b[3]]
    groups = kd.homologous_series(mixed)
    assert groups == [[0, 3, 5, 8, 9], [1, 4, 7, 10]]  # Indizes; a vor b, je Gruppe nach m/z aufsteigend
    assert kd.homologous_series(mixed, min_size=5) == [[0, 3, 5, 8, 9]]
    assert kd.homologous_series([100.0, 300.5], min_size=2) == []


def test_sortierung_der_gruppe():
    reihe = [200.1234 + n * kd.CH2 for n in (3, 0, 2, 1)]
    assert kd.homologous_series(reihe) == [[1, 3, 2, 0]]


@pytest.mark.parametrize("call", [
    lambda: kd.kendrick_mass(0), lambda: kd.kendrick_mass(100, base=0), lambda: kd.kendrick_mass(100, nominal=0),
    lambda: kd.kendrick_defect(-1), lambda: kd.homologous_series([100, -2.0]), lambda: kd.homologous_series([100.0], tol=-1),
    lambda: kd.homologous_series([100.0], min_size=1),
])
def test_ungueltige_eingaben(call):
    with pytest.raises(ValueError):
        call()
```

## Prüfen
```powershell
D:\claude\aprogram\.venv\Scripts\python -m pytest tests/test_ms_kendrick.py -q
```
Alle 11 Tests müssen grün sein. Antworte danach kurz: welche Datei geändert wurde und das Testergebnis. Mehr nicht.
