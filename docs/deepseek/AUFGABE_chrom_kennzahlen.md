# Aufgabe für DeepSeek: Chromatographie-Kennzahlen (`peakwerk/chrom/metrics.py`)

Du arbeitest direkt im Projektordner `D:\claude\aprogram` (Git-Repository, Python 3.14 in `.venv`). Gerüst und Tests stehen unten und liegen schon als Dateien dort.

## Kontext
Peakwerk ist ein Python-Desktopprogramm (PySide6) zur Auswertung von NMR, IR, MS, UV/Vis, Chromatographie, CV, PXRD und Kristallstrukturen. Für HPLC/GC-Läufe sollen Retentionsfaktor, Auflösung, Bodenzahl und Peaksymmetrie berechnet werden.
Gesucht ist ein kleines reines Rechenmodul ohne Oberfläche.

## Was du tun sollst
Ändere die Datei `peakwerk/chrom/metrics.py`: das unten stehende Gerüst, aber mit echten Funktionsrümpfen statt `raise NotImplementedError`.
Es sind 9 Funktionen. Die Tests unten sind die Vorgabe; alle 24 müssen bestehen.

## Regeln
- Nur die Standardbibliothek, keine weiteren Importe, kein numpy.
- Signaturen, Namen, Konstanten und Docstrings **unverändert** lassen; nur die Rümpfe ersetzen.
- Ungültige Eingaben lösen `ValueError` aus (genau die Fälle, die der Docstring nennt), mit kurzer deutscher Meldung.
- Kommentare auf Deutsch, kurz. Keine zusätzlichen Funktionen, Klassen, Dateien oder Beispiele.
- Ändere **nur** `peakwerk/chrom/metrics.py`. Die Tests nicht ändern, keine neuen Dateien anlegen, **nicht committen und nicht pushen**.
- Speichere die Datei selbst und führe danach die Tests aus (siehe „Prüfen“). Sind sie nicht alle grün, behebe es, bis sie es sind.

## Gerüst (`peakwerk/chrom/metrics.py`)
```python
"""Kennzahlen der Chromatographie (HPLC/GC): Retention, Auflösung, Bodenzahl, Peaksymmetrie."""

from __future__ import annotations


def capacity_factor(t_r: float, t_0: float) -> float:
    """Retentionsfaktor k = (t_r − t_0)/t_0. t_0 ≤ 0 oder t_r < t_0: ``ValueError``."""
    raise NotImplementedError


def selectivity(t_1: float, t_2: float, t_0: float) -> float:
    """Trennfaktor α = k₂/k₁ = (t_2 − t_0)/(t_1 − t_0) mit t_0 < t_1 ≤ t_2; sonst ``ValueError``."""
    raise NotImplementedError


def resolution(t_1: float, t_2: float, w_1: float, w_2: float) -> float:
    """Auflösung Rs = 2·|t_2 − t_1|/(w_1 + w_2) mit den Basisbreiten w (Tangentenmethode). w_1 oder w_2 ≤ 0,
    oder eine Retentionszeit < 0: ``ValueError``."""
    raise NotImplementedError


def resolution_half_height(t_1: float, t_2: float, wh_1: float, wh_2: float) -> float:
    """Auflösung aus den Halbwertsbreiten: Rs = 1,18·|t_2 − t_1|/(wh_1 + wh_2). Breiten ≤ 0 oder Zeit < 0: ``ValueError``."""
    raise NotImplementedError


def plates_half_height(t_r: float, wh: float) -> float:
    """Bodenzahl N = 5,54·(t_r/wh)² aus der Halbwertsbreite. t_r ≤ 0 oder wh ≤ 0: ``ValueError``."""
    raise NotImplementedError


def plates_tangent(t_r: float, w: float) -> float:
    """Bodenzahl N = 16·(t_r/w)² aus der Basisbreite (Tangenten). t_r ≤ 0 oder w ≤ 0: ``ValueError``."""
    raise NotImplementedError


def tailing_factor(a: float, b: float) -> float:
    """USP-Tailingfaktor T = (a + b)/(2·a); a und b sind vordere und hintere Peakbreite bei 5 % der Höhe. a ≤ 0 oder b ≤ 0:
    ``ValueError``."""
    raise NotImplementedError


def asymmetry_factor(a: float, b: float) -> float:
    """Asymmetriefaktor As = b/a bei 10 % der Höhe (a vorn, b hinten). a ≤ 0 oder b ≤ 0: ``ValueError``."""
    raise NotImplementedError


def plate_height(column_length_mm: float, plates: float) -> float:
    """Bodenhöhe H = L/N in mm. L ≤ 0 oder N ≤ 0: ``ValueError``."""
    raise NotImplementedError
```

## Tests (`tests/test_chrom_metrics.py`), nicht ändern
```python
"""Chromatographie-Kennzahlen: Vorgabe für ``peakwerk.chrom.metrics`` (Tests zuerst)."""
import pytest

from peakwerk.chrom import metrics as m


def test_retention():
    assert m.capacity_factor(5.0, 1.0) == pytest.approx(4.0)
    assert m.capacity_factor(1.0, 1.0) == pytest.approx(0.0)
    assert m.selectivity(5.0, 6.0, 1.0) == pytest.approx(1.25)
    assert m.selectivity(5.0, 5.0, 1.0) == pytest.approx(1.0)


def test_aufloesung():
    assert m.resolution(5.0, 6.0, 0.5, 0.5) == pytest.approx(2.0)
    assert m.resolution(6.0, 5.0, 0.5, 0.5) == pytest.approx(2.0)  # Betrag
    assert m.resolution_half_height(5.0, 6.0, 0.25, 0.25) == pytest.approx(1.18 * 1.0 / 0.5)


def test_bodenzahl():
    assert m.plates_half_height(10.0, 0.5) == pytest.approx(5.54 * 400)
    assert m.plates_tangent(10.0, 0.5) == pytest.approx(16 * 400)
    assert m.plate_height(150.0, 10000.0) == pytest.approx(0.015)


def test_symmetrie():
    assert m.tailing_factor(0.1, 0.1) == pytest.approx(1.0)
    assert m.tailing_factor(0.1, 0.3) == pytest.approx(2.0)
    assert m.asymmetry_factor(0.1, 0.15) == pytest.approx(1.5)


@pytest.mark.parametrize("call", [
    lambda: m.capacity_factor(1.0, 0.0), lambda: m.capacity_factor(0.5, 1.0),
    lambda: m.selectivity(1.0, 2.0, 1.0), lambda: m.selectivity(6.0, 5.0, 1.0), lambda: m.selectivity(5.0, 6.0, 0.0),
    lambda: m.resolution(5, 6, 0.0, 0.5), lambda: m.resolution(5, 6, 0.5, -1), lambda: m.resolution(-1, 6, 0.5, 0.5),
    lambda: m.resolution_half_height(5, 6, 0.0, 0.5), lambda: m.resolution_half_height(5, -6, 0.5, 0.5),
    lambda: m.plates_half_height(0, 0.5), lambda: m.plates_half_height(10, 0), lambda: m.plates_tangent(10, -1),
    lambda: m.plates_tangent(-1, 1), lambda: m.tailing_factor(0, 0.1), lambda: m.tailing_factor(0.1, 0),
    lambda: m.asymmetry_factor(0, 1), lambda: m.asymmetry_factor(1, -1), lambda: m.plate_height(0, 100), lambda: m.plate_height(100, 0),
])
def test_ungueltige_eingaben(call):
    with pytest.raises(ValueError):
        call()
```

## Prüfen
```powershell
D:\claude\aprogram\.venv\Scripts\python -m pytest tests/test_chrom_metrics.py -q
```
Alle 24 Tests müssen grün sein. Antworte danach kurz: welche Datei geändert wurde und das Testergebnis. Mehr nicht.
