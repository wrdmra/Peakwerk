# Aufgabe für DeepSeek: Elementarzelle, d(hkl) und 2θ (`peakwerk/xrd/lattice.py`)

Du arbeitest direkt im Projektordner `D:\claude\aprogram` (Git-Repository, Python 3.14 in `.venv`). Gerüst und Tests stehen unten und liegen schon als Dateien dort.

## Kontext
Peakwerk ist ein Python-Desktopprogramm (PySide6) zur Auswertung von NMR, IR, MS, UV/Vis, Chromatographie, CV, PXRD und Kristallstrukturen. Für Pulverdiffraktogramme sollen Reflexlagen aus einer Zelle berechnet werden.
Gesucht ist ein kleines reines Rechenmodul ohne Oberfläche.

## Was du tun sollst
Ändere die Datei `peakwerk/xrd/lattice.py`: das unten stehende Gerüst, aber mit echten Funktionsrümpfen statt `raise NotImplementedError`.
Es sind 3 Funktionen. Die Tests unten sind die Vorgabe; alle 13 müssen bestehen.

## Regeln
- Nur die Standardbibliothek(`math`), keine weiteren Importe, kein numpy.
- Signaturen, Namen, Konstanten und Docstrings **unverändert** lassen; nur die Rümpfe ersetzen.
- Ungültige Eingaben lösen `ValueError` aus (genau die Fälle, die der Docstring nennt), mit kurzer deutscher Meldung.
- Kommentare auf Deutsch, kurz. Keine zusätzlichen Funktionen, Klassen, Dateien oder Beispiele.
- Ändere **nur** `peakwerk/xrd/lattice.py`. Die Tests nicht ändern, keine neuen Dateien anlegen, **nicht committen und nicht pushen**.
- Speichere die Datei selbst und führe danach die Tests aus (siehe „Prüfen“). Sind sie nicht alle grün, behebe es, bis sie es sind.

## Gerüst (`peakwerk/xrd/lattice.py`)
```python
"""Elementarzelle: Volumen, Netzebenenabstand d(hkl) und Beugungswinkel 2θ für beliebige Zellen (triklin eingeschlossen)."""

from __future__ import annotations

import math


def cell_volume(a: float, b: float, c: float, alpha: float = 90.0, beta: float = 90.0, gamma: float = 90.0) -> float:
    """Zellvolumen in Å³ (Längen in Å, Winkel in Grad): V = a·b·c·√(1 − cos²α − cos²β − cos²γ + 2·cosα·cosβ·cosγ).
    Eine Länge ≤ 0 oder ein Wurzelargument ≤ 0 (unmögliche Zelle): ``ValueError``."""
    raise NotImplementedError


def d_spacing(h: int, k: int, l: int, a: float, b: float, c: float,
              alpha: float = 90.0, beta: float = 90.0, gamma: float = 90.0) -> float:
    """Netzebenenabstand d in Å aus 1/d² = (h k l)·G⁻¹·(h k l)ᵀ mit dem Metriktensor
    G = [[a², ab·cosγ, ac·cosβ], [ab·cosγ, b², bc·cosα], [ac·cosβ, bc·cosα, c²]]. Gilt für jedes Kristallsystem.
    (h, k, l) = (0, 0, 0) oder eine unmögliche Zelle: ``ValueError``. Die 3×3-Inverse selbst berechnen (Kofaktoren), ohne numpy."""
    raise NotImplementedError


def two_theta(h: int, k: int, l: int, a: float, b: float, c: float, wavelength: float,
              alpha: float = 90.0, beta: float = 90.0, gamma: float = 90.0) -> float | None:
    """2θ in Grad aus der Bragg-Gleichung λ = 2·d·sinθ (λ in Å). Ist λ/(2d) > 1, ist die Reflexion nicht erreichbar:
    Rückgabe ``None``. Wellenlänge ≤ 0: ``ValueError``."""
    raise NotImplementedError
```

## Tests (`tests/test_xrd_lattice.py`), nicht ändern
```python
"""Gitter: Vorgabe für ``peakwerk.xrd.lattice`` (Tests zuerst)."""
import math

import pytest

from peakwerk.xrd import lattice as lt


def test_volumen():
    assert lt.cell_volume(5.0, 6.0, 7.0) == pytest.approx(210.0)
    assert lt.cell_volume(4.9134, 4.9134, 5.4052, 90, 90, 120) == pytest.approx(4.9134**2 * 5.4052 * math.sqrt(3) / 2)
    assert lt.cell_volume(10, 8, 6, 90, 100, 90) == pytest.approx(480 * math.sin(math.radians(100)))


def test_d_kubisch():
    assert lt.d_spacing(2, 0, 0, 5.6402, 5.6402, 5.6402) == pytest.approx(2.8201)
    assert lt.d_spacing(1, 1, 1, 5.6402, 5.6402, 5.6402) == pytest.approx(5.6402 / math.sqrt(3))
    assert lt.d_spacing(-1, 1, 0, 4.0, 4.0, 4.0) == pytest.approx(4.0 / math.sqrt(2))


def test_d_hexagonal():
    a, c = 4.9134, 5.4052
    assert lt.d_spacing(1, 0, 0, a, a, c, 90, 90, 120) == pytest.approx(a * math.sqrt(3) / 2)
    assert lt.d_spacing(0, 0, 1, a, a, c, 90, 90, 120) == pytest.approx(c)
    soll = 1 / math.sqrt(4 / 3 * (1 + 1 + 1) / a**2 + 1 / c**2)  # (111): 4/3·(h²+hk+k²)/a² + l²/c²
    assert lt.d_spacing(1, 1, 1, a, a, c, 90, 90, 120) == pytest.approx(soll)


def test_d_monoklin_und_triklin():
    a, b, c, beta = 10.0, 8.0, 6.0, math.radians(100)
    h, k, l = 1, 1, 1
    s2 = math.sin(beta) ** 2
    inv = h * h / (a * a * s2) + k * k / (b * b) + l * l / (c * c * s2) - 2 * h * l * math.cos(beta) / (a * c * s2)
    assert lt.d_spacing(h, k, l, a, b, c, 90, 100, 90) == pytest.approx(1 / math.sqrt(inv))
    # triklin mit Symmetrie: Vertauschen von a und b samt Winkeln ändert d(hkl)↔d(khl) nicht
    d1 = lt.d_spacing(1, 2, 3, 7.0, 8.0, 9.0, 80, 85, 95)
    d2 = lt.d_spacing(2, 1, 3, 8.0, 7.0, 9.0, 85, 80, 95)
    assert d1 == pytest.approx(d2)


def test_zwei_theta():
    assert lt.two_theta(2, 0, 0, 5.6402, 5.6402, 5.6402, 1.5406) == pytest.approx(31.71, abs=0.01)  # NaCl (200), Cu Kα
    assert lt.two_theta(1, 1, 1, 5.6402, 5.6402, 5.6402, 1.5406) == pytest.approx(27.37, abs=0.01)
    assert lt.two_theta(10, 0, 0, 5.0, 5.0, 5.0, 1.5406) is None  # λ/(2d) > 1


@pytest.mark.parametrize("call", [
    lambda: lt.cell_volume(0, 5, 5), lambda: lt.cell_volume(5, -5, 5), lambda: lt.cell_volume(5, 5, 5, 0, 0, 180),
    lambda: lt.cell_volume(5, 5, 5, 150, 150, 150),
    lambda: lt.d_spacing(0, 0, 0, 5, 5, 5), lambda: lt.d_spacing(1, 0, 0, 5, 5, 5, 0, 0, 180),
    lambda: lt.two_theta(1, 0, 0, 5, 5, 5, 0.0), lambda: lt.two_theta(0, 0, 0, 5, 5, 5, 1.54),
])
def test_ungueltige_eingaben(call):
    with pytest.raises(ValueError):
        call()
```

## Prüfen
```powershell
D:\claude\aprogram\.venv\Scripts\python -m pytest tests/test_xrd_lattice.py -q
```
Alle 13 Tests müssen grün sein. Antworte danach kurz: welche Datei geändert wurde und das Testergebnis. Mehr nicht.
