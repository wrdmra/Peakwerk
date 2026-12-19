# Aufgabe für DeepSeek: Thermoanalyse-Kinetik (Kissinger, Ozawa, Kristallinität) (`peakwerk/thermal/kinetics.py`)

Du arbeitest direkt im Projektordner `D:\claude\aprogram` (Git-Repository, Python 3.14 in `.venv`). Gerüst und Tests stehen unten und liegen schon als Dateien dort.

## Kontext
Peakwerk ist ein Python-Desktopprogramm (PySide6) zur Auswertung von NMR, IR, MS, UV/Vis, Thermoanalyse, Chromatographie, CV, PXRD und Kristallstrukturen. Aus DSC/TGA-Messungen bei mehreren Heizraten soll die Aktivierungsenergie bestimmt werden, und aus der Schmelzenthalpie die Kristallinität.
Gesucht ist ein kleines reines Rechenmodul ohne Oberfläche.

## Was du tun sollst
Ändere die Datei `peakwerk/thermal/kinetics.py`: das unten stehende Gerüst, aber mit echten Funktionsrümpfen statt `raise NotImplementedError`.
Es sind 3 Funktionen. Die Tests unten sind die Vorgabe; alle 13 müssen bestehen.

## Regeln
- Nur die Standardbibliothek(`math` darf importiert werden), keine weiteren Importe außer den im Gerüst schon vorhandenen, kein numpy.
- Signaturen, Namen, Konstanten, Datenklassen und Docstrings **unverändert** lassen; nur die Rümpfe ersetzen. Kleine private Hilfsfunktionen in derselben Datei sind erlaubt.
- Ungültige Eingaben lösen `ValueError` aus (genau die Fälle, die der Docstring nennt), mit kurzer deutscher Meldung.
- Kommentare auf Deutsch, kurz. Keine zusätzlichen öffentlichen Funktionen, Klassen, Dateien oder Beispiele.
- Ändere **nur** `peakwerk/thermal/kinetics.py`. Die Tests nicht ändern, keine neuen Dateien anlegen, **nicht committen und nicht pushen**.
- Speichere die Datei selbst und führe danach die Tests aus (siehe „Prüfen“). Sind sie nicht alle grün, behebe es, bis sie es sind.

## Gerüst (`peakwerk/thermal/kinetics.py`)
```python
"""Thermoanalyse (DSC/TGA): Aktivierungsenergie aus Messungen bei mehreren Heizraten und Kristallinität."""

from __future__ import annotations

from dataclasses import dataclass

R = 8.314462618  # J/(mol·K)


@dataclass
class KineticFit:
    ea_kj: float  # Aktivierungsenergie, kJ/mol
    intercept: float  # Achsenabschnitt der Geraden
    r2: float


def kissinger(heating_rates, peak_temps_k) -> KineticFit:
    """Kissinger-Methode: Gerade ln(β/Tp²) gegen 1/Tp (β Heizrate in K/min, Tp Peaktemperatur in K, nur ``math``/Standardbibliothek).
    Steigung = −Ea/R, also Ea = −Steigung·R/1000 in kJ/mol. R² = 1 − SS_res/SS_tot (SS_tot = 0: 1.0).
    Weniger als 3 Punkte, ungleich lange Eingaben, β ≤ 0, Tp ≤ 0 oder alle Tp gleich: ``ValueError``."""
    raise NotImplementedError


def ozawa(heating_rates, peak_temps_k) -> KineticFit:
    """Ozawa-Methode (Flynn–Wall–Ozawa): Gerade ln β gegen 1/Tp; Steigung = −1,052·Ea/R, also Ea = −Steigung·R/(1,052·1000).
    Dieselben Fehlerfälle wie ``kissinger``."""
    raise NotImplementedError


def crystallinity(dh_melt: float, dh_100: float, dh_cold: float = 0.0, filler_fraction: float = 0.0) -> float:
    """Kristallinität in % aus DSC: (dh_melt − dh_cold)/(dh_100·(1 − filler_fraction))·100 (Enthalpien in J/g).
    dh_100 ≤ 0, filler_fraction nicht in [0, 1), dh_melt < 0, dh_cold < 0 oder dh_melt < dh_cold: ``ValueError``."""
    raise NotImplementedError
```

## Tests (`tests/test_thermal_kinetics.py`), nicht ändern
```python
"""Thermoanalyse-Kinetik: Vorgabe für ``peakwerk.thermal.kinetics`` (Tests zuerst)."""
import math

import pytest

from peakwerk.thermal import kinetics as k

R = k.R
TP = [430.0, 440.0, 450.0, 460.0, 470.0]


def test_kissinger_findet_ea():
    ea, a = 80e3, 1e10
    beta = [t * t * a * math.exp(-ea / (R * t)) for t in TP]  # ln(β/T²) = ln a − Ea/(R·T)
    f = k.kissinger(beta, TP)
    assert f.ea_kj == pytest.approx(80.0, rel=1e-9) and f.intercept == pytest.approx(math.log(a), rel=1e-9)
    assert f.r2 == pytest.approx(1.0)


def test_ozawa_findet_ea():
    ea = 120e3
    beta = [math.exp(25.0 - 1.052 * ea / (R * t)) for t in TP]
    f = k.ozawa(beta, TP)
    assert f.ea_kj == pytest.approx(120.0, rel=1e-9) and f.intercept == pytest.approx(25.0, rel=1e-9)
    assert f.r2 == pytest.approx(1.0)


def test_streuung_senkt_r2():
    beta = [t * t * 1e10 * math.exp(-80e3 / (R * t)) * (1 + e) for t, e in zip(TP, [0.05, -0.04, 0.03, -0.05, 0.02])]
    assert 0.9 < k.kissinger(beta, TP).r2 < 1.0


def test_kristallinitaet():
    assert k.crystallinity(100.0, 200.0) == pytest.approx(50.0)
    assert k.crystallinity(100.0, 200.0, dh_cold=20.0) == pytest.approx(40.0)
    assert k.crystallinity(80.0, 200.0, filler_fraction=0.2) == pytest.approx(50.0)
    assert k.crystallinity(0.0, 200.0) == 0.0


@pytest.mark.parametrize("fn", [k.kissinger, k.ozawa])
def test_fehler_der_geradenmethoden(fn):
    with pytest.raises(ValueError):
        fn([5, 10], [430, 440])
    with pytest.raises(ValueError):
        fn([5, 10, 15], [430, 440])
    with pytest.raises(ValueError):
        fn([5, 0, 15], [430, 440, 450])
    with pytest.raises(ValueError):
        fn([5, 10, 15], [430, -1, 450])
    with pytest.raises(ValueError):
        fn([5, 10, 15], [440, 440, 440])


@pytest.mark.parametrize("call", [
    lambda: k.crystallinity(10, 0), lambda: k.crystallinity(10, -5), lambda: k.crystallinity(10, 100, filler_fraction=1.0),
    lambda: k.crystallinity(10, 100, filler_fraction=-0.1), lambda: k.crystallinity(-1, 100), lambda: k.crystallinity(10, 100, dh_cold=-1),
    lambda: k.crystallinity(10, 100, dh_cold=20),
])
def test_fehler_kristallinitaet(call):
    with pytest.raises(ValueError):
        call()
```

## Prüfen
```powershell
D:\claude\aprogram\.venv\Scripts\python -m pytest tests/test_thermal_kinetics.py -q
```
Alle 13 Tests müssen grün sein. Antworte danach kurz: welche Datei geändert wurde und das Testergebnis. Mehr nicht.
