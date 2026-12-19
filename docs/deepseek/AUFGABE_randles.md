# Aufgabe für DeepSeek: Randles–Ševčík (Cyclovoltammetrie) (`peakwerk/cv/randles.py`)

Du arbeitest direkt im Projektordner `D:\claude\aprogram` (Git-Repository, Python 3.14 in `.venv`). Gerüst und Tests stehen unten und liegen schon als Dateien dort.

## Kontext
Peakwerk ist ein Python-Desktopprogramm (PySide6) zur Auswertung von NMR, IR, MS, UV/Vis, Chromatographie, CV, PXRD und Kristallstrukturen. Aus der Abhängigkeit des Spitzenstroms von der Vorschubgeschwindigkeit soll der Diffusionskoeffizient bestimmt werden.
Gesucht ist ein kleines reines Rechenmodul ohne Oberfläche.

## Was du tun sollst
Ändere die Datei `peakwerk/cv/randles.py`: das unten stehende Gerüst, aber mit echten Funktionsrümpfen statt `raise NotImplementedError`.
Es sind 4 Funktionen. Die Tests unten sind die Vorgabe; alle 16 müssen bestehen.

## Regeln
- Nur die Standardbibliothek(`math`), keine weiteren Importe, kein numpy.
- Signaturen, Namen, Konstanten und Docstrings **unverändert** lassen; nur die Rümpfe ersetzen.
- Ungültige Eingaben lösen `ValueError` aus (genau die Fälle, die der Docstring nennt), mit kurzer deutscher Meldung.
- Kommentare auf Deutsch, kurz. Keine zusätzlichen Funktionen, Klassen, Dateien oder Beispiele.
- Ändere **nur** `peakwerk/cv/randles.py`. Die Tests nicht ändern, keine neuen Dateien anlegen, **nicht committen und nicht pushen**.
- Speichere die Datei selbst und führe danach die Tests aus (siehe „Prüfen“). Sind sie nicht alle grün, behebe es, bis sie es sind.

## Gerüst (`peakwerk/cv/randles.py`)
```python
"""Randles–Ševčík-Gleichung der Cyclovoltammetrie (reversibles Paar, lineare Diffusion)."""

from __future__ import annotations

import math

F = 96485.33212  # Faraday-Konstante, C/mol
R = 8.314462618  # J/(mol·K)


def peak_current(n: int, area_cm2: float, conc_mol_cm3: float, d_cm2_s: float, scan_v_s: float,
                 temperature: float = 298.15) -> float:
    """Spitzenstrom ip in A: ip = 0,4463·n·F·A·C·√(n·F·v·D/(R·T)).
    Einheiten: A in cm², C in mol/cm³, D in cm²/s, v in V/s, T in K. Alle Werte (auch n) müssen > 0 sein, sonst ``ValueError``."""
    raise NotImplementedError


def diffusion_from_slope(slope_a_per_sqrt_vs: float, n: int, area_cm2: float, conc_mol_cm3: float,
                         temperature: float = 298.15) -> float:
    """Diffusionskoeffizient D in cm²/s aus der Steigung der Geraden ip gegen √v (in A/(V/s)^0,5): Umkehrung von
    ``peak_current``, d. h. D = (Steigung/(0,4463·n·F·A·C))²·R·T/(n·F). Alle Werte > 0, sonst ``ValueError``."""
    raise NotImplementedError


def nernst_delta_ep(n: int, temperature: float = 298.15) -> float:
    """Erwarteter Spitzenabstand ΔEp eines reversiblen Paares in V: 2,218·R·T/(n·F) (bei 298,15 K und n = 1 etwa 0,057 V).
    n ≤ 0 oder T ≤ 0: ``ValueError``."""
    raise NotImplementedError


def reversible(delta_ep_v: float, n: int, temperature: float = 298.15, tolerance: float = 0.15) -> bool:
    """True, wenn der gemessene Spitzenabstand höchstens (1 + tolerance)·``nernst_delta_ep`` beträgt (und nicht negativ ist).
    delta_ep_v < 0 oder tolerance < 0: ``ValueError``."""
    raise NotImplementedError
```

## Tests (`tests/test_cv_randles.py`), nicht ändern
```python
"""Randles–Ševčík: Vorgabe für ``peakwerk.cv.randles`` (Tests zuerst)."""
import math

import pytest

from peakwerk.cv import randles as r


def test_spitzenstrom_bekannter_wert():
    # n = 1, A = 0,0707 cm², C = 1 mM = 1e-6 mol/cm³, D = 7e-6 cm²/s, v = 0,1 V/s, 298,15 K
    ip = r.peak_current(1, 0.0707, 1e-6, 7e-6, 0.1)
    assert ip == pytest.approx(1.5891e-5, rel=2e-3)


def test_skalierung():
    base = r.peak_current(1, 0.07, 1e-6, 7e-6, 0.1)
    assert r.peak_current(1, 0.07, 1e-6, 7e-6, 0.4) == pytest.approx(2 * base)  # ∝ √v
    assert r.peak_current(1, 0.07, 2e-6, 7e-6, 0.1) == pytest.approx(2 * base)  # ∝ C
    assert r.peak_current(2, 0.07, 1e-6, 7e-6, 0.1) == pytest.approx(2 ** 1.5 * base)  # ∝ n^1,5


def test_diffusion_aus_steigung_ist_umkehrung():
    n, a, c, d = 1, 0.0707, 1e-6, 7e-6
    slope = r.peak_current(n, a, c, d, 1.0)  # ip bei √v = 1
    assert r.diffusion_from_slope(slope, n, a, c) == pytest.approx(d, rel=1e-9)
    n = 2
    slope = r.peak_current(n, a, c, d, 1.0, 310.0)
    assert r.diffusion_from_slope(slope, n, a, c, 310.0) == pytest.approx(d, rel=1e-9)


def test_nernst_und_reversibel():
    assert r.nernst_delta_ep(1) == pytest.approx(0.0570, abs=2e-4)
    assert r.nernst_delta_ep(2) == pytest.approx(r.nernst_delta_ep(1) / 2)
    assert r.reversible(0.060, 1) is True
    assert r.reversible(0.0570 * 1.15 + 1e-6, 1) is False
    assert r.reversible(0.0, 1) is True


@pytest.mark.parametrize("call", [
    lambda: r.peak_current(0, 0.07, 1e-6, 7e-6, 0.1), lambda: r.peak_current(1, 0, 1e-6, 7e-6, 0.1),
    lambda: r.peak_current(1, 0.07, -1e-6, 7e-6, 0.1), lambda: r.peak_current(1, 0.07, 1e-6, 0, 0.1),
    lambda: r.peak_current(1, 0.07, 1e-6, 7e-6, 0), lambda: r.peak_current(1, 0.07, 1e-6, 7e-6, 0.1, 0),
    lambda: r.diffusion_from_slope(0, 1, 0.07, 1e-6), lambda: r.diffusion_from_slope(1e-5, 0, 0.07, 1e-6),
    lambda: r.nernst_delta_ep(0), lambda: r.nernst_delta_ep(1, -5), lambda: r.reversible(-0.01, 1),
    lambda: r.reversible(0.06, 1, tolerance=-0.1),
])
def test_ungueltige_eingaben(call):
    with pytest.raises(ValueError):
        call()
```

## Prüfen
```powershell
D:\claude\aprogram\.venv\Scripts\python -m pytest tests/test_cv_randles.py -q
```
Alle 16 Tests müssen grün sein. Antworte danach kurz: welche Datei geändert wurde und das Testergebnis. Mehr nicht.
