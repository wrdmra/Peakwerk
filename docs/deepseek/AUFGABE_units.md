# Aufgabe für DeepSeek: Einheiten-Umrechnung (`peakwerk/units.py`)

Du hast **keinen Zugriff auf mein Repository**. Alles Nötige steht in dieser Nachricht.

## Kontext
Peakwerk ist ein Python-Desktopprogramm (PySide6) zur Auswertung von NMR, IR, UV/Vis und Pulverdiffraktometrie. Gesucht ist ein
kleines reines Rechenmodul ohne Oberfläche.

## Was du tun sollst
Schreibe die **komplette Datei `peakwerk/units.py`**: Das unten stehende Gerüst, aber mit echten Funktionsrümpfen statt
`raise NotImplementedError`. Es sind 8 kleine Funktionen. Die Tests unten sind die Vorgabe; sie müssen alle bestehen.

## Regeln
- Nur die Standardbibliothek (`math`), kein numpy, keine weiteren Importe.
- Signaturen, Namen, Konstante `HC_EV_NM` und die Docstrings **unverändert** lassen; nur die Rümpfe ersetzen.
- Ungültige Eingaben lösen `ValueError` aus (genau die Fälle, die der Docstring nennt), mit kurzer deutscher Meldung.
- Kommentare auf Deutsch, kurz. Keine zusätzlichen Funktionen, Klassen, Dateien oder Beispiele.
- Antworte mit **genau einem** Codeblock, der den gesamten Inhalt von `peakwerk/units.py` enthält, und sonst nichts.

## Gerüst (`peakwerk/units.py`)
```python
"""Einheiten-Umrechnung für Spektroskopie: Wellenlänge, Wellenzahl, Energie, chemische Verschiebung, Beugung."""

from __future__ import annotations

import math

HC_EV_NM = 1239.841984  # h·c in eV·nm


def nm_to_wavenumber(nm: float) -> float:
    """Wellenlänge in nm → Wellenzahl in cm⁻¹ (= 10⁷/nm). nm ≤ 0: ``ValueError``."""
    raise NotImplementedError


def wavenumber_to_nm(wavenumber: float) -> float:
    """Wellenzahl in cm⁻¹ → Wellenlänge in nm. Wellenzahl ≤ 0: ``ValueError``."""
    raise NotImplementedError


def nm_to_ev(nm: float) -> float:
    """Wellenlänge in nm → Photonenenergie in eV (= HC_EV_NM/nm). nm ≤ 0: ``ValueError``."""
    raise NotImplementedError


def ev_to_nm(ev: float) -> float:
    """Photonenenergie in eV → Wellenlänge in nm. ev ≤ 0: ``ValueError``."""
    raise NotImplementedError


def ppm_to_hz(ppm: float, spectrometer_mhz: float) -> float:
    """Verschiebung in ppm → Hz bei der Messfrequenz in MHz (Hz = ppm·MHz). Frequenz ≤ 0: ``ValueError``."""
    raise NotImplementedError


def hz_to_ppm(hz: float, spectrometer_mhz: float) -> float:
    """Hz → ppm bei der Messfrequenz in MHz. Frequenz ≤ 0: ``ValueError``."""
    raise NotImplementedError


def two_theta_to_q(two_theta_deg: float, wavelength_angstrom: float) -> float:
    """Beugungswinkel 2θ in Grad → Streuvektor q in Å⁻¹ (q = 4π·sin(θ)/λ). Wellenlänge ≤ 0 oder 2θ nicht in [0, 180]:
    ``ValueError``."""
    raise NotImplementedError


def q_to_two_theta(q: float, wavelength_angstrom: float) -> float:
    """Streuvektor q in Å⁻¹ → 2θ in Grad. Wellenlänge ≤ 0, q < 0 oder q > 4π/λ (sin θ > 1 + 1e-9): ``ValueError``; sin θ knapp über 1 (Rundung) wird auf 1 gesetzt."""
    raise NotImplementedError
```

## Tests (`tests/test_units.py`), nicht ändern
```python
"""Einheiten-Umrechnung: Vorgabe für ``peakwerk.units`` (Tests zuerst)."""
import math

import pytest

from peakwerk import units as u


def test_wellenzahl():
    assert u.nm_to_wavenumber(500.0) == pytest.approx(20000.0)
    assert u.wavenumber_to_nm(20000.0) == pytest.approx(500.0)
    assert u.wavenumber_to_nm(u.nm_to_wavenumber(254.3)) == pytest.approx(254.3)


def test_energie():
    assert u.nm_to_ev(1239.841984) == pytest.approx(1.0)
    assert u.nm_to_ev(620.0) == pytest.approx(2.0, rel=1e-3)
    assert u.ev_to_nm(u.nm_to_ev(380.0)) == pytest.approx(380.0)


def test_verschiebung():
    assert u.ppm_to_hz(7.26, 400.0) == pytest.approx(2904.0)
    assert u.hz_to_ppm(2904.0, 400.0) == pytest.approx(7.26)
    assert u.ppm_to_hz(-1.5, 600.0) == pytest.approx(-900.0)
    assert u.hz_to_ppm(u.ppm_to_hz(3.3, 500.13), 500.13) == pytest.approx(3.3)


def test_streuvektor():
    # Cu Kα, 2θ = 30°: q = 4π·sin(15°)/1.5406
    assert u.two_theta_to_q(30.0, 1.5406) == pytest.approx(4 * math.pi * math.sin(math.radians(15)) / 1.5406)
    assert u.two_theta_to_q(0.0, 1.5406) == 0.0
    assert u.q_to_two_theta(u.two_theta_to_q(47.3, 1.5406), 1.5406) == pytest.approx(47.3)
    assert u.q_to_two_theta(4 * math.pi / 1.5406, 1.5406) == pytest.approx(180.0)


@pytest.mark.parametrize("call", [
    lambda: u.nm_to_wavenumber(0), lambda: u.nm_to_wavenumber(-5), lambda: u.wavenumber_to_nm(0),
    lambda: u.nm_to_ev(0), lambda: u.ev_to_nm(-1), lambda: u.ppm_to_hz(1, 0), lambda: u.hz_to_ppm(1, -400),
    lambda: u.two_theta_to_q(30, 0), lambda: u.two_theta_to_q(-1, 1.54), lambda: u.two_theta_to_q(181, 1.54),
    lambda: u.q_to_two_theta(-0.1, 1.54), lambda: u.q_to_two_theta(10, 1.54), lambda: u.q_to_two_theta(1, 0),
])
def test_ungueltige_eingaben(call):
    with pytest.raises(ValueError):
        call()
```

## So geht es weiter (für mich, nicht für DeepSeek)
1. Antwort als `peakwerk/units.py` speichern (Gerüst ersetzen).
2. `.venv\Scripts\python -m pytest tests/test_units.py -q` muss 17 Tests grün zeigen; dann Diff an Claude zur Prüfung.
