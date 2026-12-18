# Aufgabe für Copilot: vier Rechenkerne (Sammelauftrag 3.12.0)

Projekt: Peakwerk, Desktop-Programm zur Auswertung von NMR, IR, MS, PXRD, UV und Kristallstrukturen (Python, numpy).

## Was zu tun ist
In vier Dateien steht je Funktion der Rumpf `raise NotImplementedError`. Schreibe die Rümpfe so, dass **alle Tests grün
werden**. Die Tests sind die Vorgabe, die Docstrings beschreiben das Verhalten und die Einheiten. Arbeite eine Datei nach der
anderen und lass nach jeder ihren Test laufen.

| Nr. | Datei | Test | Inhalt |
|---|---|---|---|
| 1 | `peakwerk/nmr/dosy.py` | `tests/test_nmr_dosy.py` | b-Wert, Diffusionsfit (ln I gegen b), Stokes-Einstein-Radius |
| 2 | `peakwerk/xrd/williamson_hall.py` | `tests/test_xrd_williamson_hall.py` | Gerade β·cosθ gegen 4·sinθ: Größe und Verspannung |
| 3 | `peakwerk/uv/calibration.py` | `tests/test_uv_calibration.py` | Kalibriergerade, Nachweis-/Bestimmungsgrenze, Rückrechnung |
| 4 | `peakwerk/kinetics.py` | `tests/test_kinetics.py` | Arrhenius und Eyring (lineare Fits gegen 1/T) |

## Vorgaben
- Nur numpy und Standardbibliothek, **kein scipy**, keine neue Abhängigkeit. Geradenanpassung mit `np.polyfit(x, y, 1)`.
- Eingaben nicht verändern. Ungültige Eingaben (zu wenige Punkte, ungleiche Längen, Werte ≤ 0 wo verlangt, keine Streuung
  im x-Wert): `ValueError` mit kurzer deutscher Meldung. Genaue Fälle stehen in den Docstrings und Tests.
- R² = 1 − SS_res/SS_tot (ist SS_tot 0, dann 1.0).
- Kleine private Hilfsfunktionen in derselben Datei sind erlaubt (z. B. gemeinsame Vorprüfung in `kinetics.py`).
- Kommentare und Fehlertexte deutsch, kurz. Kein `NotImplementedError` darf bleiben.

## Regeln
- Ändere **nur** die vier Dateien der Tabelle. Tests nicht ändern, keine neuen Dateien, nicht committen.

## Prüfen
```powershell
D:\claude\aprogram\.venv\Scripts\python -m pytest tests/test_nmr_dosy.py tests/test_xrd_williamson_hall.py tests/test_uv_calibration.py tests/test_kinetics.py -q
```
Alle 18 Tests müssen grün sein. Danach den Diff an Claude zurückgeben.
