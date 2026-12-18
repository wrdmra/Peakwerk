# Aufgabe für Copilot: IR-Differenzspektrum (`peakwerk/ir/difference.py`)

Projekt: Peakwerk, Desktop-Programm zur Auswertung von NMR, IR, MS und weiteren Messdaten (Python, numpy).

## Was zu tun ist
In `peakwerk/ir/difference.py` stehen zwei Funktionen, deren Rumpf `raise NotImplementedError` ist:
`scale_factor` und `difference`. Schreibe die Rümpfe so, dass **alle Tests in `tests/test_ir_difference.py` grün werden**.
Die Tests sind die Vorgabe, die Docstrings der Funktionen beschreiben das Verhalten.

## Vorgaben
- Nur numpy, keine neue Abhängigkeit; kein scipy.
- Interpolation mit `np.interp`. `np.interp` verlangt aufsteigendes x: sortiere die Referenz vorher aufsteigend (Spektren dürfen
  auf- oder absteigend vorliegen); die Reihenfolge der Probe bleibt im Ergebnis erhalten.
- `scale_factor`: kleinste Quadrate, k = Σ(y·yr) / Σ(yr²) über die Punkte der Probe, die im Fenster und im Bereich der Referenz
  liegen. Fehlerfälle als `ValueError` mit kurzer deutscher Meldung (keine Überlappung, Referenz ist null, Fenster ohne Punkte).
- `difference`: gibt `(x, y − k·yr_interpoliert, k)` zurück; Punkte der Probe außerhalb des Referenzbereichs entfallen.
  Die Eingabefelder nicht verändern (keine In-place-Operationen auf `y` oder `yr`).
- Kommentare und Fehlertexte auf Deutsch, kurz. Keine Platzhalter, keine `NotImplementedError` mehr.

## Regeln
- Ändere **nur** `peakwerk/ir/difference.py`. Die Tests nicht ändern, keine neuen Dateien, nicht committen.

## Prüfen
```powershell
D:\claude\aprogram\.venv\Scripts\python -m pytest tests/test_ir_difference.py -q
```
Alle 6 Tests müssen grün sein. Danach den Diff an Claude zurückgeben.
