# Aufgabe für Copilot: Strukturüberlagerung (`peakwerk/cif/superpose.py`)

Projekt: Peakwerk, Desktop-Programm zur Auswertung von NMR, IR, MS, Kristallstrukturen und mehr (Python, numpy).

## Was zu tun ist
In `peakwerk/cif/superpose.py` stehen drei Funktionen, deren Rumpf `raise NotImplementedError` ist:
`kabsch`, `match_atoms` und `compare` (die zwei Datenklassen sind fertig). Schreibe die Rümpfe so, dass **alle Tests in
`tests/test_cif_superpose.py` grün werden**. Die Tests sind die Vorgabe, die Docstrings beschreiben das Verhalten.

## Vorgaben
- Nur numpy, keine neue Abhängigkeit; kein scipy.
- `kabsch`: Schwerpunkte (gewichtet) abziehen, Kovarianzmatrix `H = (P−cP)ᵀ · diag(w) · (Q−cQ)`, SVD, Drehung `R = V·diag(1,1,d)·Uᵀ`
  mit `d = sign(det(V·Uᵀ))` (keine Spiegelung), `t = cQ − R·cP`. Festlegung: `P @ R.T + t` liegt auf `Q`. RMSD gewichtet:
  `sqrt(Σ w·d² / Σ w)`. Mit `allow_inversion=True` zusätzlich `−P` überlagern; ist das Ergebnis besser, gilt `inverted=True`
  und `rotation = R'·(−I)` (det = −1), sodass dieselbe Formel `P @ R.T + t` weiter stimmt.
- Fehler als `ValueError` mit kurzer deutscher Meldung: Formen ungleich oder nicht (n, 3), n < 3, Gewichte negativ oder Summe 0.
- `match_atoms`: wie im Docstring (Bezeichnung ohne Beachtung der Groß-/Kleinschreibung, zusätzlich gleiches Element; oder je
  Element der Reihe nach); H und D auslassen, wenn `skip_h`; Ergebnis nach Index in `a` sortiert; unbekanntes `by` → `ValueError`.
- `compare`: Paare bilden, Koordinaten der Paare mit `kabsch` überlagern, `Comparison` mit RMSD, Paaren, Abstand je Paar und
  `inverted` zurückgeben; weniger als 3 Paare → `ValueError`.
- Eingabefelder nicht verändern. Kommentare und Fehlertexte auf Deutsch, kurz. Keine Platzhalter, kein `NotImplementedError` mehr.

## Regeln
- Ändere **nur** `peakwerk/cif/superpose.py`. Die Tests nicht ändern, keine neuen Dateien, nicht committen.

## Prüfen
```powershell
D:\claude\aprogram\.venv\Scripts\python -m pytest tests/test_cif_superpose.py -q
```
Alle 8 Tests müssen grün sein. Danach den Diff an Claude zurückgeben.
