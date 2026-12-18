# Aufgabe für Copilot: qNMR-Messunsicherheit (`peakwerk/nmr/qnmr.py`)

Projekt: Peakwerk, Desktop-Programm zur Auswertung von NMR, IR, MS, Kristallstrukturen und mehr (Python).

## Was zu tun ist
In `peakwerk/nmr/qnmr.py` hat die Funktion `qnmr_uncertainty` den Rumpf `raise NotImplementedError` (die Datenklasse
`QnmrResult` und `PARTS` sind fertig). Schreibe den Rumpf so, dass **alle Tests in `tests/test_nmr_qnmr.py` grün werden**.
Die Tests sind die Vorgabe, der Docstring beschreibt das Verhalten.

## Vorgaben
- Gehalt: `qnmr_content(...)` aus `peakwerk/nmr/core.py` aufrufen (nicht neu schreiben). Dessen `ValueError` bei ungültigen
  Eingaben bleibt unverändert bestehen.
- Der Gehalt ist ein Produkt aus Potenzen ±1 der Größen. Die relativen Standardunsicherheiten addieren sich daher
  quadratisch: `(u/P)² = Σ u_rel²` über i_a, i_s, mw_a, mw_s, w_a, w_s, p_s. Die H-Zahlen n_a, n_s sind exakt.
- `u` = P · √Σ u_rel² (in %-Punkten), `expanded` = k · u. `shares[name]` = u_rel² / Σ u_rel² (Summe 1); sind alle
  Unsicherheiten 0, ist jeder Anteil 0.0 und `u` = 0.0.
- Negatives `u_*` oder `k ≤ 0` → `ValueError` mit kurzer deutscher Meldung.
- Nur Standardbibliothek (kein numpy nötig). Kommentare und Fehlertexte deutsch, kurz. Kein `NotImplementedError` mehr.

## Regeln
- Ändere **nur** `peakwerk/nmr/qnmr.py`. Tests nicht ändern, keine neuen Dateien, nicht committen.

## Prüfen
```powershell
D:\claude\aprogram\.venv\Scripts\python -m pytest tests/test_nmr_qnmr.py -q
```
Alle 5 Tests müssen grün sein. Danach den Diff an Claude zurückgeben.
