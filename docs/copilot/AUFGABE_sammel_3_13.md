# Aufgabe für Copilot: Übersetzungstabelle und Abfragekern (Sammelauftrag 3.13.0)

Projekt: Peakwerk, Desktop-Programm zur Auswertung von NMR, IR, MS, PXRD, UV und Kristallstrukturen (Python, PySide6).

## Teil 1: Englische Oberfläche (`peakwerk/i18n_en.py`, Test `tests/test_i18n.py`)
Die Mechanik (`peakwerk/i18n.py`) ist fertig. Fülle das Wörterbuch `EN` in `peakwerk/i18n_en.py`: Schlüssel ist der deutsche
Text, Wert die englische Übersetzung. **Jede Zeile von `docs/copilot/strings_de.txt` (390 Texte) muss ein Schlüssel sein.**
- Fachsprache der Chemie/Spektroskopie, wie in englischen Programmen üblich (z. B. „Basislinie“ → „Baseline“,
  „Integral“ → „Integral“, „Kristallstruktur“ → „Crystal structure“, „Bandenbereiche“ → „Band regions“).
- Menütexte und Knöpfe knapp, Satzanfang groß, Titelschreibweise nicht nötig.
- Endet der deutsche Text auf „…“, endet die Übersetzung auch darauf; enthält er „&“, enthält sie es auch.
- Chemische Formeln, Einheiten, Sonderzeichen (¹H, ¹³C, cm⁻¹, ε, δ) unverändert übernehmen.
- Fachbegriffe, die in beiden Sprachen gleich sind (z. B. „NMR“, „CIF“, „PXRD“), bleiben gleich.
- Sortiert nach Schlüssel schreiben, ein Eintrag pro Zeile, Datei als UTF-8.

## Teil 2: PubChem/COD-Abfrage (`peakwerk/lookup.py`, Test `tests/test_lookup.py`)
Fünf Funktionen haben den Rumpf `raise NotImplementedError` (`parse_pubchem`, `lookup_name`, `parse_cod`, `search_cod`,
`fetch_cod_cif`). Schreibe sie so, dass die 4 Tests grün werden; die Docstrings beschreiben das Verhalten. Nur Standardbibliothek
(`json`, `urllib.parse`), **kein echter Netzzugriff in den Rümpfen außer über den Parameter `fetch`**.

## Regeln
- Ändere **nur** `peakwerk/i18n_en.py` und `peakwerk/lookup.py`. Tests und `strings_de.txt` nicht ändern, keine neuen Dateien,
  nicht committen. Kommentare und Fehlertexte deutsch, kurz.

## Prüfen
```powershell
D:\claude\aprogram\.venv\Scripts\python -m pytest tests/test_i18n.py tests/test_lookup.py -q
```
Alle 7 Tests müssen grün sein. Danach den Diff an Claude zurückgeben.
