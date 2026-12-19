# Aufgabe für ChatGPT: hkl-Zuordnung in der PXRD-Ansicht

Bei bekannter Elementarzelle soll die Reflextabelle der PXRD-Ansicht (`peakwerk/xrd/view.py`, Tabelle `self.table`, Spalten 2θ, d, I rel., FWHM, Kristallit, Referenz) eine Spalte „hkl“ bekommen.

## Teil 1 – reiner Kern `peakwerk/xrd/indexing.py`
Gerüst (`assign_hkl`, Datenklasse `HklMatch`) und Tests `tests/test_xrd_indexing.py` (9) liegen da. Setze den Rumpf um; er nutzt `peakwerk.xrd.lattice.two_theta` (existiert bereits und ist getestet, nicht ändern). Signatur und Docstring beachten, besonders die Gleichstandsregel.

## Teil 2 – Oberfläche
Tests `tests/test_xrd_hkl_view.py` (4) liegen da und sind die Vorgabe (noch nicht gegen eine Lösung geprüft; falsche Annahmen zur Struktur der Ansicht benennen, nicht verbiegen). Verlangt: `XrdView.set_cell(cell | None)` setzt die Zelle (a, b, c, α, β, γ) und baut die Tabelle neu mit letzter Spalte „hkl“, Zellen wie `(111)` (negative Indizes mit Minus, z. B. `(1-10)`), leer bei keinem Treffer; `None` entfernt die Spalte. Eingabe über einen Knopf „Elementarzelle …“ mit kleinem Dialog (sechs Felder, Wellenlänge kommt aus der Messung bzw. der vorhandenen Cu-Kα-Einstellung der Ansicht), vorbelegt aus der geladenen Referenz-CIF, falls vorhanden. Zelle in `state()`/`restore()` der Sitzung (alte Sitzungen ohne Zelle müssen weiter laden).

## Arbeitsweise
- Du arbeitest direkt im Projektordner `D:\claude\aprogram` (Git, Python 3.14 in `.venv`, PySide6, pyqtgraph, numpy, scipy): Dateien lesen, ändern, neu anlegen und Befehle ausführen darfst du dort selbst. Speichere alles direkt dort, nicht als Chat-Codeblöcke.
- Tests-first: die Testdateien liegen schon im Ordner und sind die Vorgabe. Nicht ändern. Fehlt dir etwas oder hältst du einen Test für falsch, schreibe das ausdrücklich, statt den Test zu verbiegen.
- Kommentare, Oberfläche, Meldungen auf Deutsch. Kleine, einfache Lösung, keine neuen Abhängigkeiten, keine unbeteiligten Dateien ändern. Nicht committen, nicht pushen.
- Vereinfachungen markieren: `# shortcut: <Grenze>, <wann nachrüsten>`.
- Prüfen : `D:\claude\aprogram\.venv\Scripts\python -m pytest <testdatei> -q`, am Ende `-m "not slow"` für die ganze Suite. Sage ehrlich, was du ausgeführt hast und was nicht.
- scipy/nmrglue nur lazy importieren (Startzeit). Nie in Messdatenordner schreiben.

## Fertig, wenn
`tests/test_xrd_indexing.py`, `tests/test_xrd_hkl_view.py`, `-m "not slow"` grün. Antworte kurz: Dateien, Testergebnis, offene Punkte.
