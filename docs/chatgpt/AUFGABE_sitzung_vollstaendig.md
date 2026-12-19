# Aufgabe für ChatGPT: Sitzung vollständig (Roadmap 3.16.0)

Eine Auswertung wird als `.aprog` (JSON) gespeichert (`peakwerk/session.py`, `state()`/`restore()` der Ansichten). Einige Eingaben gehen dabei noch verloren (im README ausdrücklich genannt). Schließe die Lücken, **ohne ältere Sitzungsdateien unlesbar zu machen** (fehlende Schlüssel = Voreinstellung).

## Lücken
1. IR „Referenz abziehen“ (`peakwerk/ir/view.py`, `peakwerk/ir/difference.py`): gewählte Referenz (Pfad), Faktor, ob automatisch skaliert, ob Differenz angezeigt wird.
2. PXRD Williamson–Hall (`peakwerk/xrd/view.py`, `peakwerk/xrd/williamson_hall.py`): Auswahl der einbezogenen Reflexe.
3. Dialogwerte von DOSY, UV-Kalibrierung und Arrhenius/Eyring (`peakwerk/tabledialog.py`, Konfigurationen `dosy_dialog`, `calibration_dialog`, `arrhenius_dialog`): Tabelle und Parameter beim Schließen im Zustand der Ansicht/des Hauptfensters merken und beim nächsten Öffnen derselben Auswertung wiederherstellen.
4. Oberflächensprache steht schon in den Einstellungen (nicht ändern); nur prüfen, dass sie nicht in die Sitzung gelangt.
5. Rückgängig/Wiederholen für 2D-NMR (`peakwerk/nmr/view2d.py`) und IR: schau, wie die 1D-NMR-Ansicht es löst (Undo-Stapel für Peak- und Integralbearbeitung), und übernimm dasselbe Muster, wo Bearbeitungen (Peaks setzen/löschen, Kreuzpeaks) entstehen. Nur das, kein neues Framework.

## Tests
`tests/test_session_vollstaendig.py` (offscreen): je Punkt Rundlauf (setzen → `state()` → neue Ansicht → `restore()` → gleiche Werte) und ein Test, dass eine Sitzung **ohne** die neuen Schlüssel unverändert lädt (vorhandene Sitzungsdateien aus `tests/data` nehmen). README: den Hinweis auf Lücken (Abschnitt „Auswertung speichern“) entsprechend kürzen.

## Fertig, wenn
neue Tests, `tests/test_session*.py`, `tests/test_migration*.py` und `-m "not slow"` grün. Antworte kurz: Dateien, Testergebnis, Punkte, die du nicht lösen konntest.

## Arbeitsweise
- Du arbeitest direkt im Projektordner `D:\claude\aprogram` (Git, Python 3.14 in `.venv`, PySide6, pyqtgraph, numpy, scipy): Dateien lesen, ändern, neu anlegen und Befehle ausführen darfst du dort selbst. Speichere alles direkt dort, nicht als Chat-Codeblöcke.
- Tests-first: die Testdateien liegen schon im Ordner und sind die Vorgabe. Nicht ändern. Fehlt dir etwas oder hältst du einen Test für falsch, schreibe das ausdrücklich, statt den Test zu verbiegen.
- Kommentare, Oberfläche, Meldungen auf Deutsch. Kleine, einfache Lösung, keine neuen Abhängigkeiten, keine unbeteiligten Dateien ändern. Nicht committen, nicht pushen.
- Vereinfachungen markieren: `# shortcut: <Grenze>, <wann nachrüsten>`.
- Prüfen : `D:\claude\aprogram\.venv\Scripts\python -m pytest <testdatei> -q`, am Ende `-m "not slow"` für die ganze Suite. Sage ehrlich, was du ausgeführt hast und was nicht.
- scipy/nmrglue nur lazy importieren (Startzeit). Nie in Messdatenordner schreiben.

