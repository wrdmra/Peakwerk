# Aufgabe für ChatGPT: Englische Oberfläche vollständig (Roadmap 3.17.0)

Die englische Oberfläche (`peakwerk/i18n.py`: `tr`, `set_language`, `translate_tree`; Wörterbuch `peakwerk/i18n_en.py`, Menüpunkt „English interface (after restart)“) übersetzt bisher feste Beschriftungen. Es fehlen: zur Laufzeit erzeugte Texte (Ergebnisse, Hinweise, Statusmeldungen, Fehlermeldungen), Auswahllisten (QComboBox-Einträge) und die Kurzhilfe (`peakwerk/hilfe.py`).

## Aufgaben
1. Suche die Stellen, an denen deutsche Texte erst beim Rechnen/Anzeigen entstehen (`setText(f"...")`, `QMessageBox`, Statusleiste, Ergebnistabellen) und führe `tr(...)` ein; bei f-Strings das Muster in `i18n.py` verwenden oder `tr("Text {x}").format(x=…)`. **Priorität:** NMR, IR, MS, UV, XRD, CIF, Hauptfenster. Danach die übrigen Methoden.
2. Auswahllisten: Einträge übersetzen, aber gespeicherte Werte (Sitzung, Einstellungen) bleiben deutsch bzw. interne Schlüssel, damit alte Sitzungen laden. Lege dafür die Anzeige per `itemData` vom Schlüssel getrennt.
3. Kurzhilfe: `hilfe.py` je Reiter englische Fassung (gleicher Inhalt, kein Kürzen).
4. Neue Übersetzungen nach `peakwerk/i18n_en.py` (`EN`); `tools/extract_strings.py` erzeugt die Liste der deutschen Texte (`docs/copilot/strings_de.txt`), nutze sie als Abdeckungskontrolle. Fachbegriffe: „Peak“, „Integral“, „Baseline“, „Phase correction“, „Shift“ usw. in üblichem Englisch; Einheiten, Formeln, Dateiendungen unverändert.
5. Test `tests/test_i18n_reste.py`: setzt die Sprache auf Englisch, baut das Hauptfenster offscreen, öffnet jede Methode mit einer Datei aus `tests/data`, sammelt alle sichtbaren Texte (Beschriftungen, Tabellenköpfe, Auswahllisten, Tooltips, Ergebnis-/Statusfelder) und meldet Texte mit deutschen Umlauten oder Wörtern aus einer kleinen Liste (z. B. „Auswertung“, „Fehler“, „Speichern“). Erlaubt-Liste für Eigennamen und feste Begriffe in der Datei. Der Test darf Treffer als Liste ausgeben; er soll am Ende grün sein.

Ehrlich bleiben: was ihr nicht übersetzt habt (z. B. Texte aus Drittbibliotheken, Qt-Standarddialoge), in der Antwort nennen. Startzeit darf nicht merklich steigen (`tests/test_start*`).

## Fertig, wenn
`tests/test_i18n*.py`, `-m "not slow"` grün. Antworte kurz: Dateien, Testergebnis, offene Reste.

## Arbeitsweise
- Du arbeitest direkt im Projektordner `D:\claude\aprogram` (Git, Python 3.14 in `.venv`, PySide6, pyqtgraph, numpy, scipy): Dateien lesen, ändern, neu anlegen und Befehle ausführen darfst du dort selbst. Speichere alles direkt dort, nicht als Chat-Codeblöcke.
- Tests-first: die Testdateien liegen schon im Ordner und sind die Vorgabe. Nicht ändern. Fehlt dir etwas oder hältst du einen Test für falsch, schreibe das ausdrücklich, statt den Test zu verbiegen.
- Kommentare, Oberfläche, Meldungen auf Deutsch. Kleine, einfache Lösung, keine neuen Abhängigkeiten, keine unbeteiligten Dateien ändern. Nicht committen, nicht pushen.
- Vereinfachungen markieren: `# shortcut: <Grenze>, <wann nachrüsten>`.
- Prüfen : `D:\claude\aprogram\.venv\Scripts\python -m pytest <testdatei> -q`, am Ende `-m "not slow"` für die ganze Suite. Sage ehrlich, was du ausgeführt hast und was nicht.
- scipy/nmrglue nur lazy importieren (Startzeit). Nie in Messdatenordner schreiben.

