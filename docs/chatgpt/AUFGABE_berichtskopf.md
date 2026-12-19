# Aufgabe für ChatGPT: Berichtsvorlage mit Gruppen-/Firmenkopf

Roadmap „Weitere Ideen“: Berichtsvorlagen mit Firmen-/Gruppenkopf. Bisher schreiben die PDF-Berichte (Strg+P je Methode, Messreihen-Berichte `series_view.py`, Publikationsexport `publication_export.py` mit PDF/LaTeX/DOCX) nur Kopfdaten der Messung, keinen frei gestalteten Kopf.

## Teil 1 – Kern `peakwerk/reporthead.py` (neu, GUI-frei)
- Datenklasse `ReportHead` (Felder: `organisation`, `group`, `address` (mehrzeilig), `operator`, `project`, `logo_path` (optional), `footer_text`, `show_date` (bool), `show_page_numbers` (bool)), `to_dict()`/`from_dict()` (fehlende/unbekannte Schlüssel tolerieren, falsche Typen → Standardwert, nie Ausnahme).
- Ablage als JSON im Benutzerdatenordner (Muster: wie `substances.py`/andere Einstellungen dort speichern; zuerst nachsehen, wie der Ordner ermittelt wird). Mehrere benannte Vorlagen („Standard“, „Praktikum“ …), eine ist aktiv. `load_all()`, `save(name, head)`, `delete(name)`, `active()`, `set_active(name)`. Defekte Datei → leere Standardvorlage, Datei nicht überschreiben, bevor der Nutzer speichert.
- `lines(head, today=None) -> list[str]`: die Kopfzeilen als Text (leere Felder entfallen), `footer(head, page, pages, today=None) -> str`.
- Logo: nur PNG/JPG, Größe begrenzt (z. B. ≤ 2 MB, wird auf Höhe ≤ 25 mm skaliert); fehlende/defekte Datei → ohne Logo weiter, keine Ausnahme, ein Hinweis im Rückgabewert.

## Teil 2 – Anbindung
- Einstellungsdialog „Berichtskopf …“ (Menü Datei oder Einstellungen; Muster der vorhandenen Dialoge und `tr` nutzen): Vorlagenliste, Felder, Logo wählen (Dateidialog), Vorschau der Kopfzeilen, Speichern/Löschen/Aktiv.
- Kopf und Fußzeile in alle vorhandenen PDF-Berichte einbauen (Methoden-Berichte, Messreihen-Bericht, Publikationsexport PDF) sowie in LaTeX und DOCX des Publikationsexports. Zuerst nachsehen, welche Funktionen die Seiten zeichnen, und einen gemeinsamen Zeichenhelfer verwenden statt Kopien. Ohne aktive Vorlage bzw. ohne Felder muss die Ausgabe **byte-/layoutgleich bleiben** wie heute (bestehende Berichtstests dürfen sich nicht ändern).
- Seitenzahlen „Seite i/n“, Datum im Format der Sprache (Deutsch/Englisch laut Oberflächensprache).
- Aktive Vorlage nicht in `.aprog` speichern (Gerätesache), aber der verwendete Kopf wird als Text in den Bericht geschrieben.

## Tests (zuerst; neue Dateien `tests/test_reporthead.py`, `tests/test_reporthead_view.py`)
- Roundtrip, defekte/fehlende Datei, falsche Typen, mehrere Vorlagen, aktive Vorlage, Löschen der aktiven Vorlage.
- Zeilen/Fußzeile: leere Felder entfallen, Seitenzahl, Datum deutsch/englisch (festes `today`).
- Logo: kein Logo, defekt, zu groß → Hinweis, kein Absturz.
- Bericht: mit Kopf enthält die Ausgabe die Organisation (PDF-Text bzw. LaTeX/DOCX-Quelltext prüfen, so wie es die vorhandenen Berichtstests tun); ohne Kopf identisch zu vorher. Dialog öffnen, speichern, Vorschau.
- Test in eigenem temporären Benutzerdatenordner (nie in den echten schreiben).

## Arbeitsweise
- Du arbeitest direkt im Projektordner `D:\claude\aprogram` (Git, Python 3.14 in `.venv`, PySide6, pyqtgraph, numpy, scipy). Speichere alles dort, nicht als Chat-Codeblöcke.
- Tests zuerst. Bestehende Testdateien nicht ändern (neue Tests in **neue** Dateien mit neuem Namen, nicht an vorhandene anhängen); hältst du einen Test für falsch, schreibe es ausdrücklich.
- Kommentare, Oberfläche, Meldungen auf Deutsch; Texte über `tr`, englische Fassung in `peakwerk/i18n_en.py` (`tests/test_i18n_reste.py` bleibt grün). Kleine einfache Lösung, keine neuen Abhängigkeiten, `peakwerk/ir/vendor/` nicht ändern. Nicht committen, nicht pushen.
- Vereinfachungen markieren: `# shortcut: <Grenze>, <wann nachrüsten>`.
- Startzeit nicht verschlechtern (nichts Schweres beim Import, `test_start_ohne_scipy`). Nie in Messdatenordner schreiben.
- Prüfen: `D:\claude\aprogram\.venv\Scripts\python -m pytest <testdatei> -q`, am Ende `-m "not slow"`. Sage ehrlich, was du ausgeführt hast und was nicht.

## Fertig, wenn
Neue Tests und `-m "not slow"` grün. Antworte kurz: Dateien, Testergebnis, offene Punkte.
