# Aufgabe für ChatGPT: Menü „Rechner“ mit den reinen Rechenkernen

Peakwerk (PySide6) hat mehrere fertige, getestete Rechenmodule ohne Oberfläche. Sie sollen in **einem** gemeinsamen Dialog „Rechner“ erreichbar werden (Menü „Werkzeuge“ bzw. wo `MainWindow` die anderen Werkzeug-Einträge hat, siehe `peakwerk/app.py`, `MainWindow._tool(name)` und `peakwerk/tabledialog.py`/`peakwerk/lookup_view.py` als Muster).

## Die Rechner (lies die Signaturen und Docstrings in den Modulen, nichts davon ändern)
1. Einheiten: `peakwerk/units.py` (nm ↔ cm⁻¹ ↔ eV, ppm ↔ Hz bei gegebener Spektrometerfrequenz, 2θ ↔ q bei Wellenlänge)
2. Karplus: `peakwerk/nmr/karplus.py` (³J ↔ Diederwinkel, mehrere Lösungen anzeigen)
3. ESI-Addukte: `peakwerk/ms/adducts.py` (Formel/Masse → m/z je Addukt, und m/z → neutrale Masse)
4. Chromatographie-Kennzahlen: `peakwerk/chrom/metrics.py` (k, α, Rs, N, Tailing aus t₀, tR, Breiten)
5. Randles–Ševčík: `peakwerk/cv/randles.py`
6. Gitter: `peakwerk/xrd/lattice.py` (Zellvolumen, d(hkl), 2θ(hkl))
7. Falls vorhanden und Tests grün (prüfe, ob in den Dateien noch `NotImplementedError` steht; wenn ja, **weglassen**): `peakwerk/thermal/kinetics.py` (Kissinger, Ozawa, Kristallinität), `peakwerk/nmr/ab_system.py` (AB-Quartett), `peakwerk/ms/kendrick.py` (Kendrick-Defekt).

## Umsetzung
- Neue Datei `peakwerk/calcdialog.py`: Klasse `CalcDialog(QDialog)` mit einer Auswahlliste links (die Rechner) und rechts je Rechner ein Formular. **Tabellengesteuert**: ein Eintrag je Rechner in einer Liste `CALCULATORS` (Name, Eingabefelder mit Beschriftung/Einheit/Voreinstellung, Funktion, die aus den Werten ein Ergebnis aus Zeilen „Bezeichnung: Wert Einheit“ macht). Kein eigenes Widget je Rechner. Eingabefehler (`ValueError` aus den Kernen, leere oder nicht lesbare Felder) erscheinen als verständliche deutsche Meldung unter dem Formular, nie als Absturz. Zahlen mit Komma oder Punkt annehmen.
- Knopf „Ergebnis kopieren“ (Zwischenablage, Text).
- Menüeintrag „Rechner …“ in `peakwerk/app.py`, Tastenkürzel Strg+Umschalt+R, falls frei (prüfen, nichts überschreiben).
- Bei MS-Addukten: wenn die Formel gültig ist (`peakwerk/ms/core.py: parse_formula`/`mass`), darf sie statt der Masse eingegeben werden; sonst nur Masse.
- Englisch: neue sichtbare Texte stehen mit `tr(...)` aus `peakwerk/i18n.py`, und die englischen Fassungen kommen in `peakwerk/i18n_en.py` (`EN`); `tests/test_i18n.py` meldet fehlende Einträge (`tools/extract_strings.py` erzeugt die Liste).
- Tests `tests/test_calcdialog.py` (offscreen): je Rechner ein Beispiel mit bekanntem Ergebnis (aus den Tests der Kerne übernehmen), ein Eingabefehler je Rechner, Kopieren, Menüeintrag vorhanden.
- README: Abschnitt „Weitere Werkzeuge im Menü“ um „Rechner“ ergänzen (4–6 Zeilen).

## Fertig, wenn
`tests/test_calcdialog.py`, `tests/test_i18n.py` und `-m "not slow"` grün. Antworte kurz: Dateien, Testergebnis, ausgelassene Rechner mit Grund, offene Punkte.

## Arbeitsweise
- Du arbeitest direkt im Projektordner `D:\claude\aprogram` (Git, Python 3.14 in `.venv`, PySide6, pyqtgraph, numpy, scipy): Dateien lesen, ändern, neu anlegen und Befehle ausführen darfst du dort selbst. Speichere alles direkt dort, nicht als Chat-Codeblöcke.
- Tests-first: die Testdateien liegen schon im Ordner und sind die Vorgabe. Nicht ändern. Fehlt dir etwas oder hältst du einen Test für falsch, schreibe das ausdrücklich, statt den Test zu verbiegen.
- Kommentare, Oberfläche, Meldungen auf Deutsch. Kleine, einfache Lösung, keine neuen Abhängigkeiten, keine unbeteiligten Dateien ändern. Nicht committen, nicht pushen.
- Vereinfachungen markieren: `# shortcut: <Grenze>, <wann nachrüsten>`.
- Prüfen : `D:\claude\aprogram\.venv\Scripts\python -m pytest <testdatei> -q`, am Ende `-m "not slow"` für die ganze Suite. Sage ehrlich, was du ausgeführt hast und was nicht.
- scipy/nmrglue nur lazy importieren (Startzeit). Nie in Messdatenordner schreiben.

