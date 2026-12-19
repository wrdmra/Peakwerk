# Aufgabe für ChatGPT: Werkzeuge an Messdaten anbinden (Roadmap 3.15.0)

Seit Version 2.10 gibt es drei Auswertedialoge, die nur von Hand eingegebene Tabellenwerte nehmen: DOSY (`peakwerk/nmr/dosy.py`, Dialog `dosy_dialog`), UV-Kalibriergerade (`peakwerk/uv/calibration.py`, `calibration_dialog`) und Arrhenius/Eyring (`peakwerk/kinetics.py`, `arrhenius_dialog`). Gemeinsamer Dialog: `peakwerk/tabledialog.py` (`TableFitDialog`, aufgerufen über `MainWindow._tool(name)` in `peakwerk/app.py`). Sie sollen ihre Tabelle **aus den geladenen Messdaten vorbelegen** können (der Nutzer darf danach weiter von Hand ändern).

## 1. DOSY aus Bruker-Daten
- Pseudo-2D-Experiment (Bruker `ser`, Gradientenliste `difflist` im Experimentordner, Einheit je nach Parameter; Gradient in G/cm oder T/m: lies die Einheit aus den Parametern und rechne in die vom Kern erwartete um) laden und erkennen: Muster `peakwerk/nmr/relax.py` (erkennt Pseudo-2D mit `vdlist`/`vclist`, `acqu2s`). Δ (`D20`/`d20`) und δ (`P30`/`p30`, in µs, bzw. `D16` je nach Pulsprogramm: nimm die Parameter, die TopSpin für Stejskal–Tanner verwendet, nenne in der Antwort welche du gewählt hast) aus `acqus`.
- Im NMR-Reiter: Wenn die geladenen Daten ein Diffusionsexperiment sind, bietet der Dialog „Diffusion (DOSY) auswerten …“ Knopf „Aus Spektrum übernehmen“: Intensität je Gradientenstufe am gewählten Signal (aktueller Peak bzw. Integralbereich der 1D-Ansicht) in die Tabelle. Δ, δ eintragen.
- Es liegt **kein echtes DOSY-Beispiel** in `tests/data`. Prüfe das (`tests/data/nmr`), und baue sonst einen kleinen synthetischen Bruker-Ordner im Test (`tmp_path`: `acqus`, `acqu2s`, `ser`, `difflist`, aus bekanntem D erzeugt), damit der Test das Ergebnis D zurückfindet. Sage ausdrücklich, dass es nicht gegen eine echte Messung geprüft ist.

## 2. UV-Kalibrierung aus der UV-Ansicht
Im UV-Reiter (`peakwerk/uv/view.py`) Knopf „Zur Kalibriergeraden hinzufügen“: Konzentration abfragen (Eingabefeld, Einheit wählbar wie im Dialog), Absorbanz bei der gewählten Wellenlänge λ (Feld in der Ansicht; gibt es keins: aktuelle Cursor-/Maximum-Wellenlänge, deutlich anzeigen) als neue Zeile. Der Dialog `calibration_dialog` zeigt die gesammelten Punkte; Punkte bleiben in der Sitzung (`state()`/`restore()` der UV-Ansicht, alte Sitzungen ohne den Schlüssel laden weiter).

## 3. Arrhenius aus der Messreihe
In der Messreihe (`peakwerk/series.py`, `peakwerk/series_view.py`, Menü „Messreihe“) bekommt jede Probe optional eine Temperatur (Spalte, editierbar, aus Bruker-`TE` bzw. Parameter `TE`/`TEMP` der NMR-Daten vorbelegt, in K) . Ist zusätzlich eine Größe k je Probe vorhanden (z. B. die Auswertung der Reihe, die ihr pro Probe eine Geschwindigkeitskonstante liefert; sonst eine frei eintragbare Spalte „k“), übernimmt `arrhenius_dialog` Temperatur/k aus der Reihe. Tabelle in der CSV-Ausgabe der Reihe mit aufnehmen. Wo die Reihe heute nichts berechnet, genügt die frei eintragbare Spalte; sage ehrlich, was du eingebaut hast.

## Tests und Doku
`tests/test_werkzeuge_messdaten.py` (offscreen): je Anbindung ein Rundlauf mit bekannter Lösung (DOSY synthetisch, UV: drei Punkte → Gerade, Arrhenius: Temperaturen/k → bekannte Ea), Sitzungs-Rundlauf, Fehlerfälle (kein Diffusionsexperiment, keine Wellenlänge, fehlende Temperatur) mit verständlicher Meldung. Neue sichtbare Texte `tr(...)` und englisch in `peakwerk/i18n_en.py` (`tests/test_i18n*.py` grün halten). README: die drei Absätze zu den Werkzeugen ergänzen (Grenzen ehrlich).

## Fertig, wenn
neue Tests, `tests/test_dosy*.py`, `tests/test_uv*.py`, `tests/test_series*.py`, `tests/test_i18n*.py` und `-m "not slow"` grün. Antworte kurz: Dateien, Testergebnis, gewählte Bruker-Parameter, was nur synthetisch geprüft ist.

## Arbeitsweise
- Du arbeitest direkt im Projektordner `D:\claude\aprogram` (Git, Python 3.14 in `.venv`, PySide6, pyqtgraph, numpy, scipy): Dateien lesen, ändern, neu anlegen und Befehle ausführen darfst du dort selbst. Speichere alles direkt dort, nicht als Chat-Codeblöcke.
- Tests-first: die Testdateien liegen schon im Ordner und sind die Vorgabe. Nicht ändern. Fehlt dir etwas oder hältst du einen Test für falsch, schreibe das ausdrücklich, statt den Test zu verbiegen.
- Kommentare, Oberfläche, Meldungen auf Deutsch. Kleine, einfache Lösung, keine neuen Abhängigkeiten, keine unbeteiligten Dateien ändern. Nicht committen, nicht pushen.
- Vereinfachungen markieren: `# shortcut: <Grenze>, <wann nachrüsten>`.
- Prüfen : `D:\claude\aprogram\.venv\Scripts\python -m pytest <testdatei> -q`, am Ende `-m "not slow"` für die ganze Suite. Sage ehrlich, was du ausgeführt hast und was nicht.
- scipy/nmrglue nur lazy importieren (Startzeit). Nie in Messdatenordner schreiben.

