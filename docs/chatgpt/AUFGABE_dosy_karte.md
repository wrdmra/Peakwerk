# Aufgabe für ChatGPT: DOSY-Auswertung über alle Signale mit Diffusionskarte

Roadmap „Weitere Ideen“ (Relaxation/DOSY-Auswertung). Bisher: `peakwerk/nmr/dosy.py` lädt eine Bruker-Pseudo-2D mit `difflist` (`is_dosy`, `parameters`, `load`, `spectrum_rows`) und `fit_diffusion(g, intensity, delta, big_delta)` passt **einen** Bereich mit Stejskal–Tanner an. Es fehlt die Auswertung aller Signale einer Mischung. Lies zuerst `nmr/dosy.py`, die vorhandene Anbindung in `nmr/view.py`/`app.py` und `tests/test_werkzeuge_messdaten.py` (nicht ändern).

## Teil 1 – Kern `peakwerk/nmr/dosy_map.py` (neu, GUI-frei, scipy lazy)
- `fit_peaks(spec, peaks, *, delta, big_delta, window_ppm=0.05, model="auto") -> list[DosyPeak]`: je Signal (Lage in ppm, aus der Peakliste des Spektrums oder automatisch aus dem ersten Gradientenschritt) Intensität über die Gradientenschritte (Maximum bzw. Integral im Fenster) und Anpassung:
  - mono-exponentiell: D, Standardfehler, R², Intensität bei g = 0;
  - bi-exponentiell (zwei D mit Anteilen) nur, wenn das Signal ≥ 6 Gradientenpunkte hat und BIC es deutlich (ΔBIC > 6) bevorzugt; sonst mono. `model="mono"` erzwingt mono.
  - Zu kleines Signal (< 5 × Rauschen im letzten Schritt) oder D außerhalb 1e-12…1e-8 m²/s → Signal markiert (`ok=False`, `reason`), nicht still verworfen.
- `group(peaks, rel_tol=0.1) -> list[DosyGroup]`: fasst Signale mit gleichem D (innerhalb ihrer Fehler **und** `rel_tol`) zu Komponenten zusammen (Mittel-D gewichtet nach 1/σ², Liste der Signale). Überlappende Signale (bi-exp) gehören zu beiden Gruppen.
- `radius(group, T, eta)` über vorhandenes `stokes_einstein_radius`; nur anzeigen, wenn Temperatur und Viskosität gesetzt sind.
- `map_image(spec, delta, big_delta, d_grid=None, ppm_range=None) -> (ppm, log10_D, Z)`: einfache DOSY-Karte pro ppm-Spalte: für jeden ppm-Punkt oberhalb der Rauschschwelle D mono-exponentiell fitten (schnell, vektorisiert, ggf. log-lineare Regression mit Gewichtung), Z = Intensität bei g=0 an der Stelle log10 D (Gauß-Verbreiterung mit dem Fehler). Kein ILT/Regularisierung (als `# shortcut:` markieren).
- NaN/zu wenige Gradientenpunkte (< 4) → ValueError mit klarer Meldung. Gradientenreihenfolge nicht annehmen sortiert; nichts am Eingabespektrum verändern.

## Teil 2 – Oberfläche
Erweitere die vorhandene DOSY-Anbindung (nicht doppeln): Dialog „DOSY-Auswertung …“ mit Tabelle der Signale (δ, D, ±, R², Modell, ok/Grund), Komponentenliste (Gruppen, mit Radius falls möglich), Abklingkurven-Ansicht zum gewählten Signal (Messpunkte + Anpassung, logarithmisch umschaltbar) und der Diffusionskarte (δ horizontal wie im Spektrum, absteigend; log D vertikal; Komponentenmarker darüber). Export der Tabelle (CSV/Zwischenablage wie bei anderen Tabellen) und der Karte als Bild über den vorhandenen Bildexport. Auswahl/Parameter (Fenster, Modell, Toleranz) in `state()`/`restore()` speichern (alte Sitzungen laden weiter).

## Tests (zuerst; neue Dateien `tests/test_dosy_map.py`, `tests/test_dosy_map_view.py`, keine vorhandene Testdatei anfassen)
- Synthetik, fester Seed: Gemisch aus zwei Komponenten (D = 8e-10 und 2e-10 m²/s, mehrere Signale je Komponente) als Pseudo-2D-Array + Rauschen → `group` findet genau zwei Gruppen, D innerhalb 3 % bzw. 3 σ; Radius plausibel.
- Überlappendes Signal beider Komponenten → bi-exponentiell gewählt, beide D innerhalb 10 %; einzelnes Signal → mono (kein Überanpassen).
- Zu kleines Signal, D außerhalb des Bereichs, < 4 Punkte, NaN → wie oben.
- `map_image`: Maxima der Karte liegen bei den richtigen (δ, log D) innerhalb eines Gitterschritts.
- Ein Test über die Bruker-Testdaten in `tests/data`, falls dort ein DOSY liegt (sonst überspringen, ausdrücklich sagen). Dialog: öffnen, anpassen, Signal wählen, Karte, Sitzungs-Roundtrip.

## Arbeitsweise
- Du arbeitest direkt im Projektordner `D:\claude\aprogram` (Git, Python 3.14 in `.venv`, PySide6, pyqtgraph, numpy, scipy). Speichere alles dort, nicht als Chat-Codeblöcke.
- Tests zuerst. Bestehende Tests nicht ändern; hältst du einen für falsch, schreibe es ausdrücklich. `dosy.py` nur erweitern, wenn unvermeidbar (begründen).
- Kommentare, Oberfläche, Meldungen auf Deutsch; Texte über `tr`, englische Fassung in `peakwerk/i18n_en.py` (`tests/test_i18n_reste.py` bleibt grün). Kleine einfache Lösung, keine neuen Abhängigkeiten, `peakwerk/ir/vendor/` nicht ändern. Nicht committen, nicht pushen.
- Vereinfachungen markieren: `# shortcut: <Grenze>, <wann nachrüsten>`.
- scipy/nmrglue nur lazy importieren (`test_start_ohne_scipy`); in Tests auf `scipy.optimize.least_squares` patchen, nicht im nutzenden Modul. Nie in Messdatenordner schreiben.
- Prüfen: `D:\claude\aprogram\.venv\Scripts\python -m pytest <testdatei> -q`, am Ende `-m "not slow"`. Sage ehrlich, was du ausgeführt hast und was nicht.

## Fertig, wenn
Neue Tests und `-m "not slow"` grün. Antworte kurz: Dateien, Testergebnis, offene Punkte (besonders: was die Karte nicht auflösen kann).
