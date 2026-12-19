# Aufgabe für ChatGPT: Bandenentfaltung mit automatischer Bandenzahl

Roadmap „Weitere Ideen“ (IR: Bandenentfaltung). `peakwerk/peakfit.py` (`fit_peaks(x, y, peaks, shape, baseline, bounds) -> FitResult`) passt eine vorgegebene Zahl Banden an. Es fehlt die Entfaltung überlappender Banden mit begründeter Bandenzahl und belastbaren Unsicherheiten – z. B. Amid-I-Bande (IR), Raman-Doppelbanden, überlappende XRD-Reflexe.

## Teil 1 – Kern `peakwerk/deconvolution.py` (neu, GUI-frei, scipy lazy)
- `seeds(x, y, smooth=None) -> list[dict]`: Startbanden aus den Minima der zweiten Ableitung (Savitzky–Golay, Fensterbreite aus der Datendichte abgeleitet) mit Lage, Höhe, Startbreite aus der Krümmung. Rauschen darf keine Schein-Startwerte erzeugen (Schwelle aus dem Rauschen der 2. Ableitung, MAD).
- `deconvolve(x, y, *, shape="voigt", baseline="linear", n_min=1, n_max=8, criterion="bic", region=None, bounds=None) -> DeconvResult`: passt für n = n_min…n_max an (Startwerte aus `seeds`, bei zu wenigen/zu vielen Seeds gekürzt bzw. aus Residuum-Maxima ergänzt), nutzt `fit_peaks`, wählt n nach AIC/BIC (Gauß-Rauschmodell, Parameterzahl korrekt je Profil) und liefert die Rangliste aller n, das beste Modell, Einzelbanden (Lage, Höhe, FWHM, Fläche, Flächenanteil in %, je mit Standardfehler), Residuum, R². Bänder, die zusammenfallen (Abstand < 0,3·FWHM) oder an eine Grenze laufen, werden als „instabil“ markiert, nicht still entfernt.
- Warnung (Feld `warnings`), wenn Δ(BIC) zwischen bestem und zweitbestem n < 2 (Bandenzahl nicht eindeutig) – Entfaltung ist mathematisch mehrdeutig, das Ergebnis muss das ehrlich sagen.
- Absteigende x-Achse (cm⁻¹) funktionieren; `region=(x1, x2)` schneidet vor der Anpassung; NaN/zu wenige Punkte → ValueError.

## Teil 2 – Oberfläche
Knopf „Entfalten …“ in IR, Raman und XRD (zuerst vorhandenen `open_peakfit`-Weg in `peakwerk/ir/view.py` und `peakfit_view.py` lesen und wiederverwenden, nicht doppeln). Dialog: Bereich (aus Zoom oder Eingabe), Profil, n_min/n_max, Kriterium; Anzeige: Kurve, Einzelbanden farbig gefüllt, Summe, Residuum darunter; Tabelle der Banden mit Fehlern; Ranglisten-Tabelle (n, BIC, ΔBIC) zum Umschalten auf ein anderes n; Warnungen sichtbar. Ergebnis als Peaktabelle exportierbar (vorhandenen Export nutzen) und in `state()`/`restore()` der Ansicht speicherbar (alte Sitzungen laden weiter).

## Tests (du schreibst sie zuerst: `tests/test_deconvolution.py`, `tests/test_deconvolution_view.py`)
- Synthetik mit festem Seed: zwei und drei überlappende Voigt-Banden (Abstand 1,2–2 FWHM) + Rauschen → richtiges n nach BIC, Lagen innerhalb 0,5 · Standardfehler-Größenordnung bzw. < 0,1·FWHM, Flächen < 5 % Abweichung. Eine einzelne Bande → n = 1 (kein Überanpassen). Reines Rauschen + Linie → keine Schein-Banden.
- Absteigende Achse, `region`, Fehlerfälle, Warnung bei mehrdeutigem n.
- Ein Test mit echtem Spektrum aus `tests/data` (z. B. ein vorhandenes IR-JCAMP), der nur prüft, dass es läuft, n im Bereich liegt und die Summe das Spektrum im Bereich auf < 2 % der Höhe trifft.
- Dialog: Öffnen, Anpassen, Umschalten auf anderes n, Sitzungs-Roundtrip.

## Arbeitsweise
- Du arbeitest direkt im Projektordner `D:\claude\aprogram` (Git, Python 3.14 in `.venv`, PySide6, pyqtgraph, numpy, scipy). Speichere alles dort, nicht als Chat-Codeblöcke.
- Tests zuerst. Bestehende Tests nicht ändern; `peakfit.py` nur erweitern, wenn unvermeidbar (dann begründen, bestehende `test_peakfit*.py` müssen grün bleiben).
- Kommentare, Oberfläche, Meldungen auf Deutsch; Texte über `tr` und englische Fassung in `peakwerk/i18n_en.py` (`tests/test_i18n_reste.py` bleibt grün). Kleine einfache Lösung, keine neuen Abhängigkeiten, `peakwerk/ir/vendor/` nicht ändern. Nicht committen, nicht pushen.
- Vereinfachungen markieren: `# shortcut: <Grenze>, <wann nachrüsten>`.
- scipy lazy importieren (`test_start_ohne_scipy`); in Tests auf `scipy.optimize.least_squares` patchen, nicht im nutzenden Modul. Nie in Messdatenordner schreiben.
- Prüfen: `D:\claude\aprogram\.venv\Scripts\python -m pytest <testdatei> -q`, am Ende `-m "not slow"`. Sage ehrlich, was du ausgeführt hast und was nicht.

## Fertig, wenn
Neue Tests und `-m "not slow"` grün. Antworte kurz: Dateien, Testergebnis, offene Punkte (besonders: wo die Bandenzahl nicht eindeutig war).
