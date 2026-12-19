# Aufgabe für ChatGPT: gemeinsame Basislinienkorrektur für IR, Raman, UV, PL, XRD

Roadmap „Weitere Ideen“ (IR/Raman: Basislinie) und 3.2.0 (gemeinsame Bausteine). Bisher hat nur NMR eine Basislinie (`peakwerk/nmr/baseline.py`), IR/Raman/XRD/UV/PL haben je eigene oder keine einfache Korrektur. Ziel: ein gemeinsamer, GUI-freier Kern und eine Anbindung in den Ansichten.

## Teil 1 – Kern `peakwerk/baseline.py` (neu, nur numpy; scipy nur lazy)
- `estimate(x, y, method="arpls", *, lam=1e5, order=3, ratio=1e-3, max_iter=50, anchors=None, exclude=None) -> np.ndarray` liefert die Basislinie (gleiche Länge wie `y`).
- Verfahren: `"arpls"` (asymmetric reweighted penalized least squares, Baek 2015, dünnbesetzte Matrizen, `scipy.sparse` lazy), `"poly"` (iterative Polynomanpassung mit Ausreißerabwurf, `order`), `"anchors"` (Spline/lineare Interpolation durch vom Nutzer gesetzte Stützpunkte `anchors=[(x, y), ...]`).
- `exclude=[(x1, x2), ...]`: Bereiche (z. B. bekannte Banden), die für die Anpassung nicht zählen (Gewicht 0); Basislinie wird dort interpoliert.
- Ungleichmäßig oder absteigend sortierte x-Achse (IR in cm⁻¹ absteigend) muss funktionieren. NaN in `y` → ValueError mit klarer Meldung; weniger als 10 Punkte → ValueError.
- `subtract(x, y, **kw) -> (y_korr, basis)`.
- Nie `y` verändern (Kopie).

## Teil 2 – Anbindung
Menüpunkt/Knopf „Basislinie …“ in den Ansichten IR, Raman, UV, PL, XRD (jeweils dort, wo schon die Peaktabelle/Messkurve liegt; zuerst vorhandenen Code lesen, Muster der bestehenden Knöpfe und `undo.py` übernehmen). Ein gemeinsamer Dialog `peakwerk/baseline_dialog.py`: Verfahren wählen, Parameter, Ausschlussbereiche eintragen, Vorschau (Basislinie gestrichelt über der Kurve), „Übernehmen“ (Rückgängig muss funktionieren) und „Abbrechen“. Gewählte Einstellung in `state()`/`restore()` der jeweiligen Ansicht speichern (alte Sitzungen ohne den Eintrag müssen weiter laden). Rohdaten in der Datei nie verändern; korrigierte Kurve nur im Speicher/Export.

## Tests (du schreibst sie zuerst, neue Dateien `tests/test_baseline.py`, `tests/test_baseline_dialog.py`)
- Synthetik: Gauß-Banden + bekannte Polynom-/Exponential-Basislinie + Rauschen (fester Seed): Restfehler der Basislinie unter 2 % der Bandenhöhe; Banden werden nicht „weggefressen“ (Fläche nach Korrektur ≥ 98 % der wahren).
- `exclude` und `anchors` wirken; absteigende x-Achse; NaN/zu kurz → ValueError; Eingabe bleibt unverändert.
- Dialog: Vorschau, Übernehmen, Rückgängig, Sitzungs-Roundtrip in mindestens IR und XRD (Muster: vorhandene GUI-Tests, `QApplication.instance() or QApplication([])`).

## Arbeitsweise
- Du arbeitest direkt im Projektordner `D:\claude\aprogram` (Git, Python 3.14 in `.venv`, PySide6, pyqtgraph, numpy, scipy). Speichere alles dort, nicht als Chat-Codeblöcke.
- Tests zuerst. Bestehende Tests nicht ändern; hältst du einen für falsch, schreibe es ausdrücklich.
- Kommentare, Oberfläche, Meldungen auf Deutsch; Texte der Oberfläche über `tr` (englische Übersetzung in `peakwerk/i18n_en.py` ergänzen; `tests/test_i18n_reste.py` muss grün bleiben). Kleine einfache Lösung, keine neuen Abhängigkeiten, `peakwerk/ir/vendor/` nicht ändern. Nicht committen, nicht pushen.
- Vereinfachungen markieren: `# shortcut: <Grenze>, <wann nachrüsten>`.
- scipy/nmrglue nur lazy importieren (`test_start_ohne_scipy`). Nie in Messdatenordner schreiben.
- Prüfen: `D:\claude\aprogram\.venv\Scripts\python -m pytest <testdatei> -q`, am Ende `-m "not slow"`. Sage ehrlich, was du ausgeführt hast und was nicht.

## Fertig, wenn
Neue Tests und `-m "not slow"` grün. Antworte kurz: Dateien, Testergebnis, offene Punkte.
