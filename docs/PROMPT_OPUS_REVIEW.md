# Prompt für Opus: Fehlersuche im ganzen Programm

Du arbeitest an Peakwerk (`D:\claude\aprogram`, PySide6, Python 3.14 in `.venv`, GitHub `wrdmra/Peakwerk`, Branch `main`). Lies zuerst `CLAUDE.md` und `docs/UEBERGABE_NEUER_CHAT.md`. Sprache mit mir: Deutsch, kurz, Rückfragen nur wenn wirklich nötig.

**Auftrag:** Durchsuche das ganze Programm gründlich auf Fehler und Schwächen und behebe sie. Schwerpunkt ist alles, was seit Release v2.10.0 neu ist (Liste in der Übergabe) – diesen Code hat nie jemand im laufenden Programm gesehen, er stammt größtenteils von ChatGPT/DeepSeek und wurde nur über Tests und Stichproben geprüft. Danach der Rest.

**Vorgehen:**
1. Volle Suite im Hintergrund starten (`.venv\Scripts\python -m pytest -q`, ~7 min); Ausgangsstand 869 passed, 2 skipped.
2. Neuen Code lesen, nicht nur Tests laufen lassen: Randfälle (leere/NaN-/absteigende Daten, Division durch 0, Einheiten), Sitzung (`state()`/`restore()`: alte `.aprog` ohne neue Schlüssel müssen laden), Rückgängig, Hintergrund-Threads (Dialoge dürfen nicht einfrieren, nach Schließen nichts mehr schreiben), fehlende Übersetzungen (`tr`, `i18n_en.py`), Startzeit (scipy/nmrglue/gemmi/rdkit nur lazy; `test_start_ohne_scipy`), Schreibzugriffe auf Messdatenordner, Datei-/Netzzugriffe ohne Fehlerbehandlung, Lizenz-/Datenhinweise.
3. Die neuen Oberflächen **wirklich bedienen** (offscreen mit `QT_QPA_PLATFORM=offscreen` und Screenshot/`grab()`, oder echtes Fenster): DC, Rechner (alle Einträge), hkl + Raumgruppe + „Zelle bestimmen“, Strukturvergleich (3D-Überlagerung), DOSY-Auswertung/Karte, Basislinie-Dialog in IR/Raman/UV/PL/XRD, Entfalten, Berichtskopf (PDF/LaTeX/DOCX ausgeben und öffnen), Anbindungen in Chrom/CV/Thermal/MS/CIF, ¹³C-Vorhersage. Layout-Fehler, abgeschnittene Texte, tote Knöpfe, Absturz beim Schließen melden und beheben.
4. Fachlich gegenprüfen, wo möglich mit Handrechnung/Literaturwert: Stejskal–Tanner/Stokes–Einstein, Kissinger/Ozawa, Randles–Ševčík, Karplus, Kendrick, Auslöschungsregeln und M20, BIC-Auswahl der Entfaltung, arPLS-Basislinie, ¹³C-Vorhersage (z. B. Ethylacetat, Acetophenon, Toluol, Cyclohexanon).
5. Statische Prüfung: `python -m compileall peakwerk`, ungenutzte Importe, tote Dateien, doppelte Logik zwischen den neuen Modulen (z. B. Basislinie vs. `nmr/baseline.py`, Fit-Funktionen), Texte mit `tr(f"…")` (f-Strings in `tr` sind ein bekanntes Muster für Fehler).

**Regeln:** Ursache beheben, nicht Symptom; kleine Änderungen; jede Korrektur mit Test; `peakwerk/ir/vendor/` nicht ändern; Kommentare/Oberfläche/Commit-Texte deutsch; Vereinfachungen als `# shortcut: <Grenze>, <wann nachrüsten>`; nie in Messdatenordner schreiben; keine neuen Abhängigkeiten. Nicht lokal als Windows-Build bauen (MSVC-Linker fehlt).

**Ablauf am Ende (ohne Rückfrage, in dieser Reihenfolge):**
1. Volle Suite grün (Zahlen nennen), Fehlerliste mit Datei:Zeile und was behoben bzw. bewusst offen gelassen wurde, in `docs/FEHLERSUCHE_2026-12.md` festhalten.
2. Lokal committen (kleine thematische Commits, `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`), `git push origin main`.
3. Windows-Build von Hand starten: `gh workflow run windows.yml --repo wrdmra/Peakwerk` (ohne Tag), Lauf beobachten, Artefakt laden (`gh run download <id>`), still installieren (`peakwerk-setup.exe /VERYSILENT /SUPPRESSMSGBOXES /NORESTART /CURRENTUSER /CLOSEAPPLICATIONS`), Rauchtest `PEAKWERK_SMOKE=1` (Argumente siehe Übergabe) und kurz sagen, ob er läuft.
4. Tags/Releases nur auf ausdrücklichen Wunsch.

Berichte ehrlich, was du geprüft und was du nicht geprüft hast.
