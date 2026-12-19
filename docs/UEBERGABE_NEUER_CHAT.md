# Übergabe für den neuen Chat (Stand 19.12.2026, abends)

## Prompt zum Einfügen
Du arbeitest an Peakwerk (`D:\claude\aprogram`, PySide6, Python 3.14 in `.venv`, GitHub `wrdmra/Peakwerk`, Branch `main`). Lies zuerst `D:\claude\aprogram\CLAUDE.md` und `docs/UEBERGABE_NEUER_CHAT.md`, dann `docs/ROADMAP.md` (Abschnitt „Ab 3.14.0“). Sprache mit mir: Deutsch, kurz. Stand: `main` ist bis Commit `250160a` gepusht, gebaut (GitHub-Lauf 50487794122) und bei mir installiert (Rauchtest ok). **Zwei weitere Commits (`64fe2fc`, `0e5f527`: ChatGPT-Block 2, 816 Tests grün) liegen nur lokal.** Nächster Schritt (so war es geplant): erst weiter mit ChatGPT/DeepSeek-Aufgaben füllen und prüfen, **morgen** alles pushen und den Windows-Build von Hand starten (`gh workflow run windows.yml --repo wrdmra/Peakwerk`, ohne Tag), Artefakt laden (`gh run download <id>`), still installieren, Rauchtest. Tags/Releases nur auf ausdrücklichen Wunsch. Nicht lokal bauen (MSVC-Linker fehlt).

## Arbeitsweise
- Externe KIs (DeepSeek: kleine reine Kerne; ChatGPT und GitHub Copilot: größere Blöcke inkl. Oberfläche) arbeiten direkt im Projektordner (Dateien lesen/ändern/anlegen, Tests ausführen), nicht committen/pushen. Ich baue Gerüst (Stub mit `raise NotImplementedError`) + Tests + Aufgabendatei (`docs/deepseek/`, `docs/chatgpt/`), prüfe vorab mit einer temporären Referenzlösung, dass die Tests erfüllbar sind, prüfe danach Diff + volle Suite und committe lokal. Der Nutzer schreibt die Prompts an die KIs selbst (kurz: „Lies `docs/chatgpt/AUFGABE_<name>.md` … setze vollständig um, Tests selbst ausführen, nicht committen/pushen“); nacheinander geben, nicht parallel (gemeinsame Dateien: `app.py`, `i18n_en.py`, `README.md`, `session.py`).
- Volle Suite: `.venv\Scripts\python -m pytest -q` (≈5–6 min, im Hintergrund; PowerShell-Aufruf allein in einer Antwort). Letzter Stand: **816 passed**.
- Regeln: Kommentare/Oberfläche/Commit-Texte deutsch; Vereinfachungen als `# shortcut: <Grenze>, <wann nachrüsten>`; `peakwerk/ir/vendor/` nicht ändern; nie in Messdatenordner schreiben; Startzeit schützen (scipy/nmrglue lazy). Commit-Abschluss `Co-Authored-By: Claude Sonnet 5.5 <noreply@anthropic.com>`.
- Installieren: `dist\peakwerk-setup.exe /VERYSILENT /SUPPRESSMSGBOXES /NORESTART /CURRENTUSER /CLOSEAPPLICATIONS` (Artefakt `peakwerk-windows\dist\peakwerk-setup.exe`); Rauchtest `PEAKWERK_SMOKE=1` mit Argumenten `D:\claude\aprogram\tests\data D:\claude\aprogram\tests\data\ir\aceton.jdx`; Installation unter `%LOCALAPPDATA%\Programs\aprogram\peakwerk.exe`.

## Was seit Release v2.10.0 neu ist
- Reine Kerne (DeepSeek): `units.py`, `nmr/karplus.py`, `ms/adducts.py`, `chrom/metrics.py`, `cv/randles.py`, `xrd/lattice.py`, `thermal/kinetics.py`, `nmr/ab_system.py`, `ms/kendrick.py`.
- ChatGPT Block 1 (gepusht, gebaut, installiert): Reiter „DC“ (`peakwerk/dc/`, Daten `dc/data/solvents.json` aus `docs/chatgpt/DC_Laufmitteloptimierung_v5.xlsx`), hkl-Zuordnung (`xrd/indexing.py`, Spalte „hkl“), Menü „Rechner“ (`calcdialog.py`), Sitzung vollständig (3.16.0), Englisch vollständig (3.17.0, `tests/test_i18n_reste.py`).
- ChatGPT Block 2 (nur lokal, noch nicht gebaut): DOSY aus Bruker-Pseudo-2D mit `difflist` (`nmr/dosy.py`: `is_dosy`, `parameters`, `load`, `spectrum_rows`), UV-Knopf „Zur Kalibriergeraden hinzufügen“ (`uv/view.py`), Temperatur/k je Probe der Messreihe für Arrhenius (`series.py`, `series_view.py`), Strukturvergleich (`cif/superpose.py`, `cif/superpose_dialog.py`, `cif/structure_plot.py`: Zuordnung über Bindungsgerüst, Atom-Tabelle, 3D-Überlagerung, zwei Verfeinerungen vergleichen) (Roadmap 3.15, 3.18).
- Roadmap noch offen: 3.19 (Echtprüfung, braucht echte Dienste/Geräte), 3.20 (¹³C-Vorhersage, Datenentscheidung: AILSA oder nmrshiftdb2), 3.21 (Startzeit: erst messen, dann lazy `MODULES`). Die ROADMAP-Tabelle steht für 3.14.x/3.15/3.16/3.17/3.18 noch auf „Gerüst liegt bereit“ und muss auf „erledigt“ gesetzt werden.

## Nicht geprüft / Risiken
- Code von ChatGPT/DeepSeek nur über Tests und Diff-Stichproben gelesen, nicht vollständig. Keine der neuen Oberflächen (DC, Rechner, hkl, Englisch, Strukturvergleich, DOSY-/UV-/Arrhenius-Anbindung) im laufenden Programm angesehen.
- DC: Sollwerte stammen aus den gespeicherten Zellwerten der Excel-Tabelle; Tabelle nicht neu gerechnet.
- DOSY: nur synthetisch getestet; verlangt ausdrückliche Gradienteneinheit (T/m oder G/cm im `difflist`-Text oder Parameter wie `DIFLISTUNIT`), echte TopSpin-Dateien haben das oft nicht → dann Meldung „Gradienteneinheit fehlt“. δ = P30, Δ = D20 passen zu `stebpgp1s`, andere Pulsprogramme ungeprüft.
- Strukturvergleich: Zuordnung über das Bindungsgerüst ist einfach (Symmetrie/Ringe nicht eindeutig, als `# shortcut:` markiert).
- `kinetics._pruefe` lehnt jede doppelte Peaktemperatur ab (Docstring: nur wenn alle gleich).
- Startzeit (~2,5 s) nach den neuen Reitern nicht neu gemessen (`test_start_ohne_scipy` grün). PubChem/COD nur gegen Testantworten, nmrML/mzML nicht gegen Fremdprogramme, zweiter Windows-Rechner und echte ATR/KBr-Spektren ungeprüft.

## Nächste Schritte
1. Wenn der Nutzer weitere ChatGPT/DeepSeek-Blöcke will: Aufgaben mit Gerüst+Tests schreiben (Kandidaten: 3.21 Startzeit nach Messung, Roadmap-Ideen in `docs/ROADMAP.md`, „Weitere Ideen“), nacheinander, jeweils Diff + volle Suite prüfen, lokal committen.
2. Morgen: ROADMAP-Tabelle und README aktualisieren, pushen, Windows-Build von Hand, Artefakt laden, still installieren, Rauchtest, neue Oberflächen kurz ansehen.
3. Release (Version erhöhen, `docs/releases/vX.Y.Z.md`, Tag) nur auf ausdrücklichen Wunsch.
