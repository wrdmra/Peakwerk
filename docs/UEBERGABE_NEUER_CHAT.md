# Übergabe für den neuen Chat (Stand 19.12.2026)

## Prompt zum Einfügen
Du arbeitest an Peakwerk (`D:\claude\aprogram`, PySide6, Python 3.14 in `.venv`, GitHub `wrdmra/Peakwerk`, Branch `main`). Lies zuerst `D:\claude\aprogram\CLAUDE.md` und `docs/UEBERGABE_NEUER_CHAT.md`, dann `docs/ROADMAP.md` (Abschnitt „Ab 3.14.0“). Sprache mit mir: Deutsch, kurz. Stand: Alles seit Release v2.10.0 liegt **lokal committet, aber nicht gepusht, nicht gebaut, nicht installiert**. Nächster Schritt: die offenen Punkte unten prüfen/abarbeiten, danach pushen, GitHub-Windows-Build von Hand starten (`gh workflow run windows.yml --repo wrdmra/Peakwerk`, ohne Tag), Artefakt laden, still installieren und Rauchtest. Tags/Releases nur auf ausdrücklichen Wunsch. Nicht lokal bauen (MSVC-Linker fehlt).

## Arbeitsweise
- Externe KIs (DeepSeek, GitHub Copilot, ChatGPT) arbeiten direkt im Projektordner (Dateien lesen/ändern/anlegen, Tests ausführen), nicht committen/pushen. Ich baue Gerüst (Stub mit `raise NotImplementedError`) + Tests + Aufgabendatei (`docs/deepseek/`, `docs/chatgpt/`, früher `docs/copilot/`), prüfe vorab mit einer temporären Referenzlösung, dass die Tests erfüllbar sind, danach prüfe ich Diff + volle Suite und committe lokal.
- Volle Suite: `.venv\Scripts\python -m pytest -q` (≈6 min, im Hintergrund, PowerShell-Aufruf allein in einer Antwort). Letzter Stand: **809 passed**.
- Regeln: Kommentare/Oberfläche/Commit-Texte deutsch; Vereinfachungen als `# shortcut: <Grenze>, <wann nachrüsten>`; `peakwerk/ir/vendor/` nicht ändern; nie in Messdatenordner schreiben; Startzeit schützen (scipy/nmrglue lazy). Commit-Abschluss `Co-Authored-By: Claude Sonnet 5.5 <noreply@anthropic.com>`.
- Installieren: `dist\peakwerk-setup.exe /VERYSILENT /SUPPRESSMSGBOXES /NORESTART /CURRENTUSER /CLOSEAPPLICATIONS`; Rauchtest `PEAKWERK_SMOKE=1 peakwerk.exe D:\claude\aprogram\tests\data D:\claude\aprogram\tests\data\ir\aceton.jdx`; Installation unter `%LOCALAPPDATA%\Programs\aprogram\peakwerk.exe`. Heruntergeladene Installer per SHA-256 prüfen (Download kann abbrechen).

## Was seit v2.10.0 neu (lokal) ist
- Reine Kerne (DeepSeek): `units.py`, `nmr/karplus.py`, `ms/adducts.py`, `chrom/metrics.py`, `cv/randles.py`, `xrd/lattice.py`, `thermal/kinetics.py`, `nmr/ab_system.py`, `ms/kendrick.py`; Tests `tests/test_*` dazu.
- ChatGPT: DC-Laufmittelrechner als Reiter „DC“ (`peakwerk/dc/core.py`, `view.py`, `data/solvents.json`, aus `docs/chatgpt/DC_Laufmitteloptimierung_v5.xlsx`; `--add-data` in `windows.yml` ergänzt, **im `aprogram-notizen/build_windows.ps1` prüfen**), hkl-Zuordnung (`xrd/indexing.py`, Spalte „hkl“ in der PXRD-Tabelle), Menü „Rechner“ (`peakwerk/calcdialog.py`), Sitzung vollständig (3.16.0), Englisch vollständig (3.17.0, `tests/test_i18n_reste.py`).
- Roadmap: 3.14.0–3.14.4 hier umgesetzt; offen sind 3.15 (Werkzeuge an Messdaten anbinden), 3.18 (Strukturvergleich ausbauen), 3.19 (Echtprüfung, braucht echte Dienste/Geräte), 3.20 (¹³C-Vorhersage, wartet auf Datenentscheidung), 3.21 (Startzeit, lazy `MODULES`). ROADMAP-Tabelle noch nicht auf „erledigt“ gesetzt für 3.14.x/3.16/3.17.

## Nicht geprüft / Vorsicht
- ChatGPTs und DeepSeeks Code nur über Tests und Stichproben gelesen, nicht vollständig. DC-Sollwerte der Tests stammen aus den Zellwerten der Excel-Tabelle; die Tabelle selbst wurde nicht in Excel/LibreOffice neu gerechnet. Ob ChatGPT zusätzliche Eingaben gerechnet hat, steht in `tests/test_dc_core.py` (Diff ansehen).
- `kinetics._pruefe` lehnt **jede** doppelte Peaktemperatur ab (Docstring: nur wenn alle gleich).
- Nichts davon wurde im laufenden Programm von Hand angesehen (Oberflächen DC, Rechner, hkl, Englisch). Startzeit (~2,5 s) nach den Änderungen nicht neu gemessen (`test_start_ohne_scipy` grün).
- Nur-Test-Stand: PubChem/COD nur gegen Testantworten, nmrML/mzML nicht gegen Fremdprogramme, zweiter Windows-Rechner und echte ATR/KBr-Spektren ungeprüft.
- Datenentscheidung offen: ¹³C-Vorhersage (welche Verschiebungstabelle, AILSA oder nmrshiftdb2).

## Vorschlag für die nächsten Schritte
1. Diff der ChatGPT-Dateien (`dc/`, `calcdialog.py`, `i18n*.py`, `session.py`) in Ruhe lesen; `build_windows.ps1` um `dc/data` ergänzen.
2. README/Roadmap aktualisieren (neue Reiter/Werkzeuge, 3.14–3.17 erledigt).
3. Pushen, Windows-Build von Hand, installieren, Rauchtest, Programm kurz ansehen (Reiter DC, Rechner, Englisch).
4. Danach 3.15 und 3.18; Release nur auf Wunsch.
