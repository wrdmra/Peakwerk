# Übergabe für den neuen Chat (Stand 20.12.2026)

## Arbeitsweise
- Externe KIs (DeepSeek: kleine reine Kerne; ChatGPT: größere Blöcke inkl. Oberfläche, Aufgaben in `docs/chatgpt/AUFGABE_*.md`) arbeiten direkt im Projektordner, committen/pushen nicht. Claude prüft Diff und volle Suite und committet lokal.
- Volle Suite: `.venv\Scripts\python -m pytest -q` (≈6–7 min, im Hintergrund). Letzter Stand: **869 passed, 2 skipped**.
- Regeln (siehe `CLAUDE.md`): Kommentare/Oberfläche/Commit-Texte deutsch; Vereinfachungen als `# shortcut: <Grenze>, <wann nachrüsten>`; `peakwerk/ir/vendor/` nicht ändern; nie in Messdatenordner schreiben; Startzeit schützen (scipy/nmrglue/gemmi lazy, `test_start_ohne_scipy`).
- Windows-Build **nicht lokal** (MSVC-Linker fehlt): `gh workflow run windows.yml --repo wrdmra/Peakwerk` (ohne Tag), Artefakt mit `gh run download <id>`, still installieren (`peakwerk-setup.exe /VERYSILENT /SUPPRESSMSGBOXES /NORESTART /CURRENTUSER /CLOSEAPPLICATIONS`), Rauchtest `PEAKWERK_SMOKE=1 peakwerk.exe D:\claude\aprogram\tests\data D:\claude\aprogram\tests\data\ir\aceton.jdx` (Installation unter `%LOCALAPPDATA%\Programs\aprogram\peakwerk.exe`). Tags/Releases nur auf ausdrücklichen Wunsch.

## Was seit Release v2.10.0 neu ist (alles in `docs/ROADMAP.md` ab „Ab 3.14.0“)
- DeepSeek-Kerne: `units.py`, `nmr/karplus.py`, `ms/adducts.py`, `chrom/metrics.py`, `cv/randles.py`, `xrd/lattice.py`, `thermal/kinetics.py`, `nmr/ab_system.py`, `ms/kendrick.py` – im Menü „Rechner“ und (seit Block 6) in den Ansichten Chrom, CV, Thermal, MS, CIF.
- ChatGPT Block 1 (gepusht, gebaut): Reiter „DC“, hkl-Zuordnung, Rechner-Dialog, Sitzung vollständig, Englisch vollständig.
- ChatGPT Blöcke 2–7 (lokal committet, **nicht gepusht, nicht gebaut**): DOSY (`nmr/dosy.py`, `nmr/dosy_map.py` mit Diffusionskarte), UV-Kalibrierung aus der Ansicht, Arrhenius aus Messreihe, Strukturvergleich (`cif/superpose.py`, `cif/graphmatch.py` mit echter Graphzuordnung), gemeinsame Basislinie (`baseline.py`, `baseline_dialog.py`) und Bandenentfaltung (`deconvolution.py`) in IR/Raman/UV/PL/XRD, Berichtskopf (`reporthead.py`, in PDF/LaTeX/DOCX), Kernanbindungen.
- ChatGPT Block 8 (Auslöschungsregeln mit Raumgruppe, Pulverindizierung `xrd/autoindex.py`, `xrd/autoindex_view.py`, `xrd/indexing.py`, `xrd/view.py`): **noch nicht committet**, im Arbeitsbaum; Suite mit diesen Dateien grün (869). Der Nutzer prüft sie selbst – vor dem Committen kurz fragen, ob er fertig ist.
- Von Claude (20.12.2026): ¹³C-Vorhersage (`nmr/hose.py`, Tabelle `nmr/data/hose13c.json.gz` aus NMRShiftDB2, Bau `tools/build_hose.py` mit RDKit, im Rechner-Dialog; MAE 3,05 ppm an 10 % zurückgehaltenen Molekülen); PubChem/COD gegen die echten Dienste geprüft, Fehler in `lookup.fetch_cod_cif` behoben (COD-Dateien beginnen mit `#`-Kommentaren); Startzeit gemessen (3.21 bewusst nicht umgesetzt).

## Roadmap-Stand
Erledigt: 3.14.0–3.18.0, 3.20.0. 3.19.0 teilweise (PubChem, COD ok). 3.21.0 gemessen, nicht umgesetzt. Offen, braucht Dateien/Geräte des Nutzers: nmrML/mzML gegen Schema oder Fremdprogramm, Numpress gegen Fremddatei, zweiter Windows-Rechner, echte ATR-/KBr-Spektren.

## Nicht geprüft / Risiken
- Code von ChatGPT/DeepSeek nur über Tests und Diff-Stichproben gelesen. **Keine der neuen Oberflächen im laufenden Programm angesehen** (DC, Rechner, hkl, Strukturvergleich, DOSY-Karte, Basislinie, Entfaltung, Berichtskopf, Kernanbindungen, Pulverindizierung).
- Mehrere neue Kerne nur synthetisch getestet (DOSY: kein echter Datensatz, Test übersprungen; Entfaltung: Bandenzahl bei echten, mehrdeutigen Spektren ungeprüft; Autoindex: nur Synthetik).
- ¹³C-Vorhersage: eigene Schalenschlüssel (kein echter HOSE-Code), ohne Stereochemie, Messwerte gemischt (meist CDCl3), Lizenz des Datensatzes vor Weitergabe prüfen (wie bei `bereiche.json`).
- Startzeit nach den neuen Reitern nur offscreen gemessen: Bau aller Ansichten 0,5 s, Import 0,8 s.
- `tests/test_cif.py::test_packung_und_torsionen_in_der_ansicht` wurde angepasst (Torsionstabelle hat zusätzliche H–C–C–H-Zeilen mit ³J).
- Berichtskopf: ob jeder PDF-Bericht den Kopf bekommt, nur über die gemeinsamen Helfer (`ui.py`, `series.py`, `publication_export.py`) angenommen.

## Nächste Schritte
1. Gründliche Fehlersuche im ganzen Programm (Prompt: `docs/PROMPT_OPUS_REVIEW.md`).
2. Pushen, Windows-Build von Hand, Artefakt installieren, Rauchtest, neue Oberflächen kurz ansehen.
3. Release (Version erhöhen, `docs/releases/vX.Y.Z.md`, Tag) nur auf ausdrücklichen Wunsch.
