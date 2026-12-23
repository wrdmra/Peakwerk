# Peakwerk – Hinweise für Claude

PySide6-Desktopprogramm (pyqtgraph, numpy, scipy, nmrglue, gemmi; Python 3.14 in `.venv`) zur Auswertung von NMR
(Bruker 1D/2D, Relaxation), IR, Raman, UV, PL, Abklingzeit, CD, EPR, CV, TGA/DSC, MS/LC-MS, HPLC/GC, PXRD, DLS und
Kristallstrukturen (CIF). Oberfläche an TopSpin angelehnt. Funktionen je Methode: `README.md` (nur den Abschnitt lesen).
Version in `peakwerk/__init__.py` **und** `pyproject.toml`. Planung: `docs/ROADMAP.md`; Dateiformate `docs/FORMATE.md`;
Abnahmen `docs/VALIDIERUNG.md`. Alte Übergabe `../aprogram-notizen/UEBERGABE.md` (Namen dort noch `aprogram`).

## Aufbau
- `peakwerk/<methode>/core.py` rechnet ohne GUI, `view.py` ist die Oberfläche. Neue Methode: Widget mit `title` und
  `open_path(path)`, in `MODULES` in `peakwerk/app.py` eintragen.
- NMR ist am größten: `nmr/core.py` (1D), `core2d.py`, `relax.py`, `literature.py`, `fragments.py`, `simulate.py`,
  `bruker.py`, `phase/acme.py`; Oberflächen `view.py`, `view2d.py`, `assign_view.py`.
- Übergreifend in `peakwerk/`: `app.py` (Hauptfenster; Methodengruppen als Mixins in `app_*.py`,
  beim NMR-Reiter `nmr/view_*.py`), `session.py` (`.aprog`-JSON), `migration.py`, `series.py`
  (Messreihen), `substances.py`, `candidates.py`, `chem.py` (SMILES), `publication*.py`, `style.py`, `display.py`.
- `rust/{phase,ms,cif,fit}-rs`: PyO3-Ports (mit rust-anything, gegen Python geprüft), `rust/common` gemeinsam. Python
  importiert sie optional (`try: import x_rs` → sonst Python-Fassung). Details `rust/MAP.md`, `rust/DECISIONS.md`.
  Änderung am Python-Original → `rust-anything record` und `gate` für das Modul.
- Tests mit echten Daten aus `tests/data`. BMRB-Referenzen liegen in `../aprogram_refdata` (oder `PEAKWERK_REFDATA`).

## Regeln
- **Tests:** `.venv/Scripts/python -m pytest -q` (mehrere Minuten, im Hintergrund starten); zwischendurch
  `-m "not slow"` (ohne Tests, die das Hauptfenster bauen). Vor jedem Commit alles grün.
- `peakwerk/ir/vendor/` ist eine Kopie aus wrdmra/ir: **nicht ändern**.
- Kommentare, Oberfläche und Commit-Texte auf Deutsch.
- Vereinfachungen markieren: `# shortcut: <Grenze>, <wann nachrüsten>` (die Roadmap baut darauf auf).
- Nie in Bruker- oder andere Messdatenordner schreiben; speichern nur per Dateidialog oder in den Benutzerdatenordner.
- Kein dekompilierter Bruker-Code; nur aus Formeln, Parametern und Dateiformaten neu umsetzen.
- Code mit `\n`/`\t` mit dem Edit-Tool einfügen, nicht per Heredoc-Python (wird sonst echter Zeilenumbruch).
- Neue Abhängigkeit nur, wenn sie im PyInstaller-Build (`.github/workflows/windows.yml`) funktioniert.
- Rust nur, wo eine Messung einen Gewinn zeigt.
- Startzeit (~2,5 s): scipy/nmrglue nur lazy importieren (`test_start_ohne_scipy`), `style.sheet` erst nach dem Fensterbau.

## Bauen und Release
- Lokal (≈10 min): `powershell -ExecutionPolicy Bypass -File ..\aprogram-notizen\build_windows.ps1` → Rust-Module,
  PyInstaller, Rauchtest (`PEAKWERK_SMOKE=1`), `dist/peakwerk-windows.zip`, `dist/peakwerk-setup.exe`. Modulliste im
  Skript muss zu `windows.yml` passen.
- Still installieren: `dist\peakwerk-setup.exe /VERYSILENT /SUPPRESSMSGBOXES /NORESTART /CURRENTUSER /CLOSEAPPLICATIONS`.
- GitHub-Workflow läuft nur bei Tag `v*` oder von Hand. Release: Version erhöhen, `docs/releases/vX.Y.Z.md`, Commit,
  Tag, push.

## Testfallen
- GUI-Tests: `QApplication.instance() or QApplication([])`, sonst endet Qt stumm (Code 127).
- Nach `QTest.keyClick` mit Strg/Umschalt `keyRelease`, sonst wählen spätere Tests nichts aus.
- scipy in Tests auf `scipy.optimize.least_squares` patchen, nicht im nutzenden Modul (Lazy Imports).
- `SHEET` in `style.py` ist ein f-String: Platzhalter als `{{name}}`.
- `SpectrumPlot` braucht `CacheNone`; Splitter `setChildrenCollapsible(False)`.

Commit-Abschluss: `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.
