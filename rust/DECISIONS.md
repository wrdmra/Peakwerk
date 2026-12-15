# Entscheidungen zur Rust-Portierung

## ADR-001: Rechenkerne nach Rust, Oberfläche bleibt PySide6
Status: angenommen (2026-12-09)
Context: rust-anything prüft Bibliotheken, Kommandozeilen und Server gegen das Original, keine Oberflächen. Die
Oberfläche (view.py-Dateien, app.py, etwa 6.000 Zeilen) hängt an PySide6 und pyqtgraph, für die es in Rust nichts
Gleichwertiges gibt.
Decision: Alle Rechenkerne (core-Module aller 14 Methoden, NMR-Hilfsmodule, CIF, Sitzung soweit ohne GUI) werden
Stück für Stück nach Rust portiert und gegen die aufgezeichneten Fälle geprüft. Die Oberfläche bleibt Python.
Consequences: Kein reines Rust-Programm; eine neue Rust-Oberfläche wäre eine eigene, spätere Entscheidung.

## ADR-002: Genauigkeit
Status: angenommen (2026-12-09)
Context: Fließkommazahlen werden in Rust selten bitgleich (Rechenreihenfolge, Mathe-Bibliothek).
Decision: Relative Abweichung bis 1e-9 (`--float-tolerance 1e-9`). Ganze Zahlen und Texte (Berichts- und
Experimentalzeilen) exakt gleich.
Consequences: Iterative Anpassungen (least_squares) können mehr abweichen; dafür ist eine eigene Entscheidung nötig.

## ADR-003: Dateiformate bleiben
Status: angenommen (2026-12-09)
Decision: `.aprog`, IR-/NMR-Bibliotheken (JSON) und alle Exporte (CSV, JCAMP, intrng) bleiben unverändert lesbar
und gleich geschrieben.

## ADR-004: Arbeitsort
Status: angenommen (2026-12-09)
Decision: Lokaler Branch `rust-port` (von `kristall-olex2`), Rust-Teile unter `rust/`. Nichts wird hochgeladen.

## ADR-005: Haltepunkte
Status: angenommen (2026-12-09)
Decision: Nach jedem Teil mit bestandenem `gate` ein kurzer Bericht; weiter erst nach OK des Nutzers.
Reihenfolge der leichten Teile: nmr/phase (vorhanden), chrom, cd, ir, raman, epr, pl, uv.

## ADR-006: Dauerhafter Zustand der Teile
Status: angenommen (2026-12-09)
Decision: Jeder Teil mit `--end-state bindings`: die Python-Oberfläche ruft den Rust-Kern dauerhaft auf. Die
Python-Fassung bleibt als Rückfall, bis alle Teile portiert sind; ihr Löschen ist eine eigene Entscheidung.

## ADR-007: Eigener Bruker-/JCAMP-Leser statt nmrglue
Status: angenommen (2026-12-09)
Decision: Leser für acqus/procs, fid/ser, 1r/2rr samt Digitalfilter in Rust, FFT mit `rustfft`. Geprüft gegen
nmrglue mit den echten Daten aus `tests/data`.

## ADR-008: Ersatz für scipy
Status: angenommen (2026-12-09)
Decision: find_peaks, peak_widths, ndimage-Filter und linear_sum_assignment selbst nach der Formel; Nachbarsuche
mit `kiddo`; eigene 3D-Hülle; least_squares mit `levenberg-marquardt`.
Consequences: Ergebnisse von Kurvenanpassungen dürfen relativ bis 1e-6 abweichen (Ausnahme zu ADR-002).

## ADR-009: Ein gemeinsames Rust-Modul im Build
Status: angenommen (2026-12-09)
Decision: Alle Teile werden zu einem Modul `peakwerk_rs` zusammengefasst und wie phase-rs in
`.github/workflows/windows.yml` gebaut. Gemeinsames (Peaksuche, Leser) gibt es nur einmal.

## ADR-010: Zahlenfelder
Status: angenommen (2026-12-09)
Decision: `ndarray` in Rust, Austausch mit Python über das PyO3-Paket `numpy`.

## ADR-011: Array-Funktionen über Listen prüfbar machen
Status: angenommen (2026-12-09)
Context: rust-anything zeichnet keine numpy-Arrays als Argumente auf und die Bindings geben keine Arrays zurück.
Decision: Kernfunktionen, die Arrays nehmen, beginnen mit `np.asarray(..., dtype=float)` und nehmen so auch Listen.
Aufgezeichnet wird mit echten Messdaten als Listen (`record --inputs`). Funktionen, die Arrays an die Oberfläche
zurückgeben (z. B. Dateileser `load`), bleiben vorerst in Python (`bridge --keep`).
Consequences: Kleine Änderung am Python-Original; die Rust-Seite nimmt `Vec<f64>`.
