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
