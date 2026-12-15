# Rust-Portierung von peakwerk – Karte

Ursprüngliches Ziel: alle Rechenkerne in Rust, Oberfläche bleibt PySide6 (ADR-001). Entscheidungen: `DECISIONS.md`
(ADR-001 bis 011).

**Stand 15. Dezember 2026: nur noch, was spürbar schneller ist.** Eine Rust-Funktion bleibt nur eingebunden, wenn sie
mindestens 1,2× schneller ist als die Python-Fassung UND pro Benutzeraktion spürbar Zeit spart (grob ab 20 ms, oder
bei jedem Ziehen/Neuzeichnen). Gemessen mit Aufruf wie im Programm, Übergang Python↔Rust eingerechnet. Am 15.12.
neu gemessen: 13 Crates sparten unter 20 ms (sechs waren mit Rust sogar langsamer) und wurden entfernt: chrom, cd,
cv, epr, pl, uv, xrd, raman, thermal, ir, nmr, nmrspec, nmrlit. Früher entfernt: decay-rs, chem-rs, nmr2d-rs,
bruker-rs. Der vollständige Stand aller Ports liegt im Branch `rust-port-archiv`.

## Eingebunden
| Teil | Rust-Funktionen (gemessen 15.12.2026) |
|---|---|
| peakwerk/nmr/phase/ | rust/phase-rs: acme (2,6–3,3×, spart 250–385 ms je Laden/Autophase) |
| peakwerk/decay/ | rust/fit-rs (von Hand): Löser von `fit`, eigener Levenberg-Marquardt mit Grenzen (bis 5×, spart bis 37 ms bei jedem Verschieben des Fit-Bereichs); geprüft nach der vereinbarten Regel statt gegen scipys Endpunkt: χ² nicht schlechter, Parameter innerhalb max(1e-5 relativ, 1 % ihrer Unsicherheit), tests/test_fit.py |
| peakwerk/ms/ | rust/ms-rs: nur pick (6,7× bei 200 000 Punkten, spart 500 ms je Laden) |
| peakwerk/cif/ | rust/cif-rs: nur parse und loops (11,7× beim Lesen einer 500-KB-CIF, spart 87 ms) |

Die übrigen Funktionen dieser Crates sind weiter portiert und vom gate geprüft, aber nicht eingebunden (mit Rust
langsamer oder nicht spürbar schneller). shortcut: sie bleiben in den Crates, damit gate und diff
unverändert laufen; beim nächsten Umbau eines Crates herausnehmen.

## Nicht in Rust
NMR-Rest (Multiplettanalyse, Linienzerlegung, Grundlinie, Laden, relax, fragments, structure, purity, assign2d,
batch, library, Literatur, Rauschen), core2d, chem.py, Chromatographie, CD, CV, EPR, PL, UV, PXRD, Raman,
Thermoanalyse, IR-Struktur, DLS, crosscheck.py, characterisation.py, Oberfläche. `peakwerk/nmr/bruker.py`
bleibt als eine Stelle zum Lesen der Bruker-Daten, liest über nmrglue.

## Hinweise
- Gemeinsame Bausteine (numpy/scipy, Python-Verhalten) in `rust/common`, als Pfad-Abhängigkeit
  `peakwerk-common = { path = "../common" }` in der Cargo.toml des Teils (nach `refresh` prüfen).
- `record`/`bench` mit `.venv/Scripts` vorn im PATH (sonst fehlt scipy) und `PEAKWERK_PYTHON_ONLY=1` (sonst
  zeichnet es den eingebundenen Rust-Port statt des Originals auf).
- Eingebunden wird am Ende des core-Moduls (siehe ms/core.py); im venv findet `ms_rs_dev.pth` das Paket.
- Neue Ports nur, wenn eine Messung einen spürbaren Engpass zeigt; erst `bench`, dann einbinden.

## Außerhalb
Oberfläche (view.py, app.py), `peakwerk/ir/vendor/` (unverändert), tools/.
