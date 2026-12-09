# Rust-Portierung von aprogram – Karte

Ursprüngliches Ziel: alle Rechenkerne in Rust, Oberfläche bleibt PySide6 (ADR-001). Entscheidungen: `DECISIONS.md`
(ADR-001 bis 011).

**Stand Dezember 2026: nur noch, was schneller ist.** Gemessen (rust-anything `bench`, Aufruf wie im Programm, Übergang
eingerechnet; handgeschriebene Module mit echten Daten) wird eine Rust-Funktion nur eingebunden, wenn sie mindestens
1,2× schneller ist als die Python-Fassung. Start und Arbeitsspeicher des Programms ändern sich durch Rust nicht
(rund 1,7 s, 188 MB). Ganz entfernt wurden decay-rs, chem-rs, nmr2d-rs (nichts schneller) und bruker-rs (gleich schnell
oder langsamer als nmrglue). Der vollständige Stand aller Ports liegt im Branch `rust-port-archiv`.

## Eingebunden
| Teil | Rust-Funktionen (Faktor gegenüber Python) |
|---|---|
| aprogram/nmr/phase/ | rust/phase-rs: acme (5,2×) |
| aprogram/chrom/ | rust/chrom-rs: find (2,3×) |
| aprogram/cd/ | rust/cd-rs: cotton (1,4×), zero_crossings (4,3×) |
| aprogram/ir/structure.py | rust/ir-rs: expected (4,7×), compare (2,2×) |
| aprogram/raman/ | rust/raman-rs: assign (7,7×) |
| aprogram/epr/ | rust/epr-rs: band (5,2×), lines (2,1×) |
| aprogram/pl/ | rust/pl-rs: maxima, fwhm, integral, quantum_yield, cie, srgb (1,2–33×) |
| aprogram/uv/ | rust/uv-rs: bands (1,8×), band_gap (1,9×) |
| aprogram/xrd/ | rust/xrd-rs: d_spacing (4,6×), scherrer (1,4×), reflexes (1,6×) |
| aprogram/cv/ | rust/cv-rs: peaks (2,8×) |
| aprogram/decay/ | rust/fit-rs (von Hand): Löser von `fit`, eigener Levenberg-Marquardt mit Grenzen (1–5× schneller, ein Fall 1,4× langsamer, findet aber ein besseres Optimum); geprüft nach der vereinbarten Regel statt gegen scipys Endpunkt: χ² nicht schlechter, Parameter innerhalb max(1e-5 relativ, 1 % ihrer Unsicherheit), tests/test_fit.py |
| aprogram/thermal/ | rust/thermal-rs: tga (1,9×), dsc (2,3×) |
| aprogram/ms/ | rust/ms-rs: parse_formula (1,4×), isotope_pattern (3,8×), search (1,2×), pick (1,5×) |
| aprogram/cif/ | rust/cif-rs: parse (2,2×), number (2,0×), loops (8,0×), powder (2,3×), shelx (1,4×), major (1,3×) |
| aprogram/nmr/core.py | rust/nmr-rs: saturation_loss (1,5×), proton_unit (21×); rust/nmrspec-rs (von Hand): Rauschen (10×), sino-Fenster (25×), tests/test_nmrspec.py |
| aprogram/nmr/literature.py | rust/nmrlit-rs: parse (1,2×) |

Die übrigen Funktionen dieser Crates sind weiter portiert und vom gate geprüft, aber nicht eingebunden (mit Rust
langsamer, weil der Übergang mehr kostet als die Arbeit). shortcut: sie bleiben in den Crates, damit gate und diff
unverändert laufen; beim nächsten Umbau eines Crates herausnehmen.

## Nicht in Rust
NMR-Rest (Multiplettanalyse, Linienzerlegung, Grundlinie, Laden, relax, fragments, structure, purity, assign2d,
batch, library), core2d, chem.py, DLS, crosscheck.py, characterisation.py, Oberfläche. `aprogram/nmr/bruker.py`
bleibt als eine Stelle zum Lesen der Bruker-Daten, liest über nmrglue.

## Hinweise
- Gemeinsame Bausteine (numpy/scipy, Python-Verhalten) in `rust/common`, als Pfad-Abhängigkeit
  `aprogram-common = { path = "../common" }` in der Cargo.toml des Teils (nach `refresh` prüfen).
- `record`/`bench` mit `.venv/Scripts` vorn im PATH (sonst fehlt scipy) und `APROGRAM_PYTHON_ONLY=1` (sonst
  zeichnet es den eingebundenen Rust-Port statt des Originals auf).
- Eingebunden wird am Ende des core-Moduls (siehe chrom/core.py); im venv findet `chrom_rs_dev.pth` das Paket.
- Neue Ports nur, wenn eine Messung einen spürbaren Engpass zeigt; erst `bench`, dann einbinden.

## Außerhalb
Oberfläche (view.py, app.py), `aprogram/ir/vendor/` (unverändert), tools/.
