# Rust-Portierung von aprogram – Karte

Ziel: alle Rechenkerne in Rust, Oberfläche bleibt PySide6 (ADR-001). Entscheidungen: `DECISIONS.md` (ADR-001 bis 011).

## Teile
| Teil | Zustand |
|---|---|
| aprogram/nmr/phase/ | done: rust/phase-rs, gate bestanden, 212/212 exakt |
| aprogram/chrom/ | done: rust/chrom-rs, gate bestanden, 955/955 (ohne Toleranz nötig); `load` bleibt Python; eingebunden in chrom/core.py, im Windows-Build |
| aprogram/cd/ | done: rust/cd-rs, gate bestanden, 723/723 exakt; to_delta_eps, molar_ellipticity, g_factor bleiben Python; eingebunden |
| aprogram/ir/ | done: rust/ir-rs (structure.py), gate bestanden, 603/603 exakt; library.py bleibt Python (Dateien des Nutzers, vendor/irlib); eingebunden |
| aprogram/raman/ | done: rust/raman-rs, gate bestanden, 901/901 exakt; baseline bleibt Python (gibt ein Feld zurück); eingebunden |
| aprogram/epr/ | done: rust/epr-rs, 996/996; eingebunden, im Windows-Build |
| aprogram/pl/ | done: rust/pl-rs, 1935/1935; eingebunden, im Windows-Build |
| aprogram/uv/ | done: rust/uv-rs, 1224/1224; eingebunden, im Windows-Build |
| aprogram/xrd/ | done: rust/xrd-rs, gate bestanden; eingebunden, im Windows-Build |
| aprogram/cv/ | done: rust/cv-rs, 1000/1000; eingebunden, im Windows-Build |
| aprogram/decay/ | done: rust/decay-rs, 868/868; den Löser von `fit` rechnet rust/fit-rs (eigener Levenberg-Marquardt mit Grenzen, von Hand); geprüft nach der vereinbarten Regel statt gegen scipys Endpunkt: χ² nicht schlechter, Parameter innerhalb max(1e-5 relativ, 1 % ihrer Unsicherheit), tests/test_fit.py; eingebunden, im Windows-Build |
| aprogram/thermal/ | done: rust/thermal-rs, 912/912; eingebunden, im Windows-Build |
| aprogram/ms/ | done: rust/ms-rs, 5122/5122; eingebunden, im Windows-Build |
| aprogram/cif/ | done: rust/cif-rs (parse, get, number, formula, paragraph, loops, cell, powder, shelx, major, pretty), 2967/2967; Strukturen mit numpy-Feldern, Dichte (ms.core) und geom_esd bleiben Python; eingebunden, im Windows-Build |
| aprogram/nmr/core.py | teilweise: rust/nmr-rs (solvent_key, qnmr_content, stick_lines, saturation_loss, proton_unit), 1179/1179; dazu Spektrum-Kerne von Hand in rust/nmrspec-rs (find_peaks, Rauschen, sino-Fenster, Halbwertsbreite, Signalläufe; geprüft in tests/test_nmrspec.py). Python bleiben Linienzerlegung (scipy least_squares, wie beim Decay-Fit nicht nachbaubar), Grundlinie (polyfit), Multiplettanalyse und Phasen-/Lade-Logik |
| aprogram/nmr/literature.py | teilweise: rust/nmrlit-rs (parse), 250/250; match/assign arbeiten auf Spectrum |
| aprogram/nmr/bruker.py (neu, ADR-007) | done: rust/bruker-rs von Hand (PyO3 + numpy, rustfft): JCAMP-Parameter, 1D-fid, 1r/1i, Digitalfilter, FFT, dazu ser (2D, T1/T2-Serien) und 2rr/2ri/2ir/2ii mit Untermatrix-Umordnung; gegen nmrglue geprüft in tests/test_bruker.py (Parameter und Rohdaten exakt, FFT/Filter bis 1e-9); nur JCAMP-DX-Spektren und 3D lesen weiter über nmrglue |
| aprogram/nmr/core2d.py | teilweise: rust/nmr2d-rs (experiment_type), 255/255; Laden und Kreuzpeaks auf numpy |
| aprogram/nmr/ (relax, fragments, structure, purity, assign2d, batch, library) | offen: nehmen Spectrum-Objekte oder fitten mit scipy; erst nach ADR-007 |
| aprogram/chem.py | done: rust/chem-rs, 2195/2195 exakt, Zusatzaufrufe in rust/chem-rs/inputs/calls.py; eingebunden, im Windows-Build |
| aprogram/ (app.py, session.py, …) | GUI bleibt |

## Hinweise für den nächsten Teil
- Gemeinsame Bausteine (numpy/scipy, Python-Verhalten) in `rust/common`, als Pfad-Abhängigkeit
  `aprogram-common = { path = "../common" }` in der Cargo.toml des Teils (nach `refresh` prüfen).
- `record` mit `.venv/Scripts` vorn im PATH (sonst fehlt scipy) und `APROGRAM_PYTHON_ONLY=1` (sonst zeichnet es
  den eingebundenen Rust-Port statt des Originals auf).
- Eingebunden wird am Ende des core-Moduls (siehe chrom/core.py); im venv findet `chrom_rs_dev.pth` das Paket.
- Parameter mit Zahl-/Text-Vorgabe, die auch None oder Fremdes bekommen: im Port `Option<Value>` mit Vorgabe;
  rust-anything 5.1.1 erzeugt dafür eine nicht baubare Signatur, daher in `src/lib.rs` die Vorgaben auf `None`
  setzen (nach jedem `refresh` wiederholen).
- Rückgaben von Datenklassen kommen als dict `{"$object", "attrs"}` zurück; beim Einbinden in Python
  zurück in die Klasse wandeln.

## Offene Fragen
Keine. Entscheidungen bis ADR-010.

## Außerhalb
Oberfläche (view.py, app.py), `aprogram/ir/vendor/` (unverändert, ADR folgt), tools/.
