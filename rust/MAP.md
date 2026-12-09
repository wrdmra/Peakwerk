# Rust-Portierung von aprogram – Karte

Ziel: alle Rechenkerne in Rust, Oberfläche bleibt PySide6 (ADR-001). Entscheidungen: `DECISIONS.md` (ADR-001 bis 005).

## Teile
| Teil | Zustand |
|---|---|
| aprogram/nmr/phase/ | vorhanden (rust/phase-rs), gate prüfen |
| aprogram/chrom/, cd/, ir/, raman/, epr/, pl/, uv/ | offen |
| aprogram/cv/, decay/, ms/, thermal/, xrd/, cif/ | offen (Vorsicht) |
| aprogram/nmr/ (core, core2d, relax, literature, …) | offen (Vorsicht, nmrglue) |
| aprogram/ (app.py, session.py, chem.py, …) | GUI bleibt; chem.py offen |

## Offene Fragen
Runde 2: Ende je Teil, Ersatz für nmrglue und scipy, Bau im Windows-Build.

## Außerhalb
Oberfläche (view.py, app.py), `aprogram/ir/vendor/` (unverändert, ADR folgt), tools/.
