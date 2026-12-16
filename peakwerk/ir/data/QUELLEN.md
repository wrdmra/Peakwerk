# Gruppenmodell fg_model.json

Neuronales Netz (3 Läufe, 34 funktionelle Gruppen), nur Gewichte. Keine Spektren, keine Strukturen, keine Trainings-IDs.
Training: `tools/fg_experiment.py` aus wrdmra/ir (Struktur-getrennte Aufteilung nach InChIKey-Konnektivität),
exportiert mit `tools/ir_modell_export.py`. Vergleich: `docs/VALIDIERUNG.md`.

Trainingsdaten (6021 Strukturen im Training):

| Quelle | Paare | Lizenz |
| --- | ---: | --- |
| NIST-Trainingsdaten (Release `trainingsdaten` von wrdmra/ir, Transmission/Gas/Lösung) | 6819 vor Aufteilung | NIST SRD 69, Urheberrecht NIST/Coblentz. Wie das bisherige Modell in `vendor/data/fg_model.json` (7209 NIST-Spektren): nur abgeleitete Gewichte im Repo. |
| Chemotion Repository, FT-IR (doi 10.22000/OGoEQGlsZGElrgst), fast alle ATR | 1693 + 85 | CC BY-SA 4.0 |
| Weitere Messungen (Zenodo 10.5281/zenodo.19637299 und 10.5281/zenodo.22307573) | 13 | CC BY 4.0 |

Hinweis: CC BY-SA verlangt Namensnennung (Jung, Tremouilhac, Punjabi, Huang u. a., KIT, 2024) und gleiche Weitergabe.
