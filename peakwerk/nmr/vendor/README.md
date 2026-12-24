# Übernommener Code

`../c13net.py` (¹³C-Netz) ist nach shiftpred 1.2.0 neu geschrieben, die Gewichte stammen von dort; gleiche Lizenz `LICENSE`.

`groups.py` ist eine **unveränderte** Kopie aus dem Fork `wrdmra/nmr` (AILSA), Stand Commit `34ddce1`,
Datei `src/ailsa/analysis/groups.py`. MIT-Lizenz, Copyright (c) 2026 Christoph Steinbeck, Text in `LICENSE`.

Die zwei benötigten Funktionen `ailsa.case.model.dbe`/`parse_formula` stellt `../gruppen.py` bereit; dort
sitzt auch die einzige Anpassung (DEPT/APT-Unentschiedenheit), ohne diese Datei zu ändern. Aktualisieren: Datei
neu kopieren, `tests/test_fragmente.py` laufen lassen.
