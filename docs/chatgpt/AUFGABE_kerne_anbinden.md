# Aufgabe für ChatGPT: DeepSeek-Kerne in die Messansichten einbauen

Die reinen Kerne aus Roadmap 3.14.x sind fertig und getestet, aber nur im Menü „Rechner“ (`peakwerk/calcdialog.py`) erreichbar. Die Ansichten selbst nutzen sie noch nicht – das war in der Roadmap als „danach Oberfläche“ vorgesehen. Baue sie ein. **Nicht** die Kerne ändern (`chrom/metrics.py`, `cv/randles.py`, `thermal/kinetics.py`, `ms/kendrick.py`, `ms/adducts.py`, `nmr/karplus.py`, `xrd/lattice.py`, `nmr/ab_system.py`) und nicht ihre Tests; Fehler darin nur melden. Lies je Ansicht zuerst den vorhandenen Aufbau (Muster für Karten, Tabellen, Knöpfe, `state()`/`restore()`, `ui.py`) und nutze `calcdialog.py` als Beispiel für den Aufruf der Kerne.

## 1. Chromatographie (`peakwerk/chrom/view.py`)
Unter/neben der Peaktabelle (vorhandene Kennzahl-Kacheln `self.metrics` erweitern oder eine zweite Tabelle): für den gewählten Peak k′ (aus t₀), Bodenzahl N (Halbwertsbreite bzw. Tangente, umschaltbar), Tailing-/Asymmetriefaktor; für zwei gewählte Peaks α und Rs (nach Basisbreite bzw. Halbwertsbreite). t₀ als Eingabefeld, in `state()`/`restore()` speichern (alte Sitzungen ohne Eintrag laden weiter). Fehlt t₀ oder eine Breite → Feld „–“ statt Fehler.

## 2. Cyclovoltammetrie (`peakwerk/cv/view.py`)
Knopf „Diffusionskoeffizient …“: Dialog mit n, Elektrodenfläche, Konzentration; nutzt Peakströme mehrerer Vorschubgeschwindigkeiten (aus den geladenen Zyklen/Sweeps, falls die Ansicht mehrere hat; sonst manuelle Tabelle v / ip), Gerade ip gegen √v, D aus der Steigung (`diffusion_from_slope`), ΔEp mit Nernst-Erwartung (`nernst_delta_ep`, `reversible`) als Hinweis „reversibel / quasi-reversibel“. Einheiten im Dialog beschriften und umrechnen (cm² / mol/L → mol/cm³).

## 3. Thermoanalyse (`peakwerk/thermal/view.py`)
Knopf „Kinetik …“: Tabelle Heizrate β / Peaktemperatur (aus der Messreihe oder manuell, vorhandene Muster für Tabellendialoge in `tabledialog.py` nutzen), Kissinger und Ozawa mit Ea ± Fehler, Gerade im Plot; Kristallinität aus ΔH_m, ΔH_100 %, ΔH_cc (+ Füllstoffanteil) im selben Dialog. Beachte `_pruefe` (Mindestanzahl, doppelte Temperaturen) – Fehlermeldung des Kerns dem Nutzer anzeigen, nicht verschlucken.

## 4. MS (`peakwerk/ms/view.py`)
- Kendrick: Umschaltbare Darstellung „Kendrick-Diagramm“ (KMD gegen nominelle Masse, Basis CH₂ oder frei wählbar) für die Peakliste; homologe Reihen (`homologous_series`) farbig markieren; Klick auf Punkt wählt Peak. Als eigenes Fenster/Dialog reicht, wenn die Hauptansicht dafür zu eng ist.
- Addukte: bei HRMS-Treffersuche zusätzlich „erklärt durch“ (`explain`) für gewählten Peak gegen die Massen der Kandidaten/Summenformel (vorhandene Addukt-Auswahl `self.adduct` weiter nutzen, nichts doppeln).

## 5. CIF → Karplus (`peakwerk/cif/view.py`, Tabelle der Torsionen aus `core.torsions`)
Neue Spalte „³J (Karplus)“ nur für H–C–C–H-Torsionen (Wasserstoffe in der Struktur vorhanden), Kopplung aus `karplus(phi)`; Konstanten (A, B, C) im Tooltip nennen. Wasserstofflose Strukturen: Spalte leer, kein Fehler.

## Tests (zuerst; neue Dateien, vorhandene nicht anfassen): `tests/test_anbindung_chrom.py`, `…_cv.py`, `…_thermal.py`, `…_ms.py`, `…_cif.py`
- Je Ansicht: Daten laden (kleine synthetische Daten oder Testdaten aus `tests/data`), Werte der Anzeige gegen direkten Aufruf des Kerns prüfen, Fehlerfälle (fehlende Eingabe, zu wenige Punkte) geben Meldung/„–“ statt Ausnahme, Sitzungs-Roundtrip bei den gespeicherten Feldern.
- GUI-Tests: `QApplication.instance() or QApplication([])`; nach `QTest.keyClick` mit Strg/Umschalt `keyRelease`.

## Arbeitsweise
- Du arbeitest direkt im Projektordner `D:\claude\aprogram` (Git, Python 3.14 in `.venv`, PySide6, pyqtgraph, numpy, scipy). Speichere alles dort, nicht als Chat-Codeblöcke.
- Tests zuerst. Hältst du einen vorhandenen Test oder Kern für falsch, schreibe es ausdrücklich, statt es zu verbiegen.
- Kommentare, Oberfläche, Meldungen auf Deutsch; Texte über `tr`, englische Fassung in `peakwerk/i18n_en.py` (`tests/test_i18n_reste.py` bleibt grün). Kleine einfache Lösung, keine neuen Abhängigkeiten, `peakwerk/ir/vendor/` nicht ändern. Nicht committen, nicht pushen.
- Vereinfachungen markieren: `# shortcut: <Grenze>, <wann nachrüsten>`.
- Startzeit: scipy/nmrglue nur lazy (`test_start_ohne_scipy`), nichts Schweres beim Import. Nie in Messdatenordner schreiben.
- Arbeite die fünf Punkte nacheinander ab und lasse nach jedem die zugehörigen Tests laufen. Prüfen: `D:\claude\aprogram\.venv\Scripts\python -m pytest <testdatei> -q`, am Ende `-m "not slow"`. Sage ehrlich, was du ausgeführt hast und was nicht.

## Fertig, wenn
Neue Tests und `-m "not slow"` grün. Antworte kurz: Dateien, Testergebnis, offene Punkte; benenne jeden der fünf Punkte, den du nicht oder nur teilweise geschafft hast.
