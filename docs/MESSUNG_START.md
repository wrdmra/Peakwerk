# Messung Startzeit (offscreen, Python 3.14 `.venv`)

Messung am 2026-12-18: `python -X importtime -c "import peakwerk.app"` (Rohdaten `%TEMP%\imp.txt`) und Zeit bis zum
sichtbaren Hauptfenster (`QT_QPA_PLATFORM=offscreen`, `MainWindow()` + `show()` + `processEvents()`), 3 Läufe.

## Zeit bis Hauptfenster

| Lauf | Import `peakwerk.app` | bis Fenster fertig |
|---|---|---|
| 1 | 0,98 s | 1,50 s |
| 2 | 0,90 s | 1,45 s |
| 3 | 0,92 s | 1,45 s |
| **Median** | **0,92 s** | **1,45 s** |

Das ist ohne Interpreterstart (~0,05 s) und ohne Qt-Plugins des echten Fensters; im installierten Build (~2,5 s laut
CLAUDE.md) kommen Entpacken und echter Fensteraufbau dazu.

## Größte kumulative Importe (ms, Import einmalig dem ersten Importeur zugerechnet)

| Modul | kumuliert | Bemerkung |
|---|---|---|
| peakwerk.app (gesamt) | 946 | |
| peakwerk.display → pyqtgraph | 285 / 281 | davon pyqtgraph.Qt 106, Farbpaletten 107 |
| peakwerk.characterisation | 164 | fast nur `nmr.core` (163), dieses zieht numpy (110) |
| PySide6 / shiboken6 | 104 / 102 | unvermeidbar |
| peakwerk.cif.view | 73 | |
| peakwerk.crosscheck | 65 | |
| peakwerk.session | 58 | |
| peakwerk.ir | 48 | |
| peakwerk.nmr.view | 47 | |
| urllib.request | 33 | |
| gemmi | 10 | |

scipy, nmrglue, pandas, matplotlib werden beim Import **nicht** geladen (`test_start_ohne_scipy` grün).

## Befund

- Rund 0,5 s des Imports sind numpy (110) + pyqtgraph (280) + PySide6 (104): nicht lazy machbar, da die Oberfläche sie
  sofort braucht.
- Der Aufbau des Hauptfensters (≈0,53 s) ist größer als jeder einzelne Import.
- Keine offensichtliche, risikoarme Verzögerung gefunden; es wurde kein Modul geändert.

## Vorschläge (nicht umgesetzt)

1. `app.py`: Module (`MODULES`) erst beim ersten Öffnen der Methode importieren und bauen, statt alle Ansichten
   (cif.view, nmr.view, crosscheck, characterisation) beim Start; geschätzt 0,15–0,25 s Import + anteilig Fensteraufbau.
   Erfordert Änderung in `app.py`.
2. `pyqtgraph.colors.palette` (107 ms) wird von pyqtgraph beim Import geladen; nur durch Verzicht auf bestimmte
   pyqtgraph-Importe (`pyqtgraph.opengl`/Farbkarten) beeinflussbar, riskant.
3. `urllib.request` (33 ms) nur bei Bedarf importieren, falls ein Peakwerk-Modul es auf Modulebene lädt (nicht geprüft,
   welches).
