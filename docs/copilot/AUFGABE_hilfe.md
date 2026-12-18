# Aufgabe für Copilot: Hilfetexte in `peakwerk/hilfe.py`

Projekt: Peakwerk, Desktop-Programm zur Auswertung von NMR, IR, MS und weiteren Messdaten (Python, PySide6).

## Was zu tun ist
In `peakwerk/hilfe.py` steht das Wörterbuch `HILFE`. Jeder Eintrag hat bisher den Text `""`.
Schreibe für **jeden** der 15 Einträge eine Kurzhilfe auf Deutsch.

## Quelle der Inhalte
Nimm **nur** Informationen aus `README.md` im Abschnitt der jeweiligen Methode. Erfinde keine Funktionen, Schaltflächen oder Tastenkürzel.
Wenn der README etwas nicht nennt, lass es weg.

| Schlüssel | README-Abschnitt |
|---|---|
| NmrView | „NMR“ und „2D-NMR“ |
| IrView | „IR“ |
| MsView | „MS (HRMS)“ |
| UvView | „UV/Vis“ |
| ChromView | „HPLC/GC“ |
| ThermalView | „TGA/DSC (Thermoanalyse)“ |
| XrdView | „PXRD (Pulverdiffraktometrie)“ |
| PlView | „Fluoreszenz“ |
| CvView | „CV (Cyclovoltammetrie)“ |
| DecayView | „Lebensdauer“ |
| EprView | „EPR“ |
| RamanView | „Raman“ |
| CdView | „CD“ |
| CifView | „Kristall (CIF)“ |
| DlsView | „DLS (Partikelgröße)“ |

## Form jedes Textes
- 4 bis 8 Zeilen, höchstens 1200 Zeichen, reiner Text ohne Markdown.
- Erste Zeile: Was die Methode macht (ein Satz).
- Dann: Datei öffnen (welche Formate), die wichtigsten Auswertungsschritte, Speichern/Exportieren, genannte Tastenkürzel.
- Fachbegriffe wie im README schreiben. Kein „TODO“, keine Platzhalter.

## Regeln
- Ändere **nur** `peakwerk/hilfe.py`, und dort nur die Textwerte in `HILFE`. Keine Schlüssel umbenennen, keine Funktionen ändern.
- Keine neuen Dateien, keine neuen Abhängigkeiten, nicht committen.

## Prüfen
```powershell
D:\claude\aprogram\.venv\Scripts\python -m pytest tests/test_hilfe.py -q
```
Der Test muss grün sein (in diesem Worktree gibt es kein eigenes `.venv`, deshalb der Pfad zum Python aus `D:\claude\aprogram`). Danach den Diff an Claude zurückgeben.
