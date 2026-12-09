# aprogram – Hinweise für Claude

Desktop-Programm (PySide6, pyqtgraph, nmrglue, numpy, scipy) zur Auswertung von NMR- (Bruker) und IR-Spektren
(CSV/JCAMP), angelehnt an TopSpin. Aufbau und Funktionen: `README.md`. Aktueller Arbeitsplan:
`docs/PLAN_AUSWERTUNG.md`.

## Regeln

- **Tests:** `.venv/Scripts/python -m pytest -q` (Windows, Python 3.14 in `.venv`). Alles muss grün sein.
  Zwischendurch schneller: `.venv/Scripts/python -m pytest -q -m "not slow"` (ohne die Tests, die das ganze
  Hauptfenster bauen). Vor einem Commit läuft trotzdem alles.
- **Aufbau:** Die Rechenkerne liegen ohne GUI in eigenen Modulen (`aprogram/nmr/core.py`, `core2d.py`, `relax.py`,
  `literature.py`, …) und werden mit echten Daten aus `tests/data` getestet. Die Oberflächen liegen in `view.py`,
  `view2d.py`, `aprogram/ir/view.py` und `app.py`. Auswertungen werden in `session.py` als `.aprog`-JSON gespeichert.
- `aprogram/ir/vendor/` ist eine unveränderte Kopie aus wrdmra/ir: **nicht ändern**, nur importieren.
- **Sprache:** Kommentare, Oberfläche und Commit-Texte auf Deutsch.
- **Bewusste Vereinfachungen** werden im Code so markiert: `shortcut: <Grenze>, <wann nachrüsten>`.
- **Datenordner:** Niemals in Bruker-Datenordner oder andere Messdaten des Nutzers schreiben. Speichern nur über
  einen Dateidialog oder in den Benutzerdatenordner.
- **Bruker-Code:** Kein dekompilierter Bruker-Code. Verhalten wird aus Formeln, Parametern und Dateiformaten neu
  umgesetzt.
- **Escape-Sequenzen:** Code mit `\n` oder `\t` nicht über Heredoc-Python-Skripte einfügen, sondern mit dem Edit-Tool.
  Sonst werden daraus echte Zeilenumbrüche.
- **Commit-Abschluss:** `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.
- Keine neue Abhängigkeit für wenige Zeilen. Jede neue Abhängigkeit muss im Windows-Build
  (`.github/workflows/windows.yml`, PyInstaller) funktionieren.
