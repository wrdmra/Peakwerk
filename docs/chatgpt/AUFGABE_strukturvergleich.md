# Aufgabe für ChatGPT: Strukturvergleich ausbauen (Roadmap 3.18.0)

Es gibt „RMSD zu anderer Struktur …“ (`peakwerk/cif/view.py: rmsd_dialog`, Kern `peakwerk/cif/superpose.py`: `kabsch`, `match_atoms`, `compare`). Bisher wird nur nach Atombezeichnung zugeordnet, das Ergebnis ist eine Zahl plus Text. Ausbauen:

## 1. Zuordnung wählbar
- `match_atoms` kann schon `by="label"`; ergänze eine Zuordnung **nach Element mit Nachbarschaft** (`by="graph"`): Atome gleicher Elemente, Zuordnung über das Bindungsgerüst (Bindungen aus den vorhandenen Abständen/Kovalenzradien wie in `peakwerk/cif/`), greedy nach Elementfolge und Nachbarschaftsgrad, mit Tests an kleinen Beispielmolekülen (z. B. Ethanol mit umbenannten Atomen: gleiche RMSD wie nach Label). Grenzen (Symmetrie, Ringe) mit `# shortcut:` kennzeichnen, nicht stillschweigend ignorieren. Ist die Zuordnung nicht eindeutig oder fehlen Atome, meldet `Comparison` das (Anzahl nicht zugeordneter Atome je Struktur).
- Von-Hand-Zuordnung: Tabelle der Atompaare (A-Atom ↔ B-Atom) im Dialog, Zeilen lösch- und änderbar, „Neu zuordnen“ ruft die automatische Zuordnung.

## 2. RMSD je Atom und Überlagerung
- `Comparison` liefert zusätzlich den Abstand je zugeordnetem Atompaar (Å, nach der besten Überlagerung); der Dialog zeigt ihn als sortierbare Tabelle (Atom A, Atom B, Element, Abstand) und markiert das Atom mit größtem Abstand.
- Überlagerung im 3D-Bild: die zweite Struktur wird transformiert (Rotation/Translation aus `kabsch`, bei erlaubter Inversion gespiegelt) und in anderer Farbe zusammen mit der ersten im Strukturbild (`peakwerk/cif/view.py`, Klasse `StructurePlot`) gezeichnet; Schalter „Überlagerung anzeigen“, Rücknahme stellt das normale Bild wieder her. Die Ausgangsdatei wird nicht verändert.

## 3. Zwei Verfeinerungen derselben Struktur
Einstieg „Zwei Verfeinerungen vergleichen …“: beide CIF wählen, gleiche Atombezeichnungen erwartet, Ausgabe: RMSD je Atom, Differenz von Bindungslängen/-winkeln (Tabelle der 10 größten Abweichungen, in Vielfachen der kombinierten Standardabweichung, wenn beide Werte Unsicherheiten haben; sonst nur Δ). Verwende vorhandene Hilfen aus `peakwerk/cif/` (Bindungen, Parser mit Unsicherheiten); keine neue Parser-Abhängigkeit.

## Tests und Doku
`tests/test_cif_strukturvergleich.py` plus Ergänzungen an `tests/test_cif_superpose*.py` (vorhandene prüfen, nicht abschwächen). Beispiele aus `tests/data/cif`. Offscreen-GUI-Tests für Tabelle und Überlagerung. Neue Texte `tr(...)` und englisch in `peakwerk/i18n_en.py`. README (Abschnitt CIF): Strukturvergleich neu beschreiben, Grenzen ehrlich (Symmetrie, Zuordnung nicht kanonisch).

## Fertig, wenn
neue Tests, `tests/test_cif*.py`, `tests/test_i18n*.py` und `-m "not slow"` grün. Antworte kurz: Dateien, Testergebnis, Grenzen der Zuordnung.

## Arbeitsweise
- Du arbeitest direkt im Projektordner `D:\claude\aprogram` (Git, Python 3.14 in `.venv`, PySide6, pyqtgraph, numpy, scipy): Dateien lesen, ändern, neu anlegen und Befehle ausführen darfst du dort selbst. Speichere alles direkt dort, nicht als Chat-Codeblöcke.
- Tests-first: die Testdateien liegen schon im Ordner und sind die Vorgabe. Nicht ändern. Fehlt dir etwas oder hältst du einen Test für falsch, schreibe das ausdrücklich, statt den Test zu verbiegen.
- Kommentare, Oberfläche, Meldungen auf Deutsch. Kleine, einfache Lösung, keine neuen Abhängigkeiten, keine unbeteiligten Dateien ändern. Nicht committen, nicht pushen.
- Vereinfachungen markieren: `# shortcut: <Grenze>, <wann nachrüsten>`.
- Prüfen : `D:\claude\aprogram\.venv\Scripts\python -m pytest <testdatei> -q`, am Ende `-m "not slow"` für die ganze Suite. Sage ehrlich, was du ausgeführt hast und was nicht.
- scipy/nmrglue nur lazy importieren (Startzeit). Nie in Messdatenordner schreiben.

