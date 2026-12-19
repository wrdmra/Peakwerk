# Aufgabe für ChatGPT: echte Graph-Zuordnung für den Strukturvergleich

Roadmap 3.18. `peakwerk/cif/superpose.py::_graph_match` ordnet Atome zweier Strukturen bisher nur über lokale Nachbarschaften und eine gierige Auswahl zu (`# shortcut:` in Zeile ~149). Bei symmetrischen Gruppen (Phenylringe, CF₃, tert-Butyl, Cp-Ringe, Ringflips) wird dadurch ein unnötig großer RMSD oder eine falsche Zuordnung geliefert. Ersetze das durch eine echte Graphzuordnung. Lies zuerst `superpose.py` (`match_atoms`, `_neighbors`, `compare`, `kabsch`), `superpose_dialog.py` und `tests/test_cif_superpose.py`, `tests/test_cif_strukturvergleich.py` (nicht ändern; sie müssen grün bleiben).

## Teil 1 – Kern `peakwerk/cif/graphmatch.py` (neu, GUI-frei, nur numpy; keine neue Abhängigkeit, kein networkx)
- `match(elements_a, graph_a, elements_b, graph_b, xyz_a=None, xyz_b=None, *, skip_h=True, time_limit=2.0) -> MatchResult` mit `pairs: list[tuple[int,int]]` (i in A → j in B), `exact: bool` (vollständiger Isomorphismus der betrachteten Atome), `n_unmatched_a/b`, `ambiguous: bool`, `timed_out: bool`, `n_automorphic_choices`.
- Verfahren: Elemente als Knotenfarben; Farbverfeinerung (Morgan/Weisfeiler–Lehman, Bindungsgrad + Nachbarfarben) zur Klasseneinteilung; danach Backtracking-Suche (VF2-artig) über Knoten gleicher Klasse. Wasserstoffe optional ausblenden (`skip_h`), Kanten nur zwischen Schweratomen.
- **Symmetrie:** gibt es mehrere gleichwertige Zuordnungen (Automorphismen), entscheide mit den Koordinaten: für jede (oder, bei zu vielen, eine begrenzte Zahl von Kandidaten, z. B. ≤ 5000 mit Verfeinerung durch lokale Optimierung statt Vollaufzählung) Zuordnung Kabsch-Überlagerung (`superpose.kabsch`) und wähle die mit kleinstem RMSD. Ohne Koordinaten: kleinste lexikographische Zuordnung, `ambiguous=True`.
- **Teil-Isomorphie:** sind die Strukturen nicht identisch (andere Substituenten, fehlendes Fragment), liefere das größte gemeinsame verbundene Teilgerüst, soweit in `time_limit` findbar (Wachsen von Ankerpaaren, bester Treffer nach Atomzahl, dann RMSD); `exact=False`, Rest gezählt. Läuft die Zeit ab: bestes bisheriges Ergebnis, `timed_out=True`, nie hängen, nie Ausnahme.
- Eingaben nicht verändern; leere Strukturen/ungleiche Längen → ValueError mit klarer Meldung; Graph als Nachbarlisten (`list[set[int]]`) wie `_neighbors` sie liefert.

## Teil 2 – Anbindung
- `superpose._graph_match` ruft `graphmatch.match` auf und liefert wie bisher `(sorted pairs, ambiguous)`; `# shortcut:` entfernen, neuen Hinweis nur setzen, wenn ein neuer Grenzfall bleibt (z. B. Zeitlimit). Die Signatur von `compare` bleibt; `Comparison` bekommt ein Textfeld/Warnung (nutze, was es schon gibt), das „nur Teilgerüst X von Y Atomen“ bzw. „Zeitlimit erreicht“ nennt, und der Dialog zeigt es an (`superpose_dialog.py`, Muster der vorhandenen Hinweise).
- Vorhandene Hand-Zuordnung (`pairs=` in `compare`) hat weiter Vorrang.

## Tests (zuerst; neue Dateien `tests/test_cif_graphmatch.py`, `tests/test_cif_graphmatch_view.py`)
- Synthetik mit festem Seed: ein Molekül mit Phenylring und CF₃ (Koordinaten selbst bauen), Kopie gedreht/verschoben und Ring um 180° geklappt, Atome in zufälliger Reihenfolge → RMSD ≈ 0 (< 1e-6 Å ohne Rauschen), alle Paare stimmen mit der Permutation überein bis auf Automorphie (Test prüft RMSD, nicht Indizes). Mit Rauschen 0,02 Å: RMSD < 0,05 Å.
- Bisheriger Greedy-Weg wäre hier schlechter: Test, der mit einem absichtlich geklappten tert-Butyl einen deutlich kleineren RMSD verlangt als eine naive Identitätszuordnung.
- Teil-Isomorphie: gleiche Struktur mit zusätzlichem Substituenten → Gerüst ohne Substituent zugeordnet, `exact=False`, Zähler stimmen.
- Verschiedene Elemente → unmöglich → leeres Ergebnis ohne Absturz; Zeitlimit (`time_limit=0.0` auf großem symmetrischem Graphen, z. B. Fulleren-ähnlicher Käfig oder 6×6-Gitter) → `timed_out=True`, kein Hänger, Laufzeit < 1 s.
- Echte Daten: zwei Strukturen aus `tests/data` (CIF, z. B. dieselbe Substanz oder Zuckerstrukturen wie in vorhandenen Tests), Vergleich läuft, RMSD endlich, Paarzahl ≤ Atomzahl.
- Dialog: Hinweis „Teilgerüst“ erscheint; vorhandene Dialogtests bleiben grün.
- Benchmark im Testbericht, nicht als Test: Laufzeit für ein Molekül mit ~60 Schweratomen ausgeben (Sekunden), damit wir die Grenze kennen.

## Arbeitsweise
- Du arbeitest direkt im Projektordner `D:\claude\aprogram` (Git, Python 3.14 in `.venv`, PySide6, pyqtgraph, numpy, scipy). Speichere alles dort, nicht als Chat-Codeblöcke.
- Tests zuerst. Vorhandene Tests nicht ändern; hältst du einen für falsch, schreibe es ausdrücklich (nicht still umbauen).
- Kommentare, Oberfläche, Meldungen auf Deutsch; Texte über `tr`, englische Fassung in `peakwerk/i18n_en.py` (`tests/test_i18n_reste.py` bleibt grün). Kleine einfache Lösung, keine neuen Abhängigkeiten, `peakwerk/ir/vendor/` nicht ändern. Nicht committen, nicht pushen.
- Vereinfachungen markieren: `# shortcut: <Grenze>, <wann nachrüsten>`.
- scipy lazy importieren (`test_start_ohne_scipy`). Nie in Messdatenordner schreiben.
- Prüfen: `D:\claude\aprogram\.venv\Scripts\python -m pytest <testdatei> -q`, am Ende **die ganze Suite** (`python -m pytest -q`, läuft ~7 min; im Hintergrund starten) – eine Änderung an Bestehendem wie zuletzt an der Torsionstabelle muss in der Antwort stehen. Sage ehrlich, was du ausgeführt hast und was nicht.

## Fertig, wenn
Neue Tests und volle Suite grün. Antworte kurz: Dateien, Testergebnis, Laufzeit der Messung, offene Punkte (wo die Zuordnung weiterhin nicht eindeutig oder unvollständig ist).
