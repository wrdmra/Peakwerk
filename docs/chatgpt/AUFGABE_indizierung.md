# Aufgabe für ChatGPT: Auslöschungsregeln und Pulverindizierung (XRD)

Roadmap „Weitere Ideen“/XRD. `peakwerk/xrd/indexing.py::assign_hkl` ordnet Reflexe einer **bekannten** Zelle zu, wendet aber keine Auslöschungsregeln an (`# shortcut:` im Docstring) – ein kubisch-flächenzentriertes Muster bekommt so Indizes wie (100), die es nicht gibt. Außerdem fehlt der Weg, wenn die Zelle **unbekannt** ist. Baue beides. Lies zuerst `xrd/indexing.py`, `xrd/lattice.py` (nicht ändern), `xrd/view.py` (`set_cell`, hkl-Spalte, Dialog „Elementarzelle …“) und `tests/test_xrd_indexing.py`, `tests/test_xrd_hkl_view.py` (nicht ändern, müssen grün bleiben).

## Teil 1 – Auslöschungsregeln
- Neue optionale Parameter für `assign_hkl`: `spacegroup: str | None = None` (Hermann–Mauguin-Name oder Nummer, z. B. `"F m -3 m"`, `"225"`, `"P 21/c"`). Bei Angabe werden systematisch ausgelöschte (h,k,l) nicht als Kandidaten zugelassen. Umsetzung mit `gemmi` (ist schon Abhängigkeit): `gemmi.find_spacegroup_by_name(...)`/`by_number` → `.operations().is_systematically_absent(hkl)`; **gemmi lazy importieren**. Unbekannter Name → `ValueError` mit Meldung. Ohne Angabe verhält sich alles wie bisher (bestehende Tests grün).
- Hinweis: Auslöschungen gelten für Reflexe im Pulver nach Zellwahl der Raumgruppe; Achsen-/Aufstellungsvarianten (z. B. monoklin b- vs. c-unique) in Docstring benennen, nicht lösen.
- Oberfläche: im Dialog „Elementarzelle …“ ein Feld „Raumgruppe (optional)“; vorbelegt aus der geladenen Referenz-CIF (`_space_group_name_H-M_alt`/`_symmetry_space_group_name_H-M`, falls vorhanden – vorhandenen CIF-Lesecode nutzen). In `state()`/`restore()` speichern (alte Sitzungen laden weiter).

## Teil 2 – Pulverindizierung unbekannter Zellen
Neuer Kern `peakwerk/xrd/autoindex.py` (GUI-frei, numpy; scipy lazy):
- `autoindex(two_thetas, wavelength, *, systems=("cubic","tetragonal","hexagonal","orthorhombic"), tol_deg=0.05, max_cells=10, a_range=(2.0, 30.0), n_peaks=None) -> list[IndexResult]`.
- Verfahren (kein externes Programm): aus den ersten 15–20 Reflexen (nach 2θ sortiert) Q = 1/d² bilden; je Kristallsystem Q = Funktion der Zellparameter und (h,k,l)-Gruppen. Kubisch: Verhältnisse Q/Q₁ gegen ganzzahlige Folgen (h²+k²+l²) – inkl. P/I/F-Zentrierung. Tetragonal/hexagonal: Zweidimensionale Suche (Gitter über a, c) mit Ito-artigem Ansatz oder Rasterverfeinerung der ersten Reflexe, danach Verfeinerung per Least-Squares (`scipy.optimize.least_squares`, lazy). Orthorhombisch: nur gelingend, wenn die Suche in `time_limit` (Parameter, Standard 5 s) fertig wird; sonst Hinweis „abgebrochen“.
- Bewertung: de-Wolff-Gütezahl M20 (und Anzahl nicht indizierter Reflexe, Mindestzahl Reflexe 6 → sonst `ValueError`); Ergebnisse nach M20 absteigend, jede mit System, Zelle (a,b,c,α,β,γ), Volumen, M20, `n_indexed`, `n_unindexed`, `zero_shift` (falls mitgefittet), **`warning`** bei M20 < 10 („nicht belastbar“).
- Ehrlichkeit: Indizierung kann mehrdeutig sein (Vielfache/Teiler der Zelle, kubisch vs. tetragonal bei Stauchung). Liefere die Alternativen mit ihren M20 statt nur der besten, markiere Zellen mit ganzzahligem Volumenverhältnis zur besten (`related_to`). Niedrig-symmetrische Systeme (monoklin/triklin) ausdrücklich **nicht**: Docstring und Oberfläche nennen das als Grenze (`# shortcut:`).
- Rauschen/Fremdlinien: bis zu 2 nicht indizierbare Linien unter den ersten 20 dürfen den Erfolg nicht verhindern (robuste Gütezahl).

## Teil 3 – Oberfläche
Knopf „Zelle bestimmen …“ in der XRD-Ansicht: nimmt die Peaktabelle (2θ), Wellenlänge der Ansicht; Dialog mit Systemauswahl, Toleranz, Tabelle der Ergebnisse (System, a, b, c, Winkel, V, M20, nicht indiziert, Warnung); „Übernehmen“ setzt die Zelle über `set_cell` und füllt die hkl-Spalte. Rechenzeit: im Hintergrund-Thread oder mit Fortschritt, Dialog darf nicht einfrieren (Muster der vorhandenen Hintergrundrechnungen, z. B. Fits/Batch, nutzen).

## Tests (zuerst; neue Dateien `tests/test_xrd_extinction.py`, `tests/test_xrd_autoindex.py`, `tests/test_xrd_autoindex_view.py`)
- Auslöschung: aus `F m -3 m` (a = 4,05 Å, Al) berechnete Reflexe → kein (100)/(110); fcc-Reihe 111, 200, 220, 311, 222 stimmt; `I m -3 m` (bcc: 110, 200, 211); `P 21/c` verbietet (0 k 0) mit k ungerade; unbekannter Name → ValueError; ohne Raumgruppe alle bisherigen Ergebnisse unverändert.
- Autoindex mit Synthetik (λ = 1,5406 Å, fester Seed, 2θ-Rauschen 0,01°): NaCl-artig (fcc, a = 5,64), bcc-Metall, tetragonal (a = 4,0, c = 6,5), hexagonal (a = 3,2, c = 5,2), orthorhombisch (4,1 / 5,7 / 7,3) → beste Zelle innerhalb 0,5 % der wahren (gleiche Achsenwahl nicht verlangt: Volumen und sortierte Achsen vergleichen), M20 > 20. Eine Linie fremd eingestreut → weiter gefunden. Nur 4 Linien → ValueError. Reines Rauschen → kein Ergebnis oder `warning`.
- Ein Test mit echten Pulverdaten aus `tests/data` (falls XRD-Testdaten mit bekannter Zelle liegen), sonst ausdrücklich überspringen und das melden.
- Dialog: öffnen, rechnen, übernehmen → hkl-Spalte gefüllt; Raumgruppenfeld wirkt auf die Tabelle; Sitzungs-Roundtrip.
- Messung im Bericht (kein Test): Laufzeit je System bei 20 Linien.

## Arbeitsweise
- Du arbeitest direkt im Projektordner `D:\claude\aprogram` (Git, Python 3.14 in `.venv`, PySide6, pyqtgraph, numpy, scipy, gemmi). Speichere alles dort, nicht als Chat-Codeblöcke.
- Tests zuerst. Vorhandene Tests nicht ändern; hältst du einen für falsch, schreibe es ausdrücklich. Ändere Bestehendes nur, wo nötig, und **nenne jede solche Änderung in der Antwort**.
- Kommentare, Oberfläche, Meldungen auf Deutsch; Texte über `tr`, englische Fassung in `peakwerk/i18n_en.py` (`tests/test_i18n_reste.py` grün). Kleine einfache Lösung, keine neuen Abhängigkeiten, `peakwerk/ir/vendor/` nicht ändern. Nicht committen, nicht pushen.
- Vereinfachungen markieren: `# shortcut: <Grenze>, <wann nachrüsten>`.
- scipy, gemmi, nmrglue nur lazy importieren (`test_start_ohne_scipy`). Nie in Messdatenordner schreiben.
- Prüfen: Einzeltests je Datei, am Ende die **ganze Suite** (`python -m pytest -q`, ~6 min, im Hintergrund). Sage ehrlich, was du ausgeführt hast und was nicht.

## Fertig, wenn
Neue Tests und volle Suite grün. Antworte kurz: Dateien, Testergebnis, Messzeiten, offene Punkte (besonders: wo die Indizierung mehrdeutig bleibt).
