# Verschiebungsbereiche bereiche.json

Perzentil-Tabellen und Wahrscheinlichkeiten je Verschiebung, abgeleitet aus **nmrshiftdb2** (Datei `nmrshiftdb2withsignals.sd`,
33 637 Moleküle mit gemessenen 1H-/13C-Spektren und Atomzuordnung; berechnete Spektren sind ausgeschlossen).
Ableitung: `tools/nmr_bereiche_ableiten.py` (Struktur-getrennt: 20 % der Strukturen nur zum Prüfen). Vergleich: `docs/VALIDIERUNG.md`.

Die Datei enthält nur Statistik (Bereiche, Zähler, Dichten), keine Strukturen und keine einzelnen Spektren.
Quelle: https://nmrshiftdb2.sourceforge.io (Kuhn, Schlörer u. a.). Die Lizenz des Datensatzes ist hier nicht geprüft
(nmrshiftdb2 nennt offene Daten; vor einer Weitergabe bitte die Lizenzseite des Projekts prüfen).

# ¹³C-Vorhersagetabelle hose13c.json.gz

Median, Streuung und Zahl der gemessenen ¹³C-Verschiebungen je Umgebungsschlüssel (Atom + Schalen 1–4, siehe `peakwerk/nmr/hose.py`),
aus derselben nmrshiftdb2-Datei (Feld „Spectrum 13C 0“, nur eindeutig zugeordnete Kohlenstoffe, Schlüssel mit mindestens 2 Beobachtungen).
Bau: `tools/build_hose.py` (braucht RDKit, nur dort). Keine Strukturen oder einzelnen Spektren in der Datei, 946 kB.
Prüfung (10 % der Moleküle zurückgehalten, `--holdout 0.1`): 36 247 Vorhersagen, alle mit Treffer, mittlerer Fehler 3,05 ppm,
Median 1,32 ppm; Schale 4: 1,50 ppm (17 313), Schale 3: 2,96 ppm, Schale 2: 4,70 ppm. Lizenz wie oben: vor Weitergabe prüfen.
