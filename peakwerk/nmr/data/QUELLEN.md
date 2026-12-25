# Verschiebungsbereiche bereiche.json

Perzentil-Tabellen und Wahrscheinlichkeiten je Verschiebung, abgeleitet aus **nmrshiftdb2** (Datei `nmrshiftdb2withsignals.sd`,
33 637 Moleküle mit gemessenen 1H-/13C-Spektren und Atomzuordnung; berechnete Spektren sind ausgeschlossen).
Ableitung: `tools/nmr_bereiche_ableiten.py` (Struktur-getrennt: 20 % der Strukturen nur zum Prüfen). Vergleich: `docs/VALIDIERUNG.md`.

Die Datei enthält nur Statistik (Bereiche, Zähler, Dichten), keine Strukturen und keine einzelnen Spektren.
Quelle: https://nmrshiftdb2.sourceforge.io (Kuhn, Schlörer u. a.). Die Lizenz des Datensatzes ist hier nicht geprüft
(nmrshiftdb2 nennt offene Daten; vor einer Weitergabe bitte die Lizenzseite des Projekts prüfen).

# ¹³C-Vorhersagenetz c13net.npz

Gewichte der genauen Stufe von shiftpred 1.2.0 (https://github.com/steinbeck/shiftpred, MIT-Lizenz, Copyright (c) 2026 Christoph
Steinbeck), als float16 gespeichert, 4,6 MB. Bau und Vergleich mit dem Original: `tools/build_c13net.py` (höchstens 0,02 ppm Unterschied).
Trainiert mit gemessenen Werten aus nmrshiftdb2 (open content license) und NMRexp (Zenodo 17296666, CC BY 4.0), dazu Strukturen
aus COCONUT (CC0). Die Datei enthält Netzgewichte, keine Strukturen oder Spektren. Lizenzhinweis von shiftpred zu nmrshiftdb2: Software,
die darauf aufbaut, muss quelloffen sein; vor einer Weitergabe von Peakwerk klären. Prüfung: `docs/VALIDIERUNG.md`.

# ¹³C-Vorhersagetabelle hose13c.json.gz

Ersatz, wenn das Netz eine Struktur nicht lesen kann.

Median, Streuung und Zahl der gemessenen ¹³C-Verschiebungen je Umgebungsschlüssel (Atom + Schalen 1–4, siehe `peakwerk/nmr/hose.py`),
aus derselben nmrshiftdb2-Datei (Feld „Spectrum 13C 0“, nur eindeutig zugeordnete Kohlenstoffe, Schlüssel mit mindestens 2 Beobachtungen).
Bau: `tools/build_hose.py` (braucht RDKit, nur dort). Keine Strukturen oder einzelnen Spektren in der Datei, 946 kB.
Prüfung (10 % der Moleküle zurückgehalten, `--holdout 0.1`): 36 247 Vorhersagen, alle mit Treffer, mittlerer Fehler 3,05 ppm,
Median 1,32 ppm; Schale 4: 1,50 ppm (17 313), Schale 3: 2,96 ppm, Schale 2: 4,70 ppm. Lizenz wie oben: vor Weitergabe prüfen.

# ¹H-Vorhersagetabelle hose1h.json.gz

Median, Streuung und Zahl der gemessenen ¹H-Verschiebungen je Umgebungsschlüssel (Kohlenstoff mit H, Schalen 0–4 wie bei ¹³C, siehe
`peakwerk/nmr/hose.py`), aus derselben nmrshiftdb2-Datei (Felder „Spectrum 1H n“; ein Wert je Kohlenstoff = Median seiner zugeordneten
Signale, diastereotope H zusammengefasst; Spektren mit „Program“/„NMRProgram“ = berechnet sind ausgeschlossen; Schlüssel mit mindestens
2 Beobachtungen). Bau: `tools/build_hose1h.py` (braucht RDKit, nur dort), 17 256 Moleküle, 30 924 Schlüssel, 274 kB. Keine Strukturen oder
einzelnen Spektren in der Datei. Eine Lösungsmittel-Auswahl gibt es nicht: im SDF ist es bei etwa 80 % der Spektren „Unreported“, und der
Fehler an CDCl3-Spektren (0,21 ppm) weicht kaum vom Gesamtfehler (0,24 ppm) ab.
Prüfung (`--holdout 0.1`, Random(1) wie bei ¹³C): 1 725 Testmoleküle, 11 380 Kohlenstoffe, alle mit Treffer, mittlerer Fehler **0,24 ppm**
(Median 0,11) gegen 0,35 ppm (Median 0,18) für die Bereichstabelle `bereiche.json` auf denselben Atomen. Mit den Teststrukturen von
`bereiche.json` (`--holdout-key`, 3 405 Moleküle, 22 828 Kohlenstoffe): 0,25 gegen 0,35 ppm. `simulate.py` nutzt die Tabelle, ohne Treffer
weiter `bereiche.json`.

**Lizenz:** Die Hauptseite von nmrshiftdb2 (https://nmrshiftdb.nmr.uni-koeln.de/) sagt: „The nmrshiftdb2 software is open source, the data
is published under an open content license.“ Den Namen der Lizenz (z. B. CC-Variante) konnte ich auf den erreichbaren Seiten nicht finden
(sourceforge.net und nmrshiftdb2.sourceforge.io liefern 403 bzw. keine Angabe). Die Dateien enthalten nur abgeleitete Statistik. Vor der
Weitergabe im Installer den Lizenztext beim Projekt (nmrshiftdb2-admin@uni-koeln.de) oder im Datensatz nachlesen; Quelle angeben
(Steinbeck, Kuhn: NMRShiftDB, Phytochemistry 2004; Kuhn, Schlörer: Magn. Reson. Chem. 2015).

# Gemessene Referenz-Signallisten nmrshiftdb_ref.json.gz

Gemessene ¹H- und ¹³C-Signallisten je InChIKey (Feld „INChI key“ der SDF) aus derselben nmrshiftdb2-Datei: Verschiebung (ppm),
bei ¹³C die Multiplizität (S/D/T/Q), Lösungsmittel, Feldstärke und nmrshiftdb2-ID; je Kern höchstens 3 Spektren je Verbindung;
Spektren mit „Program“/„NMRProgram“ (berechnet) sind ausgeschlossen. 43 400 Verbindungen (17 501 mit ¹H, 32 773 mit ¹³C), 2,0 MB.
Bau: `tools/build_nmrshiftdb_index.py` (kein RDKit nötig). Anders als die Tabellen oben enthält diese Datei **einzelne Spektren**
(Signallisten, keine Strukturen); Nutzung: `peakwerk/mol/references.py` (Anzeige als Referenz, ohne Netz). Lizenz wie oben: Name
nicht geprüft („open content license“); vor Weitergabe im Installer klären. Quelle im Programm: „NMRShiftDB2 <ID>“.

## hetero.json (31P, 19F, 11B: Klassenverteilung je Verschiebungsbereich)
Nur Zählwerte (Bereich 5 ppm, 11B 4 ppm; ab 5 Werten), abgeleitet aus `nmrshiftdb2withsignals.sd` (nmrshiftdb2,
C. Steinbeck, S. Kuhn u. a.; Datenlizenz wie dort angegeben, https://nmrshiftdb.nmr.uni-koeln.de). Keine
Spektren oder Strukturen übernommen. Klasse je Atom per SMARTS. Ilm-NMR und NMRexp wurden hier nicht verwendet.
Güte (20 % der Strukturen zurückgehalten, häufigste Klasse des Bereichs): 31P 0,63 (häufigste Klasse überhaupt 0,35;
n=1693), 19F 0,72 (0,44; n=1192), 11B 0,65 (0,33; n=46, klein). Schlecht erkannt: Phosphinoxid, Phosphoramid,
Phosphoniumsalz, Vinyl-/Aryl-F. 29Si weggelassen (zu wenige Werte).


# ¹H-Netzkopf h1net.npz

Eigene Gewichte (548 kB, float16), Bau: `tools/build_h1net.py` (nur numpy/scipy, RDKit zum Lesen; fester Zufallskeim).
Gelernt aus den gemessenen ¹H-Spektren derselben nmrshiftdb2-Datei (Training 12 098 Moleküle); Eingabe sind die
Atommerkmale des ¹³C-Netzes (siehe oben, shiftpred, MIT). Die Datei enthält keine Strukturen oder Spektren.
Der BMRB-Prüfsatz ging nicht ins Training ein und wird nicht ausgeliefert.

# Lizenz von nmrshiftdb2 (nachgelesen 25.12.2026)

Quelle: https://nmrshiftdb.nmr.uni-koeln.de/nmrshiftdbhtml/nmrshiftdb2datalicense.txt, Titel „nmrshiftdb2 Database License“,
nach eigener Angabe aus der ODbL abgeleitet, ergänzt um Abschnitt 4.5. Wortlaut von 4.5 (Anfang): „If you build a software
which relies on the database, a derivative database or a produced work for its functionality, this software must be licensed
under an Open Source Initiative-approved license.“ Weiter: „This includes, but is not restricted to, NMR prediction software
using the database for the prediction.“ Abschnitt 4.3 verlangt bei öffentlicher Nutzung abgeleiteter Werke einen Hinweis;
als Beispiel: „Contains information from nmrshiftdb2 (www.nmrshiftdb.org), which is made available here under the
nmrshiftdb2 Database License.“ Weitere Pflichten (4.2, 4.4, 4.7) im Lizenztext. Ob und wie Peakwerk das erfüllt, ist vor
einer Weitergabe vom Projektinhaber zu entscheiden; das Repo hat dafür noch keine LICENSE-Datei.
Die älteren Angaben „open content license“ oben stammen von der Projektseite; maßgeblich ist dieser Text.
