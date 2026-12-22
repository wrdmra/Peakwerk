# Peakwerk-Roadmap: vom Spektrum zum fertigen Ergebnis

Planungsstand 22. Dezember 2026 · Ausgangspunkt Release v2.11.1 · Vorschlag, noch nicht abgestimmt.
Abgeschlossen: [Molekül-Arbeitsplatz M1–M7](ROADMAP_MOLEKUEL.md), [Planung bis 3.21.0](ROADMAP_2026.md).

**Ziel:** Peakwerk liest und zeigt inzwischen viele Methoden. Jetzt sollen die Auswertungen bis zum Ergebnis reichen,
das im Laborbuch steht: Umsatz, Gehalt, Bindungskonstante, bestätigte Struktur.

Grundlage: Review von 2.11.0, die `shortcut:`-Kommentare und ein Abgleich mit dem Code. Der Nutzen im Labor ist eine
Einschätzung und nicht abgefragt.

| Schritt | Schwerpunkt | Ergebnis im Labor | Aufwand |
| --- | --- | --- | --- |
| R1 | Bekannte Fehler und Datenverlust | Keine Auswertung geht mehr ohne Rückfrage verloren. | klein |
| R2 | Abnahme mit echten Gerätedateien | Belegt, dass die eigenen Dateien richtig gelesen werden. | klein, braucht Dateien |
| R3 | Strukturprüfung auf einen Klick | Molekül + ¹H, ¹³C, 2D, MS, IR → Übersicht „passt / offen / widerspricht“. | mittel |
| R4 | Reaktionsverfolgung | Umsatz gegen Zeit, k und Halbwertszeit aus einer Spektrenserie. | mittel |
| R5 | HPLC/GC quantitativ | Kalibriergerade und interner Standard → Gehalt in mg/mL. | mittel |
| R6 | MS/MS auswerten | Fragmentpeaks mit Formel, Neutralverlust und Teilstruktur. | mittel |
| R7 | Ansatzrechner und Reaktionsschema | Edukte und Äquivalente → Einwaagen, Ausbeute, Text für den Experimentalteil. | mittel |
| R8 | Titration und Bindungskonstanten | K_a aus NMR-, UV/Vis- oder Fluoreszenztitration. | mittel |
| R9 | PXRD: Phasen und Zelle | Phasen gegen eigene CIF-Sammlung suchen, Gitterparameter verfeinern. | groß |
| R10 | Bedienung und Wartbarkeit | Weniger Klicks, lesbar für Farbenblinde, kleinere Quelldateien. | laufend |

Empfehlung: R1 und R2 zuerst, dann R3 und R4 und danach ein Release. R5–R9 sind voneinander unabhängig und lassen sich
nach Bedarf umsortieren.

## R1 · Bekannte Fehler und Datenverlust

- „Aus FID neu verarbeiten“ verwirft Peaks und Integrale ohne Rückfrage → Bereiche behalten, neu integrieren und den
  Schritt rückgängig machen können.
- H-Werte der Signaltabelle nach einer Phasenkorrektur auch ohne Handkalibrierung neu berechnen.
- Diffusions-, Kinetik- und PL-Dialoge: Werte der vorigen Datei nicht stehen lassen.
- SHELX: codierte U-Werte (`10.05`) und gleiche Atomnamen in mehreren `RESI` richtig lesen (danach `rust-anything gate`).
- Summenformelsuche: Methan, Harnstoff und ähnliche kleine Moleküle nicht durch die H/C- und N/C-Regeln ausschließen.
- **Abnahme:** je Punkt ein Test, der vorher fehlschlägt.

## R2 · Abnahme mit echten Gerätedateien

- Je Gerät eine echte Datei gegen die Herstellersoftware prüfen: Peaklagen, Integrale, Achsen, Einheiten.
- Vorrang haben bisher nur nach Formatbeschreibung gebaute oder ungeprüfte Teile: DOSY, Varian/Agilent, DLS-Export, HPLC.
- Molfile aus echtem ChemDraw einfügen; eine Projektkopie auf einem zweiten PC öffnen.
- **Abnahme:** Tabelle „Gerät · Datei · Sollwert · Abweichung“ in `VALIDIERUNG.md`. Was nicht vorliegt, bleibt dort
  als „ungeprüft“ stehen. Dateien kommen nur mit Zustimmung ins Repository.

## R3 · Strukturprüfung auf einen Klick

Fast alle Teile gibt es (Vorhersage, Kandidatenvergleich, Kreuzpeak-Prüfung, HRMS), sie sind aber auf mehrere Fenster
verteilt.

- Knopf „Struktur prüfen“ im Molekül-Reiter: ein Ergebnisblatt für alle geöffneten Messungen der Probe.
- HSQC, HMBC und COSY aus der Struktur vorhersagen und als Marken über das gemessene 2D-Spektrum legen.
- Zuordnung ¹H/¹³C als Gesamtoptimum statt Signal für Signal (`scipy.optimize.linear_sum_assignment`).
- Je Signal eine Begründung und ein Sprung ins Spektrum. Keine Prozentzahl „Struktur richtig“, solange sie nicht an
  falschen Strukturen geprüft ist.
- **Abnahme:** 10 Stoffe aus Referenzdaten, je mit der richtigen Struktur und zwei Isomeren. Angegeben wird, wie oft
  die richtige vorn liegt.

## R4 · Reaktionsverfolgung

Vorhanden sind relative Integrale über mehrere Spektren sowie Arrhenius und Eyring. Dazwischen fehlt der Schritt von
den Integralen zur Geschwindigkeitskonstante.

- Zeitachse aus den Messzeiten der Bruker-Ordner oder von Hand; Edukt- und Produktbereich festlegen.
- Umsatz und Konzentration gegen Zeit, Fit 0., 1. und 2. Ordnung mit Fehlerangabe und Residuen, Halbwertszeit.
- k direkt an Arrhenius/Eyring übergeben. Danach dieselbe Rechnung für UV/Vis und HPLC/GC nutzen.
- **Abnahme:** simulierte Reihen mit Rauschen (k innerhalb der angegebenen Unsicherheit) und eine echte Messreihe.

## R5 · HPLC/GC quantitativ

Bisher gibt es Flächenprozente und Trennkennzahlen, aber keinen Gehalt.

- Kalibriergerade je Substanz (Fläche gegen Konzentration) mit R², Nachweis- und Bestimmungsgrenze; der Rechenkern der
  UV/Vis-Kalibrierung wird wiederverwendet.
- Interner Standard mit Responsefaktor; Peaks über Zeitfenster benennen.
- Mehrere Chromatogramme überlagern, mehrere Detektorkanäle wählen; Gehalt auch in der Messreihe.
- **Abnahme:** nachgerechnetes Lehrbuchbeispiel und ein echter Kalibriersatz.

## R6 · MS/MS auswerten

MS2-Scans werden gelistet und angezeigt, aber nicht gedeutet.

- Fragmentpeaks mit möglichen Teilformeln der Vorläuferformel und typischen Neutralverlusten (H₂O, CO, NH₃ …) beschriften.
- Bei bekanntem Molekül Teilstrukturen aus einfachen und doppelten Bindungsbrüchen zuordnen.
- Vergleich mit dem geladenen MassBank-Spektrum: gespiegelte Darstellung und Kosinus-Ähnlichkeit.
- **Abnahme:** 10 MassBank-Spektren; Anteil erklärter Intensität für die richtige und für falsche Strukturen.

## R7 · Ansatzrechner und Reaktionsschema

- Edukte und Reagenzien als Molekül oder Name; Äquivalente, Masse, Volumen (Dichte), Stoffmenge; limitierende Komponente.
- Theoretische Ausbeute und Ausbeute in %. Molmassen kommen aus dem Molekül, Dichten aus den PubChem-Daten.
- Reaktionsschema aus den vorhandenen Strukturbildern: Pfeil, Bedingungen, Export als SVG/PNG.
- Durchführung mit Mengenangaben in den Publikationsexport übernehmen.
- **Nicht geplant:** ein eigenes Laborjournal mit Rechten und Revisionssicherheit.
- **Abnahme:** 5 Vorschriften aus der Literatur nachrechnen.

## R8 · Titration und Bindungskonstanten

- Eingabe: δ, Absorbanz oder Intensität gegen Gastkonzentration, auch direkt aus geöffneten Spektren.
- 1:1-Modell exakt (quadratische Lösung, nicht Benesi-Hildebrand), Verdünnung, globaler Fit über mehrere Signale;
  1:2 erst nach bestandener Abnahme.
- K_a mit Vertrauensbereich und Residuen; Warnung, wenn die Konzentrationen K_a nicht festlegen.
- **Abnahme:** simulierte Daten von K_a = 10 bis 10⁶ M⁻¹ und ein publizierter Datensatz.

## R9 · PXRD: Phasen und Zelle

- Diffraktogramm gegen eine eigene CIF-Sammlung und gezielt geladene COD-Einträge vergleichen, auch als Gemisch.
- Ganzprofilanpassung ohne Strukturmodell (Pawley/Le Bail): Gitterparameter mit Fehler, Nullpunkt, Profil, R_wp.
- **Nicht geplant:** volle Rietveld-Verfeinerung; dafür gibt es GSAS-II, TOPAS und FullProf.
- **Abnahme:** Standard (Si oder LaB₆) innerhalb der zertifizierten Gitterparameter und ein bekanntes Zweiphasengemisch.

## R10 · Bedienung und Wartbarkeit (nebenbei)

- Befehlssuche (Strg+K): Funktion tippen statt im Menü suchen.
- Grün/Orange/Rot zusätzlich mit Symbolen kennzeichnen.
- Beim ersten Start ein Beispielprojekt anbieten.
- Restliche Laufzeittexte und Kurzhilfe ins Englische übersetzen.
- `nmr/view.py` (2064 Zeilen) und `app.py` (1627) beim nächsten größeren Eingriff teilen, nicht als Selbstzweck.
- Bekannte Genauigkeitslücken: ¹³C-Vorhersage bei dünn belegten Umgebungen (Ethanol, Toluol ortho).

## Bewusst nicht geplant

- Cloud, Benutzerkonten und Mehrbenutzerbetrieb: Messdaten bleiben lokal.
- Automatische Strukturaufklärung ohne Vorschläge: dafür gibt es AILSA (`nmr/`).
- KI-Deutung ohne nachvollziehbaren Rechenweg.
- Weitere Messmethoden, bevor R1–R5 stehen.

## Regeln für alle Schritte

- Jeder Schritt einzeln: umsetzen, Tests, volle Suite, lokal committen, Stand hier abhaken.
- Push, GitHub-Build und Release nur auf Wunsch.
- Tests laufen ohne Netz. Startzeit bleibt unverändert (schwere Module nur lazy).
- Jede neue Zahl bekommt Einheit und Unsicherheit und wird gegen echte oder publizierte Daten geprüft.
- Nichts wird in Messdatenordner geschrieben.

## Stand

Alle zehn Schritte umgesetzt am 22. Dezember 2026, Messwerte in `docs/VALIDIERUNG.md`. Offen gebliebene Teile stehen dabei.

- [x] R1 · Bekannte Fehler. Rest: Probenabsorbanz im PL-Reiter bleibt beim Öffnen einer neuen Probe stehen.
- [x] R2 · NMR, DLS, UV/Vis, IR und Einkristall mit echten Dateien geprüft. Rest: DOSY, HPLC, PXRD, Kinetik-Reihen und
  Varian/Agilent ohne echte Daten ungeprüft; Projektkopie auf einem zweiten PC.
- [x] R3 · Strukturprüfung. Rest: unabhängiger Test mit Stoffen, die nicht in NMRShiftDB2 stehen.
- [x] R4 · Reaktionsverfolgung. Rest: echte Zeitreihe.
- [x] R5 · HPLC/GC quantitativ. Rest: echter Kalibriersatz.
- [x] R6 · MS/MS. Rest: echter LC-MS2-Lauf, Negativmodus mit echten Daten.
- [x] R7 · Ansatzrechner. Rest: PubChem-Suche und Dichtevorschlag mit echtem Netz.
- [x] R8 · Titration 1:1. Rest: publizierter Datensatz.
- [x] R9 · PXRD. Rest: zertifizierter Standard (Si oder LaB6).
- [x] R10 · Befehlssuche (Strg+F), Zeichen zu Farben, Beispiel, Englisch. ¹³C-Vorhersage unverändert: gewichtete Mischung
  der Schalen bringt nur 0,012 ppm. Rest: Berichte auf Englisch, große Dateien aufteilen.
