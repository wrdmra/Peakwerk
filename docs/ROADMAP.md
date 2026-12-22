# Peakwerk-Roadmap: eine Übersicht über alle Proben, Zahlen, denen man trauen kann

Planungsstand 22. Dezember 2026 · Ausgangspunkt Release v2.14.0.
Abgeschlossen: [W1–W8](ROADMAP_W1-W8.md), [V1–V9](ROADMAP_V1-V9.md), [R1–R10](ROADMAP_R1-R10.md),
[Molekül-Arbeitsplatz M1–M7](ROADMAP_MOLEKUEL.md), [Planung bis 3.21.0](ROADMAP_2026.md).

**Ziel:** Alle Proben eines Projekts stehen mit ihren Kennwerten in einer Tabelle, jede Zahl nennt ihre Unsicherheit und
Herkunft, und das Ergebnis kommt ohne Umweg nach Word und Excel.

Grundlage: Durchsicht des Codes und der 135 `shortcut:`-Kommentare, die offenen Punkte aus W1–W8. Nutzen und Aufwand
sind Einschätzungen.

| Schritt | Schwerpunkt | Ergebnis im Labor | Aufwand |
| --- | --- | --- | --- |
| X1 | Bekannte Fehlerquellen | DOSY-Koeffizienten und DLS-Größen stimmen auch bei geformten Gradienten und anderen Lösungsmitteln. | klein |
| X2 | Nach Word und Excel | Abbildung und Tabelle kopieren, einfügen, fertig. | klein |
| X3 | Probenübersicht | Eine Tabelle: Zeile = Probe, Spalten = Größe, λmax, Bandlücke, Φ, Reinheit … über alle Methoden. | groß |
| X4 | Rückgängig überall | Ein Fehlklick kostet in keinem Reiter mehr Arbeit. | mittel |
| X5 | Quantenausbeute belastbar | Φ aus einer Verdünnungsreihe mit Unsicherheit statt aus einem Punkt. | mittel |
| X6 | Liganden im NMR | Freier und gebundener Ligand unterschieden, Liganden je Partikel, Abgleich mit der TGA. | mittel |
| X7 | Verläufe auswerten | Wachstum, Alterung und Kinetik direkt aus dem Vergleich, nicht nur eine Gerade. | klein |
| X9 | Fragmente aus NMR und IR | Funktionelle Gruppen und Molekülbausteine sicherer erkannt, mit den verbesserten Modellen aus den eigenen Repos. | mittel |
| X8 | Einstieg und Pflege | Beispielprojekt zum Ausprobieren, Reste aus W1–W8. | laufend |

Empfehlung: X1 zuerst, weil es Zahlen betrifft, die heute falsch sein können. X2 ist der kleinste Schritt mit täglichem
Nutzen. X9 läuft gleich mit, weil Modell und Regeln schon vorliegen. X3 ist der größte Gewinn und baut auf Vergleich, Wiederholungen und Fundliste auf. X6 braucht X1.

## X1 · Bekannte Fehlerquellen

- **DOSY:** Gerechnet wird mit rechteckigen Gradienten. Bei geformten Pulsen (SMSQ, Sinus) ist b kleiner, D käme dann zu klein
  heraus. Zuerst klären, ob TopSpin den Formfaktor schon in die `difflist` einrechnet; danach Form aus den Parametern lesen und
  effektives b benutzen, oder nur anzeigen, dass es schon berücksichtigt ist. Nie doppelt korrigieren.
- **DLS:** Viskosität und Brechungsindex werden von Hand eingetragen, vorbelegt ist Wasser bei 25 °C. Auswahl gängiger
  Lösungsmittel (Toluol, Hexan, Chloroform, Ethanol …) mit Temperaturabhängigkeit und Quelle. Eine fertige
  Größenverteilung aus der Gerätedatei wird nicht stillschweigend umgerechnet.
- **Gewichtete Anpassung** in Titration und Peakfit, wo Unsicherheiten je Punkt vorliegen.
- **Kalibriergerade HPLC/GC:** Gewichtung 1/x wählbar, Residuen entscheiden sichtbar.
- **Abnahme:** D einer Referenz mit publiziertem Wert und bekannter Pulsform; Viskositäten gegen Tabellenwerte bei
  mindestens zwei Temperaturen; ohne neue Angaben bleiben alle bisherigen Ergebnisse gleich.

## X2 · Nach Word und Excel

Der Abbildungsdialog speichert Dateien, kann aber nichts in die Zwischenablage legen. Tabellen lassen sich nur an einigen
Stellen kopieren, nach Excel geht es über CSV.

- „Bild kopieren“ im Abbildungsdialog: in der eingestellten Breite in mm und mit richtiger Auflösung.
- Jede Ergebnistabelle: Strg+C und Rechtsklick kopieren so, dass Word eine Tabelle und Excel echte Zahlen erhält
  (Dezimaltrennzeichen passend). Unsicherheiten auf Wunsch in eigener Spalte.
- Excel-Datei (.xlsx) mit Kennwerten, Einzelwerten und Kurvendaten, ohne neue große Abhängigkeit.
- **Abnahme:** Einfügen in Word und Excel am echten Rechner; Bildbreite in Word auf 0,5 mm; Zahlen in Excel rechenbar.
  Damit wird auch das offene SVG aus W1 in Word geprüft.

## X3 · Probenübersicht

Die Messreihe kennt nur ¹H, IR und HPLC/GC. Der Vergleich kann viele Dateien, aber immer nur eine Methode. Niemand zeigt
alle Werte einer Probe neben denen der anderen.

- Tabelle mit einer Zeile je Probe und wählbaren Kennwerten aller Methoden, mit Mittelwert ± Streuung und n. Leere
  Felder heißen „nicht gemessen“, unsichere sind gekennzeichnet.
- Füllen aus der Fundliste eines Projektordners; Zuordnung Datei → Probe als Vorschlag aus Ordner und Dateiname, gilt
  erst nach Bestätigung.
- Klick auf eine Zahl öffnet die Messung im Reiter mit genau den Einstellungen, aus denen sie stammt. Geänderte Dateien
  und veraltete Werte fallen auf.
- Zwei Kennwerte gegeneinander auftragen, z. B. Größe gegen Bandlücke. Sortieren und nach Eigenschaften filtern.
- Die bestehende Messreihe geht darin auf, damit es nicht zwei Wege gibt. Alte Sitzungen bleiben lesbar.
- **Abnahme:** jeder Wert gleich dem im Einzelreiter; ein Projekt mit 50 Proben und 5 Methoden bleibt flüssig (messen); die
  vorhandenen echten NMR-, UV/Vis-, DLS- und IR-Dateien ohne Nacharbeit richtig zugeordnet.

## X4 · Rückgängig überall

Rückgängig gibt es für NMR (1D und 2D) und IR, sonst nicht.

- Strg+Z und Strg+Y in allen Reitern sowie in Vergleich, Übersicht und Nanopartikel-Blatt, mit dem vorhandenen
  Befehlsstapel. Der Menüeintrag nennt, was zurückgenommen wird.
- Gilt für Einstellungen, Bereiche, gelöschte Peaks, Gruppen und entfernte Dateien. Laden einer Datei leert den Stapel nur
  im betroffenen Reiter.
- **Abnahme:** je Reiter eine Folge von zehn Änderungen vollständig zurück und wieder vor, Ergebnis Zahl für Zahl gleich.

## X5 · Quantenausbeute belastbar

Heute stammt Φ aus einem Messpunkt je Probe und Standard und hat keine Unsicherheit.

- Verdünnungsreihe: integrierte Fluoreszenz gegen Absorptanz für Probe und Standard, Φ aus dem Verhältnis der Steigungen.
  Punkte mit A über 0,1 und sichtbare Krümmung werden gekennzeichnet.
- Unsicherheit aus Steigungen, Φ des Standards und Brechungsindex; der größte Beitrag wird genannt.
- Korrekturkurve des Detektors laden und anwenden (im NIR entscheidend). Fehlt sie, steht das am Ergebnis. Eine schon im
  Gerät korrigierte Messung wird nicht noch einmal korrigiert.
- NIR-Standards an den Originalarbeiten prüfen, sobald die PDFs vorliegen.
- **Abnahme:** künstliche Reihe mit bekanntem Φ; Unsicherheit gegen Simulation; ein publiziertes Paar zweier Standards.

## X6 · Liganden im NMR

- Freien und gebundenen Liganden trennen: Linienbreite und Diffusionskoeffizient, dazu Anteile aus der Anpassung
  überlagerter breiter und schmaler Signale. Ohne DOSY nur als Hinweis.
- Liganden je Partikel und je nm² aus qNMR mit internem Standard, Kerndurchmesser und Teilchenkonzentration. Rechenweg und
  Annahmen stehen dabei.
- Im Nanopartikel-Blatt neben dem Wert aus der TGA, mit Unsicherheiten und Hinweis bei Widerspruch.
- Breite Signale gebundener Liganden werden leicht unterschätzt (T2, Basislinie); das Programm warnt davor.
- **Abnahme:** künstliche Spektren mit bekanntem Anteil; Handrechnung für die Belegung; publiziertes Beispiel, z. B. Oleat auf
  CdSe oder PbS. Ohne echte Messung gilt der Schritt als vorläufig.

## X7 · Verläufe auswerten

Kennwert gegen Zeit kennt nur eine Gerade. Die Kinetik 0., 1. und 2. Ordnung steckt in der Reaktionsverfolgung.

- Dieselben Modelle im Vergleich anbieten, dazu einfache Sättigung und für Partikelwachstum d³ gegen t (LSW).
- Modelle über AICc und Residuen vergleichen, keines als „richtig“ ausgeben. Wert zu einem Zeitpunkt nur innerhalb des Messbereichs.
- Geschwindigkeitskonstanten bei mehreren Temperaturen mit Unsicherheit an Arrhenius/Eyring übergeben.
- **Abnahme:** gleiche Ergebnisse wie die Reaktionsverfolgung; künstliche Daten mit bekannten Konstanten.

## X9 · Fragmente aus NMR und IR

Peakwerk rechnet mit einem IR-Gruppenmodell aus 6021 Strukturen und einer alten Kopie von `wrdmra/ir`. Aus dem NMR kommen nur
einfache ¹H-Fragmente aus Kopplungspartnern, ¹³C fließt dort nicht ein. Beide Repos sind inzwischen weiter.

- **IR (X9a):** `wrdmra/ir` neu übernehmen: Modell aus 10 343 Spektren (NIST und ATR, 35 Gruppen), Summenformel per Bayes
  verrechnet, schräge Grundlinie und Luft-CO₂ erkannt. Welches Modell je Messart gilt, entscheidet der Vergleich auf
  Spektren, die keines der beiden kennt; sonst zählen nur die im Repo dokumentierten Werte zurückgehaltener Stoffe. Schwache
  Gruppen (Thiol, Halogene, Sulfonylguanidine) werden als solche bezeichnet. Trefferquote je Gruppe steht am Ergebnis.
- **NMR (X9b):** Regeln `analyze groups` aus `wrdmra/nmr` (AILSA, MIT) für ¹H und ¹³C zusammen: Ethyl, Isopropyl, tert-Butyl,
  Säure, Aldehyd, Ketten, Substitutionsmuster am Benzol, Pyridin, Furan, Thiophen, Pyrrol/Indol, Geometrie der
  Doppelbindung; dazu, wie viele H und Ungesättigtheiten noch offen sind. Bereiche für ³¹P, ¹⁹F, ¹¹B und ²⁹Si als kleine
  abgeleitete Tabelle, wenn sie auf zurückgehaltenen Stoffen trägt.
- **Zusammen:** eine Fragmentliste je Probe mit Beleg aus NMR, IR und Formel; Übereinstimmung und Widerspruch sichtbar. Klick
  springt zum Signal oder zur Bande. Die Liste füttert Strukturvergleich und Plausibilitätsprüfung. Die Quellen zählen nicht
  doppelt, und es entsteht keine Gesamtwahrscheinlichkeit, die niemand geprüft hat.
- Große Datenbanken (über 700 MB) kommen nicht ins Programm. Spektren mit fremden Rechten auch nicht, nur abgeleitete Gewichte
  mit Quelle und Lizenz.
- **Abnahme:** Präzision und Trefferquote vorher/nachher je Gruppe auf Stoffen, die nicht im Training waren; die echten NMR- und
  IR-Dateien; Literatur-Signallisten. Was nicht besser wird, wird nicht übernommen.

## X8 · Einstieg und Pflege

- Beispielprojekt aus freien Testdaten, von der Startseite zu öffnen; zugleich der Ablauf für die Endprüfung nach einer Installation.
- Vergleich: Segment bei TGA/DSC und Übergang bzw. Redoxpaar je Probe wählbar statt fester Vorgabe.
- Bild: Linie durch „D50“ bei sehr schmalen Verteilungen; Kontextmenü „Export…“ auf Deutsch.
- Englische Fachbegriffe einmal gegenlesen lassen.
- `app.py` und `nmr/view.py` teilen, wenn X3 und X4 dort ohnehin eingreifen.

## Welche Daten welchen Schritt absichern

Ohne diese Dateien läuft die Umsetzung mit künstlichen Daten, und das Ergebnis ist entsprechend vorläufig.

| Datei | hilft bei |
| --- | --- |
| Drei Wiederholungen einer Probe (DLS, UV/Vis) | X3, Nachprüfung W2 |
| DOSY, am besten auch einer bekannten Substanz | X1, X6 |
| ¹H-NMR der Partikel und des freien Liganden, mit internem Standard | X6 |
| TGA und TEM-Durchmesserliste derselben Partikel | X6, Nachprüfung W7 |
| Fluoreszenz von Probe und Standard als Verdünnungsreihe, Korrekturkurve | X5 |
| Reihe über die Zeit (UV/Vis, DLS) | X7 |
| Zetapotenzial-Export vom Zetasizer | Aufnahme in den DLS-Reiter, erst mit Datei planbar |

Weiter offen: Raman, HPLC mit Kalibriersatz, PXRD mit Standard, LC-MS2, Varian/Agilent. Bruker RAW4 bleibt ungelesen, solange
keine offene Beschreibung vorliegt.

## Bewusst nicht geplant

- Cloud, Benutzerkonten und Mehrbenutzerbetrieb: Messdaten bleiben lokal.
- Elektronisches Laborjournal: Die Übersicht verweist auf Proben, sie ersetzt kein Journal.
- Automatische Strukturaufklärung ohne Vorschläge: dafür gibt es AILSA (`nmr/`).
- KI-Deutung ohne nachvollziehbaren Rechenweg.
- Partikelerkennung in TEM-Bildern: dafür gibt es ImageJ.
- Rietveld-Verfeinerung: Pawley reicht für Zelle und Phasenreinheit.

## Regeln für alle Schritte

- Jeder Schritt einzeln: umsetzen, Tests, volle Suite, lokal committen, Stand hier abhaken.
- Push, GitHub-Build und Release nur auf Wunsch.
- Tests laufen ohne Netz. Startzeit bleibt unverändert (schwere Module nur lazy).
- Jede neue Zahl bekommt Einheit und Unsicherheit und wird gegen echte oder publizierte Daten geprüft.
- Nichts wird in Messdatenordner geschrieben; private Messdaten kommen nicht ins Repository.

## Stand

- [x] X1 · [x] X2 · [x] X3 · [x] X4 · [x] X5 · [x] X6 (vorläufig, ohne echte Messung) · [x] X7 · [x] X8 · [x] X9

Offene Belege je Schritt stehen in `docs/VALIDIERUNG.md`.
