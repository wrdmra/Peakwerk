# Peakwerk-Roadmap: verlässliche Vorhersagen und schneller Probenvergleich

Planungsstand 22. Dezember 2026 · Ausgangspunkt Release v2.12.1.
Abgeschlossen: [R1–R10](ROADMAP_R1-R10.md), [Molekül-Arbeitsplatz M1–M7](ROADMAP_MOLEKUEL.md), [Planung bis 3.21.0](ROADMAP_2026.md).

**Ziel:** Was Peakwerk vorhersagt, soll stimmen oder als unsicher erkennbar sein. Und mehrere Proben sollen sich in jeder
Methode direkt nebeneinander vergleichen lassen.

Grundlage: das Beispiel 3-Phenyl-1-buten, 18 Stoffe mit bekannten ¹H-Lagen, die `shortcut:`-Kommentare, die Reste aus
R1–R10 und echte DLS-, UV/Vis- und IR-Dateien (Quantenpunkte). Nutzen und Aufwand sind Einschätzungen.

| Schritt | Schwerpunkt | Ergebnis im Labor | Aufwand |
| --- | --- | --- | --- |
| V1 | ¹H-Vorhersage | Keine grob falschen Verschiebungen mehr, Unsicherheit sichtbar. | mittel |
| V2 | Molekül und Spektrum verbinden | Klick auf die Zahl zeigt das Signal und umgekehrt; Bild fertig für die Arbeit. | klein |
| V3 | Proben vergleichen | DLS, UV/Vis, IR und PL mehrerer Proben übereinander, mit Wertetabelle. | mittel |
| V4 | Dateien ohne Nachdenken öffnen | Unklare Tabelle → Vorschau mit Spaltenwahl statt Fehlermeldung. | mittel |
| V5 | Nanopartikel-Blatt | Größe, Bandkante, Emission und Ligandenbanden einer Probe auf einer Seite. | mittel |
| V6 | Verlässliche Phase | „Autophase“ macht ein gut phasiertes Spektrum nicht mehr schlechter. | klein |
| V7 | Bekannte Lücken und Pflege | Reste aus R1–R10, englische Berichte, kleinere Quelldateien. | laufend |

Empfehlung: V1 und V2 zuerst, danach V3 und V4. V5 baut auf V3 auf, V6 und V7 sind unabhängig.

## V1 · ¹H-Vorhersage

Gemessen an 45 Lagen (CDCl₃, Tabellenwerte): Trifft die Tabelle die Umgebung bis Schale 4, ist der mittlere Fehler
0,08 ppm. Kennt sie nur das Atom selbst (Schale 0), sind es 1,44 ppm, im schlimmsten Fall 2,6 ppm (CH₂Cl₂: 2,70 statt
5,30; Ethanol-CH₂: 2,70 statt 3,72). Angezeigt wird beides gleich.

- Schale 0 nicht mehr als Vorhersage ausgeben; stattdessen Inkrementregeln (Shoolery für CH₂/CH, Substituenteninkremente
  für Aromaten und Alkene) oder die Bereichsmitte wie bei ¹³C.
- Dünn belegte Schalen (n = 2) gegen die nächstkleinere abwägen. Beispiel: ortho-H in 3-Phenyl-1-buten 6,76 ppm aus zwei
  Messwerten, üblich sind etwa 7,2 ppm.
- =CH₂ mit zwei verschiedenen H rechnen: zwei Signale mit J(trans) ≈ 17 und J(cis) ≈ 10 Hz statt eines gemittelten
  Dubletts mit 13 Hz.
- OH und NH als „breit, lösungsmittelabhängig“ kennzeichnen statt mit einem scheinbar genauen Wert (3,00; 6,00).
- Unsicherheit und Herkunft auch in der ¹H-Tabelle zeigen, wie bei ¹³C.
- **Abnahme:** Kreuzvalidierung an ganzen, zurückgehaltenen Molekülen vorher/nachher; die 45 Lagen als Test, kein Fehler
  über 0,5 ppm; die Trefferquote von „Struktur prüfen“ (R3) wird nicht schlechter.

## V2 · Molekül und Spektrum verbinden

- [x] Zahlen am Molekül: gerade, gleicher Abstand, keine Überlappung; ebenso die Atomnummern im Reiter „Struktur“.
- Klick auf eine Zahl hebt Signal und Tabellenzeile hervor, Klick ins Spektrum die Atome.
- Unsichere Werte blasser zeigen (nutzt V1).
- Bild mit Verschiebungen kopieren und als SVG/PNG speichern; gemessene statt vorhergesagter Werte wählbar.
- **Abnahme:** jeder Weg (Zahl → Signal, Signal → Zahl) mit Test, auch bei gleichwertigen Atomen.

## V3 · Proben vergleichen

Messreihen gibt es für NMR, IR, HPLC/GC, UV/Vis, Thermoanalyse und PXRD, nicht für DLS und Fluoreszenz. Im UV/Vis-Reiter
lassen sich nur Spektren derselben Datei überlagern.

- Mehrere Dateien gleichzeitig hineinziehen → Frage „Vergleichen oder einzeln öffnen?“.
- Gemeinsame Überlagerung für DLS, UV/Vis, IR und PL: Farbe und Name je Probe, ein-/ausblenden, normieren, versetzen.
- Wertetabelle darunter (z. B. Modus und D50, λmax und Bandkante, Bandenlagen) mit Differenz zur ersten Probe.
- Beim Öffnen einer neuen PL-Probe keine Absorbanz der vorigen Probe stehen lassen (Rest aus R1).
- **Abnahme:** echte DLS-Dateien „alt“ und „frisch“ sowie IR vor und nach Ligandenaustausch in einem Bild; Werte gleich
  denen der Einzelauswertung.

## V4 · Dateien ohne Nachdenken öffnen

- Erkennt kein Leser die Datei, erscheint eine Vorschau der ersten Zeilen: x- und y-Spalten, Trennzeichen, Einheit und
  Methode wählen, das Bild aktualisiert sich dabei.
- Die Wahl als Vorlage merken und auf Dateien mit gleichem Kopf wieder anwenden.
- Zweispaltige Dateien ohne Kopf: Methode vorschlagen (Bereich, Schrittweite) und nachfragen, statt still den offenen
  Reiter zu nehmen. Betrifft vor allem IR-Extinktion gegen Raman.
- Excel-Tabellen (`.xlsx`) nur, wenn es ohne neue Abhängigkeit geht.
- **Abnahme:** jede Datei in `tests/data` öffnet wie bisher ohne Rückfrage; zehn künstlich verdrehte Tabellen gelingen
  mit dem Dialog.

## V5 · Nanopartikel-Blatt

- Eine Seite je Probe: DLS-Größe, Absorptionskante (Tauc), Emissionsmaximum und Halbwertsbreite, Quantenausbeute, Banden
  des Liganden vor und nach dem Austausch.
- Größe aus der Bandkante nur für Materialien mit publizierter Eichkurve, mit Quelle und Gültigkeitsbereich. Sonst kein Wert.
- Hinweis, dass DLS den hydrodynamischen Durchmesser samt Ligandenhülle misst und nicht den Kern.
- **Abnahme:** Werte gegen die Einzelreiter; Eichkurven gegen Zahlen aus der Originalarbeit.

## V6 · Verlässliche Phase

Bei ¹H und ¹³C kann der Knopf „Autophase“ eine gute TopSpin-Phase verschlechtern.

- Neue Phase nur übernehmen, wenn sie messbar besser ist (negative Fläche, Symmetrie der Linienfüße), sonst melden.
- Die TopSpin-Phase bleibt mit einem Klick wiederherstellbar.
- **Abnahme:** echte ¹H- und ¹³C-Spektren; in keinem Fall mehr negative Fläche als mit der TopSpin-Phase.

## V7 · Bekannte Lücken und Pflege

- Berichte auf Englisch.
- PXRD-Indizierung für monokline Zellen; Hinweislinien für Zahlen an völlig zugebauten Atomen.
- SDF mit mehreren Molekülen: Auswahl statt nur des ersten.
- `nmr/view.py` (2139 Zeilen) und `app.py` (1655) beim nächsten größeren Eingriff teilen, nicht als Selbstzweck.

## Wartet auf Daten

Ohne echte Dateien ist hier keine Abnahme möglich: DOSY, HPLC mit Kalibriersatz, PXRD-Standard (Si oder LaB₆),
Kinetik-Reihe, Titration, LC-MS2, Varian/Agilent. Bruker RAW4 bleibt ungelesen, solange keine offene Beschreibung vorliegt.

## Bewusst nicht geplant

- Cloud, Benutzerkonten und Mehrbenutzerbetrieb: Messdaten bleiben lokal.
- Automatische Strukturaufklärung ohne Vorschläge: dafür gibt es AILSA (`nmr/`).
- KI-Deutung ohne nachvollziehbaren Rechenweg.
- Weitere Messmethoden, bevor V1–V4 stehen.

## Regeln für alle Schritte

- Jeder Schritt einzeln: umsetzen, Tests, volle Suite, lokal committen, Stand hier abhaken.
- Push, GitHub-Build und Release nur auf Wunsch.
- Tests laufen ohne Netz. Startzeit bleibt unverändert (schwere Module nur lazy).
- Jede neue Zahl bekommt Einheit und Unsicherheit und wird gegen echte oder publizierte Daten geprüft.
- Nichts wird in Messdatenordner geschrieben; private Messdaten kommen nicht ins Repository.

## V8 · Darstellung und Achsen wählbar

Nutzerwunsch vom 22. Dezember 2026.

- DLS im Vergleich als Kurve oder Histogramm, auch mit mehreren Proben.
- DLS-Histogramm mit Fehlerbalken (Std Dev), angepasster Gauß- oder Lognormalkurve und Mittelwert im Bild.
- Achsengrößen und Einheiten in jeder Methode umschaltbar, Vorgabe ist die übliche Größe. UV/Vis heißt „Absorption“.
- Umgeschaltet wird nur die Darstellung; Auswertung und Tabellen bleiben gleich.
- **Abnahme:** jede Umrechnung an Zahlenwerten, Markierungen und ziehbare Bereiche in jeder Achse an der richtigen Stelle.

## V9 · Achsen aus der Kopfzeile erkennen

Nutzerwunsch vom 22. Dezember 2026, baut auf V8 auf.

- Größe und Einheit aus den Spaltenköpfen lesen (deutsch und englisch, auch zweizeilig wie bei Zetasizer und Cary) und
  die Achsen danach vorwählen.
- Liegen die Werte in einer anderen Einheit vor, richtig umrechnen, nicht nur anders beschriften.
- Ohne Kopfzeile gilt die Vorgabe. Eine Wahl des Nutzers geht immer vor. Unklare Köpfe gelten als nicht erkannt.
- **Abnahme:** echte und künstliche Kopfzeilen je Methode; Dateien ohne Kopf unverändert; keine Fehlzuordnung.

## Stand

- [x] V1 · [x] V2 · [x] V3 · [x] V4 · [x] V5 · [x] V6 · [x] V7 · [ ] V8 · [ ] V9
