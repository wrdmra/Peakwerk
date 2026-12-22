# Peakwerk-Roadmap: von der Messung zur fertigen Abbildung

Planungsstand 22. Dezember 2026 · Ausgangspunkt Release v2.13.0.
Abgeschlossen: [V1–V9](ROADMAP_V1-V9.md), [R1–R10](ROADMAP_R1-R10.md), [Molekül-Arbeitsplatz M1–M7](ROADMAP_MOLEKUEL.md),
[Planung bis 3.21.0](ROADMAP_2026.md).

**Ziel:** Ein Ordner voller Messungen wird ohne Umweg über Excel oder Origin zu belastbaren Werten (Mittelwert ± Streuung)
und zu Abbildungen, die so in die Arbeit können.

Grundlage: Durchsicht des Codes und der 128 `shortcut:`-Kommentare, die bekannten Grenzen aus 2.13.0 und die echten
DLS-, UV/Vis- und IR-Dateien (Quantenpunkte). Nutzen und Aufwand sind Einschätzungen.

| Schritt | Schwerpunkt | Ergebnis im Labor | Aufwand |
| --- | --- | --- | --- |
| W1 | Abbildungen für die Arbeit | Bild in richtiger Breite und Schriftgröße, mehrere Teilbilder (a), (b), (c) in einem. | mittel |
| W2 | Wiederholmessungen | Drei Messungen einer Probe werden ein Wert mit Streuung. | mittel |
| W3 | IR lesbar, Ligandenaustausch | Bandennamen verdecken nichts mehr; „gebunden oder frei?“ mit Belegen. | mittel |
| W4 | Ordner hineinziehen | Ein Probenordner öffnet alle Messungen im richtigen Reiter. | klein |
| W5 | Spektren verrechnen | Leerprobe, Lösungsmittel und Streuuntergrund abziehen, innerer Filter korrigiert. | mittel |
| W6 | Vergleich für alle Methoden | PXRD, Raman, CD, TGA/DSC, HPLC/GC und CV überlagern; Kennwert gegen Zeit oder Konzentration. | mittel |
| W7 | Nanopartikel vertiefen | TEM-Größen neben DLS und PXRD, Ligandenanteil aus der TGA, Standards für das NIR. | mittel |
| W8 | Bekannte Lücken und Pflege | Reste aus V1–V9, hängender Test, restliches Englisch. | laufend |

Empfehlung: W1 und W2 zuerst, weil sie jede Methode betreffen. W3 und W4 sind unabhängig davon. W6 baut auf W2 auf,
W7 auf W2 und W5.

## W1 · Abbildungen für die Arbeit

Heute speichert „Exportieren“ den Bildschirminhalt als SVG oder als PNG mit fest 2400 px. Breite, Schriftgröße und Liniendicke im
gedruckten Bild sind damit Zufall, und mehrere Diagramme müssen in einem anderen Programm zusammengesetzt werden.

- Exportdialog mit Vorschau: Breite in mm (einspaltig, zweispaltig, Textbreite, frei), Höhe, Schriftart und -größe in pt,
  Liniendicke, Achsenbereich, Legende; Ausgabe als SVG, PDF und PNG mit richtiger dpi-Angabe. Hintergrund weiß, auch
  im dunklen Design.
- Einstellungen als Stil speichern, damit alle Bilder einer Arbeit gleich aussehen.
- Mehrere Teilbilder zu einer Abbildung anordnen (Raster, Buchstaben, gemeinsame Achse), auch aus verschiedenen Methoden.
- Strukturformel als Einsatz im Bild. Farben, die auch bei Rot-Grün-Schwäche und in Graustufen unterscheidbar sind.
- Der Publikationsexport und das Nanopartikel-Blatt benutzen denselben Weg.
- **Abnahme:** in PDF und SVG nachgemessen: Breite auf 0,5 mm, Schrift auf 0,2 pt genau; keine abgeschnittenen
  Beschriftungen bei einspaltiger Breite in jeder Methode; Kurvenwerte im Bild gleich den Messwerten.

## W2 · Wiederholmessungen

Heute gibt es Unsicherheiten nur aus Anpassungen, nicht aus wiederholten Messungen.

- Im Vergleich Dateien zu einer Probe gruppieren (Vorschlag aus dem Dateinamen, änderbar).
- Kennwerte als Mittelwert ± Standardabweichung mit n; Einzelwerte bleiben sichtbar. Bei n = 1 keine Streuung angeben.
- Mittelkurve mit Streuband; nur im gemeinsamen Bereich, nie über den Messbereich hinaus.
- Ausreißer nur kennzeichnen. Weglassen kann sie der Nutzer, und das steht im Bericht.
- Klar benennen, was gestreut hat: Wiederholmessung derselben Lösung oder neue Präparation. „Std Dev“ aus dem Zetasizer
  und die Breite der Verteilung sind etwas anderes.
- **Abnahme:** Mittelwerte und Streuungen gegen Handrechnung; Dateien mit verschiedener Schrittweite; Messreihe und
  Vergleich liefern dieselben Zahlen.

## W3 · IR lesbar, Ligandenaustausch

In Absorption drücken lange Bandennamen die Kurve zusammen. Der Vergleich nennt Banden als „neu“ oder „fehlt“, zieht
aber keinen Schluss daraus.

- Kurze Namen am Peak, voller Name in Tabelle und Tooltip; Beschriftungen weichen einander und der Kurve aus.
- Freier Ligand gegen beladene Partikel, jede Aussage mit der Bande als Beleg: S–H (um 2550 cm⁻¹) verschwunden,
  Carboxylat asymmetrisch/symmetrisch und deren Abstand Δν, N–H, Reste des alten Liganden (C–H, Oleat).
- Die S–H-Bande ist schwach: Ihr Fehlen gilt nur als Hinweis, wenn sie im freien Liganden über dem Rauschen liegt.
  Δν ist eine Regel aus Metallcarboxylaten (Deacon und Phillips) und wird auch so bezeichnet.
- **Abnahme:** die echten IR-Dateien (freier Ligand, beladene Partikel); dazu publizierte Bandenlagen eines Thiols und eines
  Carboxylat. Kein Text schneidet die Kurve im Standardfenster.

## W4 · Ordner hineinziehen

Ein hineingezogener Ordner geht heute immer an den NMR-Reiter. Gemischte Ordner öffnet nur die Messreihe, und die
erwartet je Probe einen Unterordner.

- Ordner durchsuchen (nur lesen, begrenzte Tiefe), Fund als Liste mit Häkchen und Methode zeigen, dann öffnen. Reine
  Bruker-Ordner öffnen wie bisher ohne Rückfrage.
- Mehrere Dateien derselben Methode: gleich als Vergleich oder als Wiederholungen (W2) anbieten.
- Auf Wunsch einen Ordner beobachten und neue Messungen melden. Unfertig geschriebene Dateien abwarten, nichts
  ungefragt öffnen.
- **Abnahme:** gemischter Ordner mit allen Methoden aus `tests/data`; großer Ordner blockiert die Oberfläche nicht;
  Inhalt und Zeitstempel im Ordner unverändert.

## W5 · Spektren verrechnen

Differenzen gibt es für NMR und IR, nicht für UV/Vis, Fluoreszenz und Raman.

- Spektrum minus Faktor × Referenz (Leerprobe, Lösungsmittel) mit Regler und Vorschau. Rezept in der Sitzung, die Datei
  bleibt unverändert.
- UV/Vis: Streuuntergrund A = c·λ⁻ⁿ in einem bandenfreien Bereich anpassen und abziehen. Vorher/nachher sichtbar, weil
  sich die Bandkante dadurch verschiebt.
- Fluoreszenz: innerer Filter F·10^((A_ex + A_em)/2) mit den Absorptionen aus dem UV/Vis-Reiter, mit Gültigkeitsgrenze.
  Raman-Lage des Lösungsmittels bei der eingestellten Anregung anzeigen, damit sie nicht als Emission gilt.
- **Abnahme:** künstliche Spektren mit bekanntem Anteil; Formeln gegen die Originalarbeiten; die echten UV/Vis-
  Dateien in zwei Lösungsmitteln.

## W6 · Vergleich für alle Methoden

Der Vergleich kennt DLS, UV/Vis, IR und Fluoreszenz. HPLC/GC überlagert nur im eigenen Reiter.

- PXRD, Raman, CD, TGA/DSC, HPLC/GC und CV aufnehmen; Kennwerte aus denselben Funktionen wie im Einzelreiter.
- Je Probe eine Größe eintragen (Zeit, Temperatur, Konzentration, pH) und Kennwerte dagegen auftragen, z. B. Größe gegen
  Lagerzeit; Fehlerbalken aus W2, auf Wunsch Ausgleichsgerade.
- Versetzte Darstellung (Wasserfall) mit Namen direkt an der Kurve.
- **Abnahme:** Werte gleich denen der Einzelreiter für jede Methode; 20 Proben bleiben flüssig bedienbar (messen).

## W7 · Nanopartikel vertiefen

- **TEM:** Durchmesserliste (CSV, Einfügen) als Histogramm mit Mittelwert, Streuung und n neben DLS. Nur gleiche
  Gewichtungen vergleichen (Anzahl mit Anzahl). Keine Bilderkennung.
- **PXRD:** Kristallitgröße nach Scherrer als eigene Zeile im Blatt.
- **TGA:** Ligandenanteil und Belegungsdichte (Moleküle je nm²) aus Massenverlust, Durchmesser und Dichte, mit
  Unsicherheit und den Annahmen (Kugel, Rest = Kern).
- **NIR:** Quantenausbeute-Standards für Emission über 800 nm, nur mit belegtem Φ, Lösungsmittel und Quelle.
- **Konzentration** aus Absorption nur für Materialien mit publizierter Formel (CdSe, CdS, CdTe nach Yu 2003).
  Für Ag₂S kein Wert, solange keine belastbare Quelle gefunden ist.
- **Abnahme:** jede Formel und jeder Standard an einem Zahlenbeispiel aus der Originalarbeit.

## W8 · Bekannte Lücken und Pflege

- Seltener Hänger in `tests/test_mol_view.py::test_stoffdaten_und_vorhersage`: Ursache finden, nicht nur abbrechen.
- DLS nennt die erkannte Kopfzeile unter dem Dateinamen wie die anderen Reiter.
- Lebensdauer: gestreckte Exponentialfunktion für Partikel mit breiter Verteilung, neben den 1–3 Termen.
- Titration: 1:2-Modell, wenn die Residuen gegen 1:1 sprechen.
- Übrige deutsche Hinweistexte, Auswahllisten und die Kurzhilfe auf Englisch.
- Von Hand prüfen: Ziehen direkt aus WinRAR, Einfügen in Word, zweiter Windows-Rechner.
- `nmr/view.py` (2162 Zeilen) und `app.py` (1834) beim nächsten größeren Eingriff teilen, nicht als Selbstzweck.

## Wartet auf Daten

Ohne echte Dateien ist hier keine Abnahme möglich: Wiederholmessungen (DLS, UV/Vis), Fluoreszenz und Lebensdauer der
Quantenpunkte, TGA, TEM-Durchmesserliste, PXRD (auch Standard Si oder LaB₆), Raman, DOSY, HPLC mit Kalibriersatz,
Kinetik-Reihe, Titration, LC-MS2, Varian/Agilent. W1 bis W6 lassen sich mit den vorhandenen und mit künstlichen Dateien
umsetzen, W2 und W6 sind dann aber nicht an echten Wiederholungen geprüft. Bruker RAW4 bleibt ungelesen, solange keine offene Beschreibung vorliegt.

## Bewusst nicht geplant

- Cloud, Benutzerkonten und Mehrbenutzerbetrieb: Messdaten bleiben lokal.
- Automatische Strukturaufklärung ohne Vorschläge: dafür gibt es AILSA (`nmr/`).
- KI-Deutung ohne nachvollziehbaren Rechenweg.
- Partikelerkennung in TEM-Bildern: dafür gibt es ImageJ.
- Rietveld-Verfeinerung: Pawley reicht für Zelle und Phasenreinheit.
- Neue Messmethoden: erst die vorhandenen bis zur fertigen Abbildung bringen.

## Regeln für alle Schritte

- Jeder Schritt einzeln: umsetzen, Tests, volle Suite, lokal committen, Stand hier abhaken.
- Push, GitHub-Build und Release nur auf Wunsch.
- Tests laufen ohne Netz. Startzeit bleibt unverändert (schwere Module nur lazy).
- Jede neue Zahl bekommt Einheit und Unsicherheit und wird gegen echte oder publizierte Daten geprüft.
- Nichts wird in Messdatenordner geschrieben; private Messdaten kommen nicht ins Repository.

## Stand

- [x] W1 · [x] W2 · [x] W3 · [x] W4 · [x] W5 · [x] W6 · [x] W7 · [x] W8 (22.12.2026)
- Offen: SVG in Word, WinRAR und zweiter Rechner nur von Hand prüfbar; große Dateien nicht geteilt. W7: Yu 2003 und
  NIR-Standards an Formeln und Zusammenfassungen geprüft, nicht an Zahlenbeispielen der Originalarbeiten.
- W2, W5, W6, W7 und die neuen Modelle aus W8 sind nur mit künstlichen Dateien geprüft (siehe „Wartet auf Daten“).
