# Peakwerk-Roadmap: weniger Handgriffe, bessere Vorhersage, belegte Zahlen

Planungsstand 25. Dezember 2026 · Ausgangspunkt Release v2.17.2.
Abgeschlossen: [Y1–Y8](ROADMAP_Y1-Y8.md) (Y8 bis auf Reste, siehe Z8), [X1–X9](ROADMAP_X1-X9.md), [W1–W8](ROADMAP_W1-W8.md),
[V1–V9](ROADMAP_V1-V9.md), [R1–R10](ROADMAP_R1-R10.md), [Molekül-Arbeitsplatz M1–M7](ROADMAP_MOLEKUEL.md),
[Planung bis 3.21.0](ROADMAP_2026.md).

**Ziel:** Die zehnte Probe einer Serie braucht nur noch einen Klick, und die Vorhersagen helfen auch bei ¹H so gut wie seit
2.17.0 bei ¹³C.

Grundlage: die offenen Punkte in `VALIDIERUNG.md`, die `shortcut:`-Kommentare, die Messungen zu 2.17.2 und ein Abgleich, was im
Programm schon vorhanden ist. Nutzen und Aufwand sind Einschätzungen.

| Schritt | Schwerpunkt | Ergebnis im Labor | Aufwand |
| --- | --- | --- | --- |
| Z1 | Auswerten wie zuletzt | Einstellungen einer Probe mit einem Klick auf die nächsten anwenden, in jedem Reiter. | mittel |
| Z2 | ¹H-Vorhersage verbessern | Verlässlichere ¹H-Lagen beim Prüfen einer Struktur. | groß |
| Z3 | Große Dateien ohne Warten | Lange Chromatogramme und TGA-Läufe öffnen ohne spürbare Pause. | mittel |
| Z4 | Text vor der Abgabe prüfen | SI-Text einfügen, Peakwerk findet Unstimmigkeiten mit Formel und Messung. | mittel |
| Z5 | NMR bei mehreren Temperaturen | Austauschrate und Aktivierungsbarriere aus einer Temperaturreihe. | mittel |
| Z6 | NOESY/ROESY auswerten | Räumliche Nähe von Protonen mit der Struktur vergleichen. | mittel |
| Z7 | Daten weitergeben | Rohdaten, Auswertung und Struktur als geordnetes Paket für ein Datenarchiv. | mittel |
| Z8 | Belege und Pflege | Weitere Zahlen an echten Messungen geprüft, bekannte Reste erledigt. | laufend |

Empfehlung: Z1 zuerst, weil es bei jeder Messung Zeit spart. Danach Z3 (kleiner Rest aus 2.17.2) und Z4. Z2 ist am
aufwendigsten und beginnt mit einer Prüfung, die auch „lohnt sich nicht“ ergeben darf. Die Schritte hängen nicht voneinander ab.

## Z1 · Auswerten wie zuletzt

Messreihen kennen schon eine gemeinsame Vorlage. Im einzelnen Reiter stellt man Bereiche, Basislinie, Glättung und Grenzen bei
jeder Datei neu ein.

- „Wie bei der vorigen Probe“ in jedem Reiter: überträgt Einstellungen und Bereiche, nie Ergebnisse, Namen oder Einwaagen.
- Benannte Vorlagen je Methode speichern, umbenennen, löschen; eine davon kann Vorgabe für neue Dateien sein.
- Auf mehrere offene Spektren anwenden, als ein Rückgängig-Schritt.
- Dieselben Vorlagen in der Messreihe verwenden, kein zweites Format.
- Passt eine Einstellung nicht zur Datei (Bereich außerhalb, andere Einheit), wird das gemeldet und nicht stillschweigend gekürzt.
- **Abnahme:** Übertragen ergibt Zahl für Zahl dasselbe wie das Einstellen von Hand, je Methode ein Test; alte Sitzungen öffnen
  unverändert.

## Z2 · ¹H-Vorhersage verbessern

¹H-Lagen kommen aus Schalentabelle und Inkrementregeln: im Mittel 0,23 ppm Fehler (Kreuzvalidierung), bei Umgebungen, die in der
Tabelle kaum vorkommen, 0,35 bis 0,9 ppm. Bei ¹³C hat ein Netz den Fehler an unbekannten Stoffen von 2,66 auf 0,98 ppm gesenkt.

- Zuerst nur prüfen: Gibt es ein freies ¹H-Modell oder freie Trainingsdaten mit passender Lizenz und vertretbarer Größe?
- Prüfsatz vorher festlegen: Stoffe, die weder in den Trainingsdaten noch in der eigenen Tabelle stehen.
- Einbau wie bei ¹³C: ohne Internet, ohne neue Abhängigkeit, Lösungsmittel wählbar, ehrliche Streuung.
- OH, NH und SH bleiben als unsicher gekennzeichnet.
- **Abnahme:** deutlich kleinerer Fehler auf dem Prüfsatz. Sonst bleibt die Tabelle, und das Ergebnis wird dokumentiert.

## Z3 · Große Dateien ohne Warten

Gemessen mit 2.17.2: Tabellen mit 50 000 bis 60 000 Zeilen brauchen 1 bis 2 s, eine Auswertung über eine schon offene zu laden 3 bis
4 s, der Vergleich von acht großen HPLC-Dateien 7 s.

- Reine Zahlentabellen am Stück einlesen; der bisherige Leser bleibt für alles Ungewöhnliche.
- Jede Datei je Öffnen nur einmal lesen und zerlegen (HPLC liest sie für Kanäle, Einheit und Kurve mehrfach).
- Beim Laden einer Auswertung vorhandene Reiter weiterverwenden, statt alle neu zu bauen.
- Rückgängig-Schritte und Molekülsuche nachmessen und nur ändern, wenn es spürbar ist.
- **Abnahme:** gleiche Zahlen für alle Testdateien; 60 000 Zeilen unter 0,5 s, Auswertung laden unter 2 s, mit Messung vorher und
  nachher.

## Z4 · Text vor der Abgabe prüfen

Peakwerk schreibt Experimentalzeilen, prüft aber keinen fertigen Text.

- Text aus Word einfügen; je Verbindung werden NMR, HRMS, Elementaranalyse und Schmelzpunkt erkannt.
- Prüfen: Zahl der H und C gegen die Formel, berechnete HRMS- und EA-Werte, Kopplungskonstanten ohne Partner, Reihenfolge der
  Signale, fehlende Angaben (MHz, Lösungsmittel), Lösungsmittelsignale in der Liste.
- Auf Wunsch gegen die geöffnete Messung: Signale, die im Text fehlen oder im Spektrum nicht zu sehen sind.
- Jeder Befund nennt die Textstelle. Der Text wird nie selbst geändert.
- **Abnahme:** eingebaute Fehler in Beispieltexten werden gefunden; an mindestens 20 veröffentlichten Verbindungen wird gezählt, wie
  viele Meldungen unberechtigt sind.

## Z5 · NMR bei mehreren Temperaturen

- Temperaturreihe öffnen, Spektren gestapelt, Temperatur aus der Datei, mit Hinweis auf fehlende Kalibrierung.
- Austausch zwischen zwei Lagen: Linienform anpassen, dazu die Schätzung aus der Koaleszenztemperatur zum Vergleich.
- ΔG‡, ΔH‡ und ΔS‡ mit Unsicherheit über die vorhandene Eyring-Auswertung.
- Verschiebung gegen Temperatur für NH- und OH-Signale (ppb/K).
- **Abnahme:** künstliche Reihen mit bekannter Rate innerhalb der Unsicherheit; eine veröffentlichte Reihe (z. B. gehinderte
  Amidrotation), sonst als „ungeprüft“ gekennzeichnet.

## Z6 · NOESY/ROESY auswerten

Die Spektren lassen sich öffnen, die Kreuzpeaks aber nicht in Abstände übersetzen.

- Kreuzpeaks integrieren und dem Atompaar zuordnen; Vorzeichen gegen die Diagonale unterscheidet NOE und Austausch, wo das möglich ist.
- Abstandsbereiche (nah, mittel, weit) über ein bekanntes Protonenpaar; keine scheingenauen Zahlen.
- Vergleich mit einer 3D-Struktur aus CIF: Welche Kontakte passen, welche fehlen?
- Fehlende Kreuzpeaks gelten nicht als Widerspruch.
- **Abnahme:** ein offenes NOESY einer Verbindung mit bekannter Struktur; Zuordnung und Abstandsklassen gegen die Struktur geprüft.

## Z7 · Daten weitergeben

- Aus der Probenübersicht ein Paket: Rohdaten als Kopie, Kurven in offenem Format, Struktur, Kennwerte, Einstellungen, Prüfsummen.
- Vor dem Schreiben eine Liste, was enthalten ist, mit Abwahl: Namen, Pfade und Laborjournal-Nummern lassen sich entfernen.
- Formatvorgaben von nmrXiv, Chemotion und RADAR4Chem prüfen und das am weitesten nutzbare zuerst umsetzen.
- Peakwerk lädt nichts hoch.
- **Abnahme:** Paket mit einem fremden Programm gelesen; in den entfernten Feldern bleibt nachweislich nichts zurück.

## Z8 · Belege und Pflege

- Weiter ungeprüft an echten Daten: HPLC-Kalibrierung, Titration, Quantenausbeute-Reihe, TGA/DSC, CD, Raman, Abklingzeit, DOSY an
  einer Standardprobe, Karten aus Reihen. Je Methode ein Soll-Ist-Vergleich, sobald Daten vorliegen.
- Zetapotenzial lesen, sobald eine Datei vorliegt.
- CIF: anomale Dispersion f′/f″ im berechneten Pulverdiagramm.
- Zerfall: Punktwolke beim Zoomen (zuletzt 0,07 bis 0,09 s je Schritt).
- Englische Fachbegriffe von einer fachkundigen Person gegenlesen lassen.

## Welche eigenen Daten am meisten helfen

| Datei | hilft bei |
| --- | --- |
| Große Originaldateien, die sich noch träge anfühlen | Z3 |
| Ein SI-Text, gern mit bekannten Fehlern | Z4 |
| NMR-Reihe über die Temperatur | Z5 |
| NOESY oder ROESY einer Verbindung mit Kristallstruktur | Z6 |
| HPLC-Kalibrierung, Titration, TGA/DSC, Fluoreszenz-Verdünnungsreihe | Z8 |
| Zetapotenzial-Export vom Zetasizer | Z8 |

## Bewusst nicht geplant

- Neue Methoden ohne Bedarf und Beispieldatei: Impedanz, BET, XPS, EDX. Mit eigenen Dateien wird das ein eigener Schritt.
- Cloud, Benutzerkonten und Mehrbenutzerbetrieb: Messdaten bleiben lokal.
- Elektronisches Laborjournal; Synthesebedingungen bleiben Spalten der Übersicht.
- Automatische Strukturaufklärung ohne Vorschläge: dafür gibt es AILSA (`nmr/`).
- KI-Deutung ohne nachvollziehbaren Rechenweg; eigenes Nachtrainieren des IR-Modells im Programm.
- Partikelerkennung in TEM-Bildern: dafür gibt es ImageJ.
- Rietveld-Verfeinerung: Pawley reicht für Zelle und Phasenreinheit.
- Bruker RAW4, solange keine offene Beschreibung vorliegt.

## Regeln für alle Schritte

- Jeder Schritt einzeln: umsetzen, Tests, volle Suite, lokal committen, Stand hier abhaken.
- Push, GitHub-Build und Release nur auf Wunsch. Dateien aus dem Netz nur nach Freigabe laden.
- Tests laufen ohne Netz. Startzeit bleibt unverändert (schwere Module nur lazy).
- Jede neue Zahl bekommt Einheit und Unsicherheit und wird gegen echte oder publizierte Daten geprüft.
- Nichts wird in Messdatenordner geschrieben; private Messdaten kommen nicht ins Repository.

## Stand

- [x] Z1 · [x] Z2 · [x] Z3 (teilweise) · [x] Z4 · [x] Z5 · [x] Z6 · [x] Z7 · [ ] Z8 (teilweise)
- Z2: eigener kleiner Netzkopf statt Fremdmodell; mittlerer Fehler an 519 unabhängigen Stoffen 0,243 → 0,190 ppm. Keine Wahl des
  Lösungsmittels für ¹H, die Daten geben es nicht her.
- Z3 offen: Auswertung über eine schon offene laden dauert weiter 3 bis 4 s. Reiter weiterzuverwenden wurde verworfen, weil Reste der
  alten Auswertung stehen bleiben könnten.
- Z5, Z6: nur an künstlichen Daten geprüft; eine echte Temperaturreihe und ein NOESY mit bekannter Struktur fehlen.
- Z7: noch kein Paket bei einem Archiv eingereicht.
- Z8 erledigt: anomale Dispersion im Pulverdiagramm, Zoomen bei Abklingkurven. Offen: Belege an echten Messungen, Zetapotenzial,
  Gegenlesen der englischen Fachbegriffe.
