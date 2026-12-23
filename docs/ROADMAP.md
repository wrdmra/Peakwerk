# Peakwerk-Roadmap: an echten Daten belegen, Synthese und Messung verbinden

Planungsstand 23. Dezember 2026 · Ausgangspunkt Release v2.15.1.
Abgeschlossen: [X1–X9](ROADMAP_X1-X9.md), [W1–W8](ROADMAP_W1-W8.md), [V1–V9](ROADMAP_V1-V9.md), [R1–R10](ROADMAP_R1-R10.md),
[Molekül-Arbeitsplatz M1–M7](ROADMAP_MOLEKUEL.md), [Planung bis 3.21.0](ROADMAP_2026.md).

**Ziel:** Was heute nur an künstlichen Daten geprüft ist, wird an echten Messungen belegt oder berichtigt. Die
Probenübersicht beantwortet dann die eigentliche Frage im Labor: Welche Synthesebedingung führt zu welcher Eigenschaft?

Grundlage: die offenen Punkte in `VALIDIERUNG.md`, die `shortcut:`-Kommentare und die Ergebnisse von X1–X9. Nutzen und
Aufwand sind Einschätzungen.

| Schritt | Schwerpunkt | Ergebnis im Labor | Aufwand |
| --- | --- | --- | --- |
| Y1 | Belege aus offenen Messdaten | Zahlen, die an echten Dateien geprüft sind, statt „ungeprüft“ in der Dokumentation. | mittel |
| Y2 | IR-Gruppen verlässlich | Das Programm sagt, wann es eine Gruppe nicht entscheiden kann, statt falsch zu raten. | mittel |
| Y3 | Synthese und Eigenschaft | Temperatur, Zeit und Verhältnis je Probe eintragen und gegen Größe, λmax oder Φ auftragen. | mittel |
| Y4 | Substanz am NMR erkennen | ¹³C-Signale gegen 32 773 gemessene Stoffe suchen, bevor man selbst zuordnet. | mittel |
| Y5 | Dateien mit mehreren Messungen | Kein Scan, Kanal oder Block wird mehr stillschweigend weggelassen. | mittel |
| Y6 | Viele Spektren auf einmal | Zeit-, Temperatur- und Anregungsreihen als Karte mit Schnitten. | mittel |
| Y7 | Projektbericht | Aus der Übersicht ein Word-Dokument: Tabelle, Abbildungen, Experimentalteil je Probe. | mittel |
| Y8 | Pflege | Kleinere bekannte Lücken, große Dateien im Code teilen. | laufend |

Empfehlung: Y1 zuerst, weil es Fehler in vorhandenen Zahlen aufdecken kann. Y2 direkt danach, weil bei einer echten Datei schon
ein auffälliges Ergebnis vorliegt. Y3 bringt danach den größten täglichen Nutzen. Y7 braucht Y3.

## Y1 · Belege aus offenen Messdaten

DOSY, HPLC, PXRD, Kinetik, Fluoreszenz, CD und Titration sind nicht oder nur an künstlichen Kurven geprüft.

- In offenen Archiven suchen (nmrXiv, Chemotion, RADAR4Chem, Zenodo, NIST): je Methode mindestens eine Rohdatei, zu der ein
  Ergebnis veröffentlicht ist. Zuerst nur eine Liste mit Quelle, Lizenz und Größe; geladen wird nach Freigabe.
- Reihenfolge nach Risiko: DOSY einer Substanz mit bekanntem D, Quantenausbeute-Reihe, HPLC-Kalibrierung, PXRD mit Standard
  (Si oder LaB₆), DLS von Polystyrol-Standards, kinetische Reihe, 1:1- und 1:2-Titration.
- Das veröffentlichte Ergebnis wird **vor** der Auswertung notiert. Weicht Peakwerk ab, wird die Ursache gesucht und nicht
  die Prüfgrenze verschoben.
- Kleine Dateien mit freier Lizenz werden Tests, die übrigen nur mit Quelle dokumentiert.
- Coumarin 153: Herkunft von Φ = 0,53 klären (Literatur 0,38 und 0,544), NIR-Standards an den Originalarbeiten prüfen.
- **Abnahme:** für jede genannte Methode ein Vergleich Soll gegen Ist oder die belegte Aussage, dass keine freie Datei gefunden
  wurde. Alle Stellen „ungeprüft“ in `VALIDIERUNG.md` sind neu bewertet.

## Y2 · IR-Gruppen verlässlich

Das neue Modell ist auf 54 fremden Spektren im Mittel so gut wie das alte. Bei einer echten Datei verschwanden Carbonsäure und C=O,
dafür erschien ein primäres Amin.

- Diesen Fall aufklären: Messart, Grundlinie, Auflösung oder Modell. Die Datei bleibt privat.
- Dritte Antwort „nicht entscheidbar“ je Gruppe, wenn die Wahrscheinlichkeit im unsicheren Bereich liegt, das Spektrum dem
  Training unähnlich ist oder Bandenlage und Modell sich widersprechen. Eine starke C=O-Bande ohne C=O-Gruppe fällt auf.
- „Bekannte Proben“: Der Nutzer hinterlegt zu eigenen Spektren die Struktur. Das Programm zeigt Trefferquote und Präzision auf
  genau diesen Proben. Das Modell wird dadurch nicht verändert.
- **Abnahme:** weniger falsch gemeldete Gruppen auf den 54 fremden Spektren, ohne dass richtig gefundene verloren gehen;
  Anteil „nicht entscheidbar“ wird genannt. Schwellen werden nicht an denselben Spektren gewählt, an denen gemessen wird.

## Y3 · Synthese und Eigenschaft

Die Übersicht kennt Messwerte und Proben, aber nicht, wie die Proben hergestellt wurden.

- Eigene Spalten je Probe: Zahl mit Einheit, Text oder Datum, z. B. Temperatur, Zeit, Verhältnis, Ligand, Charge. Einfügen aus Excel;
  Ausfüllen vieler Proben auf einmal.
- Mengen und Verhältnisse aus dem Ansatzrechner übernehmen.
- Auftragen gegen jeden Kennwert, Punkte nach einer dritten Spalte gefärbt, mit Mittelwert und Streuung der Wiederholungen.
- Fehlende Methoden ergänzen: MS, EPR, Lebensdauer, CIF sowie die Werte aus dem Nanopartikel-Blatt.
- Zuordnung Datei → Probe: eine Namensregel des Nutzers („die ersten sechs Zeichen“, „bis zum ersten Unterstrich“) mit Vorschau,
  weil die Dateinamen allein oft nicht verraten, was zusammengehört.
- Zusammenhänge werden gezeigt, nicht gedeutet: keine automatische Ursache, Hinweis bei wenigen Punkten.
- **Abnahme:** Werte gleich dem Einzelreiter; alte Sitzungen öffnen unverändert; Einfügen aus Excel ohne verschobene Zeilen; 50
  Proben mit 10 Spalten bleiben flüssig.

## Y4 · Substanz am NMR erkennen

Peakwerk enthält gemessene Signallisten von 43 400 Stoffen (32 773 mit ¹³C), nutzt sie aber nur, wenn die Struktur schon bekannt ist.

- Suche mit der ¹³C-Liste, wahlweise mit ¹H, DEPT und Summenformel. Rangliste mit fehlenden und überzähligen Signalen.
- Lösungsmittel und Verunreinigungen werden vorher ausgenommen, Mischungen als eigene Betriebsart gekennzeichnet.
- Klick legt die gemessene Liste über das Spektrum. Name und Struktur kommen auf Klick von PubChem, gesendet wird nur der InChIKey
  des Treffers.
- Treffer gehen in den Strukturvergleich, Widersprüche aus Fragmentliste und IR stehen daneben.
- Kein Treffer heißt „nicht in der Tabelle“, nicht „unbekannte Verbindung“.
- **Abnahme:** Rang des richtigen Stoffs bei mindestens 500 Stoffen, wobei der jeweils gesuchte Datensatz entfernt ist und ein
  zweites Spektrum desselben Stoffs übrig bleibt; die echten Ibuprofen-Daten; Suche unter 1 s.

## Y5 · Dateien mit mehreren Messungen

Mehrere Leser nehmen nur das Erste: PXRD den ersten Scan, MS-JCAMP das erste Spektrum, AIA/CDF einen Kanal, EPR die erste Spur, OPUS das
erste Absorbanzspektrum.

- Ein gemeinsamer Auswahldialog wie bei UV/Vis: Liste der enthaltenen Messungen, eine öffnen oder mehrere vergleichen.
- Bis dahin sagt jeder Leser, wie viele Messungen er übergangen hat.
- PXRD: Dämpferfaktor (Abschwächer) anwenden, wenn die Datei ihn nennt. Vorher prüfen, ob die Zählwerte schon korrigiert sind.
- **Abnahme:** je Format eine echte oder nach der Formatbeschreibung gebaute Datei mit mehreren Messungen; Dateien mit einer Messung
  ergeben Zahl für Zahl dasselbe wie vorher.

## Y6 · Viele Spektren auf einmal

- Karte aus einer Reihe (Zeit, Temperatur, Konzentration, Anregungswellenlänge) für UV/Vis, Fluoreszenz, IR, Raman und PXRD: Farbe
  = Signal, mit waagerechtem und senkrechtem Schnitt.
- Anregungs-Emissions-Karte: Rayleigh- und Raman-Streuung kennzeichnen, auf Wunsch ausblenden, nie ergänzen.
- Schnitte gehen in den Vergleich und in die Verlaufsmodelle, die Karte in den Abbildungsdialog.
- Zerlegung in Komponenten (SVD) nur als Anzeige, wie viele unabhängige Beiträge nötig sind.
- **Abnahme:** künstliche Karte mit bekannten Komponenten; Schnitt gleich dem Einzelspektrum; 200 Spektren flüssig.

## Y7 · Projektbericht

- Aus der Übersicht ausgewählte Proben: Tabelle der Kennwerte, je Probe Spektren und Experimentalzeilen, Herkunft der Zahlen und
  Einstellungen im Anhang.
- Nutzt den vorhandenen Word-Export und die gespeicherten Abbildungsstile, kein zweiter Berichtsweg.
- Unsichere, veraltete und fehlende Werte bleiben im Bericht als solche erkennbar.
- **Abnahme:** Dokument in Word geöffnet und geprüft (auch das Einfügen aus X2); jede Zahl gleich der Übersicht.

## Y8 · Pflege

- DLS: Zetapotenzial lesen, sobald eine Datei vorliegt.
- Titration und Verläufe: Unsicherheit je Messpunkt in der Anpassung berücksichtigen, wenn sie vorliegt.
- ¹H-Auswertung: Vergleich mit der Vorhersage auch bei Systemen höherer Ordnung, wo das Spinsystem klein genug ist (bis 8 Spins).
- `app.py` (1941 Zeilen) und `nmr/view.py` (2192 Zeilen) teilen, ohne Verhalten zu ändern.
- Die langsamsten Tests beschleunigen, ohne Prüfungen zu streichen.
- Englische Fachbegriffe von einer fachkundigen Person gegenlesen lassen.

## Welche eigenen Daten am meisten helfen

Offene Archive ersetzen eigene Messungen nur teilweise, vor allem bei den Nanopartikeln.

| Datei | hilft bei |
| --- | --- |
| IR-Spektren von 10–20 Proben mit bekannter Struktur | Y2 |
| Liste von Proben mit Synthesebedingungen (Excel, gern anonymisiert) | Y3 |
| Drei Wiederholungen einer Probe (DLS, UV/Vis) | Y3 |
| DOSY, dazu ¹H-NMR der Partikel und des freien Liganden mit internem Standard | Y1, Nachprüfung X6 |
| Fluoreszenz von Probe und Standard als Verdünnungsreihe, Korrekturkurve | Y1, Nachprüfung X5 |
| Reihe über Zeit oder Temperatur (UV/Vis, Fluoreszenz, DLS) | Y6, Nachprüfung X7 |
| TGA und TEM-Durchmesserliste derselben Partikel | Nachprüfung X6 |
| Zetapotenzial-Export vom Zetasizer | Y8 |

## Bewusst nicht geplant

- Cloud, Benutzerkonten und Mehrbenutzerbetrieb: Messdaten bleiben lokal.
- Elektronisches Laborjournal: Y3 speichert Bedingungen als Spalten, keine Versuchsprotokolle.
- Automatische Strukturaufklärung ohne Vorschläge: dafür gibt es AILSA (`nmr/`).
- KI-Deutung ohne nachvollziehbaren Rechenweg.
- Eigenes Nachtrainieren des IR-Modells im Programm: zu wenige Proben, Ergebnis nicht prüfbar.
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

- [x] Y1 · [x] Y2 · [x] Y3 · [x] Y4 · [x] Y5 · [x] Y6 · [x] Y7 · [ ] Y8 (teilweise)
- Y8 erledigt: Unsicherheit je Messpunkt, ¹H höherer Ordnung, `app.py` und `nmr/view.py` geteilt.
- Y8 offen: Zetapotenzial (keine Datei), Gegenlesen der englischen Fachbegriffe, langsamste Tests: untersucht, kein
  Gewinn ohne Abstriche. Teuer ist der Neuaufbau der Dialoge bei jedem Rückgängig-Schritt.
