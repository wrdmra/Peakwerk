# Peakwerk ab Version 1.7.0

Planungsstand 13. Dezember 2026 · Ausgangspunkt [Version 1.6.0](https://github.com/wrdmra/Peakwerk/releases/tag/v1.6.0)

**Erstes Ziel ist ein Projekt, das auf einem zweiten PC dieselbe Auswertung zeigt.**
Anschließend sollen Messungen eindeutig einer Probe zugeordnet sein. Darauf bauen die
Kristallanalyse, die gemeinsame Strukturaufklärung und später der Vergleich ganzer Messreihen auf.
Die Versionen sind Vorschläge in empfohlener Reihenfolge. Es gibt noch keine festen Termine.

| Version | Schwerpunkt | Ergebnis im Labor |
| --- | --- | --- |
| 1.7.0 | Vollständige Projektkopien | Karten und Vergleichsläufe lassen sich am zweiten PC wieder öffnen. |
| 1.8.0 | Proben und Chargen | Ein Bericht verwendet nur die dafür ausgewählten Messungen. |
| 1.9.0 | Restdichte an der Struktur | Ein auffälliger Peak führt direkt zum Kartenschnitt und zu den Nachbaratomen. |
| 1.10.0 | Verfeinerungsverlauf | Mehrere Läufe lassen sich gemeinsam beurteilen und dokumentieren. |
| 1.11.0 | NMR- und IR-Auswertung | Unsichere Integrale und Bandenzuordnungen werden nachvollziehbar. |
| 1.12.0 | Gemeinsame Strukturaufklärung | Kandidaten lassen sich anhand von 2D-NMR, IR, HRMS und Kristalldaten prüfen. |
| 2.0.0 | Messreihen und Berichte | Mehrere Proben werden gemeinsam ausgewertet und einzeln freigegeben. |

**Umsetzungsstand 13. Dezember 2026:** Alle Punkte bis 2.0.0 sind umgesetzt, mit Tests abgedeckt und als
[Version 2.0.0](https://github.com/wrdmra/Peakwerk/releases/tag/v2.0.0) veröffentlicht, mit Installer und portabler
Fassung für Windows (Build von Hand gestartet; automatisch erst wieder ab Januar 2027). Die Testsuite lief unter Windows
vollständig grün, der Heap-Fehler lag im Testaufbau (`tests/conftest.py`). Die folgenden Abnahmeschritte
brauchen Daten oder Programme, die nur auf dem Entwicklungsrechner vorliegen. Stand 13. Dezember 2026:

- [x] 1.11.0: BMRB-Vergleichsbasis erzeugt (`PEAKWERK_REFDATA/basis.json`, zehn Fälle). Die Auswertung vor
  den Änderungen von 1.11.0 (bc64cbc) und die von 2.0.0 liefern bei allen zehn Fällen dieselben Integrale,
  Signale und Fragmente ([Prüfbericht](VALIDIERUNG.md#grenzen-der-nmr-fragmenterkennung)).
- [x] 2.0.0, auf dem Entwicklungsrechner: Installer und portable Fassung des Releases heruntergeladen
  (SHA-256 wie auf GitHub), installiert und mit Rauchtest gestartet. Eine Projektkopie (NMR, IR, RES) wurde
  verschoben, die Quellen unerreichbar gemacht; beide Fassungen öffnen sie ohne externe Verweise.
- [x] Sitzung und Projektkopie aus 1.6.0 (NMR ¹H/¹³C, IR, RES) mit 2.0.0 geöffnet, auch im installierten
  Programm: keine Hinweise, NMR-Auswertung unverändert, neue Felder erhalten Standardwerte
  ([Prüfbericht](VALIDIERUNG.md#sitzungen-früherer-versionen)).
- [~] 1.10.0 (verworfen 18. Dezember 2026, kein SHELXL verfügbar): externer Lauf mit einer installierten SHELXL-Version ([Ablauf](VALIDIERUNG.md#externer-shelxl-lauf)).
  Auf dem Entwicklungsrechner ist kein SHELXL installiert.
- [ ] 1.11.0: IR mit echten ATR-, KBr-, Film- und Lösungsspektren prüfen. Lokal liegen nur
  Gasphasen-Spektren (NIST) vor; deren Messart wird richtig als „Gas“ erkannt. Zusätzliche unabhängige
  Spektren zurückhalten.
- [ ] 2.0.0: Projektkopie, Installer und portable Fassung auf einem zweiten Windows-Rechner ausprobieren.

## 1.7.0 · Projektkopien, die sich unabhängig öffnen lassen

**Warum zuerst?** Im Test mit 1.6.0 enthielt die exportierte Kopie nur
`Auswertung.aprog` und `benzol.res`. Die geladene FCF-Datei und die CIF-Datei des
Vergleichslaufs blieben über absolute Pfade mit dem ursprünglichen Rechner verbunden.
Auf diesem Rechner konnte die Kopie dadurch vollständig wirken.

1. **Fehler als Test festhalten.** Eine RES-Struktur, eine Reflexdatei und zwei
   gleichnamige Vergleichsläufe aus unterschiedlichen Ordnern laden. Den zweiten Lauf
   auswählen, einen Kartenschnitt einstellen und eine Projektkopie erzeugen.
2. **Alle Quellen erfassen.** Die gemeinsame Dateiliste in [session.py](../peakwerk/session.py)
   um `cif.reflections` und jedes Element von `cif.comparison.paths` erweitern.
   Dieselbe Liste für Kopie, Pfadauflösung und Wiederherstellung verwenden.
   Mehrfach verwendete Dateien nur einmal kopieren, gleichnamige Quellen getrennt halten.
3. **Vor dem Kopieren prüfen.** Eine kurze Übersicht zeigt Dateianzahl, Größe und
   fehlende Quellen. Fehlende Dateien gezielt neu zuordnen oder bewusst ausschließen.
   Keine unvollständige Kopie als erfolgreich melden.
4. **Beim Öffnen prüfen.** Relative Pfade auf den Projektordner begrenzen.
   Bei älteren Kopien verbliebene externe Verweise kenntlich machen und eine neue
   Zuordnung anbieten. Ein Projekt darf ohne die Originale keine falsche Karte anzeigen.

**Abnahme** — Den Testordner verschieben und die ursprünglichen Testquellen unerreichbar
machen. Struktur, Reflexe, Kartenmodus, Schnitt und ausgewählter Vergleichslauf stimmen
nach dem Öffnen überein. Kein benötigter Messpfad zeigt aus der Kopie heraus.
Fehlende Dateien, abgebrochene Kopien und alte Sitzungen sind separat getestet.

## 1.8.0 · Proben und Chargen eindeutig zuordnen

Heute hilft der gemeinsame NMR-Ordner bei der Auswahl. Bei anderen Methoden muss der
Anwender vor dem Export prüfen, welche geöffneten Messungen dazugehören.

- Probe und Charge mit stabiler Kennung versehen. Beim Import eine Zuordnung vorschlagen
  und unklare Messungen in einer eigenen Liste zeigen.
- Die Zuordnung für Strukturaufklärung, Gesamtprüfung, Probenbericht und Supporting
  Information gemeinsam verwenden. Dieselbe Auswahl nach erneutem Öffnen wiederherstellen.
- Referenzen ausdrücklich als Vergleichsdaten kennzeichnen. Beim Wechsel der Probe
  anzeigen, welche Messungen und manuellen Zuordnungen mitwechseln.

**Abnahme** — Zwei gleich benannte Proben aus unterschiedlichen Chargen öffnen.
Eine fremde IR-Messung gelangt weder in die Kandidatenbewertung noch in den Bericht.
Alte Sitzungen lassen sich öffnen, auch wenn ihnen die Kennungen fehlen.

## 1.9.0 · Restelektronendichte räumlich untersuchen

Die vorhandenen Fo- und Fo−Fc-Schnitte, Q-Peaks und die drehbare Strukturansicht verknüpfen.

- Ein Klick auf einen Q-Peak öffnet den passenden Schnitt und markiert die Stelle
  im Modell. In der Karte Koordinaten, Dichte und Abstände zu Nachbaratomen anzeigen.
- Positive und negative Konturen getrennt einstellen. Als zweite Ausbaustufe
  dreidimensionale Isoflächen mit einstellbarer Transparenz ergänzen.
- Peaks aus der RES-Datei und lokale Extremwerte der berechneten Karte getrennt
  kennzeichnen. Quelle, Phasenherkunft, Skalierung und Kartenart mit dem Bild exportieren.

**Abnahme** — Eine analytisch bekannte Karte prüft Vorzeichen und Lage. Eine schiefwinklige
Zelle prüft die Koordinatenumrechnung und Nachbarn über die Zellgrenze hinweg.
Ein Referenzdatensatz prüft den Wechsel zwischen Modell, Schnitt und CCP4-Export.
Abweichungen zur Restdichte des Verfeinerungsprogramms werden erläutert.

## 1.10.0 · Verfeinerungsläufe als Verlauf vergleichen

- Den vorhandenen A/B-Vergleich um eine Tabelle aller Läufe erweitern. R1, wR2,
  GooF, Restdichte, Reflexzahl, Parameter und Restraints über die Laufreihenfolge darstellen.
- Zu jedem Lauf Eingabedateien, Programmversion, Protokoll und eine eigene Notiz speichern.
  Einen Lauf als bevorzugt markieren und die Auswahl begründen.
- Nach einem externen SHELXL-Lauf die Ergebnisdateien zur Übernahme anbieten.
  Fehlgeschlagene Läufe von auswertbaren Ergebnissen unterscheiden. Bei geänderten
  Reflexsätzen, Schwellen oder Gewichtungen die Vergleichbarkeit sichtbar einschränken.

**Abnahme** — Drei Läufe mit veränderter Reflexzahl und einem fehlenden Wert vergleichen.
Die Darstellung lässt die Lücke offen. Ein kleineres R1 wählt keinen Lauf automatisch aus.
Den externen Ablauf mit einer tatsächlich installierten SHELXL-Version prüfen und das
Ergebnis getrennt vom Test mit vorbereiteten Dateien dokumentieren.

## 1.11.0 · Unsichere NMR- und IR-Befunde besser erkennen

- Die [dokumentierten Grenzfälle](VALIDIERUNG.md) p-Kresol, Leucin und Phenylalanin
  zuerst mit der aktuellen Version erneut auswerten. Rohdaten, Normierung, Integrale
  und Fragmentvorschläge als Vergleichsbasis sichern.
- Bei überlagerten Signalen alternative Integrationsgrenzen und die Auswirkung
  auf die H-Zahl anzeigen. Manuelle Korrekturen bei erneuter Auswertung erhalten.
- IR-Referenzen nach Messart und Phase trennen. Breite O–H- und N–H-Banden mit
  geeigneten Referenzspektren prüfen und konkurrierende Deutungen anzeigen.

**Abnahme** — Vorher und nachher dieselben Fälle auswerten. Abweichungen der Integrale,
fehlende und falsche Fragmentvorschläge getrennt berichten. Zusätzliche unabhängige
Spektren zur Kontrolle zurückhalten. Ungeprüfte Messarten ausdrücklich benennen.

## 1.12.0 · Strukturkandidaten mit mehreren Methoden prüfen

- Für jeden Kandidaten eine Übersicht mit passenden, widersprüchlichen und offenen
  Befunden erstellen. Ein Klick springt zum zugehörigen Signal oder Kreuzpeak.
- Markierte HSQC-, HMBC- und COSY-Korrelationen zunächst als separat einschaltbares
  Bewertungskriterium anbieten. Die bisherige Reihenfolge zum Vergleich erhalten.
  Fehlende Messungen und unklare Zuordnungen als offen behandeln.
- Summenformel und Konnektivität einer zugeordneten Kristallstruktur mit dem
  Kandidaten vergleichen. Salz, Solvat und unterschiedliche Probenformen kenntlich machen.
  Die Identität in Lösung bleibt eine eigene fachliche Beurteilung.

**Abnahme** — Kandidaten mit gleicher Summenformel und ähnlichen 1D-Spektren vergleichen.
Eine eindeutige 2D-Korrelation ändert die Bewertung nachvollziehbar. Ohne ausreichende
Daten bleibt ein Gleichstand sichtbar. Manuelle Entscheidungen sind im Bericht vermerkt.

## 2.0.0 · Mehrere Proben in einem Projekt auswerten

- Eine Probenliste mit Messstatus, offenen Prüfungen und frei wählbarer Referenz anbieten.
  Zunächst NMR, IR und HPLC/GC für Reaktionsreihen und Chargenvergleiche unterstützen.
- Auswerteparameter als Vorlage speichern. Vor der Übernahme auf eine Serie
  eine Vorschau für eine Probe zeigen. Einzelne Proben ausnehmen oder nachbearbeiten.
- Probenberichte, eine gemeinsame Vergleichstabelle und ein Verzeichnis der verwendeten
  Messdateien mit Programmversion und Auswerteparametern erzeugen.

**Abnahme** — Eine gemischte Reihe mit mindestens zehn Proben einschließlich fehlender
und fehlerhafter Messungen verarbeiten. Abbruch und Fortsetzung testen. Die Ergebnisse
einzeln und in der Serie mit denselben Parametern vergleichen. Eine Kopie des Projekts
auf einem zweiten Rechner öffnen und die Berichte erneut erzeugen.

## Ab 2.1.0 · Planungsstand 15. Dezember 2026

Die nächsten Schritte setzen dort an, wo der Code heute bewusst vereinfacht (`shortcut:`).

| Version | Schwerpunkt | Ergebnis im Labor |
| --- | --- | --- |
| 2.1.0 | Überlagerte NMR-Signale | Leucin und Phenylalanin ergeben die richtige H-Zahl je Gruppe. |
| 2.2.0 | Kristallstruktur für die Publikation | Abstände und Winkel mit Standardabweichung, Prüfung nach checkCIF-Art. |
| 2.3.0 | Gerätedateien aus dem Labor | Echte Exporte der Laborgeräte lassen sich ohne Umwandeln öffnen. |
| 2.4.0 | Messreihen für alle Methoden | Auch UV-, Thermo- und PXRD-Reihen mit Trend über die Reihe. |
| 2.5.0 | Mehr Elemente in „Molekül und Signale“ | SMILES mit Se, Si, Sn, Metallen, Klammeratomen, Stereo und Ladungen lassen sich prüfen. |
| 2.8.0 | LC-MS-Chromatogramme | TIC, EIC je Masse, Spektrum je Zeitpunkt und MS2 aus mzXML, mzML und AIA. |
| 2.9.0 | ¹H-Spektrum aus der Struktur simulieren | Berechnetes Spektrum mit Multipletts liegt über dem gemessenen. |

Bewusst weggelassen: Code-Signierung (kostet etwa 200–400 € im Jahr) und ein Update-Hinweis im
Programm (2026-12-15 noch nicht umgesetzt; seit das Repo öffentlich ist, wäre er ohne Token möglich).

## 2.1.0 · Überlagerte NMR-Signale

**Warum?** Bei Leucin wird der Bereich um 0,95 ppm (zwei Dubletts der Isopropylgruppe) als ein
Triplett mit 6 H erkannt, bei Phenylalanin ergibt der aromatische Bereich 3,7 H statt 5 H. Die
Multiplett-Erkennung kennt nur Spektren 1. Ordnung ([core.py](../peakwerk/nmr/core.py)).

- Überlagerte Linien eines Bereichs mit einem Linienform-Fit (Lorentz/Gauß) zerlegen und daraus
  getrennte Multipletts bilden.
- Stark gekoppelte Spinsysteme (AB, ABX) simulieren und als Deutung anbieten.

**Abnahme** — Die BMRB-Fälle gegen `basis.json` auswerten. Leucin und Phenylalanin verbessern sich,
die übrigen Fälle bleiben gleich. Abweichungen im Prüfbericht festhalten.

**Zurückgestellt (15. Dezember 2026):** Eine Messung zeigt, dass beide Anlässe nicht an der Linienform liegen.
Leucin zeigt drei Linien im Verhältnis 1 : 2 : 1 mit je 5,7 Hz Abstand. Das sind zwei CH₃-Dubletts, deren
Verschiebung genau ihrer Kopplung entspricht. Bei 500 MHz sind sie von einem Triplett nicht zu unterscheiden. Die
H-Zahl 6 stimmt. Phenylalanin verliert etwa 26 % durch Sättigung (90°-Puls alle 3,5 s). `quant_hint` warnt davor
bereits. Ein Linienform-Fit löst keinen der beiden Fälle. Sinnvoll wäre: „t oder 2 × d“ anzeigen und mit einem
Strukturkandidaten entscheiden.

## 2.2.0 · Kristallstruktur für die Publikation

- Abstände und Winkel mit Standardabweichungen aus den Koordinaten- und Zellfehlern angeben
  ([cif/core.py](../peakwerk/cif/core.py)).
- Die Vorprüfung mit festen Faustgrenzen durch Regeln nach Art von checkCIF ersetzen.
- Den Atomformfaktor für das berechnete Pulverdiffraktogramm mit Cromer-Mann-Koeffizienten
  bestimmen.

**Abnahme** — Werte gegen eine veröffentlichte CIF-Datei mit Standardabweichungen prüfen.

**Umgesetzt (15. Dezember 2026):** Abstände und Winkel tragen s.u., aus den `_geom`-Tabellen der CIF oder per
Fehlerfortpflanzung ohne Kovarianzen. Gegen COD 2242624 liegen die gerechneten Werte bei Faktor 0,65–1,3 der
SHELXL-Werte. Die Kurzprüfung folgt den Grenzen der
[IUCr-Testliste](https://journals.iucr.org/services/cif/checking/validlist.html) (RFACG01, RFACR01, RINTA01,
GOODF01, THETM01, REFNR01, SHFSU01, DIFMX01, DIFMN01/02, STRVA01). Weitere Prüfungen sind als „Eigenregel“
gekennzeichnet. Der PXRD-Formfaktor nutzt Cromer-Mann. NaCl stimmt mit ICDD 05-0628 auf etwa 16 % überein, die
Abweichung kommt von den neutralen Atomen.

## 2.3.0 · Gerätedateien aus dem Labor

Lohnt sich nur mit echten Exporten der Laborgeräte.

- DLS: zeilenweiser Zetasizer-Export.
- Thermoanalyse: Dateien mit mehreren Segmenten.
- EPR: Feldachse in mT.
- NMR: Integrale in Hz.
- Chromatographie: Zeitachse in Sekunden.

**Abnahme** — Je Gerät mindestens eine echte Datei öffnen und mit der Geräte-Software vergleichen.

**Umgesetzt (15. Dezember 2026), ohne echte Gerätedateien:**
- DLS liest den zeilenweisen Zetasizer-Export, mit Auswahl der Messzeile.
- EPR erkennt die Feldeinheit (mT, G, T) aus dem Kopf.
- NMR liest intrng-Dateien in Hz.
- Chromatographie liest die Zeiteinheit aus dem Kopf.
- Die Thermoanalyse teilt Temperaturprogramme in Segmente (heizen, kühlen, isotherm). Das Segment ist in der Ansicht wählbar.

Geprüft ist alles mit nachgebauten Dateien. Jede Stelle trägt im Code `shortcut: … mit echter Gerätedatei prüfen`.
- [ ] Je Gerät eine echte Exportdatei öffnen (offen, braucht Dateien aus dem Labor).

## 2.4.0 · Messreihen für alle Methoden

- Messreihen ([series.py](../peakwerk/series.py)) neben NMR, IR und HPLC/GC auch für UV,
  Thermoanalyse und PXRD anbieten.
- Ein Trenddiagramm zeigt einen gewählten Kennwert über die Reihe.
- Differenzspektren in der Sitzung speichern ([session.py](../peakwerk/session.py)).

**Abnahme** — Je neue Methode eine Reihe mit fehlender Messung verarbeiten, speichern und wieder öffnen.

**Umgesetzt (15. Dezember 2026):**
- Messreihen erkennen und vergleichen jetzt auch UV/Vis, Thermoanalyse und PXRD. Die Toleranzen sind 3 nm, 10 °C
  mit 2 Gew.-%-Punkten und 0,2° 2θ.
- Ein Trenddiagramm im Messreihen-Dialog zeigt einen wählbaren Kennwert über die Proben. Fehlende Werte bleiben als
  Lücke.
- Projektkopien nehmen die Dateien aller Methoden mit.
- NMR-Differenzspektren werden als Rezept in der Sitzung gespeichert: Quellen, Faktor und Auswertung. Beim Öffnen
  werden sie neu gebildet.

## 2.5.0 · Mehr Elemente in NMR „Molekül und Signale“

**Warum?** Ein Diselenid mit Stereozentren aus dem Labor wird abgelehnt:
`CCN([C@@H](C)C1=CC=CC=C1[Se][Se]C2=C([C@@H2]N(CC)CC)C=CC=C2)CC` (15.12.2026). Zwei Sperren greifen nacheinander.
Erstens lehnte `parse_candidate` ([candidates.py](../peakwerk/candidates.py)) jedes `[`, `.` und `+` ab (Klammeratome und
Ladungen seit dem 15.12.2026 erlaubt, `.` weiter gesperrt). Zweitens kennt der SMILES-Parser ([chem.py](../peakwerk/chem.py), `_VALENCE`) nur
B, C, N, O, P, S und die Halogene. Se wird deshalb mit „Element nicht unterstützt“ abgewiesen.

- **Klammeratome fertig ausbauen:** Stereo (`@`, `@@`, wird gelesen und nicht ausgewertet), explizite H, Ladungen, Isotope
  wie `[2H]` und `[13C]`. Unsinnige Angaben wie `[C@@H2]` (CH₂ kann kein Stereozentrum sein) nehmen und nur einen
  Hinweis zeigen.
- **Elemente erweitern:** Si, Ge, Sn, Pb, As, Sb, Se und Te mit ihren üblichen Wertigkeiten. Dazu Li, Na, K, Mg, Zn,
  Cu, Fe und Pd als Metalle in Organometallen oder Gegenionen. Summenformel, Masse, DBE und Isotopenmuster für alle
  Elemente.
- **Salze und Gemische (`.`):** Gegenionen und Lösungsmittel als eigene Teile erkennen. Für die NMR-Zuordnung zählt
  der organische Hauptteil, die übrigen Teile werden angezeigt.
- **Verschiebungen:** Bereiche für H und C neben den neuen Heteroatomen, z. B. Si–CH₃ bei etwa 0 ppm, Se–CH₂ bei
  2,5–3,1 ppm, Sn–CH₃ und Aryl–Se. Die Quelle steht je Eintrag im Code. Für ein Element ohne Tabelle gilt ein breiter
  Bereich mit dem Hinweis „unsicher“, ohne Fehlermeldung.
- **NMR-aktive Heterokerne:** ⁷⁷Se, ²⁹Si und ¹¹⁹Sn mindestens als Kern erkennen und benennen. Satelliten sind
  optional.

**Abnahme** — Das Diselenid oben, ein TMS-geschütztes Molekül, ein Stannan, ein Ammoniumsalz mit Gegenion und ein
deuteriertes Molekül lassen sich prüfen. Summenformel und Masse stimmen mit einer unabhängigen Rechnung überein. Die
bisherigen Kandidaten- und Strukturtests bleiben unverändert grün.

**Umgesetzt (15. Dezember 2026):** Si, Ge, Sn, Pb, As, Sb, Se, Te und die Metalle Li, Na, K, Mg, Zn, Cu, Fe, Pd (Metalle
nur als Klammeratom, ohne H-Auffüllung). `[H]`, `[2H]` und `[13C]`, `[15N]`, `[18O]`: D wird in der Summenformel als „D“
geführt (Hill: C, H, D, dann alphabetisch) und zählt in der ¹H-Zuordnung nicht als H; die Masse nutzt die Isotopenmasse.
Ladungen werden gespeichert (Hinweis bei Nettoladung ≠ 0, DBE mit Ladung). Salze und Gemische mit „.“: Hauptteil = meiste C
für die Zuordnung, Gesamtformel in `chem.formula`, Hauptteil in `chem.formula_main`, die übrigen Teile als Hinweis in
„Molekül und Signale“ und der Strukturzeile. `[C@@H2]` ergibt nur einen Hinweis. Verschiebungs-Richtwerte für Si, Ge, Sn,
Se, Te; As, Sb, Pb und Metalle am Nachbarn: breiter Bereich, „(unsicher)“ in der Bezeichnung. Heterokerne ⁷⁷Se, ²⁹Si,
¹¹⁹Sn, ¹²⁵Te, ²⁰⁷Pb werden als Hinweis genannt, ohne Satelliten. Tests: `tests/test_chem_elements.py`. Das Diselenid hat
laut Auszählung C23H34N2Se2, nicht C24H36N2Se2.

## 2.8.0 · LC-MS-Chromatogramme (Planungsstand 17. Dezember 2026)

**Warum?** Seit 2.6/2.7 liest Peakwerk mzXML, mzML und AIA/ANDI, zeigt aber nur ein über alle Scans gemitteltes
Spektrum. LC-MS-Läufe (Trennung über die Zeit) lassen sich damit nicht auswerten.

- **TIC und Basispeak-Chromatogramm** über die Retentionszeit, im MS-Reiter über dem Spektrum.
- **EIC:** Spur einer oder mehrerer Massen (m/z ± ppm), z. B. für [M+H]⁺ und [M+Na]⁺ aus der eingegebenen Formel.
- **Spektrum je Zeitpunkt:** Klick oder Bereich im Chromatogramm zeigt das Spektrum dort (gemittelt über den Bereich),
  optional mit Abzug des Untergrunds daneben.
- **MS2:** Fragment-Spektren mit Vorläufer-m/z auflisten und anzeigen.
- Direkteinspritzung (kurzer Lauf ohne Trennung) verhält sich wie heute: ein gemitteltes Spektrum.

**Abnahme** — Eine echte mzXML-Datei (Direkteinspritzung) zeigt dasselbe Spektrum wie bisher. Ein LC-MS-Lauf zeigt
TIC und EIC; das Spektrum am Peak hat den erwarteten Basispeak. Die Sitzung speichert Zeitbereich und EIC-Massen.

## 2.9.0 · ¹H-Spektrum aus der Struktur simulieren (Planungsstand 17. Dezember 2026)

**Warum?** Ob eine vermutete Struktur passt, sieht man am schnellsten, wenn ein berechnetes Spektrum über dem gemessenen
liegt. Die Verschiebungsbereiche je Umgebung (nmrshiftdb2, 2.6.0) und die Äquivalenzklassen sind schon da.

- Je H-Umgebung: Verschiebung (Mitte des Bereichs aus `bereiche.json`, sonst Regel), Integral, Kopplungen zu
  benachbarten H über 3 Bindungen mit typischen J (aliphatisch ≈ 7 Hz, aromatisch ortho ≈ 8, meta ≈ 2, vinylisch
  cis/trans ≈ 10/16 Hz); austauschbare H (OH, NH) als breites Singulett.
- Spektrum erster Ordnung bei der Feldstärke der Messung, Lorentz-Linien; wo Δν/J klein ist, Hinweis „höhere Ordnung“.
  Kein Vollrechner für Spinsysteme im ersten Schritt.
- Anzeige als zweite Kurve im NMR-Reiter (ein-/ausschaltbar, gleiche Skala), Zuordnung Umgebung ↔ Multiplett per Hover.

**Abnahme** — Ibuprofen und Ethylbenzoat: berechnete Multiplizitäten stimmen mit dem gemessenen Spektrum
(`tests/data`) überein, Verschiebungen liegen innerhalb der Bereiche, Integrale stimmen. Bisherige Tests bleiben grün.

## Für jede Veröffentlichung

- Bestehende Sitzungen und Projektkopien mit Beispielen früherer Versionen prüfen.
- Wissenschaftliche Berechnungen mit bekannten Sollwerten und realen Messdaten testen.
  Annahmen, Toleranzen und ungeprüfte Fälle im Prüfbericht festhalten.
- Windows-Installer und portable Fassung mit denselben Beispielen testen.
  Den tatsächlich installierten Stand und die veröffentlichten Dateien überprüfen.

## Ab 3.14.0 · Planungsstand 19. Dezember 2026

Stand: 2.10.0 ist veröffentlicht. Hier steht, was noch fehlt, nach Nutzen geordnet. „Copilot“ = reiner Rechenkern nach Testvorgabe
möglich (Gerüst und Anweisung baut Claude, Oberfläche und Prüfung bleiben bei Claude); „Claude“ = Entscheidung, Oberfläche oder
querschneidend; „Daten“ = zuerst eine Entscheidung des Nutzers.

| Nr. | Punkt | Wer | Zustand |
|---|---|---|---|
| 3.14.0 | **Einheiten-Umrechner**: nm ↔ cm⁻¹ ↔ eV, ppm ↔ Hz, 2θ ↔ q (`units.py`), danach kleiner Dialog im Menü | DeepSeek (Kern, Test `test_units.py`), Claude (Dialog) | erledigt (19.12.2026, 816 Tests grün; Oberfläche nicht im laufenden Programm angesehen) |
| 3.14.1 | **Karplus-Rechner** (`nmr/karplus.py`, ³J ↔ Diederwinkel, danach Anbindung an die Torsionen in CIF) und **ESI-Addukte** (`ms/adducts.py`, m/z und neutrale Masse, danach Anbindung an HRMS) | DeepSeek (Kerne, Tests `test_nmr_karplus.py`, `test_ms_adducts.py`), Claude (Oberfläche) | erledigt (Kerne, Rechner-Dialog und Anbindung in die Ansichten; 846 Tests grün, Oberfläche nicht im laufenden Programm angesehen) |
| 3.14.2 | **Drei weitere Kerne von DeepSeek**: Chromatographie-Kennzahlen (`chrom/metrics.py`: k, α, Rs, N, Tailing), Randles–Ševčík (`cv/randles.py`: D aus ip gegen √v, ΔEp-Nernst), Gitter (`xrd/lattice.py`: V, d(hkl), 2θ für jede Zelle). Danach Oberfläche: Kennzahlen unter der Peak-Tabelle (Chrom), D-Dialog in CV, hkl-Zuordnung der PXRD-Reflexe aus einer Zelle | DeepSeek (Kerne), Claude (Oberfläche) | erledigt (Kerne, Rechner-Dialog und Anbindung in die Ansichten; 846 Tests grün, Oberfläche nicht im laufenden Programm angesehen) |
| 3.14.3 | **Drei weitere Kerne von DeepSeek**: Thermoanalyse-Kinetik (`thermal/kinetics.py`: Kissinger, Ozawa, Kristallinität), AB-Spinsystem (`nmr/ab_system.py`), Kendrick-Defekt (`ms/kendrick.py`); Oberflächen danach von Claude | DeepSeek (Kerne), Claude | erledigt (Kerne, Rechner-Dialog und Anbindung in die Ansichten; 846 Tests grün, Oberfläche nicht im laufenden Programm angesehen) |
| 3.14.4 | **Für ChatGPT**: DC-Laufmittelrechner aus `DC_Laufmitteloptimierung_v5.xlsx` als Reiter „DC“ (`dc/core.py`, `dc/view.py`), hkl-Zuordnung in der PXRD-Tabelle (`xrd/indexing.py`) | ChatGPT, Claude prüft | erledigt (19.12.2026, 816 Tests grün; Oberfläche nicht im laufenden Programm angesehen) |
| 3.14.5 | **Für ChatGPT (Block 2)**: 3.15.0 Werkzeuge an Messdaten anbinden und 3.18.0 Strukturvergleich ausbauen; Aufgaben `docs/chatgpt/AUFGABE_werkzeuge_messdaten.md`, `AUFGABE_strukturvergleich.md` | ChatGPT, Claude prüft | erledigt (19.12.2026, 816 Tests grün; Oberfläche nicht im laufenden Programm angesehen) |
| 3.15.0 | **Werkzeuge an Messdaten anbinden**: DOSY aus Bruker-Gradientenliste (`difflist`, pseudo-2D), UV-Kalibrierung mit Absorbanz bei λ aus der UV-Ansicht, Arrhenius aus Messreihe (Temperatur je Probe) | Claude | erledigt (19.12.2026, 816 Tests grün; Oberfläche nicht im laufenden Programm angesehen) |
| 3.16.0 | **Sitzung vollständig**: „Referenz abziehen“ samt Faktor, Williamson–Hall-Auswahl, Dialogwerte und Sprache in `.aprog` speichern; Rückgängig für 2D-NMR und IR | Claude | erledigt (19.12.2026, 816 Tests grün; Oberfläche nicht im laufenden Programm angesehen) |
| 3.17.0 | **Englisch vollständig**: zur Laufzeit gesetzte Texte (Ergebnisse, Hinweise), Auswahllisten und Kurzhilfe übersetzen (`tr` an den Stellen, wo Texte entstehen); Test, der deutsche Reste in der englischen Oberfläche meldet | Claude (Stellen), Copilot (Übersetzungen) | erledigt (19.12.2026, 816 Tests grün; Oberfläche nicht im laufenden Programm angesehen) |
| 3.18.0 | **Strukturvergleich ausbauen**: Zuordnung nach Element oder von Hand wählbar, Überlagerung im 3D-Bild zeigen, Vergleich zweier Verfeinerungen mit RMSD je Atom | Claude, Copilot (Zuordnung) | erledigt (19.12.2026, 816 Tests grün; Oberfläche nicht im laufenden Programm angesehen) |
| 3.19.0 | **Echtprüfung**: PubChem/COD gegen die echten Dienste, nmrML/mzML gegen Schema oder Fremdprogramm, Numpress gegen Fremddatei, zweiter Windows-Rechner, echte ATR-/KBr-Spektren | Nutzer + Claude | teilweise (20.12.2026): PubChem und COD gegen die echten Dienste geprüft, dabei Fehler gefunden und behoben (COD-CIF mit Kommentarkopf wurde abgelehnt); offen bleiben nmrML/mzML gegen Schema oder Fremdprogramm, Numpress gegen Fremddatei, zweiter Windows-Rechner, echte ATR-/KBr-Spektren (brauchen Dateien/Geräte des Nutzers) |
| 3.20.0 | **¹³C-Vorhersage** (HOSE): Verschiebungstabelle aus AILSA oder nmrshiftdb2 übernehmen, ohne RDKit rechnen (eigenes `chem.py` nutzen), Abgleich mit Messwerten | Daten, dann Claude/Copilot | erledigt (20.12.2026): Tabelle aus gemessenen NMRShiftDB2-Werten (946 kB, `tools/build_hose.py`), `nmr/hose.py`, im Rechner-Dialog; MAE 3,1 ppm an zurückgehaltenen Molekülen. Nicht HOSE-Codes im engeren Sinn (eigene Schalenschlüssel); Lizenz des Datensatzes vor Weitergabe prüfen |
| 3.21.0 | **Startzeit**: Methoden-Ansichten erst beim ersten Öffnen bauen (lazy `MODULES`), erwarteter Gewinn ~0,15–0,25 s, vorher messen | Claude | gemessen, nicht umgesetzt (20.12.2026): Bau aller Ansichten 0,5 s (offscreen) von ~2 s, Import dominiert von pyqtgraph/numpy/PySide; `MODULES` wird an ~50 Stellen in `app.py` indiziert (Verdrahtung, Sitzung, Seitenleiste), Gewinn < 0,4 s steht nicht im Verhältnis zum Risiko |
| Danach | qNMR-Molmassenunsicherheit, Berichtsvorlagen mit Gruppenkopf, DAD-Kanäle, Rauschen-Spektrum `DAD71 / 12 – 77Se` untersuchen | nach Bedarf | |

**Arbeitsweise:** Je Punkt ein Test als Vorgabe, Rechenkern an Copilot oder DeepSeek, Prüfung und Oberfläche durch Claude, volle Suite
vor jedem Commit, Windows-Build auf GitHub ohne Tag, Tag nur für Veröffentlichungen. Ungeprüftes steht in den Release-Notizen.

## Entwurf ab 3.0.0 · Planungsstand 18. Dezember 2026 (noch nicht abgestimmt)

Grundlage: die 72 `shortcut:`-Kommentare im Code, die offenen Abnahmen oben und die Größe der Dateien
(`nmr/view.py` 1929, `cif/view.py` 1524, `nmr/core.py` 1335, `app.py` 1271 Zeilen). Nicht geprüft: Bedienung im
laufenden Programm, Fehlerfälle mit fremden Messdaten. Reihenfolge ist ein Vorschlag.

| Version | Schwerpunkt | Ergebnis im Labor |
| --- | --- | --- |
| 2.9.x | Abschluss offener Abnahmen | Zweiter PC und echte ATR-/KBr-Spektren sind geprüft oder bewusst gestrichen (SHELXL verworfen). |
| 3.0.0 | Spinsysteme (AB, ABX, AA'BB') | Simulation höherer Ordnung statt nur 1. Ordnung; Dacheffekte stimmen mit der Messung. |
| 3.1.0 | 2D-NMR zur Struktur | HSQC/HMBC/COSY-Kreuzpeaks gegen Kandidaten prüfen; Treffer-/Widerspruchsliste. |
| 3.2.0 | Gemeinsame Peakanpassung | Ein Fit-Baustein (Gauß/Lorentz/Voigt, Grenzen, Fehler) für NMR, IR, Raman, UV, XRD, PL. |
| 3.3.0 | MS vertiefen | Profildaten, Numpress, DAD-Kanäle, Isotopenmuster-Simulation über dem Spektrum. |
| 3.4.0 | Stapel und Skript | Mehrere Dateien mit gleicher Einstellung verarbeiten, auch per Kommandozeile ohne Fenster. |
| 3.5.0 | Austauschformate | Export nach JCAMP-DX, nmrML, mzML-Auszug; Import weiterer Gerätedateien (Varian, JEOL) an echten Daten. |
| 3.6.0 | Bedienkomfort | Rückgängig/Wiederholen, zuletzt geöffnet, Ziehen und Ablegen, Update-Hinweis, lokales Fehlerprotokoll. |
| 3.7.0 | Aufräumen | Große Dateien teilen, `shortcut:`-Schulden abbauen (nach Nutzen), Startzeit unter 2 s. |

### Erläuterungen

- **2.9.x Abschluss:** Die zwei offenen Kästchen oben erledigen oder streichen (SHELXL ist verworfen). Ohne echte Daten bleiben sie
  Behauptungen. Beim Streichen im Prüfbericht als „ungeprüft“ vermerken.
- **3.0.0:** Größte fachliche Lücke der Simulation (`simulate.py`: nur 1. Ordnung). Spin-Hamilton für bis zu etwa 8
  Spins reicht für typische Aromaten und ABX; größere Systeme bleiben Näherung. Abnahme gegen gemessene Spektren.
- **3.1.0:** Baut auf `core2d.py`, `assign_view.py`, `candidates.py` auf. Kern ist eine Punktzahl je Kandidat mit
  Nennung, welche Kreuzpeaks fehlen oder überzählig sind. Keine automatische Strukturaufklärung (dafür gibt es `nmr/`).
- **3.2.0:** Heute rechnet jede Methode ihre eigene Anpassung. Gemeinsamer Baustein spart Code und macht Fehlerangaben
  (Standardabweichung der Parameter) einheitlich. Vorher messen, ob eine Rust-Fassung nötig ist (`rust/fit-rs` existiert).
- **3.3.0:** Aufhebung der `shortcut:`-Grenzen in `ms/` (Profil wie Zentroid, ein Detektorkanal, Abzug nur gegen nächsten
  Peak). Isotopenmuster aus Summenformel ist die häufigste Laborfrage bei HRMS.
- **3.4.0:** Größter Hebel für Routinearbeit: eine Einstellung auf 20 Spektren anwenden, Ergebnistabelle exportieren.
  Teilweise durch `series.py` vorhanden; Kommandozeile fehlt.
- **3.5.0:** Nur mit echten Dateien umsetzen (Varian-Orientierung ist laut Code „nicht an echten Daten geprüft“).
- **3.6.0:** Rückgängig/Wiederholen ist bei Integration, Peakwahl und Zuordnung der meist vermisste Komfort.
  Update-Hinweis ist ohne Token möglich (Repo öffentlich), Code-Signierung bleibt weggelassen.
- **3.7.0:** Erst nach Messung: Profil der Startzeit, dann nur Teilungen, die Tests oder Lesbarkeit verbessern.

### Umsetzungsplan 3.0.0 und 3.3.0 (Start 18. Dezember 2026, je zwei Sonnet-Agenten)

**3.0.0 Spinsysteme.** Schnittstelle vorab festgelegt: `peakwerk/nmr/spinsys.py` mit
`lines(shifts_hz, J, min_rel=1e-3) -> list[tuple[float, float]]` (Frequenz in Hz, relative Intensität), `J` symmetrische Matrix in Hz.
- N-A (Kern): neues `spinsys.py`, Spin-1/2-Hamilton im Produktraum (bis 8 Spins), Eigenwerte, Übergangsintensitäten,
  `shortcut:` für Grenze. Test `tests/test_nmr_spinsys.py` gegen Sollwerte (AB-Dacheffekt, AX = 2 Dubletts, Summe der Intensitäten).
- N-B (Einbindung): `simulate.py` erkennt Gruppen gekoppelter H mit Δν/J < 10, ruft `spinsys.lines`, fällt sonst auf
  1. Ordnung zurück; Hinweis „höhere Ordnung“ bleibt nur, wo die Gruppe zu groß ist. Tests in `tests/test_nmr_simulate.py`.
- Abnahme: AB/AA'BB'-Beispiel zeigt Dacheffekt; bisherige Simulationstests bleiben grün.

**3.3.0 MS (erster Teil).**
- M-A (Lesen): `ms/core.py` und `ms/lcms.py`: Profil-Scans erkennen und zentroidieren, MS-Numpress (linear, slof, pic) in mzML
  lesen. Test `tests/test_ms_profile.py` mit selbst erzeugten Numpress-Daten.
- M-B (Anzeige): `ms/view.py`: Isotopenmuster aus der eingegebenen Formel (`core.isotope_pattern`) als Stabreihe über dem
  Spektrum, ein-/ausschaltbar, in der Sitzung gespeichert. Test mit Offscreen-Qt.
- DAD-Kanäle (`chrom/`) bleiben für einen späteren Schritt.

### Umsetzungsplan 3.1.0 und 3.4.0 (Start 18. Dezember 2026, je zwei Sonnet-Agenten)

Ausgangslage: `candidates.py` kennt schon `assigned_contacts` und `use_2d`; `series.py` kennt `scan`, `run`, `table`, `write_reports`.

**3.1.0 2D-NMR zur Struktur.** Schnittstelle: `Comparison.cross` (dict) mit `matched`, `unexplained`, `missing`, je Liste von
Dicts `{"type": "COSY|HSQC|HMBC", "f2": ppm, "f1": ppm, "text": str}`; dazu `Comparison.cross_score` (0..1 oder None ohne 2D).
- K-A (Kern): `candidates.py` (+ neuer Test `tests/test_candidates_2d.py`): erwartete Kreuzpeaks je Kandidat (HSQC 1J, COSY 3J H-H,
  HMBC 2–3J) gegen gepickte 2D-Peaks abgleichen, Toleranzen in ppm, Punktzahl und die drei Listen füllen.
- K-V (Anzeige): `candidate_view.py`: Tabelle je Kandidat mit Treffern, nicht erklärten und fehlenden Kreuzpeaks (Farbe/Text);
  Test mit Offscreen-Qt und Stub-Daten in der Schnittstellenform.

**3.4.0 Stapel und Kommandozeile.**
- S-A (Kommandozeile): neues `peakwerk/batch.py`, `__main__.py` (nur Weiche: Argument `batch` → ohne Fenster, ohne `peakwerk.app`
  zu importieren), Aufruf `python -m peakwerk batch <Ordner|Reihe.aprog> --out <Ordner> [--methods ...]`: scannen, auswerten,
  Tabelle (CSV) und Berichte schreiben, Exitcode ≠ 0 bei Fehlern. Test `tests/test_batch.py`. `series.py` nicht ändern.
- S-B (Oberfläche): `series_view.py` (und nur falls nötig minimal `series.py`): eine Einstellung auf ausgewählte Proben
  anwenden und die Ergebnistabelle als CSV exportieren, soweit nicht schon vorhanden; Test mit Offscreen-Qt.

### Umsetzungsplan 3.2.0 und 3.5.0 (Start 18. Dezember 2026, je zwei Sonnet-Agenten)

**3.2.0 Gemeinsame Peakanpassung.** Schnittstelle: `peakwerk/peakfit.py` mit
`fit_peaks(x, y, peaks, shape="voigt", baseline="linear", bounds=None) -> FitResult`; `peaks` Liste von Dicts
`{"x0", "height", "width"}` (Startwerte), `shape` in gauss|lorentz|voigt|pseudovoigt, `baseline` in none|const|linear.
`FitResult`: `params` (je Peak x0, height, fwhm, Anteil, Fläche), `errors` (Standardabweichungen aus der Jacobi-Matrix),
`curve`, `components`, `baseline_curve`, `chi2`, `r2`, `ok`, `message`. Kein Rust, bevor gemessen ist.
- P-A (Kern): `peakfit.py` mit `scipy.optimize.least_squares` (lazy importieren), `tests/test_peakfit.py` mit synthetischen
  Spektren (Rausch-Sollwerte, überlappende Peaks, Grenzen, Fehlerangaben).
- P-B (Oberfläche): `peakwerk/peakfit_view.py` (Dialog: Peaks aus Peakliste, Linienform, Grundlinie, Ergebnistabelle,
  Kurve über dem Spektrum) und Einhängen in IR, Raman, UV, PL, XRD (je ein Knopf „Peakanpassung …“ in `view.py`).
  Test mit Offscreen-Qt und einer Stub-Fassung der Schnittstelle.

**3.5.0 Austauschformate.** Import von Varian/JEOL bleibt zurückgestellt (nur mit echten Dateien).
- E-A (Schreiber): neues `peakwerk/exporters.py`: JCAMP-DX für IR/Raman/UV/XRD (XYDATA/XYPOINTS), MS-Peaktabelle als JCAMP,
  mzML-Auszug (ein Spektrum, Zentroid) und nmrML (1D, minimal) mit `tests/test_exporters.py` (Rundlauf über die
  vorhandenen Leser, nmrML gegen die eigenen Erwartungen; Schema-Abweichungen als `# shortcut:` benennen).
- E-B (Menü): `app.py` und die `view.py` der betroffenen Methoden: Menüpunkt „Exportieren als …“ je aktiver Methode mit
  Dateidialog (nie in Messdatenordner schreiben); Test mit Offscreen-Qt.

### Umsetzungsplan 3.6.0 und 3.7.0 (Start 18. Dezember 2026, je zwei Sonnet-Agenten)

Dateibereiche getrennt: `app.py` nur U-A, `nmr/view.py` nur U-B, `cif/view.py` nur R-A, `series.py`/`series_view.py` nur R-B.

**3.6.0 Bedienkomfort.**
- U-A (`app.py`, neue Testdatei): prüfen, was es schon gibt, und ergänzen: Liste „Zuletzt geöffnet“ (Datei/Ordner, max. 10, Einstellungen),
  Ziehen und Ablegen von Dateien/Ordnern aufs Hauptfenster (öffnet in passender Methode), lokales Fehlerprotokoll
  (unbehandelte Ausnahmen in eine Datei im Benutzerdatenordner, Menü „Fehlerprotokoll öffnen“), Update-Hinweis (beim Start
  optional, einmal pro Tag, GitHub-Releases-API des öffentlichen Repos wrdmra/Peakwerk, ohne Token, abschaltbar, nur Hinweis ohne
  Download, Netzfehler still ignorieren). Kein Netzzugriff in Tests.
- U-B (neues `peakwerk/undo.py`, `nmr/view.py`, Test): Rückgängig/Wiederholen (Strg+Z / Strg+Y) für Integrale, Peakauswahl und
  Zuordnung der NMR-Ansicht über eine allgemeine Befehlsliste; andere Ansichten später.

**3.7.0 Aufräumen.**
- R-A (`cif/view.py` → Teilmodule, `cif/`): `cif/view.py` (1524 Zeilen) ohne Verhaltensänderung in sinnvolle Teile zerlegen
  (z. B. Tabellen, Plot, Verfeinerungsverlauf); öffentliche Namen bleiben aus `cif.view` importierbar; alle CIF-Tests unverändert grün.
- R-B (`series.py`, `series_view.py`, Messung): (1) Lücke aus 3.4.0 schließen: Abweichung einer Probe (`template_for`) in
  `series.files()` (messdateien.csv) und im Probenbericht; (2) Startzeit messen (`python -X importtime`, Zeit bis Fenster) und das
  Ergebnis mit den größten Importen in `docs/MESSUNG_START.md` festhalten; nur offensichtliche, risikoarme Verzögerungen
  beheben (lazy Import), alles andere als Vorschlag melden.

### 3.8.0 Kurzhilfe je Methode (18. Dezember 2026, Versuch mit GitHub Copilot)

**Warum?** Neue Nutzer finden die Schritte je Methode nur in der README. Jede Methode bekommt eine Kurzhilfe (Menü „Hilfe“, F1)
mit den wichtigsten Schritten und Tastenkürzeln.
- Gerüst (Claude): `peakwerk/hilfe.py` mit `HILFE` (ein Eintrag je Klasse in `app.MODULES`), `hilfe_text(widget)`, Menüpunkt in `app.py`,
  Test `tests/test_hilfe.py` (jeder Eintrag vorhanden, nicht leer, höchstens 1200 Zeichen, kein „TODO“).
- Texte (Copilot): die 15 Einträge nach den README-Abschnitten ausfüllen. Anweisung: `docs/copilot/AUFGABE_hilfe.md`.
- Prüfung (Claude): Texte gegen README und Programm gegenlesen, Tests, Commit.
- Abnahme: F1 in jedem Reiter zeigt den Text der aktiven Methode; die Texte nennen nur Funktionen, die es gibt.

### 3.9.0 IR-Differenzspektrum (18. Dezember 2026, zweiter Versuch mit GitHub Copilot)

**Warum?** Lösungsmittel- und Hintergrundbanden stören die Auswertung; die Referenz lässt sich bisher nur überlagern, nicht abziehen.
- Kern (Copilot): `peakwerk/ir/difference.py` mit `scale_factor` (kleinste Quadrate im Fenster) und `difference` (Probe − k·Referenz).
  Vorgabe sind die Tests `tests/test_ir_difference.py`, Anweisung `docs/copilot/AUFGABE_ir_differenz.md`.
- Oberfläche (Claude): Knopf „Differenz zur Referenz“ in `ir/view.py` mit Fenster und Faktor, Ergebnis als eigene Kurve; in der Sitzung gespeichert.
- Abnahme: Probe mit bekanntem Lösungsmittelanteil ergibt nach dem Abzug die Probenbanden; Tests grün.

### 3.10.0 Strukturvergleich (RMSD) (18. Dezember 2026, dritter Versuch mit GitHub Copilot)

**Warum?** Zwei Kristallstrukturen derselben Verbindung (andere Temperatur, Polymorph, berechnete Struktur) lassen sich bisher nicht quantitativ vergleichen.
- Kern (Copilot): `peakwerk/cif/superpose.py` mit `kabsch`, `match_atoms`, `compare`; Vorgabe `tests/test_cif_superpose.py`, Anweisung `docs/copilot/AUFGABE_cif_superpose.md`.
- Oberfläche (Claude): „RMSD zu anderer Struktur …“ in der CIF-Ansicht: zweite Datei wählen, Tabelle mit Abstand je Atompaar und Gesamt-RMSD.
- Abnahme: dieselbe Struktur gegen sich selbst ergibt RMSD 0; `sucrose.cif` gegen ein gedrehtes, verschobenes Duplikat ebenfalls.

### 3.11.0 qNMR mit Messunsicherheit (18. Dezember 2026, vierter Versuch mit GitHub Copilot)

**Warum?** Der qNMR-Gehalt (Tab Integrale) hat bisher keine Unsicherheitsangabe.
- Kern (Copilot): `peakwerk/nmr/qnmr.py` mit `qnmr_uncertainty` (GUM, quadratische Fortpflanzung, Anteile je Größe); Vorgabe `tests/test_nmr_qnmr.py`, Anweisung `docs/copilot/AUFGABE_qnmr_unsicherheit.md`.
- Oberfläche (Claude): Eingabefelder für relative Unsicherheiten im qNMR-Kasten, Ausgabe „Gehalt ± U (k = 2)“ und größter Beitrag.

### 3.12.0 Vier Rechenkerne in einem Auftrag (18. Dezember 2026, fünfter Versuch mit GitHub Copilot)

Sammelauftrag `docs/copilot/AUFGABE_sammel_3_12.md`, Kerne von Copilot, Oberfläche danach von Claude:
- DOSY (`nmr/dosy.py`): Diffusionskoeffizient aus Gradientenreihe, hydrodynamischer Radius.
- Williamson–Hall (`xrd/williamson_hall.py`): Größe und Verspannung aus den Reflexbreiten.
- UV-Kalibriergerade (`uv/calibration.py`) mit Nachweis- und Bestimmungsgrenze.
- Arrhenius/Eyring (`kinetics.py`) für Reihen bei verschiedenen Temperaturen.
- Bewusst nicht an Copilot: ¹³C-Vorhersage (braucht eine HOSE-Datenbank), englische Oberfläche (querschneidend), PubChem/COD (Netz, nur mit Rückfrage).

### 3.13.0 Oberflächen, Übersetzung und Abfrage (18. Dezember 2026, sechster Versuch mit GitHub Copilot)

- Fertig von Claude: Dialoge für DOSY, Kalibriergerade und Arrhenius/Eyring (`tabledialog.py`, Menü „Auswertung“).
- Sammelauftrag `docs/copilot/AUFGABE_sammel_3_13.md`: englische Übersetzungstabelle (390 Texte) und Abfragekern PubChem/COD.
- Danach Claude: Sprachwahl und Menü „Substanz bei PubChem suchen …“ / „Struktur aus COD laden …“ (mit Hinweis, was ins Netz geht).
- Zurückgestellt: ¹³C-Vorhersage (braucht RDKit und eine Verschiebungstabelle, siehe AILSA `prediction/`; Datenentscheidung offen).

### Weitere Ideen (ohne Version, nach Bedarf)

- ¹³C-Verschiebungsvorhersage (HOSE-Codes) und DEPT-Zuordnung im Programm; ähnliche Pfade liegen in `nmr/` (AILSA).
- Relaxation/DOSY-Auswertung, qNMR mit Referenzsignal und Unsicherheit.
- IR: Differenzspektren, Bandenentfaltung, Lösungsmittelabzug.
- Berichtsvorlagen mit Firmen-/Gruppenkopf, englische Oberfläche, eingebaute Kurzhilfe pro Reiter.
- CIF: Vergleich mehrerer Strukturen (RMSD), Wasserstoffbrücken-Tabelle, Kristallpackungsbild als Export.
- Optionale Anbindung an PubChem/COD per Name oder CAS (nur mit Rückfrage, Netzzugriff).
