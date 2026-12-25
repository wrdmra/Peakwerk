# Prüfbericht für Peakwerk 1.0.0

Stand 12. Dezember 2026 · Windows · Python 3.14.7 · NumPy 2.5.5 · SciPy 1.18.1 · nmrglue 0.12 · PySide6 6.12.1

## Aussagebereich

Die Prüfungen betreffen die Software zur Auswertung von Forschungsdaten. Für jeden der 15 Bereiche ist mindestens eine überprüfbare Größe mit Sollwert und Prüfgrenze festgelegt. Alle Einzelwerte müssen die jeweilige Grenze einhalten. Fehlende externe Dateien zählen als ungeprüft. Die Grenzen sind Testvorgaben für diese Beispiele und keine Spezifikationen für Laborgeräte oder Proben.

Die Referenzfälle waren bei der Entwicklung bekannt. Sie erlauben eine Regressionsprüfung. Aus ihnen lässt sich keine Trefferquote für unbekannte Proben ableiten. Es fehlen insbesondere unabhängige Blindproben, Wiederholmessungen an verschiedenen Geräten und eine Untersuchung von Matrixeffekten und Messunsicherheit.

## Referenzdateien und Gegenproben

- **NMR** · [Ibuprofen](../tests/test_core.py) in CDCl₃. Die sieben automatisch gefundenen ¹H-Multiplettzentren werden nach Verschiebung sortiert mit der im Test hinterlegten Liste verglichen. Größte absolute Abweichung bei verarbeiteten Daten 0,01301 ppm, aus dem FID 0,01272 ppm. Grenze jeweils 0,03 ppm. Beide Wege verarbeiten dieselbe Messung. Der Test prüft auch einen unpassenden ¹H-Datensatz und den Abgleich von zehn ¹³C-Verschiebungen.
- **IR** · Fünf [NIST-Gasphasenspektren](../tests/data/ir/QUELLE.md). Abstand des nächsten erkannten Peaks zur vorgegebenen Bande höchstens 15 cm⁻¹. Der [Strukturtest](../tests/test_ir_real.py) verlangt je Spektrum Übereinstimmung der erwarteten Gruppen und mindestens eine Abweichung bei einer gezielt unpassenden Struktur. Die Prüfung deckt keine ATR-Messungen an Feststoffen ab.
- **IR-Messart (ab 1.11.0)** · Die [Messart](../peakwerk/ir/measurement.py) wird aus dem JCAMP-Kopf gelesen (ATR, KBr, Flüssigfilm, Lösung, Gas) oder aus der gewählten ATR-Korrektur übernommen. Die eigene Bibliothek ordnet Referenzen gleicher Phase vor unbekannten und vor solchen anderer Phase. Breite Banden zwischen 2300 und 3650 cm⁻¹ erhalten alle passenden Deutungen mit Für und Wider: Carbonsäure, Alkohol/Phenol, N–H, Feuchte, Ammoniumsalz. Keine davon wird ausgewählt. [Geprüft](../tests/test_ir_measurement.py) sind die Gasphase mit echten NIST-Spektren (O–H schmal, keine Deutung) und die kondensierte Phase nur mit einem synthetischen Säurespektrum. **Ungeprüft mit echten Messungen:** ATR, KBr, Flüssigfilm und Lösung. Die NIST-Bibliothek enthält nur Gasphasenspektren. Die Suche weist bei Proben anderer oder unbekannter Phase darauf hin.
- **CIF** · [Saccharose](../tests/test_cif.py). Für alle 23 anisotropen Atome muss ein Drittel der Spur des kartesischen Verschiebungstensors mit dem in der Datei angegebenen Ueq auf 0,0006 Å² übereinstimmen. Das prüft die Koordinatentransformation. Die Qualität der Kristallverfeinerung ist damit nicht bewertet.

| IR-Verbindung | Soll in cm⁻¹ | Gefunden in cm⁻¹ | Differenz in cm⁻¹ |
|---|---:|---:|---:|
| Essigsäure | 1802 | 1802 | 0 |
| Ethanol | 1062 | 1062 | 0 |
| Aceton | 1738 | 1738 | 0 |
| Toluol | 726 | 726 | 0 |
| Benzonitril | 2230 | 2234 | +4 |

### Grenzen der NMR-Fragmenterkennung

Die [acht ausgewählten BMRB-Fälle](../tests/test_refdata.py) prüfen jeweils die genaue Menge der im Test definierten Fragmente. Die Bruker-Daten in D₂O liegen lokal vor. Bei p-Kresol erkennt die Software den para-disubstituierten Ring. Das Singulett bei 2,23 ppm wird mit 2 H integriert und die Methylgruppe fehlt in der Fragmentliste.

Zwei zusätzliche Fälle außerhalb dieser Auswahl zeigen weitere Grenzen. Bei Leucin fasst die Automatik den Bereich um 0,95 ppm als Triplett mit 6 H zusammen. Bei Phenylalanin ergeben sich für den aromatischen Bereich 3,7 H. In beiden Fällen bleibt die Fragmentliste leer. Ein fehlender Vorschlag schließt das Fragment daher nicht aus. Bei Überlagerungen die Linien und die Normierung der Integrale manuell prüfen.

**Vergleichsbasis (ab 1.11.0).** [baseline.py](../peakwerk/nmr/baseline.py) hält je Datensatz Normierung, Integrale, H-Zahlen, Multiplizitäten und Fragmentvorschläge fest. Ein späterer Stand wird damit verglichen. Der Bericht trennt geänderte Integrale, Signale, die nur vorher oder nur nachher vorkommen, fehlende Fragmente und falsche bzw. zusätzliche Fragmente. Für Ibuprofen liegt die Basis im Repository ([ibuprofen_1h.json](../tests/data/baseline/ibuprofen_1h.json)). Für die BMRB-Fälle einschließlich Leucin und Phenylalanin wird sie lokal einmal vor jeder Änderung an der Auswertung erzeugt:

```powershell
cd $env:PEAKWERK_REFDATA
python -m peakwerk.nmr.baseline p-kresol leucin phenylalanin ethanol propionsaeure alanin milchsaeure valin 4-hydroxybenzoesaeure acetophenon > basis.json
python -m peakwerk.nmr.baseline --vergleich basis.json p-kresol leucin phenylalanin
```

`test_refdata_against_local_baseline` vergleicht danach bei jedem Testlauf. Die BMRB-Basis wurde am 13. Dezember 2026 mit 2.0.0 für alle zehn Fälle erzeugt. Zusätzlich wurde der Stand vor den Änderungen von 1.11.0 (Commit bc64cbc) mit denselben Daten ausgewertet und mit 2.0.0 verglichen: Alle zehn Fälle sind unverändert, also gleiche Normierung, Integrale, H-Zahlen, Multiplizitäten und Fragmente. Die oben beschriebenen Grenzen bei p-Kresol, Leucin und Phenylalanin bestehen damit weiter.

## Simulationen mit Rauschen

Pro Stufe wurden fünf Signale mit den Zufallsstarts 11 bis 15 erzeugt. Die Tabelle zeigt den größten absoluten Fehler je Stufe in derselben Reihenfolge wie die Vorgaben. Die Streuung entsteht allein durch simuliertes Rauschen.

| Bereich und Prüfgröße | Vorgaben | Grenze je Signal | Beobachtete Maxima |
|---|---|---|---|
| [UV/Vis](../tests/test_uv.py) · ε bei 254 nm, Soll 8000 L mol⁻¹ cm⁻¹ | 25 / 50 / 100 µmol/L | 1 % relativ, Peak ±1 nm | 0,084 / 0,066 / 0,033 % |
| [HPLC/GC](../tests/test_chrom.py) · Anteil der ersten von zwei getrennten Peakflächen | 50 / 90 / 98 % | 0,4 Prozentpunkte | 0,0128 / 0,0116 / 0,0117 Prozentpunkte |
| [Lebensdauer](../tests/test_decay.py) · monoexponentieller Abfall, Anpassung ab 6 ns | 1 / 3 / 6 ns | 2 % relativ | 0,183 / 0,156 / 0,083 % |

UV/Vis nutzt eine Gauß-Bande, die Chromatographie zwei Gauß-Peaks auf linearer Drift. Die Abklingkurven enthalten eine gefaltete Instrumentenantwort, Untergrund und Poisson-Rauschen. Flächenanteile sind ohne substanzspezifische Responsefaktoren keine Massenanteile.

## Weitere Rechen- und Simulationstests

| Bereich | Geprüftes Beispiel und Grenze |
|---|---|
| [MS](../tests/test_ms.py) | C₁₃H₁₈O₂, Natriumaddukt bei m/z 229,11990 ±0,00001. [Gegenprobe](../tests/test_crosscheck.py) mit 229,1215 muss bei ±10 ppm passen und bei ±3 ppm außerhalb liegen. |
| [TGA/DSC](../tests/test_thermal.py) | TGA-Rückstand 30 ±0,2 Prozentpunkte. DSC-Peak 150 ±0,3 °C und Enthalpie 6 J/g ±5 %. |
| [PXRD](../tests/test_xrd.py) | Netzebenenabstand bei 2θ = 28,443° mit Cu Kα auf 3,1355 ±0,001 Å. |
| [PL](../tests/test_pl.py) | Halbwertsbreite 60 ±0,5 nm und Stokes-Verschiebung 6349 ±1 cm⁻¹. |
| [CV](../tests/test_cv.py) | Halbstufenpotential 0,450 ±0,005 V und Peakabstand 70 ±6 mV. |
| [EPR](../tests/test_epr.py) | Ableitung einer Lorentz-Linie, g = 2,0034 ±0,0002. |
| [Raman](../tests/test_raman.py) | Banden nach Basislinienkorrektur bei 1350, 1582 und 2690 cm⁻¹, jeweils ±3 cm⁻¹. |
| [CD](../tests/test_cd.py) | Extremstellen bei 260, 290 und 360 nm, jeweils ±1 nm. Die mittlere Bande muss negativ sein. |
| [DLS](../tests/test_dls.py) | Lognormalverteilung mit Median 100 nm. D10, D50 und D90 jeweils innerhalb 1 % relativ. |

## Externer SHELXL-Lauf

Der [Test mit vorbereiteten Dateien](../tests/test_compare.py) (`test_external_job_result_and_failed_run`) prüft nur die Auswertung des Arbeitsordners: eine vorhandene `struktur.res` gilt als auswertbar, eine `**`-Fehlerzeile in der LST-Datei, ein Abbruch oder eine fehlende RES-Datei als fehlgeschlagen. Ein echtes SHELXL wird dabei nicht gestartet. Die Prüfung mit einer installierten Version ist getrennt davon festzuhalten:

1. Eine INS-Datei ohne `+`-Verweise und die passende HKL-Datei bereitlegen. Die INS-Datei öffnen.
2. Im Reiter der Fourier-Karte „SHELX starten …“ wählen, die HKL-Datei und `shelxl.exe` auswählen.
3. Nach dem Ende „In den Verlauf übernehmen?“ bestätigen. Im Reiter „Verlauf aller Läufe“ steht der neue Lauf mit R1, wR2 und Programmversion aus der RES-Datei. Die Programmversion mit der Kopfzeile der LST-Datei vergleichen.
4. Den Lauf mit einer leeren HKL-Datei wiederholen. Der Lauf erscheint mit ✗, eine Statuszeile nennt die SHELXL-Fehlermeldung, und im Diagramm bleibt für ihn eine Lücke.
5. Sitzung speichern und neu öffnen. Der Status bleibt erhalten.

Festzuhalten sind SHELXL-Version, Betriebssystem, verwendete Dateien und ob die Schritte 3 bis 5 wie beschrieben abliefen. Ein solcher Lauf ist noch nicht dokumentiert, weil auf dem Entwicklungsrechner kein SHELXL installiert ist.

## Sitzungen früherer Versionen

Am 13. Dezember 2026 wurden mit dem ausgecheckten Tag v1.6.0 eine Sitzung und eine Projektkopie gespeichert: Ibuprofen ¹H und ¹³C, `aceton.jdx` und `benzol.res`. Beide wurden mit 2.0.0 geöffnet, aus dem Quellstand und mit dem installierten Programm. Beim Öffnen erschienen keine Hinweise. Die NMR-Einträge stimmen Feld für Feld überein. Im Reiter Kristallstruktur kommen nur die neuen Felder hinzu (Konturen, Isofläche, Notizen, bevorzugter Lauf und Status der Vergleichsläufe), jeweils mit Standardwerten. Nicht geprüft wurden Sitzungen vor 1.6.0 und Sitzungen mit Vergleichsläufen oder Reflexdateien aus 1.6.0.

## Ergebnis und Wiederholung

Im vollständigen Lauf bestanden 311 Tests, keiner wurde übersprungen. Sechs Warnungen betrafen ein veraltetes Qt-Testereignis und das Lesen des Pulsprogramms bei synthetischen Relaxationsdaten. Die [45 ausgewählten Prüfungen](../tests/validation.txt) bestanden auch mit den Python-Funktionen. Die acht BMRB-Fälle sind in diesen Zahlen enthalten.

Im ausgecheckten Tag v1.0.0 mit installierten Entwicklungsabhängigkeiten ausführen. Für die acht externen Fälle enthält `PEAKWERK_REFDATA` die Verzeichnisse aus `REF` mit jeweils einer Datei `acqus`. Standard ist `../peakwerk_refdata`. Die Rohdaten werden nicht mitgeliefert.

```powershell
$env:QT_QPA_PLATFORM = 'offscreen'
$env:PYTHONUTF8 = '1'
python -m pytest -ra
python -m pytest -s -ra (Get-Content tests/validation.txt)
```

Für den Vergleich mit den Python-Funktionen vor dem zweiten Aufruf `$env:PEAKWERK_PYTHON_ONLY = '1'` setzen. Die zwölf Testfälle mit numerischer Protokollausgabe lieferten in beiden Betriebsarten dieselben Werte bei der gezeigten Rundung.

## IR-Gruppenmodell aus wrdmra/ir (Messung vom 22.12.2026, ersetzt das eigene Modell)

Ausgeliefert wird jetzt das Modell aus `vendor/data/fg_model.json` (Stand c267124, 10343 Spektren, auf allen Daten
trainiert; das eigene `peakwerk/ir/data/fg_model.json` ist entfallen). Vergleich auf 54 ATR-Spektren, die in keinem der
beiden Trainings waren (56 aus einer Lieferung nach dem Training, 2 mit Struktur im Trainingsbestand entfernt, Prüfung
über den InChIKey-Konnektivitätsblock). 34 gemeinsame Gruppen, Schwelle 0,5, Mikromittel:

| Auswertung | alt P / R / F1 | neu P / R / F1 |
| --- | --- | --- |
| ohne Formel | 0,557 / 0,446 / 0,495 | 0,544 / 0,449 / 0,492 |
| mit Formel | 0,595 / 0,489 / 0,537 | 0,569 / 0,522 / 0,544 |
| Modell auf ATR-korrigierten Daten | 0,542 / 0,395 / 0,457 | 0,551 / 0,413 / 0,472 |
| ohne Formel, ohne die Sulfonylguanidin-Arbeit (n = 17) | 0,653 / 0,571 / 0,610 | 0,686 / 0,625 / 0,654 |

Insgesamt gleichauf (Unterschiede bei n = 54 nicht belastbar), ohne die 37 Spektren der Sulfonylguanidin-Arbeit neu etwas
besser; diese Stoffklasse erkennen beide fast nicht. Die Lieferung ist einseitig (viele Verbindungen aus wenigen
Arbeiten), für allgemeine Güte gelten die Testwerte im Modell (2335 zurückgehaltene Verbindungen, ohne Formel, je
Gruppe in der Kurzinfo der Tabelle; wrdmra/ir nennt Mittel-F1 0,75, für neue Laborspektren eher 0,6).
Schwächer als bisher ohne Formel: C-Cl (0 statt 4 von 14 erkannt; mit Formel kommt C-Cl aus der Formel).
Laufzeit je Spektrum 0,34–0,40 s (vorher 0,12–0,16 s), Modell 4,8 MB (vorher 1,7 + 1,4 MB), Laden erst bei der Analyse.

## Funktionelle Gruppen: IR-Modell und NMR-Bereiche (Messung vom 16.12.2026)

Alles auf Teststrukturen, die vom Training getrennt sind (Struktur-Hash des InChIKey-Konnektivitätsblocks, kein Stoff in beiden Teilen).
Skripte: `tools/ir_gruppen_vergleich.py`, `tools/ir_modell_export.py`, `tools/nmr_bereiche_ableiten.py`. Quellen und Lizenzen:
`peakwerk/ir/data/QUELLEN.md`, `peakwerk/nmr/data/QUELLEN.md`.

### IR (neues Gruppenmodell `peakwerk/ir/data/fg_model.json`)

Altes Modell: `vendor/data/fg_model.json` (nur NIST, 7209 Spektren). Neues Modell: gleiche Netzform und Merkmale, zusätzlich auf
Chemotion-ATR-Spektren und 13 weiteren Messungen trainiert (6021 Strukturen im Training). Gemessen mit dem Peakwerk-Kern (p ≥ 0,5):

| Prüfsatz | Modell | Makro-F1 | Mikro-F1 |
| --- | --- | ---: | ---: |
| 362 ATR-Strukturen (Chemotion), mit ATR-Korrektur | alt | 0,285 | 0,565 |
| 362 ATR-Strukturen, Rohspektrum | alt | 0,274 | 0,535 |
| 362 ATR-Strukturen, mit ATR-Korrektur | neu | 0,477 | 0,748 |
| 362 ATR-Strukturen, Rohspektrum | neu | **0,563** | **0,812** |
| 1359 Transmissions-/Gasstrukturen (NIST), gleiche Trainingsart ohne ATR-Daten (`modell-alt`) | alt | 0,713 | 0,856 |
| dieselben 1359 Strukturen | neu | 0,712 | 0,855 |

- ATR: Das neue Modell wurde auf Rohspektren trainiert. Darum nimmt Peakwerk die Gruppen bei gesetzter ATR-Korrektur aus dem
  unkorrigierten Spektrum (Peaks und Hinweise bleiben korrigiert). Mit Korrektur wäre es klar schlechter (0,477).
- Transmission: kein Gewinn, kein Verlust (0,713 gegen 0,712). Das ausgelieferte alte Modell war auf alle 7209 Spektren trainiert,
  daher gibt es dafür keinen sauberen Prüfsatz; als Vergleich dient dieselbe Trainingsart auf derselben Aufteilung.
- Weitere Modelle aus ir-daten-neu (`gruppen`, `beschaffung`, mit zusätzlichen Literaturspektren) waren nicht besser
  (ATR 0,548 und 0,540, Transmission 0,694 und 0,690) und wurden nicht übernommen.
- Bekannte Grenzen: C–Br und C–I bleiben bei F1 0; ein Gasspektrum (NIST-Aceton) bekommt Amid mit p = 0,64 (Test `test_ir_real`
  prüft deshalb mit Schwelle 0,7). Die im Modell gespeicherten Validierungsschwellen werden nicht genutzt (nur etwa +0,01 Makro-F1).

### NMR (`peakwerk/nmr/data/bereiche.json`, Ableitung aus nmrshiftdb2, nur gemessene Spektren)

Prüfsatz: 20 % der Strukturen. 1H: 15 360 Signale aus 2572 Strukturen; 13C: 50 147 Signale aus 4860 Strukturen.

A) Gruppenvorschlag je Signal ohne Struktur (Spalte „typische Gruppe“, `literature.assign`): Gruppen-Rangfolge nach Wahrscheinlichkeit je
Verschiebung statt nach Abstand zur Bereichsmitte. Die „richtige“ Gruppe wird mit denselben Gruppennamen aus der Struktur bestimmt.

| Kern | Treffer Top-1 alt | Top-1 neu | Top-3 alt | Top-3 neu |
| --- | ---: | ---: | ---: | ---: |
| 1H | 0,32 | **0,58** | 0,59 | **0,87** |
| 13C | 0,44 | **0,73** | 0,88 | **0,97** |

Hinweis: Die Wahrheit stammt aus einer eigenen Einteilung (SMARTS-ähnliche Regeln in `tools/nmr_bereiche_ableiten.py`) mit den Namen der
alten Tabelle; dadurch ist der Vergleich nicht unabhängig von dieser Einteilung. Die Bereiche je Gruppe (5–95 %) sind für 1H breiter
als die Tabelle (Mittel 3,0 gegen 1,3 ppm, wegen OH/NH) und werden nur für die Rangfolge genutzt, nicht als Bereich.

B) Erwarteter Bereich je Umgebung aus der Struktur (`chem._range_h/_range_c`), Schlüssel = Atom mit Nachbarn und Bindungsordnung
(`chem._skey`), nur bei mindestens 30 Belegen, sonst die alte Regel (Organometall-Nachbarn bleiben bei den Regeln):

| Kern | Messwerte im Bereich alt | neu (Mischung) | mittlere Breite alt | neu |
| --- | ---: | ---: | ---: | ---: |
| 1H (C–H, 16 269 Signale) | 0,785 | **0,882** | 1,72 ppm | 1,57 ppm |
| 13C (52 143 Signale) | 0,873 | **0,934** | 40,2 ppm | 26,5 ppm |

Die Tabelle deckt rund 95 % der Prüfsignale ab (164 Umgebungen für 1H, 494 für 13C). Perzentile: 1H 5–95 %, 13C 2,5–97,5 %.
Grenze: Die Umgebung kennt nur die direkten Nachbarn. Zum Beispiel liegt das benzylische CH2 von Ibuprofen (2,45 ppm) knapp unter
dem 5-%-Rand (2,52 ppm); beim Strukturabgleich kostet das nur einen kleinen Abstandszuschlag.

C) Verschiebung für die Simulation (`peakwerk/nmr/simulate.py`, Felder `median` und `median_fein` in `bereiche.json`): mittlerer Betrag
|δ berechnet − δ gemessen| auf denselben Prüfstrukturen (1H, C–H, 15 360 Signale aus 2572 Strukturen; Median je Umgebung nur aus den 80 %
Ableitungsstrukturen):

| Verfahren | mittlerer Fehler 1H |
| --- | ---: |
| Mitte des 5–95-%-Bereichs (vorher) | 0,444 ppm |
| Median der Umgebung (grober Schlüssel `chem._skey`) | 0,419 ppm |
| Median, feiner Schlüssel `chem._fkey` (Nachbar-Einflüsse; am Aromaten die Art der Substituenten), sonst grob, sonst Mitte | **0,315 ppm** |

Der feine Schlüssel gilt ab 5 Belegen (10: 0,342; 20: 0,356; 30: 0,361 ppm); er wird deshalb ab 5 genutzt, belegt auf Prüfstrukturen,
nicht auf den Ableitungsdaten. 13C (nur grober Schlüssel): 6,52 ppm (Mitte) gegen 5,94 ppm (Median). Benzol-Inkremente (Pretsch) trafen
die Aromaten-H schlechter als der feine Median (0,32 gegen 0,26 ppm, 3030 Signale) und wurden nicht übernommen. Ibuprofen: alle Signale
innerhalb 0,32 ppm der Messung. Grenzen: seltene Umgebungen (unter 5 Belegen) bleiben bei der Bereichsmitte; Lösungsmittel und
Konzentration sind nicht berücksichtigt; austauschbare H (OH, NH) nutzen weiter die Bereichsmitte.

## Austauschformate und Peakanpassung (18. Dezember 2026)

- **nmrML und mzML** (`peakwerk/exporters.py`): nur auf Wohlgeformtheit und Rundlauf der Daten geprüft. Weder gegen das
  offizielle Schema (XSD) noch mit einem fremden Programm geöffnet; die CV-Akzessionen sind nicht gegen die OBO-Datei
  verifiziert. Vor Weitergabe an Dritte mit einem Fremdleser prüfen.
- **JCAMP-DX-Export:** ohne Kompression; Rundlauf über die eigenen Leser. Export-Menü: nur Raman → JCAMP gegen den echten
  Schreiber getestet, IR, UV, XRD, MS und NMR-Wege ungeprüft.
- **Peakanpassung** (`peakwerk/peakfit.py`): synthetische Spektren mit festem Rauschen, Parameter innerhalb von 4σ, Fläche
  analytisch. Dialog nur gegen einen Stub getestet, nicht mit echten Messspektren; Laufzeit nicht gemessen.

## M2 PubChem-Stoffdaten (20. Dezember 2026)

- **Rechenteil** `peakwerk/mol/pubchem.py`, Test `tests/test_mol_pubchem.py` (ohne Netz, gekürzte echte PUG-View-Antworten für
  Coffein, Ethanol, Benzoesäure, Glycerin, Phenol unter `tests/data/mol/`). Getestet: °F, K, Bereiche (auch
  Dezimalkomma), „decomposes“, „sublimes“, vermindeter Druck (mmHg, kPa, Torr, „/12 mm Hg“, „@ 15 [mm Hg]“),
  fehlendes Heading (404), Zwischenspeicher frisch/offline/abgelaufen, Drossel.
- **Abnahme live** (`tools/m2_abnahme.py`, 30 Stoffe, Median bei Normaldruck): bei allen 30 gibt es Schmelz- und
  Siedepunkt, alle liegen innerhalb ±5 °C der Tabellenwerte (größte Abweichungen: Phenol Tm +0,9 °C, Anthracen
  Tm +0,9 °C, Chloroform Tb +0,7 °C).
- **Stichprobe gegen den PUG-View-Rohtext** (Phenol, Glycerin, Wasser, Benzoesäure, Aspirin): „109 °F“ → 42,78 °C,
  „554 °F (decomposes)“ → 290 °C ohne Median, „BP: 263 °C at 400 mm Hg …“ → als vermindert ausgeschlossen,
  „212 °F at 760 mmHg“ → 100 °C, „138-140“ ohne Einheit → 139 °C (Einheit aus dem Abschnitt angenommen). Dabei
  gefunden und behoben: Dezimalkomma „121,5 - 123,5 °C“ wurde als 5 gelesen.
- **Grenzen:** Mehrere Druckangaben in einem Text (z. B. „17,5 °C at 200 mm Hg; 2,5 °C at 100 mm Hg“) ergeben nur den
  ersten Wert, als vermindert gekennzeichnet. Dichte nur mit Einheit g/cm³-Schreibweisen, sonst Text. Zahlen ohne
  Einheit bei Temperaturen gelten als °C. Der Median mischt Quellen ohne Gewichtung. Die 30 Stoffe sind einfache,
  gut belegte Fälle; Stoffe mit wenigen oder widersprüchlichen Quellen sind nicht geprüft.

## M3 Vorhersage von Siede- und Schmelzpunkt (20. Dezember 2026)

Daten: 235 gängige Stoffe (`tools/m3_stoffe.txt`), Messwerte aus PubChem über `tools/fetch_props.py` (Median bei
Normaldruck, M2). Auswertung `tools/m3_validierung.py`. 226 Stoffe im Gültigkeitsbereich; außerhalb: Wasser, Ammoniak,
Schwefelkohlenstoff (keine Joback-Gruppe).

| Größe | n | MAE | Median \|Fehler\| | mittl. Fehler | \|Fehler\| < 25 K | > 100 K |
|---|---|---|---|---|---|---|
| Tb Joback | 226 | 17,7 K | 9,7 K | −0,9 K | 81 % | 8 |
| Tb Stein-Brown | 226 | 16,8 K | 10,3 K | −4,5 K | 81 % | 5 |
| Tm Joback | 230 | 29,8 K | 20,7 K | −5,8 K | 56 % | 13 |

- Übernommen: **Stein-Brown** für den Siedepunkt (kleinerer MAE, weniger grobe Fehler); der Vorsprung ist klein.
- Bänder des Aggregatzustands aus diesen Fehlern: ±2·17 K (Tb) und ±2·30 K (Tm) statt der Literaturwerte 13/23 K.
- **Aggregatzustand** (229 Stoffe mit eindeutigem Messzustand bei 25 °C): 122 richtig (53 %), 3 falsch (tert-Butanol,
  Eugenol, Dibutylphthalat), 104 „unsicher“. Von den Fällen mit fester Aussage sind 122 von 125 richtig (98 %).
  Das Roadmap-Ziel „90 % der eindeutigen Fälle“ ist damit nur erfüllt, wenn „eindeutig“ die Vorhersage meint; gemessen an
  allen Stoffen bleibt fast die Hälfte „unsicher“ – das ist die ehrliche Grenze der Gruppenbeiträge, vor allem beim
  Schmelzpunkt.
- Typische grobe Fehler der Methode: Amide und Lactone (Formamid, Acetamid, γ-Butyrolacton: Tb 100–145 K zu niedrig),
  Schmelzpunkt symmetrischer oder starrer Moleküle (Benzol, Cyclohexan, Anthracen, Campher: 90–140 K zu niedrig),
  lange Fettsäuren und Phthalate (Tb/Tm zu hoch).
- Ergänzt am 22. Dezember 2026: Bei vielen OH-/COOH-Gruppen läuft die Summe davon (Epicatechin: Tm 595 °C berechnet,
  etwa 240 °C real). Liegt der berechnete Schmelzpunkt über dem Siedepunkt, erscheint kein Wert, sondern der Grund. Auch
  ohne diesen Widerspruch sind Phenole mit mehreren OH-Gruppen und Steroide oft etwa 100 K zu hoch.
- Gefunden und behoben: aromatischer Ring-Sauerstoff (Furan, Furfural) hatte keine Gruppe; Druck in
  Exponentenschreibweise („2.00E+01 mm Hg“) wurde nicht als verminderter Druck erkannt.
- Datenqualität PubChem: einzelne Angaben ohne Druck verfälschen kleine Mediane (Laurinsäure: 91,4 °C neben 298,9 °C,
  Median 195 °C). Die Anzeige nennt deshalb Anzahl und Spannweite.

## M4 Spektren-Vorhersage (20. Dezember 2026)

- **¹H-Schalentabelle** (`tools/build_hose1h.py`, NMRShiftDB2, nur gemessene Spektren, 17 256 Moleküle, 274 kB).
  Holdout gegen die bisherige Bereichstabelle `bereiche.json` auf denselben Atomen:

  | Aufteilung | Moleküle | Atome | Schalentabelle | bereiche.json |
  |---|---|---|---|---|
  | zufällig 10 % (wie ¹³C) | 1 725 | 11 380 | MAE 0,241 ppm (Median 0,11) | 0,348 ppm (Median 0,18) |
  | Teststrukturen von bereiche.json (20 %) | 3 405 | 22 828 | 0,247 ppm | 0,346 ppm |

  Besser in jeder Atomart (sp³ 0,22/0,33, ArCH 0,26/0,37, sp²/andere 0,38/0,46) → `nmr/simulate.py` nimmt sie zuerst,
  ohne Treffer weiter `bereiche.json`. Lösungsmittel nicht getrennt: 80 % der Spektren ohne Angabe, CDCl₃ allein kaum
  besser (0,21 ppm).
- **Literaturvergleich** (CDCl₃, SDBS; vorhergesagt/Literatur): Ethylacetat ¹H und ¹³C alle innerhalb 0,1 bzw. 0,9 ppm;
  Acetophenon ¹H ortho 7,78/7,96, sonst ≤ 0,08 ppm, ¹³C para 130,4/133,0; Toluol ¹³C ortho 121,9/129,0 (nur 4 Belege in
  der ¹³C-Tabelle); Cyclohexanon H4 1,33/1,71 und C4 31,3/25,0. Die Ausreißer liegen an der Datenlage der ¹³C-Tabelle.
- **Überlagerung mit echter Messung** (`tests/data/ibuprofen_1h`): 8 Signale, alle mit Messpeak, größte Abweichung
  0,12 ppm. Die zwei ArCH-Klassen fallen bei 7,12 ppm zusammen (Messung 7,10/7,24), weil die Datenbank sie gleich führt.
- MS: Chlorbenzol M+2/M = 0,320 (Isotopenverhältnis ³⁷Cl/³⁵Cl ≈ 0,32). IR: Aceton C=O 1705–1725 cm⁻¹.
- Lizenz NMRShiftDB2: Daten unter „open content license“ (Projektseite); genauer Lizenzname nicht auffindbar, vor einem
  Release klären (`peakwerk/nmr/data/QUELLEN.md`).

## M5 Struktureditor (20. Dezember 2026)

10 Strukturen über die Editor-Bedienung gezeichnet (Ethanol, Benzol-Vorlage, Pyridin, Cyclohexanon, Essigsäure,
Acetat-Anion, Ammonium, Acetylen, Naphthalin aus zwei Benzol-Vorlagen, Chlorbenzol): SMILES jeweils gleich der
RDKit-Kanonisierung, keine Valenzfehler. Maus- und Tastenbedienung offscreen getestet. **Offen:** Molfile aus dem echten
ChemDraw am Nutzer-PC (Formatname der Zwischenablage), Bedienung im echten Fenster.

## M6 Bekannte Spektren (20. Dezember 2026)

Live-Abruf für 10 Stoffe (`tools/m6_abnahme.py`, NIST mit 1 s Abstand; Tb/Tm in K):

| Stoff | ¹H | ¹³C | NIST IR | NIST MS | Tb | Tm | MassBank |
|---|---|---|---|---|---|---|---|
| Aceton | ja | ja | ja | ja | 329,3 ± 0,3 | 178,7 ± 0,9 | 4 |
| Ethanol | ja | ja | ja | ja | 351,5 ± 0,2 | 159 ± 2 | 1 |
| Coffein | ja | ja | ja | ja | – (sublimiert) | 508,65 | 122 |
| Toluol | ja | ja | ja | ja | 383,8 ± 0,2 | 178,1 ± 0,6 | 5 |
| Benzoesäure | ja | ja | ja | ja | 522,69 | 395,2 ± 0,7 | 43 |
| Acetylsalicylsäure | ja | ja | nur Scan | ja | – | 405 ± 10 | 28 |
| Paracetamol | ja | ja | ja | ja | – | 441,1 | 102 |
| Cyclohexanon | ja | ja | ja | ja | 428 ± 2 | 243 ± 10 | 6 |
| Ethylacetat | ja | ja | ja | ja | 350,2 ± 0,2 | 190 ± 1 | 4 |
| Menthol | ja | ja | gesperrt | ja | 489,6 ± 0,1 | 314,575 | 4 |

Stichprobe gegen die NIST-Seite: Ethanol Tb/Tm, Toluol Tb (= Literatur 110,6 °C), Benzoesäure Tm gleich. Fehlende
Spektren (Aspirin nur gescanntes Bild, Menthol 404) und Offline ohne gespeicherten Stand geben eine Meldung im Klartext.
Testdaten: NIST-IR/MS-Dateien in `tests/data/mol` sind synthetisch (Urheberrecht), MassBank-Datensätze echt (Lizenz je
Datei). Aceton ¹H aus NMRShiftDB2: 2,15 ppm (Literatur 2,17).

## M7 Molekül als Mittelpunkt (20. Dezember 2026)

`tests/test_mol_probe.py`: Projekt mit Molekül und drei Messungen (NMR, IR, MS) exportiert, in einen anderen Ordner
kopiert, Original gelöscht, in neuem Fenster geladen: Molekül, NMR-SMILES, MS-Formel, Statuszeile, Probenbericht und
Publikationsexport zeigen dasselbe Molekül. Eingaben des Nutzers werden nicht überschrieben; alte Substanzdateien laden.
Offen: Prüfung auf einem echten zweiten PC.

## R4 Reaktionsverfolgung (22. Dezember 2026)

Simulation: 12 Punkte von 0 bis 40 Zeiteinheiten, [A]₀ = 0,5 mol/L, Rauschen 1 % von [A]₀, 2000 Seeds je Fall,
Überdeckung des 95-%-Intervalls:

| Ordnung (k) | Plateau fest: k / t½ | Plateau frei: k / t½ |
|---|---|---|
| 0. (0,01 mol/(L·t)) | 95,7 % / 95,5 % | nicht bestimmbar (Plateau nicht erreicht, wird gemeldet) |
| 1. (0,06 t⁻¹) | 95,2 % / 95,0 % | 94,5 % / 94,5 % |
| 2. (0,2 L/(mol·t)) | 95,3 % / 95,2 % | 94,8 % / 94,8 % |

AICc wählt bei Rauschen von 1 % von [A]₀ in 200 von 200 Seeds je Ordnung die richtige (hoher Umsatz).

Fremddaten: NIST StRD „BoxBOD“ (1. Ordnung, Bildung mit freiem Plateau) – k, Plateau, beide Standardfehler und RSS
stimmen mit den zertifizierten Werten überein. N2O5-Zerfall in flüssigem Brom (Atkins-Übungsdaten, aus dem
Gedächtnis zitiert, Quelle nicht nachgeschlagen): 1. Ordnung, k = 2,06·10⁻³ s⁻¹ (erwartet ≈ 2,1·10⁻³).

Messzeit: `DATE` in acqus ist das Ende der Messung (drei Bruker-Datensätze: „started at“ in `audita.txt` liegt
68–79 s davor, `DATE` = Schreibzeitpunkt der acqus).

**Ungeprüft:** echte NMR-Zeitreihe (lag nicht vor), Pseudo-2D-Kinetik an Gerätedaten.
## R5 HPLC/GC quantitativ (22. Dezember 2026)

`tests/test_chrom_quant.py`: Externe Kalibrierung gegen das Lehrbuchbeispiel Fluorescein (Miller & Miller, Statistics
and Chemometrics for Analytical Chemistry, 6. Aufl., Beispiele 5.1–5.6): b = 1,93, a = 1,52, s_y/x = 0,4329;
y0 = 2,9 / 13,5 / 23,0 → x0 = 0,72 / 6,21 / 11,13, s_x0 = 0,26 / 0,24 / 0,26, 95 % ±0,68 / 0,62 / 0,68 (Abweichung
≤ 0,006). Interner Standard: von Hand gerechnetes Beispiel (Rechnung im Test), 10,00 ± 9,46 mg/mL.
Offen: kein echter Kalibriersatz eines Geräts geprüft; Mehrkanal-CSV nur mit erzeugten Dateien. Unsicherheit der
Standards, der Verdünnung und der ISTD-Zugabe ist nicht enthalten.
## R3 Strukturprüfung (22. Dezember 2026)

Je Stoff die richtige Struktur und zwei Konstitutionsisomere durch `mol/check.py`; „vorn“ = echt besser als beide
(erst Zahl der Widersprüche, dann mittlere |Δδ|/Toleranz, fehlende Partner zählen 2; ¹H 0,3 ppm, ¹³C 5 ppm).

**Zirkelschluss:** Die Vorhersagetabellen stammen aus NMRShiftDB2, und **alle zehn Messstoffe stehen dort auch** (gleiche
Konnektivität). Unabhängig sind nur die Messwerte, nicht die Vorhersage; für unbekannte Stoffe sind die Zahlen deutlich
schlechter zu erwarten. Die Toleranzstufen wurden vor dieser Messung festgelegt und nicht daran angepasst.

**Eigene Messungen** (9 × BMRB-¹H in D₂O aus `aprogram_refdata/basis.json`, Ibuprofen ¹H/¹³C aus `tests/data`; H-Zahlen wie
im Programm ohne Kalibrierung nicht bewertet): p-Kresol, Leucin, Phenylalanin, Valin, Alanin, Milchsäure,
Propionsäure, 4-Hydroxybenzoesäure, Acetophenon, Ibuprofen.

- Widersprüche, dann Abweichung: **richtige Struktur vorn in 9 von 10.** Fehlfall Phenylalanin (1 Widerspruch, das
  Isomer 3-Amino-2-phenylpropansäure 0).
- Nur Abweichung: 10 von 10. Nur ¹H (außer Ibuprofen) trennt schwach: bei Valin, Leucin, 4-HBA und Ibuprofen hat auch
  ein Isomer keinen Widerspruch.

**NMRShiftDB2-Werte (reiner Zirkelschluss, nur Plausibilität):** 9 von 10 (Fehlfall Coffein: 4 Widersprüche wie das
Isomer Isocaffein); nur Abweichung 8 von 10 (Aspirin, Coffein). Die richtige Struktur hat bei Coffein, Menthol und
Benzylalkohol 3–5 Widersprüche: ein Widerspruch allein widerlegt eine Struktur nicht.

## R9 PXRD: Phasen und Zelle (22. Dezember 2026)

- **Pawley, simuliert** (`tests/test_xrd_pawley.py`: Kα-Dublett, Untergrund, Poisson-Rauschen, Nullpunkt 0,03°,
  je drei Seeds): kubisch, hexagonal, monoklin – alle Gitterparameter innerhalb von 3 σ, GoF 1 ± 0,15;
  orthorhombisch 4000 Punkte unter 20 s. Die Simulation nutzt dasselbe Profilmodell wie die Anpassung.
- **Phasensuche, simuliert** (`tests/test_xrd_phases.py`, 11 CIFs): Zweiphasengemisch und Dreiphasengemisch richtig;
  zusätzlich einmalig 60 zufällige Zweiphasengemische (25 : 10, Nullpunkt ±0,1°) ohne Fehlzuordnung. Die Intensitäten
  stammen aus derselben CIF-Simulation wie die Sammlung: keine Textur, keine Intensitätsfehler.
- **Echte Messung** (XRD-918 aus nomad-measurements): Quarz als erste Phase, Fremdreflexe 27,45°/27,91° bleiben
  unerklärt; Pawley a = 4,9126(6) Å, c = 5,405(1) Å (Literatur 4,913/5,405 Å).
- **Nicht geprüft:** zertifizierter Standard (Si SRM 640, LaB₆ SRM 660) – keine frei lizenzierte Messdatei vorhanden;
  die Roadmap-Abnahme dafür ist damit offen. Ebenso offen: ein echtes Gemisch bekannter Zusammensetzung.

## R8 Titration und Bindungskonstanten (22. Dezember 2026)

Simulation NMR 1:1: 15 Punkte, [H]0 fest, zwei Signale (Δδ 0,5 und −0,2 ppm), Rauschen 0,002 ppm, 400 Läufe je Fall
(Seed 1), Überdeckung des 95-%-Profilintervalls und Verzerrung von K (Median):

| K / M⁻¹ | [H]0 / M | [G]0 max / M | Überdeckung | Verzerrung |
|---|---|---|---|---|
| 10 | 2·10⁻² | 0,4 | 96,0 % | +0,10 % |
| 10² | 5·10⁻³ | 5·10⁻² | 94,8 % | +0,07 % |
| 10³ | 10⁻³ | 10⁻² | 93,8 % | −0,08 % |
| 10⁴ | 2·10⁻⁴ | 1,5·10⁻³ | 97,0 % | 0,00 % |
| 10⁵ | 2·10⁻⁵ | 1,5·10⁻⁴ | 96,0 % | 0,00 % |
| 10⁶ | 2·10⁻⁶ | 1,5·10⁻⁵ | 95,0 % | +0,14 % |

Die Streuung von log K liegt je Fall bei 0,008–0,009. Die Konzentrationen gelten als fehlerfrei; Einwaage- und
Pipettierfehler sind nicht im Intervall enthalten. Die Fälle bei 10⁵ und 10⁶ M⁻¹ sind rechnerisch geprüft, die
Konzentrationen aber für NMR unrealistisch klein (dort UV/Vis oder Fluoreszenz).

Grenzfälle (Tests): K = 10⁸ M⁻¹ bei [H]0 = 10 mM liefert nur eine Untergrenze mit Warnung; sehr schwache Bindung
und 1:2-Daten erzeugen die Hinweise. UV/Vis mit Verdünnung und Gastabsorption: rauschfreie Daten werden exakt
zurückgewonnen.

**Ungeprüft:** kein publizierter Datensatz (eine Websuche ergab keine vollständige Rohdatentabelle); keine echte
Titration mit Gerätedaten.
## R7 Ansatzrechner (22. Dezember 2026)

Fünf Ansätze (und ein sechster als Fehlerfall) aus Open-Access-Artikeln des Beilstein J. Org. Chem. (CC BY 4.0),
Volltext über Europe PMC; nur Mengen übernommen. Organic Syntheses wurde nicht verwendet (Browserprüfung gegen
automatische Abrufe). Vorgabe im Rechner: Masse der Bezugskomponente und die Äquivalente; Molmassen aus der
Summenformel. Dichten, die der Artikel nicht nennt, sind Literaturwerte. Abweichung = (Ist − Soll) / Soll.

| Ansatz (Quelle) | Größe | Artikel | Rechner | Abw. | Ursache |
|---|---|---|---|---|---|
| Suzuki, Verb. 9b (10.3762/bjoc.20.46) | n Bromid / mmol | 56.88 | 57.80 | +1.6 % | Artikel rechnet mit M ≈ 175.8 statt 173.01 (C5H5BrN2) |
| | m Boronsäure / g | 9.52 | 9.38 | −1.5 % | im Artikel passen 9.52 g nicht zu 65.98 mmol (139.92 g/mol: 9.23 g) |
| | m Na2CO3 / g | 12.06 | 12.25 | +1.6 % | Folge des Bromid-n |
| | m Pd(dppf)Cl2 / g | 1.67 | 1.69 | +1.3 % | Folge des Bromid-n |
| | Ausbeute / % | 93 | 91.7 | −1.3 % | Folge des Bromid-n |
| Bromierung, Verb. 10b (ebd.) | n Edukt / mmol | 52.49 | 53.03 | +1.0 % | 9.98 g / 188.20 g/mol; Artikel weicht ab |
| | m NBS / g | 20.56 | 20.76 | +1.0 % | Folge |
| | Ausbeute / % | 97 | 96.0 | −1.0 % | Folge |
| Veresterung mit SOCl2 (10.3762/bjoc.21.135) | n Säure / mmol | 29.0 | 29.11 | +0.4 % | Rundung |
| | V SOCl2 / mL (ρ 1.638, Lit.) | 10.5 | 10.57 | +0.7 % | Rundung |
| | Ausbeute / % | 94 | 92.6 | −1.5 % | Masse nur auf 2 Stellen (5.1 g) und n-Rundung |
| Verseifung mit LiOH·H2O (ebd.) | n Ester / mmol | 17.2 | 17.28 | +0.5 % | Rundung |
| | m LiOH·H2O / g | 2.1 | 2.18 | +3.6 % | Masse im Artikel abgeschnitten (51.8 mmol = 2.17 g) |
| | Ausbeute / % | 80 | 77.8 | −2.8 % | 3.7 g nur auf 2 Stellen; nicht vollständig erklärt |
| Swern-Oxidation, Verb. 16 (10.3762/bjoc.18.143) | V (COCl)2 / mL (ρ 1.455, Lit.) | 0.49 | 0.501 | +2.3 % | Rundung, Dichte |
| | V DMSO / mL (ρ 1.100, Lit.) | 0.82 | 0.816 | −0.4 % | Rundung |
| | V NEt3 / mL (ρ 0.726, Lit.) | 2.7 | 2.67 | −1.1 % | Rundung |
| | n Reagenzien / mmol | 5.75 / 11.49 / 19.15 | 5.747 / 11.493 / 19.156 | ≤ 0.1 % | – |
| | Ausbeute / % | 99 | 98.5 | −0.5 % | Rundung |
| Fehlerfall: Isatin + Ethylendiamin, Verb. 25 (10.3762/bjoc.22.63) | n Isatin / mmol | 19.85 | 20.25 | +2.0 % | Artikel weicht ab (2.98 g / 147.13 g/mol) |
| | V Diamin / mL (ρ 0.899, Lit.) | 2.25 | 2.71 | +20 % | 2.25 mL sind nicht 39.7 mmol |
| | Ausbeute / % (ν = 2 : 1) | 67 | 32.7 | | 1.06 g sind 3.31 mmol, nicht die genannten 6.62 mmol |

Wo der Artikel in sich stimmig ist (Swern, Veresterung), trifft der Rechner die Stoffmengen innerhalb von 0.5 % und
die Volumina innerhalb der Rundung. Die größeren Abweichungen sind Widersprüche in den Quellen selbst.

## R6 MS/MS auswerten (22. Dezember 2026)

10 MassBank-Spektren (Eawag, LC-ESI-Orbitrap, [M+H]+, HCD 45; CC BY; Stravs, Schymanski, Singer u. a.), abgelegt
gekürzt in `tests/data/ms/massbank/` (Accession im Dateinamen). Peaks ohne Vorläufer, 5 ppm / mindestens 1 mDa.
**Teilformeln:** bei allen 10 hat jeder Peak mindestens eine Teilformel (100 %; das gilt auch für jedes Isomer und
unterscheidet Strukturen nicht). **Teilstrukturen** (Anteil erklärter Intensität; richtige Struktur / Isomer 1 /
Isomer 2 gleicher Formel):

| Substanz | richtig | Isomer 1 | Isomer 2 |
|---|---|---|---|
| Atrazin | 0,87 | 0,80 (N-Butyl-N'-methyl) | 0,03 (N,N-Diethyl-N'-methyl) |
| Benzotriazol | 0,56 | 0,00 (2-Amino-4-cyanpyridin) | 0,00 (Imidazo[4,5-b]pyridin) |
| Coffein | 0,99 | 0,95 (1-Ethyl-3-methylxanthin) | 0,95 (Acetamido-pyrazincarbonsäureamid) |
| Carbamazepin | 1,00 | 1,00 (Phenyl-benzodiazepinon) | 0,01 (Methyl-phenyl-chinoxalinon) |
| DEET | 1,00 | 0,11 (N-Pentylbenzamid) | 0,04 (4-tert-Butylacetanilid) |
| Lidocain | 1,00 | 1,00 (Diethylaminoethyl-toluamid) | 1,00 (Isopropylamino-acetanilid) |
| Metformin | 1,00 | 1,00 (Ethylbiguanid) | 0,23 (1,5-Dimethylbiguanid) |
| Nicotin | 0,75 | 0,75 (Anabasin) | 0,64 (Phenylpiperazin) |
| Paracetamol | 0,99 | 0,05 (4-Aminobenzoesäuremethylester) | 0,98 (2-Methoxybenzamid) |
| Sulfamethoxazol | 0,56 | 0,56 (3-Methylisoxazol-5-yl) | 0,56 (meta-Amino-oxazol) |

Lesart: Deutlich vor beiden Isomeren (Abstand ≥ 0,4) liegt die richtige Struktur nur bei Benzotriazol und DEET, knapp
vor beiden bei Atrazin und Coffein; bei den übrigen 6 ist mindestens ein Isomer gleichauf oder fast gleichauf. Sie
liegt nie unter einem Isomer. Das Maß taugt eher zum Ausschließen als zum Identifizieren.

Fehlfälle: Nicotin, Basispeak m/z 130,065 (C9H8N+) bleibt ohne Teilstruktur (braucht −3 H; mit ± 3 H 0,99, dann aber
auch die Isomere 0,99/0,90). Sulfamethoxazol, m/z 108,044 (C6H6NO+) und 147/160: Umlagerungen, die kein Bindungsbruch
abbildet. Benzotriazol: nur 3 Peaks.

**Kosinus:** dieselbe Verbindung bei anderer Auflösung (R 7500 gegen 15000, 9 Paare) 0,997–1,000; verschiedene der 10
Verbindungen höchstens 0,10. Ein Vergleich über verschiedene Geräte oder Kollisionsenergien ist nicht geprüft.
## R2 Abnahme mit echten Gerätedateien (22. Dezember 2026)

Echte Dateien aus eigener Messung, nur gelesen; keine davon liegt im Repository. Die Tests in
`tests/test_geraeteformate.py` nutzen selbst erzeugte Dateien im gleichen Format mit erfundenen Zahlen.

| Methode | Geräteformat | Sollwert | Abweichung |
|---|---|---|---|
| NMR ¹H/¹³C/⁷⁷Se, Peaklagen (1r) | Bruker pdata + peaklist.xml | TopSpin-Peaks über 5 % (616) | 575 gefunden (93 %), Median 0,08 Hz, größte 1,25 Hz |
| NMR Integrale (13 Experimente) | pdata/intrng + integrals.txt | TopSpin-Integrale | höchstens 2,1 % (Integrale über 5 % des größten) |
| NMR Integralbereiche | pdata/intrng | alle Dateien mit Bereichen (36) | alle gelesen |
| NMR aus FID, ¹H (24) | Bruker fid, TopSpin-Phase | 1r aus TopSpin | Korrelation 0,996–0,999 (vorher mit eigener Autophase: dispersive Flanken) |
| NMR aus FID, ¹³C zgpg30 (20) | wie oben | 1r | Korrelation 0,75–0,91 (nur Rauschen/LB); 422 von 422 Signalen mit gleichem Vorzeichen, Höhenverhältnis 0,99–1,00 |
| NMR aus FID, ¹³C jmod (3) | wie oben | 1r | Korrelation 0,72–0,81 (Rauschen); 53 von 53 Vorzeichen gleich, Höhenverhältnis 1,00 (vorher bis 0,30, Vorzeichen falsch) |
| NMR aus FID, ⁷⁷Se (6) | wie oben | 1r | Korrelation 0,94–0,99 |
| NMR Referenzieren auf Lösungsmittel | Bruker 1r | TopSpin-Achse (SR) | ¹H Median 0,0002 ppm; ein Experiment 0,10 ppm (TopSpin-Achse weicht dort vom Restsignal ab); ¹³C größte 0,14 ppm |
| NMR 2D HMBC (1) | pdata 2rr | – | lädt mit Kreuzpeaks und Projektionen; Kreuzpeaks ungeprüft (keine TopSpin-Liste) |
| DLS (2) | Zetasizer-Tabellenexport, vier Spaltenblöcke | Inhalt der Datei | alle Klassen gelesen; keine Herstellerkennzahlen zum Vergleich (keine Intensitätsverteilung, kein Z-Average) |
| UV/Vis (2) | Cary-WinUV-CSV, mehrere Spektren | Spalten der Datei | alle Spektren mit Namen gelesen; Werte gegen Cary-Software ungeprüft |
| IR (2) | CSV `;`, Dezimalkomma, ohne Kopf, %T | Tabellenwerte L-Cystein (2550, 1520, 1580, 1400 cm⁻¹) | höchstens 11 cm⁻¹; das IR-Gruppenmodell nennt Thiol dabei nicht unter den ersten acht Gruppen |
| Einkristall | SHELX .res und CIF derselben Struktur | gleiche Werte in beiden | Zelle, Z, R1 gleich, 263 Atome; Besetzung ≤ 0,004, Uiso ≤ 0,043 Å² (H, U gerundet); kein Vergleich mit dem checkCIF-Bericht |
| DOSY | – | – | damals keine echten Daten; siehe Y1 |
| HPLC | – | – | keine echten Daten vorhanden, ungeprüft |
| PXRD | – | – | damals keine echten Daten; siehe Y1 |
| Kinetik-Reihen | – | – | damals keine echten Daten; siehe Y1, gegen veröffentlichtes k weiter ungeprüft |

Durchlauf durch das Hauptfenster (offscreen): alle Dateien öffnen, auswerten, Sitzung speichern und laden, PDF-Berichte.
Keine Ausnahme, keine blockierende Meldung, kein Schritt über 3 s (NMR 54 Experimente zusammen 39 s, übrige 9 s).
Nicht geprüft: Varian/Agilent, Molfile aus ChemDraw, Projektkopie auf zweitem PC.

## Automatische Phase (V6)

65 echte Bruker-1D-Spektren (1H, 13C, 77Se, davon 3 jmod). Gütemaß: Anteil der negativen Fläche oberhalb 3× Rauschen
(schlechterer Wert nach Basislinie Grad 1 bzw. 3). Neue Phase nur, wenn er sich mindestens halbiert und um mehr als
0,002 sinkt.

| | vorher (ACME übernimmt immer) | nachher |
|---|---|---|
| schlechter als TopSpin-Phase (62 ohne jmod) | u. a. 1H bis 0,048 statt 0,001, 13C bis 0,009 statt 0,001 | 0 |
| geändert gegenüber TopSpin | alle ohne jmod | 4 (negativer Anteil 0,006→0,000; 0,08→0,02; 0,14→0,02; 0,23→0,002) |
| um 30°, 60°/40°, −90°/−60° verdreht (62) | wie ohne Verdrehung | alle neu gephast, gleich wie ACME |
| um dieselben Winkel verdreht, jmod aus pdata (3) | auf TopSpin zurück | auf TopSpin zurück |

Laufzeit je Spektrum im Mittel 0,5 s, höchstens 2,4 s (Rechner nebenbei belastet). Grenze: beurteilt wird nur die
negative Fläche, nicht die Linienform; kleine Phasenfehler unter der Schwelle bleiben stehen.
## V4 Tabellen öffnen (22. Dezember 2026)

- Zehn künstlich verdrehte Tabellen (Semikolon/Dezimalkomma, Tab, Textkopf, Einheitenzeile, x nicht in Spalte 1, leere
  Spalten, absteigendes x, Fußtext, UTF-16, cp1252) werden mit der Vorbelegung richtig gelesen (Abweichung ≤ 1e-5).
- Sechs echte Gerätedateien (DLS-TXT, IR-CSV, UV/Vis-CSV) öffnen beim Ablegen ohne Rückfrage.
- IR/Raman-Vorschlag und Methodenerkennung sind Faustregeln aus dem Zahlenbereich, nur an synthetischen Daten geprüft.
- `.xlsx` (nur erstes Blatt) nur an einer selbst erzeugten Mappe geprüft, nicht an einer echten Excel-Datei.
## V1 ¹H-Vorhersage (22. Dezember 2026)

Schale 0 (nur das Atom) wird nicht mehr verwendet; Vorwert ist eine Inkrementregel (`nmr/increments.py`), die Schalen
1–4 werden dagegen abgewogen. Die Tabelle behält Einzelwerte, `n` zählt Moleküle (81 496 Schlüssel, 0,65 MB).

**Kreuzvalidierung** an ganzen Molekülen (NMRShiftDB2, 17 256 Moleküle, 5 Teile nach InChIKey, 114 285 C mit H;
Referenz je C: Median aller gemessenen Werte, Lösungsmittel gemischt). Schale = größte, die das alte Verfahren traf:

| Schale (alt) | n | MAE vorher → nachher (ppm) | Median | Anteil > 0,5 ppm |
|---|---|---|---|---|
| 0 | 586 | 1,359 → 0,879 | 1,25 → 0,68 | 78,3 → 57,0 % |
| 1 | 5 820 | 0,643 → 0,549 | 0,48 → 0,38 | 48,5 → 40,6 % |
| 2 | 21 446 | 0,384 → 0,345 | 0,25 → 0,21 | 25,4 → 22,4 % |
| 3 | 26 744 | 0,264 → 0,239 | 0,15 → 0,13 | 14,0 → 12,2 % |
| 4 | 59 689 | 0,140 → 0,139 | 0,06 → 0,07 | 5,5 → 5,3 % |
| alle | 114 285 | **0,246 → 0,226** | 0,111 → 0,106 | **13,8 → 12,2 %** |

Gewählt wurde aus verglichenen Varianten (Gewicht n/(n+k), streuungsabhängig, Mindestzahl 1 oder 2, Begrenzung von
Einzelwerten). Die Inkrementregeln allein sind schlechter als der Gruppenmedian aus `bereiche.json` (MAE 0,46 gegen
0,28 ppm); als Vorwert der Abwägung macht die Wahl keinen messbaren Unterschied. Die angegebene Streuung ist mindestens
der 68-%-Fehler je Schale (1: 0,8; 2: 0,45; 3: 0,27; 4: 0,15; ohne Tabelle 0,5 ppm).

**Publizierte Lagen in CDCl3** (`tests/test_h_predict.py`, Fulmer 2010 und übliche Literaturwerte): 69 Lagen, MAE
0,09 ppm, größter Fehler 0,43 ppm. Nicht unabhängig: die meisten dieser Stoffe stehen auch in NMRShiftDB2.
**Grenze:** Chloroform 7,82 statt 7,26 ppm (keine Messung in der Tabelle, Shoolery bei drei Halogenen nicht additiv).

**Strukturprüfung wie R3** (10 Stoffe, gemessene ¹H/¹³C, je 4 neu gewählte Isomere, vorher und nachher gleich):
richtige Struktur vor zwei Isomeren 9/10 → 9/10 (nur Abweichung 10/10 → 10/10), Paare 39/40 → 39/40, Widersprüche der
richtigen Strukturen unverändert.

## V3 Proben vergleichen (22. Dezember 2026)

- DLS-, UV/Vis- und PL-Werte im Vergleich gleich denen der Einzelauswertung, IR-Bandenlagen gleich `ir.analyze` (`tests/test_vergleich.py`, künstliche Dateien).
- Lokal mit echten Gerätedateien geprüft (nicht im Repo): 2 DLS (Modus 7,5 / 8,7 nm, D50 8,2 / 8,5 nm wie im Reiter), 2 IR, 9 Cary-Spektren (λmax wie im Reiter; ohne Maximum „–“).

## Monokline Pulverindizierung (V7)

Linienlagen (je 20, Cu Kα) simuliert aus publizierten Zellen: ZrO2 (COD 2108450), Paracetamol (COD 2104364), Aspirin
(COD 1515581), Saccharose (tests/data/cif/sucrose.cif), CuO (COD 7212242), Diopsid (COD 1000007), Gips (COD 2300258),
Schwefel (COD 9009891); Messfehler 0,01–0,02° 2θ, je Zelle und Fall 4 Zufallsreihen. Kriterium: Volumen ±1 % und
b ±0,6 % unter den ersten drei Vorschlägen (Standardeinstellungen, alle Systeme).

| Fremdlinien | Platz 1 | unter den ersten 3 |
|---|---|---|
| 0 | 32/32 | 32/32 |
| 1 | 32/32 | 32/32 |
| 2 | 32/32 | 32/32 |

Laufzeit je Suche (alle Systeme, im Hintergrundthread) im Mittel 3,4 s, höchstens 4,2 s (Rechner nebenbei belastet). Grenzen: an echten
monoklinen Messungen ungeprüft; keine triklinen Zellen.

Gegenprobe mit 16 Zufallszellen (P und C, Achsen 5–14 Å, β 92–115°, c-Gleitspiegel, Linien unter 0,08° zusammengefasst):
richtige Zelle auf Platz 1 bei vollständiger Liste 16/16, 20 % der Linien zufällig weggelassen 16/16, 40 % weggelassen
15/16, 20 % weggelassen und Nullpunkt um 0,03° verschoben 15/16. Dort stand einmal eine falsche Zelle mit M20 ≥ 20 vorn.

## Berichte bei englischer Oberfläche (V7)

Alle Berichtsarten der Tests (PDF, HTML, CSV) bei englischer Oberfläche erzeugt und nach deutschen Wörtern und
Umlauten durchsucht: vorher 729 Zeilen mit Treffern (132 verschiedene), nachher 22 (11 verschiedene). Verblieben: Eingaben der Testdaten
(Probennamen, Pfade, Berichtskopf), einzelne Zeilen aus dem Hauptfenster (Vergleichsdaten), freie
IR-Hinweise und Bandentexte aus `ir/vendor`. Zahlen stehen in beiden Sprachen mit Dezimalpunkt wie bisher.
## V5 Nanopartikel-Blatt (22. Dezember 2026)

Werte gleich denen der Reiter DLS, UV/Vis, Fluoreszenz und IR (`tests/test_blatt.py`, künstliche Dateien).

**Eichkurven** (Durchmesser d in nm, λ erstes Exzitonenmaximum in nm). CdSe, CdS, CdTe: Polynome aus Yu, Qu, Guo, Peng,
Chem. Mater. 2003, 15, 2854 (Original gelesen). PbS: E = 0,41 + 1/(0,0252 d² + 0,283 d), Moreels et al., ACS Nano 2009,
3, 3023 (nicht im Original gelesen, aus zwei Sekundärquellen). Gegengelesen: CdSe arXiv:1905.13385; CdS PMC10631473;
CdTe PMC3674940 und J. Chil. Chem. Soc. 2009, 54, 274; PbS PMC6641286. Gültigkeitsbereiche (CdSe 0,74–8,6, CdS 1,31–5,60,
CdTe 3,43–9,13, PbS 3,9–13,3 nm) aus der Übersichtsarbeit J. Phys. Chem. C 2022, DOI 10.1021/acs.jpcc.2c04734
(OSTI 1909227), deren eigene Anpassungen Eg(d) die Polynome auf höchstens 0,07 eV wiedergeben.

| Material | Publiziertes Paar | Peakwerk | Quelle des Paars |
|---|---|---|---|
| CdSe | 526 nm → 2,64 nm | 2,64 | Edinburgh Instruments, Application Note |
| CdSe | 579 nm → 3,8 nm | 3,79 | arXiv:1610.03026 |
| CdS | 410 nm → 3,73 nm | 3,72 | PMC10631473 |
| PbS | 1,07 eV → 3,96 nm | 3,96 | PMC6641286 |
| CdTe | 540 nm → 3,2 nm (gerundet) | 3,12 (unter dem Bereich, kein Wert) | SCIRP, DOI-Seite 1-1820070 |

**Grenzen:** Die Kurven haben keine angegebene Unsicherheit; verschiedene Arbeiten weichen bei CdS bis etwa 46 % ab.
Für CdTe kein exaktes publiziertes Paar im Bereich. Für Ag2S keine belegte Eichkurve gefunden, kein Eintrag.
Lokal mit echten DLS-, UV/Vis- und IR-Dateien angesehen (nicht im Repo).

## Achsenumrechnungen (V8b)

Geprüft in `tests/test_achsen.py`; die Umrechnungen ändern nur die Darstellung.

| Größe | Prüfwert |
|---|---|
| PXRD, Cu Kα1 (1,540598 Å) | Si (111): 2θ 28,44° = d 3,136 Å (a/√3 mit a = 5,4310 Å) = Q 2,004 Å⁻¹ |
| EPR | g = 71,4477·ν[GHz]/B[mT] (h/μB, CODATA): 9,4 GHz, 335,39 mT → 2,0025 |
| CV | 1 µA auf 0,5 cm² = 0,002 mA cm⁻² |
| DSC/TGA | 10 mW bei 5 mg = 2 W/g; 50 % von 8 mg = 4 mg |

## V8a Achsenwahl und DLS-Verteilungskurve (22. Dezember 2026)

- Umrechnungen (`tests/test_achsen.py`): 500 nm = 2,4797 eV = 20000 cm⁻¹ (hc = 1239,84198 eV·nm, CODATA 2018);
  A = 1 → 10 %T; 2000 cm⁻¹ = 5 µm; Raman 1000 cm⁻¹ bei 532 nm → 561,89 nm; θ = 32 980·ΔA, [θ] = 3298,2·Δε;
  Jacobi-Faktor erhält die Fläche der Emission (relativ 1e-5).
- DLS an einer echten Zetasizer-Anzahlverteilung (lokal; die acht besetzten Klassen auch als Testdaten): Mittelwert
  8,73 nm; Gauß Höhe 30,2 %, Lage 8,67 nm, σ 1,61 nm, R² 0,981; Lognormal Höhe 30,0 %, Median 8,44 nm,
  σ(ln d) 0,196, R² 0,997. Kleinste Quadrate ungewichtet über alle 70 Klassen.
- Grenzen: Die Kurve beschreibt die Klassenanteile des Geräts, sie ist keine eigene Inversion; ihre Parameter haben
  keine angegebene Unsicherheit.

## V9 Achsen aus der Kopfzeile (22. Dezember 2026)

Vergleich gegen main (d181492): alle Leser auf `tests/data` und die privaten Nutzerdateien, 164 Dateien, 517
erfolgreiche Lesungen; identische Arrays bis auf zwei private UV-Tabellen (Kopf „Wavelength (nm)“), die der
Raman-Leser jetzt ohne Laserwellenlänge ablehnt, statt nm als cm⁻¹ zu lesen. Künstliche Dateien in anderer Einheit
(eV, cm⁻¹, %T, K, mW, µs/ms, d, Q) liefern dieselben Werte wie in der Grundeinheit (`tests/test_kopfzeile.py`).
Kopfformen echter Geräte je Methode sind damit nicht belegt.

## W1 Abbildungen (22. Dezember 2026)

An den geschriebenen Dateien nachgemessen (`tests/test_abbildung.py`, offscreen mit Windows-Schriften):

- Breiten 85/170/160/123,4 mm bei 7/8/9,5 pt: SVG-Breite und PDF-MediaBox innerhalb 0,5 mm (Qt rundet das PDF-Blatt auf ganze pt, höchstens 0,18 mm), Schrift in SVG und PDF innerhalb 0,2 pt.
- PNG: Pixelzahl aus mm und dpi, dpi in den Metadaten.
- Kurvenpunkte aus dem SVG zurückgerechnet: Abweichung von den Messwerten unter 1 % der y-Spanne.
- 14 Methodenreiter und 2D-NMR bei 85 × 60 mm: keine Achsentitel, Achsenzahlen oder Peakmarken außerhalb des Bildes. Überlappende Marken werden beim Export ausgeblendet (stärkster Peak bleibt), Linienbeschriftungen versetzt.
- SVG mit Edge (headless) angesehen: Ausschnitte, Schrift und Balken wie im PNG.
- Nicht geprüft: Anzeige der SVG/PDF in Word, Illustrator und Inkscape.


## Wiederholmessungen (W2)

Nur synthetische Daten und Handrechnung (`tests/test_wiederholung.py`), keine echten Wiederholmessungen: 10, 12, 17 ergibt
13 ± 4 (s = √13, n = 3); Grubbs-Grenzen (zweiseitig 5 %) für n = 4, 5, 10 gleich 1,481, 1,715, 2,290 (ISO 5725-2, Werte
aus dem Gedächtnis, nicht an der Norm nachgeschlagen); Mittelkurve bei Schrittweiten 1 und 2,5 auf dem gröberen Raster.
Δ zweier Gruppen wird mit √(s₁² + s₂²) angegeben (Streuung, nicht Standardunsicherheit der Mittelwerte). Vergleich und
Messreihe liefern bei UV/Vis für λmax der stärksten Bande dieselben Zahlen; IR-Banden in der Messreihe sind auf die
acht stärksten je Spektrum beschränkt.
## W3 IR-Beschriftung und Ligandenaustausch (22. Dezember 2026)

- Abnahme mit künstlichen Spektren nach publizierten Bandenlagen (`tests/test_ir_ligand.py`): Dihydroliponsäure frei (S–H um 2560,
  C=O 1707 cm⁻¹) gegen an CdSe/CdS gebunden (1547/1408 cm⁻¹, PMC13659299); ionisches Salz Natriumacetat 1578/1414 cm⁻¹, Δν 164 cm⁻¹
  (Deacon und Phillips, Coord. Chem. Rev. 1980, 33, 227; Werte aus Sekundärangaben, Original nicht eingesehen).
- Gegenbeispiele ohne Aussage: gleiche Spektren, reines Rauschen, fehlender Messbereich, S–H unter 5 σ, Partikelspektrum zu verrauscht.
- Grenzen: Auflösung fest 4 cm⁻¹; Schwellen 200/110 cm⁻¹ für Δν sind Richtwerte; ν(as)/ν(s) nach der stärksten Bande, bei zwei
  ähnlich starken Kandidaten keine Aussage zur Bindungsart.
- Beschriftung: Kurve und Text schneiden sich in %T und Absorption nicht (ganzes Spektrum, Ausschnitt, verkleinertes Fenster).

## W5 Spektren verrechnen (22. Dezember 2026)

- Künstliche Spektren (`tests/test_verrechnen.py`): Faktor 0,62 aus verrauschtem Spektrum (σ 0,002) innerhalb 4 Standardabweichungen;
  n = 2,3 und 1,1 (mit Versatz) innerhalb max(4 σ; 0,02), n = 4 innerhalb 0,05; Innerer-Filter-Faktor 10^((0,3+0,1)/2) auf 0,1 %.
- Echte UV/Vis-Dateien (zwei Lösungsmittel, nur gelesen): zwei Konzentrationen derselben Datei gegeneinander, Faktor aus 300–500 nm:
  k = 0,4131 ± 0,0003 (größter Rest 0,009 von A = 0,57) und k = 0,854 ± 0,002 (größter Rest 0,046 von A = 0,85).
  Streuanpassung 600–800 nm bei messbarem Untergrund: n ≈ 1,0–1,5 (plausibel für Teilchen nicht viel kleiner als λ). Mit konstantem
  Versatz schwankt n zwischen 0 und 4: n und Versatz sind an solchen Daten nicht trennbar, die statistische Unsicherheit unterschätzt das.
  Bei sehr verdünnten Spektren (A < 0,1) warnt die Anpassung (Struktur größer als Rauschen). Gesättigte Bereiche werden markiert.
- Nicht geprüft: echte Leerprobe, echte Fluoreszenz- und Raman-Messungen (keine Dateien), innerer Filter gegen eine Verdünnungsreihe.
- Formeln und Grenzen: Lakowicz, Principles of Fluorescence Spectroscopy, 3. Aufl., Kap. 2.8; Grenze A ≈ 0,7 nach Panigrahi und Mishra,
  J. Photochem. Photobiol. C 2019, 41, 100318 (zitiert in PMC10483458, Original nicht eingesehen); n ≤ 4 nach Rayleigh
  (Bohren und Huffman 1983, nicht nachgeschlagen); Lösungsmittellinien nach McCreery (Raman-Shift-Standards), Bereiche nach Socrates
  (nicht nachgeschlagen).

## W7 Nanopartikel vertiefen (22. Dezember 2026)

- TEM: Freedman-Diaconis h = 2·IQR·n^(-1/3); Kurve aus Mittelwert/SD (bzw. von ln d). DLS nur Anzahl gegen Anzahl.
- Scherrer: FWHM 1° bei 2θ = 38°, K = 0,9, Cu Kα → 8,40 nm (von Hand).
- Belegungsdichte σ = w/(1−w)·ρ·d·N_A/(6·M): CdSe 3 nm, ρ = 5,81 g/cm³, 20 % Ölsäure → 1,548 nm⁻² (von Hand, gegen Rechnung über
  die Teilchenmasse). Aus TEM-Liste d₃₂ = Σd³/Σd². Unsicherheit aus u(Anteil) (Vorgabe 1 %-Punkt, Annahme), u(ρ), u(d).
- Konzentration: Yu, Qu, Guo, Peng, Chem. Mater. 2003, 15, 2854, Gl. 5–8 (Original als PDF gelesen): ε = 5857 D^2,65 (CdSe),
  21536 D^2,3 (CdS), 10043 D^2,12 (CdTe); A = Am·HWHM/K mit K = 14, 11, 18 nm. Ein publiziertes Zahlenbeispiel enthält die
  Arbeit nicht; Test gegen die Formeln. Einwand für CdSe: Jasieniak et al., eigene Kalibrierung (J. Phys. Chem. C 2009, 113,
  19468; nur Zusammenfassung). PbS und Ag₂S: kein Wert. Korrigenda zu Yu nicht geprüft.
- NIR-Standards (nur Zusammenfassungen eingesehen, Anregungswellenlängen nicht geprüft): IR-125 0,132 und IR-140 0,167 in
  Ethanol (Rurack, Spieles 2011); IR-26 in 1,2-Dichlorethan 0,048 % (Semonin 2010) gegen 0,11 % (Hatami 2015) und bis 0,5 %.
- Dichten (Volumenkristall, englische Wikipedia): CdSe 5,81, CdS 4,826, CdTe 5,85, PbS 7,60, Ag₂S 7,234 g/cm³.

## Ordner hineinziehen (W4)

Gemessen mit `tests/test_ordner.py` (offscreen, Windows 11, lokale SSD): 5000 JCAMP-Dateien in 20 Ordnern durchsuchen
und Fundliste aufbauen 7 s, Rückkehr zur Oberfläche nach 0,5 s, größte Pause der Ereignisschleife 0,3 s. Inhalt und
Änderungszeiten bleiben gleich. Nicht geprüft: Netzlaufwerke, echte OneDrive-Platzhalter (nur das Dateiattribut
nachgestellt) und laufende Geräteaufnahmen beim Beobachten.

## W6 Vergleich für alle Methoden (22. Dezember 2026)

- Kennwerte: je Methode (PXRD, Raman, CD, TGA, DSC, HPLC/GC, CV) an künstlichen Dateien gleich den Werten des
  Einzelreiters (`tests/test_vergleich_methoden.py`). Nicht an echten Messreihen geprüft.
- Ausgleichsgerade ungewichtet und gewichtet (1/SEM²) gegen `numpy.polyfit(..., cov=True)` (gleiche Gewichte).
- Neuzeichnen mit 20 Proben zu je 5000 Punkten (offscreen, Fenster 1280×760, Median aus 5): UV/Vis vorher 176 ms,
  nachher 75 ms; PXRD 106, Raman 111, CD 91, TGA 118, DSC 79, HPLC/GC 70, CV 94 ms (versetzt 92 bis 128 ms). Vor der
  Umstellung auf 1-px-Stifte bei vielen Punkten: 180 bis 755 ms (Zeit fast ganz in `QPainter.drawPath`).
  Erstes Laden der 20 Dateien: 1,5 bis 3,9 s.
## W8 Gestreckte Exponentialfunktion (22. Dezember 2026)

Künstliche Kurven (2000 Kanäle à 25 ps, Poisson-Rauschen, 20 000 Counts im Maximum, τ = 3 ns, je ein Lauf, Seed 1):
ohne IRF β = 0,5 und 0,8 auf 3 %, τ auf 5 % zurückgewonnen; mit IRF (β = 0,7, auf achtfach feinerem Raster gefaltet) β auf
4 %, τ auf 8 %; bei β = 1 gleich monoexponentiell (τ auf 1 %). Formel ⟨τ⟩ nach Lindsey und Patterson, J. Chem. Phys. 73,
3348 (1980). **Ungeprüft:** keine echte Messung; der Standardfehler von ⟨τ⟩ stammt aus der linearisierten Kovarianz und
wurde nicht durch wiederholtes Rauschen geprüft.

## W8 Titration 1:2 (22. Dezember 2026)

Künstliche NMR-Daten (25 Punkte, [H]0 = 1 mM, [G]0 bis 8 mM, zwei Signale, Rauschen 0,0005 ppm, je ein Lauf):
K1 = 10⁴ M⁻¹, K2 = 800 M⁻¹ werden im 95-%-Intervall getroffen (log K auf 0,08) und 1:2 hat ein viel kleineres AICc als
1:1; 1:1-Daten (K = 10³ M⁻¹) bevorzugen 1:1 und melden K2 als nicht bestimmt. Massenbilanz gegen unabhängige Bisektion
auf 1·10⁻⁸. **Ungeprüft:** kein publizierter oder echter 1:2-Datensatz; Überdeckung der Intervalle nicht simuliert.

## X2 Nach Word und Excel (22. Dezember 2026)

Windows 11, Excel 16.0.20527, deutsche Region. Abbildung 80 × 50 mm, 300 dpi: Zwischenablage trägt PNG (pHYs 11811/m) und
DIB/DIBV5 (biXPelsPerMeter 11811); in Excel eingefügt 80,01 × 50,04 mm. Aus Datei eingefügt: PNG 80,01 × 50,04, SVG
79,90 × 50,01 mm. Tabelle aus der Zwischenablage und als .xlsx in Excel: Zahlen sind Zahlen (−3,10 behält die Stellen),
„=1+1“, „007“, „1-2“, „3/4“, CAS-Nummern bleiben Text, keine Formel. **Ungeprüft:** Word (lief bereits in einer fremden
Instanz), LibreOffice, andere Dezimaltrennzeichen mit echtem Excel.
## X1 DOSY: Pulsform und Δ (22. Dezember 2026)

- **difflist:** Im Quelltext des Bruker-AU-Programms `dosy` (TopSpin 5.1.0, `prog/au/src.exam/dosy`) gelesen: je Stufe
  Rampenwert × Integralfaktor der Form in `GPNAM6` × Gradientenkonstante, G/cm (»scaled to rectangular gradients«). Der
  Formfaktor ist also eingerechnet; die Befürchtung »D zu klein« trifft für solche Listen nicht zu. Listen aus anderer
  Quelle sind nicht geprüft.
- **Δ′:** aus b = γ²∫F(t)²dt (Stejskal–Tanner) abgeleitet, mit I = ∫f(1−f)du: monopolar Δ − 2Iδ, bipolar
  Δ − (¼ + I/2)δ − τ/2, τ = D16 + P2 (Aufbau in `ledbpgp2s`/`stebpgp1s` gesehen). Rechteck ergibt die bekannten
  Δ − δ/3 und Δ − δ/3 − τ/2, halbe Sinuswelle monopolar Δ − δ/4; numerisch gegen ∫F² geprüft. SMSQ10.100 aus der
  Bruker-Formdatei: Integralfaktor 0,9000 (Dateikopf 0,9), I = 0,1504, monopolar Δ − 0,301δ, bipolar Δ − 0,325δ.
  Sinnaeve 2012 und Wu/Chen/Johnson 1995 wurden nicht im Original gesehen.
- **Größe:** bei δ = 4 ms, Δ = 100 ms unter 0,2 % in D. **Ungeprüft:** keine echten DOSY-Daten und keine Referenzsubstanz
  vorhanden; die Abnahme »D gegen publizierten Wert« steht aus. Doppel-Echo-Folgen (`dste…`) ohne Korrektur.

## X1 DLS: Dispersionsmittel (22. Dezember 2026)

Wasser, Toluol, n-Hexan, n-Heptan, Cyclohexan, Methanol: η aus dem NIST-WebBook (10–60 °C, 0,101325 MPa); die
Interpolation trifft NIST bei 22,5 und 37,5 °C auf 0,1 %. Ethanol: Sotiriadou 2023, Gl. 13 (1,192 mPa·s bei 20 °C,
1,084 bei 25 °C; das Erratum zu einem Koeffizienten der Arbeit wurde nicht im Original gesehen). n bei 633 nm aus
refractiveindex.info, Temperaturgang über Lorentz–Lorenz aus der NIST-Dichte: Wasser 24 °C auf 1·10⁻⁴, Cyclohexan
20→40 °C auf 1·10⁻³ gegen Messwerte. Ethanol: n ohne Temperaturgang. **Nicht aufgenommen** (keine einsehbare Quelle für
η(T)): Chloroform, THF, DMSO, DMF. n gilt für 633 nm, bei anderer Laserwellenlänge von Hand eintragen.

## X1 Gewichtete Anpassung (22. Dezember 2026)

Titration: Gewicht 1/σ² je Signal (eingegeben oder aus den Residuen, dreimal nachgewichtet); Peakanpassung PXRD: 1/σ²
je Punkt mit σ = √N, nur für .xrdml/.brml mit Zählwerten und Messzeit. Vorgabe ungewichtet, gleiche σ ergeben dieselben
Zahlen (Test). Künstliche Daten; **ungeprüft** an echten Titrationen und Diffraktogrammen. Die Unsicherheiten der
Parameter skalieren weiter mit der Reststreuung (relative Gewichte).

## X1 Gewichtete HPLC/GC-Kalibrierung (22. Dezember 2026)

Gewichtung 1, 1/x, 1/x² (Miller & Miller, Abschn. 5.10), Vorgabe 1 (unverändert). Gerade und s_x0 stimmen auf
Rechengenauigkeit mit Normalgleichungen und Fehlerfortpflanzung in Matrixform überein (unabhängig gerechnet, Test).
Hinweis »am kleinsten« nach Summe der relativen Abweichungen (Almeida 2002). LOD/LOQ gewichtet mit der Streuung am
kleinsten Standard (eigene Festlegung). **Ungeprüft:** kein publiziertes Zahlenbeispiel nachgerechnet, kein echter
Kalibriersatz; die Buchgleichungen wurden nicht im Original nachgesehen.

## X5 Quantenausbeute aus der Verdünnungsreihe (22. Dezember 2026)

Rechenweg: Φ = Φref · (m/mref) · (n²/nref²), m = Steigung der integrierten Emission gegen 1 − 10⁻ᴬ (Gerade mit
Achsenabschnitt). Einzelpunktform nach Brouwer, Pure Appl. Chem. 2011, 83, 2213, Gl. 1 (im Original gesehen);
Steigungsform nach der Jobin-Yvon-Anleitung „A Guide to Recording Fluorescence Quantum Yields“ (gesehen, dort Gerade
durch den Ursprung). Unsicherheit: relative Beiträge quadratisch addiert, k aus Student-t mit
Welch-Satterthwaite-Freiheitsgraden (übliches GUM-Verfahren, GUM nicht nachgeschlagen). Würth u. a. 2011/2013: nur
Zusammenfassungen gesehen.

| Prüfung (`tests/test_pl_quantum.py`) | Ergebnis |
|---|---|
| Künstliche Reihe, Φ = 0,30, mit Untergrund | 0,3000 |
| 2000 Simulationen (5 Punkte je Reihe): Deckung des 95-%-Bereichs | 95,3 % |
| dieselben: Streuung von Φ / mittleres u | 0,00801 / 0,00805 |

Offen: Die Abnahme „publiziertes Paar zweier Standards“ ist **nicht** erfüllt; veröffentlichte Rohdaten (Flächen und
Absorptionen oder Steigungen zweier benannter Standards) wurden nicht gefunden. Keine Messung mit echtem Gerät, keine
echte Korrekturkurve und keine echten Dateiköpfe geprüft. Systematische Fehler in A oder im Gerät stecken nicht in u.
## NMR-Bausteine (X9b): alte fragments.py gegen die AILSA-Regeln (22.12.2026)

Präzision/Trefferquote in %, je Stoff und Klasse (Wahrheit: SMARTS auf der Struktur). Skript außerhalb des Repos
(`aprogram-notizen/review/x9b/messen.py`). „Neu“ = so wie in Peakwerk (mit Ergänzung aus den alten Regeln für para,
Isopropyl, OCH3, Acetyl/Ar-CH3).

| Satz | Stoffe | alt P/R | neu P/R | Einschränkung |
|---|---|---|---|---|
| Literaturlisten aus den Tests von wrdmra/nmr | 15 | 94/42 | 94/76 | **Regeln sind darauf abgestimmt**: zu gute Werte |
| nmrshiftdb2, gemessene Muster ohne J | 344 | 79/26 | 73/43 | keine J: Kopplungsregeln können nicht greifen |
| nmrshiftdb2, gemessene δ, Muster und J aus der Struktur simuliert | 1000 | 76/43 | 77/62 | idealisierte Multipletts (erste Ordnung) |

Gemessene 1H-Listen mit J und Struktur in unabhängiger Zahl lagen nicht vor. Je Klasse (simulierter Satz, alt → neu):
Ethyl 42/72 → 100/59; Isopropyl 95/68 → 91/83; tert-Butyl 100/54 → 100/81; OCH3 92/71 → 94/73; Aldehyd 49/61 → 81/76;
para 77/71 → 83/86; neu dazu ortho 98/51, meta 92/71, Keton 86/90, Ester 83/24, Pyridin 100/25, Thiophen 86/55.
**Schwach:** Pyrrol/Indol 15/6, Nitril 15/91 (nur „möglich“), Alken 44/52 (sichere Treffer 93/48), Furan 50/25 (n=8),
COOH-Trefferquote 31 % (alt 40 %, dafür Präzision 74 statt 49). Die Rangfolge in `candidates.rank` bleibt unverändert
(keine Messung, die einen Gewinn zeigt). Heterokern-Tabelle: siehe `peakwerk/nmr/data/QUELLEN.md`.
Nach dieser Messung geändert: Pyrrol/Indol wird nicht mehr gemeldet, Nitril nur ohne IR (offen) oder mit IR-Beleg.

## X7 Verläufe auswerten (22. Dezember 2026)

- 0./1./2. Ordnung: dieselbe Funktion wie die Reaktionsverfolgung (`reaction.fit_order`), Ergebnisse identisch
  (`tests/test_verlauf.py`).
- Sättigung (2. Ordnung mit y0 = 0) gegen NIST StRD „Misra1d“: beide Parameter und RSS auf 1e-5 bzw. besser,
  Standardfehler auf 1e-3.
- LSW: künstliche Daten (d0 = 20 nm, k = 900 nm³/min) exakt zurückgerechnet. Ein veröffentlichtes LSW-Zahlenbeispiel
  wurde nicht geprüft.
- Deckung der 95-%-Intervalle per Simulation: LSW (k, d0, Wert bei t) und Arrhenius gewichtet (Eₐ, ΔS‡), Grenzen im
  Test.

## X6 Liganden im NMR (22. Dezember 2026) – vorläufig: keine eigene echte Messung

**Zerlegung** (`liganden.split`), künstliche Spektren 4,8–5,9 ppm, schmale Lorentzlinie FWHM 0,012 ppm, breite 0,08 ppm
daneben (soweit nicht anders), Anteil f = Fläche breit/gesamt. Deckung = |Abweichung| ≤ 1,96·u. 8–10 Läufe je Zeile,
also grobe Deckungswerte.

| Fall | Ergebnis |
|---|---|
| f 0,1–0,9; Breite 0,03/0,06/0,15 ppm; S/N 300 | Abweichung ≤ 0,018, Deckung meist 7/8–8/8 (f = 0,9 bei 0,03 ppm: 7 von 8 „nicht trennbar“) |
| f 0,3–0,6; S/N 30; 0,03/0,06 ppm | Abweichung −0,006 … −0,032 (systematisch nach unten), Deckung 7/8–8/8 |
| breite Linie Gauß statt Lorentz (0,05/0,15 ppm, S/N 300/50) | Abweichung ≤ 0,014, Deckung 10/10 |
| schräge Grundlinie (±5–10 % der Peakhöhe je ppm) | Abweichung ≤ 0,012; bei f 0,3 und Steigung 0,05 4/10 verworfen |
| gekrümmte Grundlinie, f 0,3–0,6 | Wert bis −0,22 zu klein; u wächst mit der Spanne (Deckung 10/10 bzw. 6/6), Extremfall (breit 0,15 ppm, starke Krümmung) verworfen |
| nur eine Linie (schmal oder breit), S/N 30/300 | 0 von 80 fälschlich mit Ergebnis |

**Versagt / verworfen:** f = 0,1 bei S/N 30 (alle verworfen); breite 0,15 ppm, f = 0,3, S/N 30 (verworfen); beide Linien am
selben Ort mit Breitenverhältnis ≤ 2,5 (38 von 40 verworfen; die zwei Ergebnisse bei f = 0,3 lagen 0,06 und 0,16 zu tief –
bei Verhältnis 6,7 dagegen 20/20 gedeckt); f = 0,9, 0,03 ppm, S/N 30: Mittel −0,08, SD 0,19. Die Unsicherheit enthält die Spanne über Grundlinie (konstant/linear/quadratisch), Bereich (80–125 %)
und Linienform; eine Wellenlinie oder ein breites Fremdsignal darunter erkennt sie nicht.

Nebenbefund: `peakfit` mit echtem Voigt liefert bei reinen Lorentzlinien oft keine Kovarianz (η an der Grenze, 6 von 8
Läufen); die Zerlegung rechnet deshalb mit Pseudo-Voigt und nimmt Voigt nur als Gegenprobe.

**Belegung, Handrechnung:** c(Standard) 10 mmol/L, Ligand 4,0 (2 H), Standard 9,0 (9 H) → c(Ligand) = 20 mmol/L; Anteil
0,75 bei 100 µmol/L Teilchen → 150 je Teilchen; d = 4 nm → 2,98 nm⁻². 10 g/L CdSe (5,81 g/cm³), d = 4 nm → 85,29 µmol/L.

**Veröffentlicht (nur Teile der Rechenkette):**
- ACS Nano 2025, doi 10.1021/acsnano.5c03943, Volltext PMC12333426 (Ölsäure/Oleat auf PbS): 158 Oleat je Teilchen,
  3,9 nm⁻²; Ferrocen als Standard, 150 µM Teilchen. Aus 158 und d = 3,6 nm (Diffusometrie) folgt 3,88 nm⁻². Im Text steht
  auch 3,0 ± 0,2 nm (UV/Vis, TEM): damit wären es 5,6 nm⁻² – die Wahl des Durchmessers ändert σ also um 44 %. Tabelle 1:
  D gebunden 1,3 ± 0,1, D frei 7,1 ± 0,2 (10⁻¹⁰ m²/s) → „stützt gebunden“.
- Nat. Commun. 2017, 8, 15257 (PMC5440806): ~100 Oleat je PbS-Teilchen, d = 3,2 nm, 3,1 nm⁻²; nachgerechnet 3,11.
- **Nicht geprüft:** die Kette vom Integral bis N. Keine der gelesenen Quellen nennt Integrale und Standardmenge
  vollständig; die Unterlagen im Anhang (PDF) wurden nicht geladen.
## X4 · Rückgängig (offscreen, Testdaten aus `tests/data` und künstliche Dateien)

Abnahme `tests/test_rueckgaengig.py`: je Bereich zehn Änderungen, ganz zurück und wieder vor; Zustand, Tabellen,
Kennwerte und sichtbare Kurven stimmen auf jedem Zwischenstand überein (auf 1e-9 gerundet).

| Messung (Entwicklungsrechner) | ohne X4 | mit X4 |
|---|---|---|
| Fensteraufbau | 0,74–0,76 s | 0,76–0,81 s |
| Start gesamt (Import und Fenster) | 2,24–2,32 s | 2,37–2,38 s |
| Vergleich nach einer Eingabe (alle Bereiche) | – | 0,5–1 ms |
| Ein Schritt zurück/vor, Median je Reiter | – | 4–76 ms (Maximum 331 ms, Molekül) |

Die IR-Auswertung liegt im Schnappschuss; ohne diese Ausnahme dauerte ein IR-Schritt 0,9 s.

## Endprüfung nach der Installation: Beispielprojekt

Peakwerk starten, Startseite → „Beispiel öffnen“. Es darf keine Fehlermeldung erscheinen. Herkunft und Lizenzen: Verweis
„Quellen und Lizenzen“ in der Statuszeile (`peakwerk/beispiel/QUELLE.md`). Dieselben Werte prüft `tests/test_beispiel.py`.

| Reiter | Erwartet | Vergleichswert |
|---|---|---|
| NMR | 13 Multipletts; u. a. 2,45 / 2,64 / 3,96 / 4,69 / 5,67 / 5,85 ppm (±0,02) | Signallage von Epicatechin in DMSO-d6 |
| MS | Methode EI, Basispeak m/z 91, Molekülion m/z 106 | Ethylbenzol, M = 106 |
| PXRD | stärkster Reflex 26,62°, rel. 20 % bei 20,84° | Quarz (101) 26,64°, (100) 20,86° (Cu-Kα1) |
| EPR | g = 2,147 (±0,001), eine Linie | Quellangabe zur Datei (g ≈ 2,147) |
| CIF | P -1; a = 2,4473(10), b = 3,4688(14), c = 3,5144(13) Å | COD 2242624 |
| MOL | C15H14O6 | Epicatechin |

Die Messungen stammen von verschiedenen Substanzen: Hinweise wie „Summenformel weicht ab“ im CIF-Reiter sind richtig.
Die automatische NMR-Auswertung ist nicht von Hand geprüft; die Werte zeigen, dass die Installation rechnet, nicht dass
jede Zuordnung stimmt.

## Vergleich: Wahl je Probe (X8)

Segment (TG/DSC), Übergang (DSC) und Redoxpaar (CV) je Probe nutzen `thermal.cut`, `thermal.dsc` und `cv.couples` wie der
Einzelreiter. Gruppenmittel nur, wenn die gewählten Lagen höchstens 10 °C bzw. 0,1 V auseinanderliegen und die Segmente
gleich sind (Festlegung, nicht an Messreihen geprüft). Nur mit künstlichen Dateien getestet (`tests/test_vergleich_methoden.py`).

## Fensterbreite (X8)

Mindestgröße des Hauptfensters mit Windows-Schriften (Segoe UI Variable 10 pt, Skalierung 100 %), vorher → nachher:
leer 1618×845 → 1277×700, mit Beispielprojekt siehe `tests/test_fenstergroesse.py` (≤ 1280×730). Breite je Reiter:
NMR 1213 → 1025, CIF 1410 → 907, Molekül 1087 → 1067 px (Höhe 723 → 588); alle übrigen unter 900 px. Andere
Windows-Skalierungen sind nicht gemessen.

## Probenübersicht (X3)

Jeder Wert kommt aus der Auswertefunktion der Messreihe bzw. des Vergleichs; gleich dem Einzelreiter nach Klick geprüft
für NMR, IR, UV/Vis (auch Tauc), DLS, HPLC/GC, TG/DSC, PXRD, Raman, CD und CV mit künstlichen bzw. freien Dateien
(`tests/test_uebersicht.py`). Fluoreszenz ist nicht gegen den Reiter verglichen.

Messung mit 50 Proben × 5 Methoden (NMR, IR, UV/Vis, DLS, HPLC; 250 künstliche Dateien bzw. Kopien, Windows, offscreen),
Zeit / längste Blockade der Oberfläche: Ordner durchsuchen und zuordnen 5,2 / 0,18 s; Auswerten 20,5 / 0,50 s;
erneut ohne Änderung 0,12 s; Neuzeichnen 0,06 s; Sortieren und Filtern unter 0,01 s; Messung öffnen 0,05 s;
Speichern 0,04 s; Laden 0,66 s.

## DSC: Scheinereignis zwischen zwei Peaks (22. Dezember 2026)

Zwischen zwei Endothermen (bzw. Exothermen) meldete die Peaksuche die Rückkehr zur Grundlinie als eigenes Gegenereignis,
bei breiten Peaks mit bis zu 3,9 J/g. Behoben, geprüft an acht künstlichen Kurven; Lage und Enthalpie der echten Peaks sind
unverändert. Auf stark schräger Grundlinie (Drift größer als der Peak) können weiterhin falsche Ereignisse erscheinen.

## Y5 Dateien mit mehreren Messungen (23. Dezember 2026)

Vorher/Nachher mit dem Standardaufruf aller betroffenen Leser über `tests/data` und die lokalen Referenzordner: 2663 Aufrufe
auf denselben Dateien, 458 davon lesbar; einzige Abweichung ist σ der echten `.brml` an den 29 Punkten mit Abschwächer 8,3
(jetzt √(N)·8,3 statt √(y), also um √8,3 größer; x und y unverändert). Mehrfachdateien sind nach den
Formatbeschreibungen gebaut, nur die `.brml` aus der echten Datei abgeleitet. Kein echtes Mehrfach-Exemplar geprüft.
## Y2: IR-Antworten „vorhanden / nicht vorhanden / nicht entscheidbar“ (23. Dezember 2026)

Modell unverändert (wrdmra/ir c267124, 10343 Spektren). Testspektren: ATR-/Transmissionsspektren mit Struktur aus
freien Sammlungen, erst nach dem letzten Training importiert. Die Trainingsliste wurde vollständig rekonstruiert (Anzahl
stimmt mit `trained_on` überein); ausgeschlossen sind Stoffe mit gleichem InChIKey-Block 1 und Spektren mit r ≥ 0,995 zu
einem Trainingsspektrum (höchstes r der übrigen 0,94). Grenze des Nachweises: die Reihenfolge Training/Import stützt sich
auf Dateizeiten; die Strukturen der Testspektren sind nicht einzeln nachgeprüft. 492 Stoffe: 232 zum Wählen der
Schwellen, 260 nur zum Messen. Unsicherheit: 95-%-Bereich aus 2000 Bootstrap-Ziehungen über Stoffe.

| Messteil, 260 Stoffe | vorher (p ≥ 0,5) | nachher |
|---|---:|---:|
| falsch gemeldete Gruppen | 269 [237, 300] | 258 [227, 288], Differenz −11 [−19, −4] |
| richtig gemeldete Gruppen | 848 | 848 |
| Präzision | 75,9 % [73,5, 78,4] | 76,7 % [74,2, 79,1] |
| Trefferquote | 61,8 % [59,3, 64,2] | 61,8 % |
| Anteil „nicht entscheidbar“ | – | 17,2 % [16,7, 17,8] |
| davon tatsächlich vorhanden | – | 16,0 % [14,4, 17,8] |
| unter „nicht vorhanden“ tatsächlich vorhanden | 6,8 % | 4,5 % [4,0, 5,1] |

- Der Gewinn bei den Fehlmeldungen ist klein und kommt nur von der Bandenprüfung (C=O, O–H/N–H, Nitril, Alkin). Auf den
  53 Spektren des früheren Vergleichs (Teilmenge des Messteils) ist es eine Fehlmeldung weniger (103 → 102), nicht belegbar.
- Rund zwei Drittel der „nicht entscheidbar“ (977 von 1522) sind Amin tertiär, C–Cl, C–Br und C–I: deren Fehlen belegt
  das Modell nicht.
- Streuung der fünf Netze trennte richtige und falsche Meldungen nicht besser als p selbst, nicht verwendet. „Spektrum dem
  Training unähnlich“ ist ohne Trainingsspektren nicht begründbar und fehlt.
- Fall „Säure und C=O verschwunden, primäres Amin 0,80“: Ursache ist das Modell, nicht Messart, Grundlinie oder Auflösung
  (2, 4, 8 cm⁻¹ gleich). Das Spektrum eines Zwitterions hat keine C=O-Bande bei 1650–1850 cm⁻¹ (Carboxylat); Säure und
  C=O stehen jetzt als „nicht entscheidbar“.
## Y3 Synthese und Eigenschaft (23. Dezember 2026)

- Laborjournal-Import: an 30 echten Exporten (privat) jede Zelle der Stofftabellen (888 Werte) gegen einen
  unabhängigen Gegenleser verglichen, 0 Abweichungen. Nachrechnen mit der Anzeigerundung als Toleranz (Masse/Molmasse,
  Volumen × Dichte, Äquivalente, Ausbeute auf den Stoff mit 1,00 Äq.) ohne Befund; gemeldet werden fehlende Produkte und
  Summenformeln, die nicht zur Molmasse passen (im Export fehlt dort ein H). Ausbeuten ohne stöchiometrischen Faktor,
  wie im Export.
- Alle Temperaturangaben mit „°C“ werden als Vorschlag gefunden; Zeitangaben nur in den erkannten Schreibweisen.
- MS, EPR, Lebensdauer, CIF: Wert der Übersicht = Wert des Reiters an erfundenen Dateien (`tests/test_spalten.py`).
- 50 Proben × 10 Spalten (offscreen): Zelle bearbeiten samt Neuaufbau und Auftragen ≈ 0,05 s, Sortieren ≈ 0,01 s.

## Y1 · Belege aus offenen Messdaten (23. Dezember 2026)

Sollwerte vor der Auswertung notiert. Kleine Auszüge: `tests/data/y1/QUELLE.md`, Test `tests/test_y1_belege.py`.

| Methode | Daten | Soll | Ist (Peakwerk) |
|---|---|---|---|
| PXRD, a(Si) | NIST SRM 640c, APS 11-BM, λ = 0,412359 Å (rietx `11BM_Si640c.xy`) | 5,4311946(92) Å, 22,5 °C | Pawley ohne Verschiebung 5,431221(5) Å (+5 ppm); mit freiem Nullpunkt 5,430854(11) Å (−63 ppm); 111…620 aus den Reflexlagen 5,43109–5,43178 Å |
| DOSY, D je Signal | Zenodo 10.5281/zenodo.25152513, ledbpgp2s, 3 Proben | Methode der Autoren, selbst nachgerechnet (keine veröffentlichten Zahlen) | 24 Signale: 23 innerhalb 1,3 %, BA H-2,6 −5,5 % (Soll selbst ±4 %), Mittel je Substanz innerhalb 0,9 % außer Benzoesäure −2,7 % |
| UV/Vis-Kalibrierung Rhodamin B | Zenodo 10.5281/zenodo.24979686, 9 Stufen | linear, durch den Ursprung | 0,206 L/mg bei 554 nm, R² = 0,9993, Achsenabschnitt +0,048 (etwa 2 % des Höchstwerts) |
| Kinetik, k(1. Ordnung) | ebenda, 21 Läufe | kein veröffentlichter Wert gefunden | 0,018–0,025 min⁻¹ je Protokoll (Plateau 0), SD der Wiederholungen 0,0004–0,003; **nicht belegt** |
| CV Ferrocyanid | Zenodo 10.5281/zenodo.11179882 | ip ∝ √v; D nicht bestimmbar (Fläche fehlt) | E½ = 0,253 V gegen Ag/AgCl, ΔEp 80–106 mV; bei allen sechs Vorschüben ein Paar (vorher ab 100 mV/s „irreversibel“: der Gegenpeak genügt jetzt mit halber Schwelle und 10-fachem Rauschen); die Spalten 150 und 200 mV/s der Datei sind identisch |
| DLS, Ringversuch | Zenodo 10.5281/zenodo.17105630, 486 Intensitätsverteilungen | Z-Average (ungewichtet) PS 57, nanoPET 83, nanoPP 187 nm in Wasser | Median der Labore von D50: 58,0 / 85,3 / 188,9 nm (+2 %, +3 %, +1 %); Mittel der Verteilung 60,5 / 92,1 / 199,5 nm. Z-Average selbst nicht nachrechenbar (keine Korrelogramme) |

DOSY: Integral über der Geraden zwischen den Bereichsrändern; vorher galt der Median des ganzen Spektrums als Null, das
Lösungsmittelsignal kam damit −6 bis +66 % falsch heraus, einzelne kleine Signale 2–9 % zu klein (ebenso T1/T2). Peakhöhen
rechnen weiter gegen den Median: schwache Signale integrieren (DMSO-d5 als Höhe 12 % zu groß). Die Δ-Korrektur ist jetzt
Vorgabe (−0,10 ms, D +0,17 %; Autoren τ = D16, Peakwerk τ = D16 + P2). Die Diffusionskarte wählt bei sehr hohem
Signal-Rausch-Verhältnis teils »bi« mit einem Scheinanteil unter 5 %.

PXRD: 11-BM-Profile nennen λ nur im Kopftext; der Reiter rechnete still mit Cu Kα. Nullpunkt und Gitterkonstante
korrelieren (kein Asymmetrieparameter): bei kalibriertem Gerät »keine« Verschiebung wählen.

Stand der früher als ungeprüft geführten Punkte:

- **Belegt:** PXRD-Lagen und Pawley (ein Synchrotronprofil, kubisch), DOSY-Rechenweg (gegen nachgerechnete Methode, nicht
  gegen eine Referenzsubstanz), UV/Vis-Linearität und UTF-16-Export (GENESYS 150), DLS-Verteilungskennwerte.
- **Weiterhin ungeprüft, keine freie Datei gefunden:** Quantenausbeute-Verdünnungsreihe, HPLC/GC-Kalibrierung mit
  Rohchromatogrammen (auch gewichtet), echte Titration 1:1 und 1:2, TGA/DSC, CD, Raman, Abklingzeit, DOSY an einer
  Standardprobe mit Literatur-D, Zetasizer-Zeilenexport.
- **Weiterhin ungeprüft, Daten nicht ausreichend oder nicht gesucht:** Kinetik gegen veröffentlichtes k, NMR-Zeitreihe,
  Zellbestimmung monoklin und triklin, gewichtete PXRD-Peakanpassung, LSW, HMBC-Kreuzpeaks, Cary-Werte, JCAMP-Export
  mit Fremdleser.
- **Standards:** Coumarin 153 bleibt bei 0,53 (meist Würth 2013 zugeschrieben, Original nicht gelesen; 0,38 und 0,544
  daneben), IR-26 bleibt bei 0,048 % (0,028–0,11 % in der Literatur). Beide zeigen die Streuung jetzt unter der Auswahl.

## Y4 Substanz am NMR erkennen (23. Dezember 2026)

`peakwerk/nmr/suche.py` gegen `nmrshiftdb_ref.json.gz`. Messung: Stoffe (InChIKey ohne Stereoblock) mit mindestens zwei
verschiedenen 13C-Listen; eine Liste ist die Anfrage, alle gleichlautenden Listen der ganzen Tabelle sind entfernt. Parameter auf
der einen Hälfte der Stoffe gewählt, gemessen auf der anderen (Teilung nach MD5 des Schlüssels). Gleichstände zählen gegen den
gesuchten Stoff. Gestört = gemeinsamer Fehler ±0,3 ppm, 1–2 Signale fehlen, 1 zufälliges Fremdsignal.

| Anfrage (13C) | n | Rang 1 | Top 5 | Top 10 |
|---|---|---|---|---|
| ohne Multiplizität | 800 | 59,8 % | 71,4 % | 74,4 % |
| mit Multiplizität | 800 | 63,1 % | 74,2 % | 77,4 % |
| ohne Multiplizität, gestört | 800 | 42,0 % | 57,5 % | 63,5 % |
| mit Multiplizität, gestört | 800 | 47,4 % | 64,6 % | 69,1 % |
| mit Mult., auch fast gleiche Listen (≤ 0,05 ppm) entfernt | 772 | 61,5 % | 73,2 % | 76,4 % |
| mit Mult. und wahrer Summenformel als C/H-Grenze | 800 | 65,0 % | 74,9 % | 78,0 % |

1H zusätzlich (nur Stoffe mit je zwei 1H- und 13C-Listen, gepaart, n = 156): Rang 1 59,0 → 64,7 %, Top 10 71,2 → 77,6 %.

- Die Fehlschläge in einer Stichprobe der Abstimmhälfte sind überwiegend Datensätze desselben Stoffs, die um mehrere ppm
  voneinander abweichen. Zwei Listen eines Stoffs können aus derselben Quelle stammen: die Zahlen sind eher günstig.
- **Einstufung** (bester Treffer, n = 800, mit Multiplizität): „alle Signale passen“ war in 159 von 167 Fällen der richtige
  Stoff (95 %). Stoff ganz entfernt (ab 6 Signalen, n = 614): trotzdem „alle Signale passen“ 1,1 % (ohne Multiplizität 1,6 %),
  „teilweise“ 40 % (46 %). „teilweise“ ist deshalb kein Beleg.
- **Mischung** (Vereinigung zweier Stoffe, n = 177): Komponente in den Top 10 43 %, beide 17 % (normale Suche 11 %). Die
  Betriebsart ist schwach; das Ergebnis sind Vorschläge.
- **C/H-Grenze:** 0,47 % (C) bzw. 0,58 % (H) der Spektren ordnen mehr Atome zu als ihre InChI-Formel hat; ein solcher
  richtiger Treffer fiele bei Formelvorgabe weg.
- **Echte Daten** (`tests/data/ibuprofen_13c`): Ibuprofen Rang 1, „alle Signale passen“, Übereinstimmung 0,99; zweiter Treffer 0,53.
- **Zeit:** Laden der Tabelle und erste Suche zusammen 0,8–0,9 s; weitere Suchen im Median 19 ms,
  höchstens 0,26 s. Beim Programmstart wird nichts davon geladen.
- Ungeprüft: PubChem-Abruf am Netz (Tests mit nachgestellter Antwort); eigene Messungen außer Ibuprofen; DEPT aus echten Daten.
  Für 13C gibt es keine Tabelle weiterer Fremdsignale: ausgenommen werden nur Lösungsmittel und TMS.

## Y7 Projektbericht (23. Dezember 2026)

- Docx wieder eingelesen (`tests/test_projektbericht.py`): jede Tabellenzelle gleich der Übersicht (ohne die angehängte
  Anmerkungsnummer), jeder Tooltip als Anmerkung im Dokument, keine leere Zelle; veraltete, gelöschte, unlesbare,
  gesättigte und nicht ausgewertete Dateien, Mehrfachmessung und eigene Einstellung sind benannt.
- Paketprüfung im Test: ZIP unbeschädigt, XML wohlgeformt, Inhaltstypen und Beziehungen vollständig; pandoc liest es.
  Kein Schema-Validator.
- Abbruch oder gesperrte Zieldatei (offener Dateigriff unter Windows): alte Datei unverändert.
- 30 erfundene Proben mit je ¹H-NMR, IR, UV/Vis (89 Abbildungen, 85 mm, 600 dpi), offscreen: 15,8 s, längster Schritt
  zwischen zwei Abbruchmöglichkeiten 0,3 s (Schreiben nicht mitgezählt), 6,1 MB. Ohne Ausdünnen der 65 536 NMR-Punkte
  waren es 196 s.
- Microsoft Word öffnet Berichte mit 2 und 30 Proben ohne Reparaturhinweis (schreibgeschützt, als PDF ausgegeben, Seiten
  angesehen): Tabellen, wiederholte Kopfzeile, Abbildungen und die Zeichen ⟳ ◆ ≠ stimmen.
- **Ungeprüft:** Einfügen aus der Zwischenablage (X2) in den Bericht, LibreOffice.


## Y6 Karte aus einer Reihe (23. Dezember 2026)

Nur an künstlichen Daten geprüft (`tests/test_karte.py`), keine echte Reihe oder Anregungs-Emissions-Messung.

| Prüfung | Soll | Ist |
|---|---|---|
| 1, 2, 3 Gauß-Banden mit verschiedenen Verläufen (40 × 300), ohne Rauschen und mit σ = 0,01 | 1, 2, 3 Beiträge | richtig; σ auf ±30 % geschätzt, Rest nach k ≤ 1,1 σ |
| Waagerechter Schnitt bei gemessenem Wert gegen das Einzelspektrum | gleich | identisch (Feld für Feld); zwischen zwei Werten das nächste gemessene, nicht interpoliert |
| Rayleigh 1./2. Ordnung, Wasser-Raman bei λex = 300 und 350 nm | λex, 2 λex, 1/(1/λex − ν̃) mit 3200–3600 cm⁻¹ | gleich (Banden aus `verrechnen.RAMAN`, Quellen dort) |
| IR in %T, Banden mit A = 0,8 und 0,2, als Tabelle und als Einzeldatei | 0,8 und 0,2 | gleich (Absorbanz ohne Normierung auf 0–1, die der IR-Reiter je Spektrum macht) |
| Außerhalb des eigenen Messbereichs | leer | NaN in Bild, Schnitt und CSV |

200 Spektren × 2000 Punkte (Entwicklungsrechner unter Last durch eine parallele Testsuite, Fenster 1280 × 760, ein Lauf):

| Schritt | Zeit |
|---|---|
| Erster Aufbau mit Lesen von 200 CSV-Dateien | 8,7 s (≈ 40 ms je Datei im vorhandenen Leser) |
| Eine Tabelle mit 200 Spalten prüfen und lesen | 2,3 s |
| Neuaufbau aus dem Speicher | 0,06 s |
| Schnitt ziehen, je Schritt mit Neuzeichnen (Median / Maximum aus 40) | 18 / 25 ms |
| Davon Rechnen | 1,5–2 ms |
| SVD | 0,13 s |

Offen: Die Breite beim Ausblenden des Streulichts (Vorgabe ±10 nm) hängt von der Spaltbreite ab und ist nicht belegt. Das Rauschen der SVD wird als weiß angenommen; bei geglätteten Daten wird es zu klein geschätzt und die Zahl zu groß.

## Y8 Pflege (23. Dezember 2026)

### Gewichte 1/s² in Verläufen und Titration

Monte-Carlo mit bekannten Parametern, Mittelwerte aus n Wiederholungen. „Rauschen 5:1“: jeder zweite Punkt (Titration:
die erste Hälfte) streut fünfmal so stark. „cov“: Anteil der 95-%-Intervalle (Student t), die den wahren Wert
enthalten; „SD“: Streuung des Schätzwerts. Gerade (10 Punkte, Steigung, 4000 Läufe), 1. Ordnung (10 Punkte, k, 500
Läufe), Titration 1:1 (14 Punkte, log K, 400 Läufe). Gepoolte SD bei gleichem n gibt gleiche Gewichte und damit
dieselben Zahlen wie ungewichtet. „wahr“: Gewichte aus dem wahren s (bestmöglich).

| Fall | n | Rauschen | ungewichtet cov / SD | SD je Punkt cov / SD | wahr cov / SD |
|---|---|---|---|---|---|
| Gerade | 2 | 1:1 | 95,5 / 0,038 | 66,0 / 0,085 | 95,5 / 0,038 |
| Gerade | 3 | 1:1 | 94,5 / 0,031 | 80,7 / 0,048 | 94,5 / 0,031 |
| Gerade | 4 | 1:1 | 95,2 / 0,027 | 87,8 / 0,035 | 95,2 / 0,027 |
| Gerade | 5 | 1:1 | 95,0 / 0,024 | 89,7 / 0,030 | |
| Gerade | 10 | 1:1 | 95,4 / 0,017 | 93,2 / 0,018 | |
| Gerade | 2 | 5:1 | 97,0 / 0,139 | 72,1 / 0,187 | 95,5 / 0,054 |
| Gerade | 3 | 5:1 | 96,6 / 0,113 | 87,0 / 0,075 | 95,0 / 0,044 |
| Gerade | 4 | 5:1 | 96,8 / 0,099 | 90,7 / 0,050 | 95,2 / 0,038 |
| Gerade | 5 | 5:1 | 97,0 / 0,087 | 92,2 / 0,040 | |
| Gerade | 10 | 5:1 | 96,7 / 0,062 | 94,0 / 0,026 | |
| 1. Ordnung | 2 | 1:1 | 93,8 / 0,0165 | 73,6 / 0,0327 | 93,8 / 0,0165 |
| 1. Ordnung | 3 | 1:1 | 95,2 / 0,0133 | 87,0 / 0,0182 | 95,2 / 0,0133 |
| 1. Ordnung | 2 | 5:1 | 97,6 / 0,056 | 79,2 / 0,088 | 95,8 / 0,023 |
| 1. Ordnung | 3 | 5:1 | 98,0 / 0,044 | 91,0 / 0,031 | 95,2 / 0,018 |
| 1. Ordnung | 4 | 5:1 | 98,2 / 0,038 | 92,4 / 0,019 | 95,4 / 0,016 |
| Titration | 3 | 1:1 | 95,8 / 0,0069 | 85,0 / 0,0103 | 95,8 / 0,0069 |
| Titration | 3 | 5:1 | 87,0 / 0,030 | 85,5 / 0,027 | 94,5 / 0,016 |

Folgerung: „Wahl nach n“ (Vorgabe in „Modelle vergleichen“) nimmt die SD je Punkt nur, wenn jeder Punkt n ≥ 5 hat,
sonst die gepoolte SD; „SD je Punkt“ und „ungewichtet“ sind wählbar. In der Titration gibt der Nutzer s selbst ein
(n unbekannt); der Bericht warnt vor s aus 2–4 Werten. Ohne Unsicherheiten sind Verläufe, 1:1- und 1:2-Fit
bitgleich zum Stand davor (22 Ergebnisse verglichen).

### ¹H-Aufspaltung höherer Ordnung (Δν/J < 10)

Spinsystem (höchstens 8 H) mit J aus den Strukturregeln an das gemessene Fenster angepasst; „passt“ ab R² 0,90,
„weicht ab“ bis 0,60, dazwischen „nicht beurteilt“. Auch „nicht beurteilt“: angepasste J am Rand der Spanne, mehr
als 8 Spins, überlagerte Signale, Rechenzeit.

| Fall | Ergebnis |
|---|---|
| AB analytisch (J 15,9 Hz; Δν 10, 25, 80 Hz; 400 MHz) | passt (R² 0,96–0,99) |
| zwei Singuletts statt AB, Δν 25 Hz | weicht ab |
| ABX-Aromat 60 MHz (J 8,7/2,5/0,3 Hz, mit ``spinsys`` erzeugt) | passt |
| AA′BB′ Ibuprofen, gemessen, 500 MHz (``tests/data``) | passt, R² 0,98, ortho 7,9 Hz |
| Rechenzeit 8 Spins (CH2-Kette, 400 MHz) | 7–9 s im Hintergrund; sofortiger Aufruf bricht nach 2 s ab |

Grenzen: Die Schwellen sind nur an diesen Fällen geprüft. Gemessen gibt es in ``tests/data`` nur den AA′BB′-Fall;
Epicatechin hat kein beurteiltes System. Gemessene AB- und ABX-Spektren sind nicht geprüft. Keine geminale
Kopplung von CH2 im Modell (dort nie „weicht ab“).

## ¹³C-Vorhersage: Netz (`nmr/c13net.py`) gegen Schalentabelle (24.12.2026)

Gemessene, zugeordnete ¹³C-Werte aus der BMRB (Metabolomics-Einträge `bmse…`, api.bmrb.io), ungeladene Stoffe in organischen
Lösungsmitteln. Weggelassen: Stoffe aus NMRShiftDB2 oder NMRexp (Trainingsdaten, gleicher erster InChIKey-Block) und 61 Stoffe der ganzen
Liste mit Datenbankfehlern (Wert außerhalb −10…240 ppm oder alle Methoden mehr als 25 ppm daneben).

| Methode | 391 Stoffe, 7276 C: MAE / Median / über 5 ppm | ohne Lignin-Modellstoffe, 108 Stoffe, 1528 C |
|---|---|---|
| Schalentabelle `hose` | 2,66 / 1,21 ppm / 17,6 % | 2,88 / 1,35 ppm / 18,5 % |
| Netz, Lösungsmittel unbekannt | 1,08 / 0,47 ppm / 3,2 % | 1,85 / 0,79 ppm / 8,0 % |
| Netz mit Lösungsmittel | 0,98 / 0,36 ppm / 3,1 % | 1,78 / 0,69 ppm / 7,7 % |

Die rechte Spalte ist der vorsichtigere Wert, weil die Lignin-Stoffe einander ähneln. D2O (16 Stoffe): 4,19 → 2,63 ppm.
Die Streuung des Netzes ist zu klein (54 % der Fehler innerhalb ±1σ) und wird deshalb mit 1,5 malgenommen (68 %, ohne Lignin 65 %).

## Z3 Große Dateien (25.12.2026)

Reine Zahlentabellen werden am Stück gelesen (`tabelle.block`), alles andere wie bisher Zeile für Zeile. Vergleich mit dem
Stand davor über 2333 Dateien (`tests/data` und erzeugte Randfälle, 58 325 Ergebnisse einschließlich Fehlermeldungen):
keine Abweichung; 138 davon nehmen den schnellen Weg.

| Messung (offscreen, Rechner mitbelastet) | vorher | nachher |
|---|---|---|
| HPLC-CSV, 60 000 Zeilen öffnen | 0,72 s | 0,33 s |
| TGA-CSV, 50 000 Zeilen öffnen | 0,42 s | 0,14 s |
| Vergleich von 8 solchen HPLC-Dateien | 2,1 s | 0,56 s |
| Auswertung über eine offene laden | 3,4 s | 3,3 s |

Das Laden über eine offene Auswertung bleibt über 2 s: Allein die 17 Reiter neu zu bauen und die alten abzubauen
kostet etwa 2,2 s. Weiterverwendet werden sie nicht, weil ihr vollständiges Zurücksetzen nicht nachweisbar ist.

## Z5 NMR bei mehreren Temperaturen (25.12.2026)

Nur an künstlichen Reihen geprüft, **ungeprüft an echten Messungen** (keine frei lesbare Reihe mit k(T)-Tabelle genutzt).
Modell: Bloch-McConnell, ungekoppelt (McConnell, J. Chem. Phys. 1958, 28, 430, DOI 10.1063/1.1744152).

Simulation: ΔH‡ = 65 kJ/mol, ΔS‡ = −10 J/(mol·K), Δν = 60 Hz, W = 1,5 Hz, 8 Temperaturen von 253 bis 343 K, korreliertes
Rauschen 0,5 % der Höhe, Temperaturunsicherheit 1 K angegeben; je Fall 13–20 Reihen (etwa 20 s). Anteil der Intervalle,
die den wahren Wert enthalten (Soll 95 %):

| Fall | k (±1,96 u) | ΔG‡(298 K) |
|---|---|---|
| gleiche Populationen, Basisbreite 1,5 ± 0,3 Hz | 83/84 | 14/14 |
| p(A) = 0,7 | 117/120 | 17/17 |
| Basisbreite falsch (1,9 ± 0,5 Hz) | 87/90 | 15/15 |
| Basisbreite aus der Referenz | 117/120 | 20/20 |
| T zufällig ±1 K | 77/78 | 13/13 |
| alle T um +1 K verschoben | 77/78 | 13/13 |

Ausgegebene Grenzen (k < bzw. k >) enthielten den wahren Wert in allen geprüften Fällen. Die ΔG‡-Intervalle sind eher zu
weit (zufälliger und gemeinsamer Temperaturfehler werden beide angesetzt). Koaleszenz: bei k = π·Δν/√2 verschwindet die
Einsattelung der Linienform (Test). Grenzen: nur zwei Lagen ohne Kopplung, Lorentzform, keine Phasenanpassung.

## Z6 NOESY/ROESY auswerten (25. Dezember 2026)

Kern `nmr/noe.py`, r = r_ref · (q_ref/q)^(1/6) mit q = Volumen/(n_A·n_B); Klassen nah ≤ 2,8, mittel ≤ 3,5,
weit ≤ 5,0 Å (übliche Grenzen der Strukturrechnung, Tabelle in PMC1087922).

**Künstliche Daten** (`tests/test_nmr_noe.py`): Gauß-Peaks, Volumina ∝ n_A·n_B·r⁻⁶, weißes Rauschen. Vorgegebene
2,5 (Referenz) / 3,0 / 4,0 Å kommen innerhalb 3 σ + 0,05 Å zurück, Klassen nah/mittel/weit, Paar ohne Kontakt ohne
Kreuzpeak. Die Rauschschätzung trifft bei weißem Rauschen den rechnerischen Wert auf 35 %. Handrechnung: q_ref/q = 30
→ 4,407 Å bei r_ref = 2,5 Å.

**Echte Messungen:** zwei phasenempfindliche NOESY (400 und 600 MHz, Nachbarprojekt, nicht im Repo) lesen sich ein;
Kreuzpeaks aromatischer Nachbarn haben das Vorzeichen gegen die Diagonale, wie für kleine Moleküle erwartet. Ohne
gesicherte Zuordnung und ohne Kristallstruktur sind **Abstände und Abstandsklassen an echten Messungen ungeprüft**; die
Abnahme der Roadmap ist damit offen.

**Grenzen:** isolierte Zweispin-Näherung (Spindiffusion, unterschiedliche Beweglichkeit und Offset-Abhängigkeit beim
ROESY nicht berücksichtigt); σ erfasst nur das Rauschen, nicht Quadratgröße, Flanken der Diagonale oder
Nullquantenbeiträge; festes Integrationsquadrat für alle Peaks; X–H aus Röntgendaten sind zu kurz.

**Freie Datensätze zur Abnahme** (nichts geladen, Inhalt und Größe nicht geprüft): nmrXiv D1409 „Strychnine.noesy“
(Bruker, CDCl3, CC BY 4.0, doi 10.57992/nmrxiv.p42.s244.d1409); Strychnin hat veröffentlichte Kristallstrukturen
(z. B. in der Crystallography Open Database, Eintrag nicht geprüft).

## Z4 Text vor der Abgabe prüfen (25.12.2026)

Volltexte mit CC-BY-Lizenz (Europe PMC, XML; nur im Speicher gelesen, keine Textstellen gespeichert). Gezählt sind
Verbindungen mit erkannten Angaben und die Meldungen des Prüfers. Die Sätze 1–3 haben die Regeln mitgeprägt (Fehler im
Erkennen wurden daran behoben) und sind deshalb keine unabhängige Probe; Satz 4 lief danach, mit nur einer späteren
Korrektur („gefunden“ wird gegen den nachgerechneten Wert verglichen).

| Satz | DOI | Verbindungen | Meldungen | davon „nicht prüfbar“ |
|---|---|---|---|---|
| 1 | 10.3390/molecules28237709, 10.3390/molecules28155831, 10.3390/molecules28041579 | 89 | 202 | 15 |
| 2 | 10.3762/bjoc.18.143, 10.3762/bjoc.18.165, 10.3390/molecules26237179, 10.3390/molecules27010247 | 91 | 58 | 8 |
| 3 | 10.3762/bjoc.18.153, 10.3762/bjoc.18.52, 10.3390/molecules26227023, 10.3390/molecules26226948 | 64 | 50 | 21 |
| 4 (Gegenprobe) | 10.3390/molecules29245848, 10.3390/molecules29246048, 10.3762/bjoc.19.143, 10.3762/bjoc.19.122 | 77 | 75 | 21 |

Satz 4, 54 Meldungen mit Aussage: 32 HRMS (berechnet bzw. gefunden; Rechnung aus den im Text stehenden Zahlen),
11 H-Summe/fehlende H, 5 C-Zahl, 3 Reihenfolge, 3 J/Multiplett. Davon **unberechtigt 5 (≈ 9 %)**: 2× H-Summe, weil eine
HRMS-Angabe der falschen Verbindung zugeordnet wurde; 3× „mehr C-Signale“ (als Hinweis), weil C–F-Dubletts als zwei Zahlen
gelistet sind. Beurteilt anhand der Zahlen und Stichproben der Textstellen, nicht jede Meldung einzeln am Artikel.
Bekannte Grenzen: Folgt einer Verbindung eine weitere, die nur eine HRMS-Angabe hat, kann die nächste HRMS falsch
zugeordnet werden; ¹³C-Listen mit ausgeschriebenen C–F-Linien zählen zu hoch.

## Z8 CIF: anomale Dispersion im Pulverdiagramm (25. Dezember 2026)

f′/f″ aus `gemmi.cromer_liberman` (gemmi 0.7.5) für die gewählte Wellenlänge; Test: Handrechnung I(111)/I(200) für
den NaCl-Typ (NaCl, PbS-artig). Berechnet, Cu-Kα1, U = 0,02 Å², Intensitäten in % ohne → mit f′/f″:
NaCl 111/220/222 = 8,3/59,6/17,4 → 8,9/60,1/17,7 (ICDD 05-0628: 13/55/15, die Dispersion erklärt die Abweichung nicht);
PbS (a = 5,936 Å) 111/311 = 98,9/43,6 → 94,0/40,9; CdS (Wurtzit) ändert sich höchstens um 0,8 Punkte.
Rechenzeit Saccharose bis 90° 2θ: 16 → 17 ms je Diagramm. Kein veröffentlichtes Referenzdiagramm eines Schweratom-Stoffs
im Bestand, gegen Messdaten ungeprüft.

## Z2 ¹H-Netzkopf (25. Dezember 2026)

`nmr/h1net.py`: 3 gemittelte Köpfe (256/128, 548 kB, nur numpy) auf den Atommerkmalen des ¹³C-Netzes, Eingabe zusätzlich
der Tabellenwert, Ausgabe dessen Korrektur; nur C–H, ein Wert je C. Training wiederholbar mit `tools/build_h1net.py`
(NMRShiftDB2: 12 098 Moleküle Training, 1 693 Validierung, 3 465 Test, getrennt nach InChIKey-Block). Aufteilung, Varianten
und Abnahmekriterium vor dem Training festgelegt; Wahl nur auf der Validierung (MAE 0,175 ppm), Test einmal.
Äußerer Satz: BMRB Metabolomics (meist D₂O), 612 Einträge, davon 525 nicht in NMRShiftDB2, 519 nach der vorab festgelegten
Fehlerregel (C–H außerhalb −1…12 ppm, ArH < 4,5 oder sp³ > 7,5 ppm). „heute“ = Inkremente + Schalentabelle.

| Satz | C | MAE heute → neu (ppm) | Median | > 0,5 ppm | Deckung ±sd |
|---|---|---|---|---|---|
| innerer Test | 22 499 | 0,227 → **0,175** | 0,108 → 0,090 | 12,5 → **7,6 %** | 67 % |
| BMRB | 6 184 | 0,243 → **0,190** | 0,127 → 0,093 | 13,9 → **9,1 %** | 64 % |
| BMRB ohne Fehlerregel | 6 259 | 0,253 → 0,200 | 0,129 → 0,094 | 14,3 → 9,5 % | 64 % |

Differenz neu − heute, 95 % (Bootstrap über Moleküle): innen MAE −0,055…−0,048 ppm, > 0,5 ppm −5,3…−4,4 Punkte; BMRB
−0,060…−0,047 ppm und −5,6…−4,0 Punkte.

| MAE (ppm) | innen heute → neu | BMRB heute → neu |
|---|---|---|
| Schale 1 | 0,61 → 0,41 | 0,55 → 0,35 |
| Schale 2 | 0,39 → 0,28 | 0,42 → 0,28 |
| Schale 3 | 0,25 → 0,19 | 0,31 → 0,24 |
| Schale 4 | 0,14 → 0,12 | 0,17 → 0,15 |
| sp³ | 0,21 → 0,18 | 0,23 → 0,20 |
| sp²/sp | 0,34 → 0,25 | 0,38 → 0,26 |
| aromatisch | 0,25 → 0,16 | 0,23 → 0,16 |

**Grenzen:** Das ¹³C-Netz hat die Strukturen aus NMRShiftDB2 (auch die Teststrukturen, nur ¹³C-Werte) und NMRexp gesehen;
wie viele BMRB-Stoffe in NMRexp stehen, ist ohne Schlüsselliste nicht feststellbar. Keine Lösungsmittelwahl (NMRShiftDB2
meist ohne Angabe). Einzelne Lagen können schlechter werden: in den 69 publizierten CDCl₃-Lagen (`test_h_predict.py`,
nicht unabhängig) sinkt der MAE 0,088 → 0,063 ppm, aber DMF N–CH₃ liegt bei 2,38 statt 2,96 ppm (Tabelle 2,57). Am Metall
bleibt die Tabelle. OH/NH/SH unverändert.

**Strukturprüfung wie R3:** richtige Struktur vorn 10/10 → 10/10, Paare 40/40 → 40/40. **Rechenzeit** (38 Schweratome):
¹H-Vorhersage 5 → 11 ms, Vergleich von 4 Kandidaten 25 → 49 ms; Programmstart unverändert (Gewichte erst bei Bedarf).

## Z8 Zerfall: Punktwolke beim Zoomen (25. Dezember 2026)

16 384 Kanäle, Fenster 1500×900, offscreen, Zeit je Mausrad-Schritt bis alles gezeichnet ist: Höhe 82 → 26 ms,
Strg+Rad 61 → 28 ms (Median aus 5 × 10 Schritten). Ursachen: pyqtgraph setzte die Punktwolke je Schritt dreimal neu,
und die Breite der y-Achsenbeschriftung änderte sich (zweites Zeichnen). Kein Ausdünnen der Punkte: bei 0,5 px Raster
hätte es nur 28 % der Punkte gespart und die Kanten sichtbar aufgehellt. Gezeichnete Punkte sind unverändert.
