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
