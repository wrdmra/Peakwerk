# Peakwerk: weitere Dateiformate für Drag & Drop (Recherche)

Stand: Recherche per WebSearch/WebFetch, Header-Bytes und Dateigrößen der Beispieldateien per `curl` selbst geprüft
(Abschnitt „Magic" = tatsächlich gelesen). Alles andere ist aus Quellen übernommen; was ich nicht bestätigen konnte,
steht als „nicht bestätigt". Kein Code im Repo geändert, nichts heruntergeladen außer Kopfbytes.

Ist-Stand im Repo (kurz geprüft): `nmr/core.py` Bruker (nmrglue) + JCAMP (`.jdx/.dx/.jcamp`); IR `.csv/.txt/.dpt/.jdx/.dx/.jcamp`;
alle anderen Reiter laufen über `ms.core.read_spectrum` (Textspalten, mzXML). nmrglue ist bereits Abhängigkeit.
Installiert war nmrglue in dieser Sandbox nicht; die Modulliste unten stammt aus dem Quelltext von `jjhelmus/nmrglue` (master).

Wichtigste Vorab-Erkenntnisse:
- **nmrglue kann mehr, als Peakwerk nutzt**: `fileio` enthält `bruker, jcampdx, jeol, nmrml, pipe, rnmrtk, rs2d, simpson, sparky, spinsolve, table, tecmag, varian (=agilent)`
  ([`__init__.py`](https://raw.githubusercontent.com/jjhelmus/nmrglue/master/nmrglue/fileio/__init__.py)). JEOL (.jdf), Varian/Agilent, NMRPipe, Spinsolve, nmrML kommen also ohne neue Abhängigkeit.
- **netCDF**: ANDI/AIA-Dateien sind netCDF **3** (classic), also mit `scipy.io.netcdf_file` lesbar (gcmstools: „can only process CDF version 3 using scipy.io.netcdf",
  [Quelle](https://rnelsonchem.github.io/gcmstools/filetypes.html)). Eine Datei-Stichprobe habe ich nicht gefunden (siehe Chromatographie).
- **Mehrdeutige Endung `.spc`**: Thermo/Galactic SPC (binär, Byte 1 = Versionsbyte `0x4B/0x4C/0x4D`, gelesen: `20 4B ...` bzw. `4B` an Offset 1) **und** Bruker ESP-EPR `.spc` (Gleitkomma-Rohdaten, Begleitdatei `.par` gleichen Namens, kein Header; gelesen: sofort Floats). Unterscheiden: existiert `<name>.par` → ESP-EPR, sonst Galactic.
- **Mehrdeutige `.raw`**: Bruker XRD-RAW beginnt mit `RAW4.00` (gelesen) bzw. `RAW1.01`/`RAW2`; Thermo-MS-RAW und Waters-RAW (Ordner) sind etwas völlig anderes (siehe „weglassen").
- **Mehrdeutige `.0/.1/.0000`**: OPUS (Magic `0A 0A FE FE`, gelesen) – numerische Endungen sonst selten; Magic prüfen, nicht Endung.
- **`.dx/.jdx`**: JCAMP-DX für NMR, IR, MS, UV, Raman usw.; Zuordnung über `##DATA TYPE=` (z. B. `INFRARED SPECTRUM`, `NMR SPECTRUM`, `MASS SPECTRUM`, `UV/VIS SPECTRUM`, `RAMAN SPECTRUM`); bei NMR zusätzlich `##.OBSERVE FREQUENCY`.
- **`.dta`**: Bruker-EPR (BES3T, Begleitdatei `.DSC` mit Zeile `#DESC`, gelesen) **und** Gamry (Textdatei, erste Zeile `EXPLAIN`, gelesen). Unterscheiden über Inhalt der ersten Bytes bzw. Begleitdatei `.DSC`.

Lizenzhinweis zu Testdateien: Der Lizenztext einer Datei steht fast nie an der Datei selbst, sondern am Repo. Ich gebe die Repo-Lizenz an und
vermerke, wo die Dateilizenz „nicht bestätigt" ist. Für automatische Tests im Peakwerk-Repo nur Dateien mit klarer Lizenz einchecken oder zur Laufzeit von raw.githubusercontent.com laden.
LFS-Dateien (galvani) kommen über `media.githubusercontent.com` (200, geprüft), nicht über raw (liefert nur den LFS-Zeiger).

---

## NMR

| Format | Verbreitung | Spezifikation | Ohne neue Abhängigkeit? | Erkennung | Testdatei (Lizenz, Größe) |
|---|---|---|---|---|---|
| **JEOL Delta `.jdf`** | hoch (JEOL-Geräte in vielen Unis) | binär, reverse-engineered, aber in nmrglue umgesetzt (`ng.jeol.read`, `guess_udic`) | **ja**, nmrglue | Magic `JEOL.NMR` an Offset 0 (gelesen), Endung `.jdf` | `epicatechin_1h.jdf` 1,08 MB, CC0 (nmrXiv P33, laut [PROVENANCE.md](https://raw.githubusercontent.com/spectrochempy/spectrochempy_data/master/testdata/nmrdata/PROVENANCE.md)): `https://raw.githubusercontent.com/spectrochempy/spectrochempy_data/master/testdata/nmrdata/jeol/epicatechin_1h.jdf`; auch `epicatechin_cosy.jdf` (2D) und `epicatechin_cosy.jdx` (8,2 MB, NMR-JCAMP) im selben Ordner |
| **Varian/Agilent** (Ordner `*.fid` mit `fid` + `procpar`) | hoch (Altbestand, viele VnmrJ-Geräte) | binär, dokumentiert genug, nmrglue `ng.varian.read(dir)` (alias `ng.agilent`) | **ja** | Ordner enthält `fid` und `procpar` | **keine direkt verlinkbare Datei gefunden**: nmrglue-Tests laden Daten extern (`tests/test_agilent.py` nutzt `DATA_DIR`), spectrochempy hat Agilent nur im Zweig `data-extra` (~300 MB, laut README, Dateiliste nicht geprüft). nicht bestätigt |
| **NMRPipe `.ft1/.ft2/.fid`** | mittel (Biomolekular-NMR) | binär, offen (NMRPipe-Doku), nmrglue `ng.pipe.read` | **ja** | Header-Float an Byte 4 = `2.345` (Bytes `ef ee 6e 4f ...`, gelesen) | `nmrpipe_2d_cosy_example.ft2` 4,2 MB, CC0: `https://raw.githubusercontent.com/spectrochempy/spectrochempy_data/master/testdata/nmrdata/nmrpipe/nmrpipe_2d_cosy_example.ft2` (2D, evtl. zu groß für Tests) |
| **Magritek Spinsolve, nmrML, Tecmag, RS2D** | niedrig bis mittel (Tisch-NMR Spinsolve verbreitet) | nmrglue-Module vorhanden | ja | Ordner/XML-Wurzel `nmrML` | nicht geprüft |
| Bruker TopSpin 1D/2D | bereits unterstützt | | | | |

Bemerkung: Die CC-BY-Bruker-Ordner in `spectrochempy_data/testdata/nmrdata/bruker/tests/nmr/...` (RbNO3, MULTIPLEX, alumina_800C; Namensnennung nötig) sind zusätzliche Bruker-Beispiele (CC BY 4.0, laut PROVENANCE.md).

## IR / Raman / UV-Vis (Spektren, optische Spektroskopie)

| Format | Verbreitung | Spezifikation | Ohne neue Abhängigkeit? | Erkennung | Testdatei |
|---|---|---|---|---|---|
| **JCAMP-DX** (IR, Raman, UV/Vis, MS, Chrom.) | sehr hoch als Austauschformat | offen, IUPAC | ja (Text; für IR schon vorhanden, Leser nur verallgemeinern: `##XYDATA=(X++(Y..Y))` mit DIF/DUP-Kompression, `##PEAK TABLE`) | `##TITLE=` / `##JCAMP-DX=` in Zeile 1; Methode über `##DATA TYPE=` | cheminfo/jcamp-data-test, **MIT** (Repo): `.../cheminfo/jcamp-data-test/main/data/ir/ethylbenzene.jdx` 19,6 KB (Coblentz-Daten; Kopf nennt „Collection (C) 2009 … U.S. Secretary of Commerce", Dateilizenz daher nicht eindeutig), `.../data/mass/ethylbenzene_ei.jdx` 535 B. UV/Raman-Beispiele: `hxhc/jcamp` (Ordner `uvvis_spectra`, `raman_spectra`, `jcamp-dx.org_official_test_data`; Lizenz der Daten laut Suchtreffer „aus frei verfügbaren Datenbanken", **nicht bestätigt**) |
| **Thermo/Galactic SPC `.spc`** | hoch (viele Geräte: Raman, NIR, FT-IR, UV, Shimadzu, auch Chromatogramme) | **offen dokumentiert** (Thermo Galactic SDK „A Brief Guide to SPC File Format", [Wikipedia](https://en.wikipedia.org/wiki/SPC_file_format)) | **ja**, `struct`+numpy (alte und neue Variante, evenly/XY, Mehrfach-Subfiles) | Byte 1 = Version `0x4B` (neues LSB-Format), `0x4C`, `0x4D`; Endung mehrdeutig mit ESP-EPR | `rohanisaac/spc`, **GPL-3.0** (Repo): `https://raw.githubusercontent.com/rohanisaac/spc/master/test_data/RAMAN.SPC` 15,3 KB, `Ft-ir.spc` 8,1 KB, `nir.spc` 58 KB, `ms.spc` 2,4 KB. GPL gilt für Testdaten vermutlich nicht automatisch, ist aber unklar; Alternative: `spectrochempy_data/testdata/galacticdata/*.SPC` (BENZENE, TOLUENE, HCL, … Lizenz des Repos **nicht bestätigt**, kein LICENSE im Root gefunden) |
| **Bruker OPUS binär `.0 .1 …`** | sehr hoch (jedes Bruker-FTIR) | **proprietär**, nur reverse-engineered (brukeropus MIT, opusreader2, brukeropusreader bestätigen: Format nicht offen) | machbar ohne Abhängigkeit: Blockverzeichnis (Typ/Länge/Offset), Parameterblöcke, `AB`/`SCRM`/`TRM` Datenblöcke als float32 + FXV/LXV/NPT. ca. 150 Zeilen | Magic `0A 0A FE FE` (gelesen) | `spectrochempy_data/testdata/irdata/OPUS/test.0000` 65,7 KB, `background.0` 34 KB (Lizenz **nicht bestätigt**). Die R-Pakete opusreader2/opusreader liefern weitere (`inst/extdata`), Lizenz nicht geprüft |
| **Thermo OMNIC `.spa`/`.spg`** | hoch | proprietär, reverse-engineered (spectrochempy `read_omnic`) | möglich, aber nicht trivial; nicht geprüft | `Thermo Nicolet`-Kennung am Anfang (nicht selbst geprüft → nicht bestätigt) | `spectrochempy_data/testdata/irdata/nh4y-activation.spg` 4,96 MB (Serie, zu groß); kleine `.spa`: nicht bestätigt |
| **PerkinElmer `.sp`** | mittel (Spectrum-Software, FTIR + UV/Vis Lambda) | proprietär, reverse-engineered | möglich (Blöcke), nicht geprüft; Hinweis: PE exportiert auch ASCII-`.sp` (Kopf `PE IR`-Text), das ist Text | Magic `PEPE` (gelesen: `PEPE2D constant interval`) | `spectrochempy_data/testdata/irdata/perkinelmer/spectra.sp` 28 KB (Lizenz **nicht bestätigt**) |
| **Renishaw WiRE `.wdf`** | mittel (Raman, verbreitet) | proprietär, reverse-engineered (py-wdf-reader u. a.) | möglich (Blöcke `WDF1`, `DATA`, `XLST`, `ORGN`, …), Aufwand mittel-hoch | Magic `WDF1` (gelesen) | `spectrochempy_data/testdata/ramandata/wire/sp.wdf` 75 KB (Einzelspektrum), `line.wdf` 1,2 MB (Lizenz **nicht bestätigt**) |
| **Horiba LabSpec `.txt`** | hoch (Raman) | Text, tabulär | ja, schon über Textleser (Kopfzeilen mit `#`) | Textkopf | `spectrochempy_data/testdata/ramandata/labspec/*.txt` (Lizenz nicht bestätigt) |
| Agilent/Cary-UV-Exporte | hoch | CSV (Kopfzeile + Spaltenpaar, Fußzeile mit Meta) | ja, nur Robustheit des Textlesers (Fußzeilen ignorieren) | Textkopf | keine Datei gefunden, nicht bestätigt |
| JASCO `.jws` (CD, UV, FTIR) | hoch (CD-Spektropolarimeter) | OLE2-Verbund, reverse-engineered (jwsProcessor/jws2txt, PRONOM-Eintrag) | **nur mit OLE-Leser**: `olefile` (BSD-2) oder eigener OLE-Parser (aufwendig) | OLE2-Magic `D0 CF 11 E0 A1 B1 1A E1`, Endung `.jws` | Fixtures in nirs4all-formats erwähnt (CD-1500, 1501 Punkte); eigene Datei-URL nicht bestätigt |
| JASCO Text-Export | hoch | Text mit Kopf (`TITLE`, `XUNITS`, `FIRSTX`, …, `XYDATA`) | ja | `TITLE` + `XYDATA`, ähnlich JCAMP-ähnlich | `jasco_parser` (PyPI) behandelt das; Beispiel-URL nicht bestätigt |

## Massenspektrometrie

| Format | Verbreitung | Spezifikation | Ohne neue Abhängigkeit? | Erkennung | Testdatei |
|---|---|---|---|---|---|
| **mzML** (+ indexedmzML, `.mzML.gz`) | sehr hoch (Standard, msconvert-Ausgabe) | **offen** (HUPO-PSI, XML + CV-Terme; Peaks base64, optional zlib, 32/64 bit) | **ja**, `xml.etree` + `base64` + `zlib` + numpy (ähnlich schon bei mzXML) | XML-Wurzel `<mzML>` oder `<indexedmzML>` | pyteomics, **Apache-2.0** (Repo): `https://raw.githubusercontent.com/levitsky/pyteomics/master/tests/test.mzML` 445 KB, `tiny.pwiz.1.1.mzML` 25 KB. Datei-spezifische Lizenz nicht gesondert angegeben |
| **MGF** (Mascot Generic Format) | hoch (MS/MS-Peaklisten) | Textformat, de-facto offen | ja (`BEGIN IONS … END IONS`, `m/z intensity`) | `BEGIN IONS` | `.../levitsky/pyteomics/master/tests/test.mgf` 504 B (Apache-2.0 Repo) |
| mzXML | schon unterstützt | | | `<mzXML` (gelesen) | `.../pyteomics/master/tests/test.mzXML` 16,7 KB |
| JCAMP-DX MS | niedrig-mittel | offen | ja (siehe oben) | `##DATA TYPE=MASS SPECTRUM` | `cheminfo/jcamp-data-test/.../mass/ethylbenzene_ei.jdx` 535 B (MIT) |
| NIST/MSP, `.msp` | mittel (Bibliotheken) | Text | ja | `Name:` / `Num Peaks:` | nicht geprüft |
| Agilent `.d` (MassHunter/ChemStation-Ordner) | hoch | proprietär (`.ms`, `MSProfile.bin`, `MSPeak.bin`) | nur mit eigenem reverse-engineertem Leser; Referenz „rainbow" ist GPL-3/LGPL, also nicht einbindbar | Ordner `*.d` | rainbow: keine Beispiel-URL bestätigt |
| Thermo `.raw` | sehr hoch | proprietär, offizielle Bibliothek nur .NET/Windows-DLL (RawFileReader, EULA) | **nein** | Magic nicht selbst geprüft | – |

## Chromatographie

| Format | Verbreitung | Spezifikation | Ohne neue Abhängigkeit? | Erkennung | Testdatei |
|---|---|---|---|---|---|
| **AIA/ANDI `.cdf`** (netCDF classic) | mittel-hoch (Exportformat fast aller GC/HPLC-Systeme) | offen (ASTM E1947, netCDF-3, feste Variablennamen, z. B. `ordinate_values`, `actual_delay_time`, `actual_sampling_interval`, `retention_unit`; für MS `point_number`, `scan_number`) | **ja**, `scipy.io.netcdf_file` (nur netCDF3, hier ausreichend) | Magic `CDF\x01` (classic) bzw. `CDF\x02` (64-bit); `\x89HDF` = netCDF4 → ablehnen mit Hinweis | **keine Fremddatei gefunden**. Für Tests Datei synthetisch mit `scipy.io.netcdf_file` im Test erzeugen. Referenz für Variablen: [pyms ANDI](https://pymassspec.readthedocs.io/en/latest/_modules/pyms/GCMS/IO/ANDI.html), [chromConverter](https://ethanbass.github.io/chromConverter/reference/read_cdf.html) |
| Agilent ChemStation `.ch`/`.D`-Ordner | sehr hoch | proprietär, reverse-engineered | möglich (Header + Delta-kodierte int16/int32), Aufwand mittel; Referenz rainbow GPL, nicht kopierbar | Magic nicht selbst geprüft (nicht bestätigt) | keine Datei bestätigt |
| Waters `.raw`-Ordner (`_CHRO*.DAT`, `_FUNC*.DAT`) | hoch | proprietär | nur reverse-engineered | Ordner `*.raw` | nicht bestätigt |
| Thermo Chromeleon, Clarity `.prm` | mittel | proprietär | nein/aufwendig | – | – |
| Text/CSV-Export (Empower, ChemStation Report) | sehr hoch | Text | schon vorhanden | – | – |

## Thermoanalyse (TGA/DSC)

| Format | Verbreitung | Spezifikation | Ohne neue Abhängigkeit? | Erkennung | Testdatei |
|---|---|---|---|---|---|
| Netzsch `.ngb-*` | hoch | proprietär, reverse-engineered (pyNGB, Zip mit binären Streams) | aufwendig | Zip-Magic `PK` | keine bestätigt |
| **Netzsch/TA TRIOS/Mettler/PerkinElmer Text-Export** | hoch | Text (Kopf mit Metadaten, Tabs; TA Q500 UTF-16) | ja, Erweiterung des Textlesers (Encoding UTF-16 erkennen, Kopf/„Segment"-Zeilen) | Kopfzeile: pyTGA erkennt Hersteller aus erster/zweiter Zeile | `pyTGA` (MIT) hat Beispieldaten im Ordner `manufacturers`; konkrete URL **nicht bestätigt** |
| TA `.tri` (TRIOS) | mittel | proprietär | nein | – | – |

## PXRD / Röntgen

| Format | Verbreitung | Spezifikation | Ohne neue Abhängigkeit? | Erkennung | Testdatei |
|---|---|---|---|---|---|
| **PANalytical `.xrdml`** | sehr hoch | **offen** (XML, Schema auf Malvern-Panalytical-Seite) | **ja**, `xml.etree`: `<positions axis="2Theta">` mit `startPosition/endPosition`, `<intensities>` / `<counts>`, `<commonCountingTime>` | XML-Wurzel `xrdMeasurements` mit Namespace `http://www.xrdml.com/XRDMeasurement/1.x` (gelesen) | FAIRmat nomad-measurements, **Apache-2.0**: `https://raw.githubusercontent.com/FAIRmat-NFDI/nomad-measurements/main/tests/data/xrd/XRD-918-16_10.xrdml` 25 KB; `m54313_om2th_10.xrdml` 18,5 KB (Omega-2Theta-Scan, Achtung: kein reines 2θ-Pulver) |
| **Rigaku `.rasx`** | hoch (neue Rigaku-Geräte) | Zip mit Textdateien (Profile als Text), reverse-engineered/kaum dokumentiert | **ja**, `zipfile`+Text, mittel | Zip-Magic `PK`, Eintrag `Data0/Profile0.txt` (nicht selbst geprüft → nicht bestätigt) | `.../nomad-measurements/main/tests/data/xrd/TwoTheta_scan_powder.rasx` 34,6 KB (Apache-2.0 Repo) |
| Rigaku `.ras` (alt) | hoch (Altbestand) | Text, Blöcke `*RAS_DATA_START … *RAS_DATA_END`, 3 Spalten | ja (Text) | Zeile `*RAS_DATA_START` / `*RAS_HEADER_START` | keine Datei bestätigt |
| **Bruker `.brml`** | hoch (D8, D2) | Zip mit XML (`RawData0.xml`, `<DataRoutes>`/`<Datum>`), reverse-engineered | **ja**, `zipfile` + `xml.etree`, mittel (laut GSAS-II-Mailingliste „zip file full of xml") | Zip-Magic `PK` (gelesen) | `.../nomad-measurements/main/tests/data/xrd/23-012-AG_2thomegascan_long.brml` 652 KB (Apache-2.0 Repo) |
| Bruker `.raw` (V1–V4) | hoch | binär, Bruker-Doku öffentlich (Version 4), xylib/GSAS-II lesen | ja (`struct`), Aufwand mittel; mehrdeutige Endung | Magic `RAW4.00` / `RAW1.01` / `RAW2` (gelesen: `RAW4.00`) | `.../nomad-measurements/main/tests/data/xrd/TwoTheta_scan_scrambled.raw` 58 KB (Name „scrambled": Datei evtl. verändert, Inhalt nicht geprüft) |
| GSAS `.gsa`, `.gda`, UXD, `.xy/.xye` | niedrig-mittel | Text | ja | – | `.xye` entspricht `.xy` mit 3. Spalte; Datei nicht geprüft |

## EPR

| Format | Verbreitung | Spezifikation | Ohne neue Abhängigkeit? | Erkennung | Testdatei |
|---|---|---|---|---|---|
| **Bruker BES3T `.DSC` + `.DTA`** | sehr hoch (Elexsys, E580, EMXnano) | gut dokumentiert (EasySpin-Doku, Header Schlüsselwörter `XPTS`, `XMIN`, `XWID`, `IKKF`, `BSEQ`, `IRFMT`, `XUNI`, `MWFQ`) | **ja**, `numpy.fromfile` mit Endianness aus `BSEQ` (BIG/LIT), `IKKF` REAL/CPLX, `IRFMT` D=float64 | Text `#DESC` in `.DSC` (gelesen), Begleitdatei | epyrtools, **MIT**: `https://raw.githubusercontent.com/BertainaS/epyrtools/main/examples/data/130406SB_CaWO4_Er_CW_5K_20.DSC` 2,7 KB + `.DTA` 8,2 KB (1D-CW, gelesen: `BSEQ BIG`, `IKKF REAL`); `Hyscore.DSC/.DTA` 4,5 KB/1 MB (2D) |
| **Bruker ESP/WinEPR `.par` + `.spc`** | mittel (EMX/ESP, Altbestand) | `.par` Text (Schlüssel wie `JEX`, `HCF`, `HSW`, `MF`), `.spc` rohe float32 | ja, mittel | Begleitdatei `.par`; **Achtung Konflikt mit Galactic-`.spc`** | `.../epyrtools/main/examples/data/CuSO4_001.par` 365 B + `CuSO4_001.spc` 4 KB (MIT) |
| ASCII-Exporte (Xepr/WinEPR) | hoch | Text | schon vorhanden | – | – |
| JEOL/Magnettech `.spe`, `.xml` | niedrig | nicht geprüft | – | – | – |

## Cyclovoltammetrie

| Format | Verbreitung | Spezifikation | Ohne neue Abhängigkeit? | Erkennung | Testdatei |
|---|---|---|---|---|---|
| **Gamry `.DTA`** | hoch | Text (Tab, `EXPLAIN`, `TAG CV`, `CURVE1 TABLE` mit Spalten `Pt T Vf Im …`), dokumentiert in Gamry-Technote | **ja**, Parser ~60 Zeilen (Tabs, mehrere `CURVEn`-Tabellen, Dezimalpunkt) | erste Zeile `EXPLAIN` (gelesen) | bcliang/gamry-parser, **MIT**: `https://raw.githubusercontent.com/bcliang/gamry-parser/master/tests/data/cv_data.dta` 5,6 KB; `cv_data_incompleteheader.dta` |
| **BioLogic EC-Lab `.mpt`** (Text) | hoch | Text mit Kopf (`Nb header lines : N`, Codierung cp1252/latin-1), Tabs, Spalten `Ewe/V`, `<I>/mA` | **ja** (Tabellenleser, Kopfzeilenanzahl aus Zeile 2) | `EC-Lab ASCII FILE` in Zeile 1 (nicht selbst gelesen, da LFS-Zeiger; Beschreibung aus galvani → nicht bestätigt) | galvani (GPL-3, Daten teils CC-BY-4.0 per `.license`): `https://media.githubusercontent.com/media/echemdata/galvani/master/tests/testdata/CV_C01.mpt` 1,1 MB (media-URL geprüft: HTTP 200, 1.103.005 B; Dateilizenz laut `.license`-Dateien teils CC-BY-4.0, für diese Datei nicht bestätigt) |
| BioLogic `.mpr` (binär) | hoch | proprietär, reverse-engineered (galvani GPL) | nur mit viel Aufwand | – | `.../galvani/.../CV_C01.mpr` (LFS) |
| CH Instruments `.txt` | hoch | Text (Kopf + `Potential/V, Current/A`) | ja | Zeilen `Cyclic Voltammetry` / `File:` | keine Datei bestätigt |
| Autolab/Metrohm `.txt/.csv`, PalmSens `.pssession` | mittel | Text bzw. (pssession: JSON in UTF-16) | Text ja | – | nicht geprüft |

## Fluoreszenz / Lebensdauer (Decay), PL, DLS, CD

| Format | Verbreitung | Spezifikation | Ohne neue Abhängigkeit? | Erkennung | Testdatei |
|---|---|---|---|---|---|
| PicoQuant `.phu` (Histogramm) / `.ptu` (Zeitmarken) | hoch bei TCSPC (FluoTime, MicroTime) | Format offen (PicoQuant GitHub „Time-Tagged-File-Format-Demos") | `.phu` machbar mit `struct` (Tag-Header), aber Aufwand mittel; `.ptu` Rohdaten braucht TTTR-Histogrammierung → nein. `ptufile` (BSD) wäre eine Abhängigkeit | Magic `PQHISTO` bzw. `PQTTTR` (aus Doku, nicht selbst geprüft) | `ptufile` Beispielname `FLIM.ptu`; `.phu`-Datei **nicht bestätigt** |
| Horiba FluoroEssence/DataStation, Edinburgh FLS `.txt/.csv`/`.fl` | hoch | Text-Exporte, `.fl` proprietär | Text ja | Textkopf | keine Datei bestätigt |
| Malvern Zetasizer `.dts`/`.zsd` | hoch | proprietär; Export als `.txt/.xlsx` ist das übliche | Text/Excel-Export schon bzw. Excel: nein | – | nicht bestätigt |
| Anton Paar Litesizer | mittel | Export CSV/xlsx | nicht bestätigt | – | – |
| Applied Photophysics Chirascan `.csv/.pcd`, JASCO CD | mittel | Text-Export | Text ja | – | nicht bestätigt |

Excel (`.xlsx`) als Austauschformat von Zetasizer/Chirascan/Mettler: bräuchte `openpyxl` (MIT) – oder ZIP+XML von Hand (aufwendig); nicht empfohlen.

## Einkristall (nur Vollständigkeit)
CIF, SHELX bereits unterstützt, gemmi vorhanden. Bruker `.p4p`, `.sfrm`, Rigaku `.crystalclear`: Rohdaten, keine Auswertung in Peakwerk sinnvoll.

---

# Empfehlung

Nach Aufwand/Nutzen sortiert, alle ohne neue Abhängigkeit.

## Jetzt umsetzen (priorisiert)

1. **NMR: JEOL `.jdf`, Varian/Agilent-Ordner, NMRPipe** – nmrglue kann sie schon (`ng.jeol.read`, `ng.varian.read`, `ng.pipe.read`); nur Erkennung + `guess_udic` an `Spectrum` anbinden. Größter Nutzen, kleinster Aufwand. Testdatei: CC0-JEOL-JDF (1 MB). Varian: keine Testdatei, im Test synthetisch mit `ng.varian.write` erzeugen.
2. **MS: mzML (+ `.gz`) und MGF** – reiner Stdlib-Code analog zu mzXML. Test: pyteomics `test.mzML`, `tiny.pwiz.1.1.mzML`, `test.mgf` (Apache-2.0-Repo).
3. **JCAMP-DX verallgemeinern** (UV/Vis, Raman, MS, Chromatographie über `##DATA TYPE=`) – der IR-Leser besteht schon. Test: cheminfo (MIT).
4. **PXRD: PANalytical `.xrdml`, Bruker `.brml`, Rigaku `.rasx`/`.ras`** – `xml.etree`/`zipfile`/Text; Testdateien (Apache-2.0-Repo) liegen vor (xrdml, brml, rasx). Bruker `.raw` (V4) als zweite Welle.
5. **EPR: Bruker BES3T `.DSC/.DTA`** (plus ESP `.par/.spc` danach) – `numpy.fromfile`; MIT-Testdateien vorhanden. Für Drag & Drop beide Dateien einer Gruppe behandeln.
6. **CV: Gamry `.DTA`, BioLogic `.mpt`** – Textparser; Tests: gamry-parser (MIT), galvani-`.mpt` via media-URL.
7. **IR/Raman/UV: Thermo/Galactic `.spc`** – offen dokumentiert, `struct`+numpy; Tests: rohanisaac/spc (GPL-Repo, kleine Dateien) oder galacticdata (Lizenz unklar). Vor dem Einchecken Lizenz klären, sonst nur zur Laufzeit laden.
8. **Chromatographie: AIA/ANDI `.cdf`** (netCDF3 über `scipy.io.netcdf_file`) – offen; aber keine Fremd-Testdatei gefunden → synthetische Testdatei mit scipy schreiben.
9. **IR: Bruker OPUS binär** – sehr verbreitet, aber reverse-engineered; wertvoll, weil heute nur der DPT-Export geht. Testdatei: `test.0000` (Lizenz des Repos unbestätigt, daher Laufzeit-Download oder eigene Datei).

## Später / bedingt
- Renishaw `.wdf`, PerkinElmer `.sp`, Thermo `.spa` (reverse-engineered, mittlerer Aufwand, Testdateien nur aus spectrochempy_data mit unklarer Lizenz).
- Textexport-Robustheit: TA/TRIOS (UTF-16), Mettler, Netzsch, Cary, Horiba LabSpec, Rigaku `.ras`, CH Instruments.
- Thermo `.phu` (PicoQuant) – machbar, aber ohne Testdatei.

## Besser weglassen
- **Thermo `.raw`, Waters `.raw`, Agilent `.d`, Thermo Chromeleon, Bruker `.baf/.tdf`**: proprietär, ohne offizielle Spezifikation oder nur mit Windows-DLL; Referenzimplementierungen (rainbow) sind GPL → nicht übernehmbar.
- **Netzsch `.ngb-*`, TA `.tri`, BioLogic `.mpr`**: proprietär/reverse-engineered, Referenz-Parser GPL, wenig Gewinn, da Textexport üblich.
- **JASCO `.jws`**: OLE2-Container, bräuchte `olefile` (BSD-2, PyInstaller unkritisch) oder eigenen Parser; nur lohnend, wenn CD-Nutzer das fordern. Textexport reicht.
- **Zetasizer `.dts/.zsd`, Anton Paar, Horiba `.fl`**: proprietär, keine Testdatei.
- **PicoQuant `.ptu`** (Zeitmarken): braucht TTTR-Auswertung, `ptufile` als Abhängigkeit.
- **netCDF4/HDF5 (`.cdf` mit `\x89HDF`)**: `scipy` kann es nicht; `h5py`/`netCDF4` als neue Abhängigkeit unnötig → nur mit Fehlermeldung ablehnen.
- **Excel `.xlsx`** als Eingabe: neue Abhängigkeit nötig.

## Drag-&-Drop-Erkennung (Vorschlag: erst Magic/Inhalt, dann Endung)

| Merkmal | Reiter |
|---|---|
| Magic `JEOL.NMR`; Ordner mit `fid`+`procpar`; Ordner mit `fid`/`ser`+`acqus`; NMRPipe-Header | NMR |
| `0A 0A FE FE` | IR (OPUS) |
| `.spc` mit Byte 1 ∈ {`4B`,`4C`,`4D`} und ohne `.par` | IR/Raman/UV (Galactic; Methode per Wellenzahl-/Wellenlängen-Typ im Header) |
| `.spc` + `.par` | EPR (ESP) |
| `WDF1` | Raman |
| `PEPE` | IR/UV (PerkinElmer) |
| `.DSC` mit `#DESC` (+ `.DTA`) | EPR |
| `.dta`/`.DTA` mit erster Zeile `EXPLAIN` | CV (Gamry) |
| `EC-Lab ASCII FILE` | CV (BioLogic) |
| XML-Wurzel `mzML`/`indexedmzML`/`mzXML`, `BEGIN IONS` | MS |
| XML mit `xrdMeasurements`; Zip mit `RawData0.xml`; `RAW4.00`; `*RAS_` | PXRD |
| `CDF\x01` | Chromatographie |
| `##JCAMP-DX=` → `##DATA TYPE=` | NMR / IR / MS / UV / Raman (siehe oben) |
| Reiner Text (csv/txt/dat/asc) | Reiter der aktuellen Seite (Fallback; nicht automatisch erkennbar) |

Rückfragen an den Nutzer lohnen sich nur beim Fallback „reiner Text" und bei `.spc` ohne Header-Kennung.

## Quellen (Auswahl)
- nmrglue: https://github.com/jjhelmus/nmrglue (`nmrglue/fileio/__init__.py`, `jeol.py`, `tests/test_jeol.py`); Docs https://nmrglue.readthedocs.io
- spectrochempy_data: https://github.com/spectrochempy/spectrochempy_data (PROVENANCE.md für CC0/CC-BY der NMR-Daten)
- SPC: https://github.com/rohanisaac/spc , https://en.wikipedia.org/wiki/SPC_file_format , https://specio.readthedocs.io/en/latest/format_spc.html
- OPUS: https://github.com/joshduran/brukeropus (MIT), https://spectral-cockpit.github.io/opusreader2/ (Format proprietär)
- pyteomics: https://github.com/levitsky/pyteomics (Apache-2.0)
- XRD: https://github.com/FAIRmat-NFDI/nomad-measurements (Apache-2.0), https://github.com/wojdyr/xylib, GSAS-II-Mailingliste zu brml: https://mailman.aps.anl.gov/pipermail/gsas-ii/2022/000523.html
- EPR: https://easyspin.org/documentation/eprload.html , https://github.com/BertainaS/epyrtools (MIT)
- CV: https://github.com/bcliang/gamry-parser (MIT), https://github.com/echemdata/galvani (GPL-3.0)
- JCAMP: https://github.com/cheminfo/jcamp-data-test (MIT), https://github.com/hxhc/jcamp , https://iupac.org/what-we-do/digital-standards/jcamp-dx/
- ANDI/netCDF: https://rnelsonchem.github.io/gcmstools/filetypes.html , https://pymassspec.readthedocs.io/en/latest/_modules/pyms/GCMS/IO/ANDI.html
- Chromatographie-Referenz: https://github.com/evanyeyeye/rainbow (GPL/LGPL), Thermo-Analyse: https://pytga.readthedocs.io
- JASCO: https://nirs4all-formats.readthedocs.io/en/latest/formats/jasco-jws.html , https://github.com/vhernandez/jwsProcessor
- PicoQuant: https://www.cgohlke.com/docs/ptufile/ (BSD-3), https://github.com/harripd/phconvert (MIT)

## Dateien mit mehreren Messungen (Stand Y5)

Öffnet man eine solche Datei von Hand, fragt „Messung wählen“ (PXRD, MS, EPR, OPUS) bzw. eine Liste im Inspektor
(UV/Vis, HPLC/GC). Die Wahl steht in Sitzung, Projektkopie und „Proben vergleichen“ (PXRD, OPUS, UV/Vis, HPLC/GC).
Ohne Oberfläche (Messreihe, Übersicht) gilt die erste.

| Format | Mehrere Messungen | Geprüft an |
|---|---|---|
| `.xrdml` | jedes `scan` je `xrdMeasurement` | gebaut (echte Datei: ein Scan) |
| `.brml` | jede `RawData*.xml` und `DataRoute` mit 2θ und Zähler | gebaut aus der echten Datei |
| `.ras`, `.rasx` | jeder `*RAS_INT_START`-Block bzw. `Data<i>/Profile<i>.txt` | gebaut |
| MGF, JCAMP-DX MS | jeder `BEGIN IONS`- bzw. `##TITLE`-Block mit Peaktabelle (NTUPLES nicht) | gebaut |
| EPR BES3T / ESP | `YPTS` bzw. `SSX`×`SSY` Spuren (ESP-2D-Parameter ungeprüft) | gebaut |
| Bruker OPUS | jeder Absorbanzblock mit Parameterblock (3D-Serien nicht) | gebaut |
| SPC | Unterspektren: UV/Vis wählbar (höchstens 200); IR und Raman zeigen das erste und nennen die Zahl | gebaut |
| AIA `.cdf`, Tabellen | zweidimensionales `ordinate_values`; Paare Zeit/Signal (Kopf „time“, „(min)“ …) | gebaut |

`.uxd` und Bruker `.raw` werden weiterhin nicht als Gerätedatei gelesen.

**Abschwächer (PXRD).** `.xrdml`: `<counts>` sind abgeschwächte Impulse und werden mit `beamAttenuationFactors`
multipliziert, `<intensities>` gelten als korrigiert. `.brml`: Die gespeicherten Werte sind schon mit `AbsorptionFactor`
multipliziert (an `tests/data` nachgerechnet: Wert/Faktor ganzzahlig an allen 29 Punkten mit 8,3). In beiden Fällen
σ = √N·Faktor mit N = gezählte Impulse. `.ras`/`.rasx`: Keine Formatbeschreibung sagt, ob die dritte Spalte schon
angewendet ist; der Faktor wird deshalb nur gemeldet. Quelle für `.xrdml` und `.brml` (Gegenprobe an echten Dateien):
<https://github.com/yue-here/rietx/blob/main/tests/data/README.md>.

## Datenpaket für Archive (Z7)

Vorgaben (Stand Dezember 2026, nur gelesen, nichts hochgeladen):
- nmrXiv: Probenordner mit Bruker-Experimentordnern (oder JCAMP-DX), Struktur als .mol/.sdf im Probenordner.
  <https://docs.nmrxiv.org/submission-guides/data-model/project.html> (Seite zur Ordnerstruktur selbst nicht erreichbar).
- Chemotion Repository: NMR als Bruker-ZIP oder JCAMP-DX; IR/Raman/XRD/UV/CV JCAMP-DX; MS mzML/JCAMP-DX; Molfile.
  <https://knowledgebase.nfdi4chem.de/knowledge_base/docs/chemotion_repository/>
- RADAR4Chem: alle Formate, Metadaten nach DataCite beim Hochladen, Registrierung nötig.
  <https://knowledgebase.nfdi4chem.de/knowledge_base/docs/radar4chem/>

Paket (ZIP oder Ordner): `README.txt`, `pruefsummen.sha256`, je Probe `<n>/` (Bruker unverändert), `<methode>/` (übrige
Rohdateien), `kurven/` (CSV; JCAMP-DX für NMR, IR, Raman, UV, PXRD, MS), `struktur.mol`/`.smi`, `kennwerte.csv`,
`einstellungen.json`. Nicht geprüft: Annahme durch die Archive selbst.
