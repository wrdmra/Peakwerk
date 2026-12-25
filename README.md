# Peakwerk – Spektrenauswertung für den Laboralltag

Desktop-Programm (Windows) für NMR-, IR-, UV/Vis-, Fluoreszenz- und Massenspektren, Chromatogramme (HPLC/GC), Thermoanalyse (TGA/DSC), Pulverdiffraktogramme (PXRD), Cyclovoltammogramme (CV) Lumineszenz-Abklingkurven (Lebensdauer), EPR-, Raman- und CD-Spektren, DLS-Messungen (Partikelgröße) sowie Einkristallstrukturen (CIF). Baut auf [wrdmra/nmr](https://github.com/wrdmra/nmr)
(Bruker-Verarbeitung) und [wrdmra/ir](https://github.com/wrdmra/ir) (IR-Analyse) auf.

Der [Prüfbericht für Version 1.0.0](docs/VALIDIERUNG.md) beschreibt Referenzdaten, Sollwerte,
Fehlergrenzen und die Grenzen der Aussagekraft für alle 15 Methodenbereiche.

Die [Roadmap](docs/ROADMAP.md) beschreibt die geplanten Verbesserungen und ihre Abnahmetests; abgeschlossen sind [Y1–Y8](docs/ROADMAP_Y1-Y8.md), [X1–X9](docs/ROADMAP_X1-X9.md), [W1–W8](docs/ROADMAP_W1-W8.md), [V1–V9](docs/ROADMAP_V1-V9.md), [R1–R10](docs/ROADMAP_R1-R10.md), [ROADMAP_2026.md](docs/ROADMAP_2026.md) (1.7.0–3.21.0) und der [Molekül-Arbeitsplatz M1–M7](docs/ROADMAP_MOLEKUEL.md).

## Herunterladen

Für Windows stehen [Installer und portable ZIP-Datei im neuesten Release](https://github.com/wrdmra/Peakwerk/releases/latest) bereit.

- `peakwerk-setup.exe` – Installer (ohne Administratorrechte, Startmenü, optional Desktop-Symbol, öffnet `.aprog`-Dateien per Doppelklick),
- `peakwerk-windows.zip` – portable Version: entpacken, `peakwerk\peakwerk.exe` starten.
- **Updates:** Einmal am Tag fragt Peakwerk beim Start GitHub nach einer neuen Version (abschaltbar unter Menü → Hilfe). **Jetzt installieren** in
  der Statuszeile oder Menü → Hilfe → „Nach Updates suchen …“ lädt sie, prüft die Prüfsumme, installiert und startet neu; ungespeicherte
  Arbeit wird vorher abgefragt. Nur mit dem Installer; die ZIP-Fassung zeigt den Link zur Release-Seite.

## Strukturaufklärung (Strg+Umschalt+K)

1. Im NMR-Reiter ein Experiment der gewünschten Probe auswählen. Die Zuordnung läuft über den gemeinsamen
   Elternordner. Bei mehreren Spektren desselben Kerns wird das aktive verwendet oder der Kern ausgelassen.
   Ohne vorhandene Multipletts oder Peaks wertet der Vergleich die 1D-Spektren vorübergehend aus.
2. IR-Spektrum analysieren. Im MS-Reiter bei Bedarf die neutrale Summenformel oder das gemessene m/z mit
   passendem Ion und Toleranz eintragen. Im **Menü → Probe → Strukturaufklärung** prüfen, ob alle aktivierten
   Messungen zur selben Probe gehören. Fremde Messungen abwählen.
3. Kandidaten ergänzen, etwa `CCO Ethanol` und `COC Dimethylether`, jeweils eine Zeile. **Strukturen vergleichen**
   aktualisiert die Tabelle. Eine Zeile auswählen, um Messwerte, offene Zuordnungen und Abweichungen zu sehen.
   Eigene Eingabezeilen bleiben in der Auswertung gespeichert. **Vergleich kopieren** übernimmt alle Befunde.

Zur Auswahl stehen 26 Beispiele und SMILES aus den lokalen NMR- und IR-Bibliotheken. Aus Formel oder
HRMS erzeugt das Programm zusätzlich offenkettige gesättigte Alkohole, Ether, Aldehyde, Ketone,
Carbonsäuren und Ester mit bis zu sechs C-Atomen. Andere Strukturen als SMILES eingeben.
Der Vergleich unterstützt einzelne neutrale organische Moleküle ohne Klammeratome und unterscheidet
keine Stereoisomere. Eine vollständige Isomerensuche findet nicht statt.

Zuerst zählt die Zahl der Abweichungen von Formel und HRMS-Toleranz. Danach zählt der Mittelwert
der Trefferanteile von ¹H, ¹³C und IR, soweit auswertbar. Bei NMR zählen passende Umgebungen im groben
Verschiebungsbereich, bei ¹H auch einfache Aufspaltungen und manuell kalibrierte H-Zahlen. Zusätzliche
Signale und fehlende Umgebungen senken den Anteil. IR vergleicht grobe Gruppen ab p = 0,5.
Bereits markierte HSQC-, HMBC- und COSY-Kreuzpeaks liefern zusätzliche Hinweise zur Verknüpfung.
Sie ändern die Reihenfolge nur mit **2D bewerten**. Die Spalte „ohne 2D“ zeigt dann den bisherigen Platz.
Gleichstände bleiben sichtbar.

Der Reiter **Übersicht** ordnet die Befunde des gewählten Kandidaten nach „widerspricht“, „offen“ und „passt“.
Ein Doppelklick springt im NMR-Reiter zum Signal oder Kreuzpeak. Fehlende Messungen stehen als offen dabei.
Die eigene Entscheidung zu einem Kandidaten wird mit Bericht und Sitzung gespeichert. Ist eine
Kristallstruktur der Probe zugeordnet, vergleicht die Spalte **Kristall** Schweratomformel,
Konnektivität und H-Zahl. Weitere Moleküle im Kristall werden als mögliches Solvat oder Gegenion genannt.
Diese Spalte zählt nicht für die Reihenfolge, denn die Spezies im Kristall muss nicht die in Lösung sein. Die Reihenfolge ist eine Arbeitshilfe,
eine Strukturidentität lässt sich daraus allein nicht ableiten.

## Molekül und Signale

Im Kandidatenvergleich eine Zeile doppelt anklicken oder im NMR-Reiter ein SMILES eintragen und
**Molekül und Signale …** wählen. SMILES dürfen alle 118 Elemente enthalten, Metalle in eckigen Klammern (`[Ag+]`, `[Pt]`,
auch mit koordinativer Bindung `->[Ag+]`). Atome direkt am Metall bekommen nur einen breiten, als „unsicher“ markierten Bereich. Die Nummern entsprechen der Reihenfolge der Schweratome im SMILES.
Über **¹H** und **¹³C** zwischen den Spektren wechseln. Ein Klick auf ein Atom, eine Tabellenzeile
oder ein Signal markiert die zugehörige Umgebung. Das Mausrad vergrößert die Struktur, Ziehen verschiebt sie.

Grün bedeutet, dass die Zuordnung zu den groben Erwartungsbereichen und den ausgewerteten
Signalmerkmalen passt. Orange weist auf Abweichungen hin. Grau kennzeichnet offene Zuordnungen.
Die Farben geben keine statistische Sicherheit an. Die Ansicht ändert weder Messdaten noch Zuordnungen.

Unter **2D-Kontakte** stehen zuordenbare markierte COSY-, HSQC- und HMBC-Kreuzpeaks derselben Probe.
Blau markiert den ersten, Violett den zweiten Partner. Bei mehreren gleichwertigen Atomen wird die
gesamte Gruppe markiert. Die gestrichelte violette Linie zeigt einen Kontakt. Die Zeichnung ist
schematisch und stellt keine Stereochemie dar.

**Simulation aus Struktur** (NMR-Reiter, bei gültigem SMILES und ¹H-Spektrum): legt ein berechnetes Spektrum
orange über das gemessene. Je H-Umgebung ein Multiplett 1. Ordnung bei der Messfrequenz (Lorentz-Linien, 1 Hz),
δ als Median der Umgebung aus nmrshiftdb2 (mittlerer Fehler 0,32 ppm), typische J über drei Bindungen (aliphatisch 7 Hz, aromatisch ortho 7,8
und meta 1,8 Hz, Vinyl, Aldehyd); OH/NH/SH sind breite Singuletts ohne Kopplung. Die Höhe folgt dem gemessenen
Integral je H. Die Maus über einem Multiplett zeigt Umgebung, δ, H-Zahl und Aufspaltung. Es ist eine grobe
Vorhersage (δ im Mittel ±0,3 ppm, keine Spinsystem-Rechnung): bei Δν/J < 3 steht der Hinweis „höhere Ordnung“.
Die ¹H-Tabelle am Molekül nennt je Signal Streuung und Quelle (Neuronales Netz, sonst Schalentabelle, Inkrementregel,
Gruppenmedian, Bereichsmitte); das Netz verbessert δ der C–H (BMRB-Prüfsatz: mittlerer Fehler 0,24 → 0,19 ppm). Endständiges =CH2 mit zwei verschiedenen H ergibt zwei Signale (J trans 17, cis 10, geminal 1,5 Hz);
OH/NH sind als breit und lösungsmittelabhängig mit „≈“ gekennzeichnet.
Über ¹H- und ¹³C-Spektrum steht die Struktur mit Verschiebungen: Klick auf Zahl oder Atom, Signal oder Tabellenzeile hebt
alle drei hervor (Esc oder Klick ins Leere hebt auf). Blasse Zahlen sind unsicher (Unsicherheit unbekannt oder über
0,3 bzw. 5 ppm). Nach „Mit Messung vergleichen“ sind auch die gemessenen Werte wählbar; Bild kopieren oder als SVG/PNG speichern.

## Substanzdatenbank und Fremdsignale (Strg+Umschalt+D)

**Aktuelle Probe speichern …** legt eine lokale Referenz unter Name und Charge an. Vorher prüfen,
ob NMR und IR zur selben Probe gehören, und andere Messungen abwählen. Die Datenbank speichert
Signalpositionen, Lösungsmittel, das IR-Vergleichsraster und die eingegebenen Angaben. Für Rohdaten
weiterhin eine Projektkopie erstellen. Vorhandene Chargen werden nicht überschrieben.
Unter **Datenquellen** steht der Speicherort von `substanzen.sqlite3`. Für eine Sicherung das Programm
schließen und die Datei kopieren. Die bestehenden NMR- und IR-Bibliotheken bleiben separat erhalten.

Nach Name, Charge, Summenformel oder Notiz filtern. Die Formel wird aus dem SMILES berechnet.
Der Strukturfilter vergleicht Elemente, Aromatizität und Bindungen. **Ganze Struktur** verlangt
denselben Schweratomgraphen. Stereochemie und alternative Aromatendarstellungen werden nicht aufgelöst.
Gespeicherte SMILES stehen auch in der Strukturaufklärung unter **Eigene Bibliotheken** zur Verfügung.

Im Feld **Probe** eine Charge oder die aktuelle Messung wählen, darunter die Referenz anklicken.
Jedes NMR-Signal zählt höchstens einmal. Angezeigt wird die doppelte Zahl der Signalpaare geteilt
durch die Gesamtzahl der Signale beider Spektren (¹H ±0,03 ppm, ¹³C ±0,5 ppm). Verschiedene bekannte
Lösungsmittel schließen den jeweiligen NMR-Vergleich aus. IR verwendet die Pearson-Korrelation
im gemeinsamen Messbereich. Die Reihenfolge ist eine Suchhilfe. Auch ein einzelnes Signal kann 100 % ergeben.

**Mögliche Fremdsignale** prüft die aktuelle ¹H-Messung auf Lösungsmittelreste und Wasser.
Für weitere Komponenten eine passende Produktreferenz im gleichen Lösungsmittel wählen.
Zusätzliche Signale können auch von Überlagerungen oder Verschiebungen stammen. Erst wenn die
Produktreferenz vollständig wiedergefunden wird, prüft das Programm weitere Einträge mit mindestens
zwei unterschiedlichen Signalen. Eine Schätzung aus kalibrierten Integralen erfasst nur erkannte
Lösungsmittelreste. Sie ersetzt keine quantitative Reinheitsbestimmung.

## Experimentalteil und Supporting Information (Strg+Umschalt+E)

Unter **Menü → Berichte → Publikation und Supporting Information** den Titel eintragen, Sprache und Vorlage wählen
und die Durchführung ergänzen. Die Angaben aus **Charakterisierung** werden übernommen. Titel,
Durchführung, Sprache und Stil werden in der Auswertung gespeichert. Bei jedem Öffnen des Dialogs
die Auswahl der Messungen kontrollieren. Die Häkchen gelten jeweils für diesen Export.

Zur Auswahl stehen die Experimente aus dem Ordner der aktuellen NMR-Probe und die geöffneten
Messungen der anderen Methoden. Bei unterschiedlichen Proben die fremden Messungen abwählen.
Die Vorschau verwendet die vorhandenen Auswertungen. Fehlende Messwerte werden nicht ergänzt.
Prüfhinweise erscheinen nur im Programm. Die Grundprüfung umfasst Durchführung, Masse, ¹H- und
¹³C-NMR, IR und MS. Welche Angaben erforderlich sind, hängt von Verbindung und Zeitschrift ab.

Die Vorlagen orientieren sich an ACS (einzelne Zeilen), RSC (Sätze und δ = …) und Wiley
(kompakter Absatz). Sie ersetzen keine Prüfung der jeweiligen Autorenvorgaben. Deutsch und Englisch
betreffen die Überschriften und Standardangaben. Freitext, gerätespezifische Bezeichnungen und
Beschriftungen vorhandener Diagramme bleiben in der Originalsprache.

Der Export legt einen **neuen Ordner** mit PDF, editierbarem Word-Dokument, XeLaTeX-Quelle und
nummerierten PNG-Abbildungen an. Der Experimentalteil steht, falls vorhanden, zusätzlich in
`Experimental.txt`. Die TeX-Datei zusammen mit den Bildern in einem eigenen Ausgabeordner kompilieren,
damit das vorhandene PDF erhalten bleibt. NMR, IR und UV/Vis werden über den vollen Messbereich
gezeichnet. Bei weiteren Diagrammen vor dem Export den sichtbaren Ausschnitt prüfen.

## Text vor der Abgabe prüfen (Menü → Berichte)

SI-Text (deutsch oder englisch) einfügen: je Verbindung werden ¹H/¹³C/¹⁹F/³¹P, HRMS, EA, Schmp. und Formel erkannt und
geprüft (H-/C-Zahl, HRMS- und EA-Rechnung, J-Partner, Multiplizität, Reihenfolge, fehlende Angaben, Lösungsmittelsignale);
Befunde als Widerspruch, Hinweis oder nicht prüfbar mit Rechenweg und Markierung der Stelle, auf Wunsch Abgleich mit dem
geöffneten 1D-Spektrum. Der Text wird nicht verändert oder gespeichert. Regelbasiert: ungewöhnliche Schreibweisen werden nicht erkannt.

## Proben vergleichen (alle Methoden mit Kurven)

Mehrere Dateien zusammen hineinziehen (oder **Menü → Probe → Proben vergleichen …**): Kurven übereinander mit Name, Farbe, Normierung und Versatz je Probe,
darunter die Werte aus den Methodenreitern mit Differenz zur ersten Probe (IR: Bandenzuordnung mit „neu“/„fehlt“). Bild und Tabelle exportierbar, Teil der Sitzung.
Auch PXRD, Raman, CD, TGA und DSC (getrennte Reiter), HPLC/GC und CV (keine Mittelkurve), mit den Vorgaben der Einzelreiter. Je Probe wählbar: Segment (TG, DSC), Übergang (DSC),
Redoxpaar (CV); Gruppenmittel nur bei gleicher Wahl.
Versatz schreibt die Namen an die Kurven. „Größe je Probe“ (Zeit, Temperatur, Konzentration, pH, frei) eintragen oder aus den
Namen vorschlagen lassen; „Kennwert gegen Größe“ mit Mittelwert ± SD und auf Wunsch Ausgleichsgerade (ab 3 Punkten). Die Modelle werden mit
1/s² gewichtet, wenn jeder Punkt eine SD hat (ab n = 5 je Punkt, sonst gepoolt; abschaltbar).
Bei der Größe Zeit „Modelle vergleichen“: Gerade, 0./1./2. Ordnung, Sättigung, für Teilchengrößen LSW (d³ gegen t),
mit 95-%-Intervallen, AICc und Residuen; k 1. Ordnung samt Standardfehler an Arrhenius/Eyring.
Direkt aus einem Archiv (Temp-Ordner) geöffnete Dateien: beim Speichern wird angeboten, sie neben die Sitzung zu kopieren.

Unter „Darstellung“ lassen sich die Achsen wählen (UV/Vis: A, %T, nm, eV, cm⁻¹; Fluoreszenz: nm, eV, cm⁻¹; IR:
Transmission/Absorption, cm⁻¹/µm; DLS: Kurve, Histogramm mit angepasster Kurve oder beides). Die Tabelle bleibt in nm bzw. cm⁻¹.

## Karte aus einer Reihe (Menü → Probe)

UV/Vis, Fluoreszenz, IR, Raman und PXRD: viele Spektren (einzelne Dateien oder eine Tabelle mit vielen Spalten) als Karte mit Farbe = Signal über x und Zeit, Temperatur, Konzentration oder Anregungswellenlänge. Die Werte der zweiten Achse werden aus Spaltenkopf, Dateikopf oder Dateiname vorgeschlagen und gelten erst mit OK. Waagerechter Schnitt = gemessenes Spektrum (auch „in den Vergleich“), senkrechter Schnitt = Verlauf mit Gerade, 0.–2. Ordnung oder Sättigung. Anregungs-Emissions-Karte: Rayleigh (1./2. Ordnung) und Lösungsmittel-Raman markieren oder ausblenden (nie ergänzt). Export als PNG/SVG/PDF und CSV-Matrix; „Zahl der Beiträge (SVD)“ nennt nur, wie viele unabhängige Anteile über dem Rauschen liegen.

## Nanopartikel-Blatt

**Menü → Probe → Nanopartikel-Blatt:** DLS-Größe, Tauc-Kante, Emission, Quantenausbeute und IR-Banden vor/nach dem Ligandenaustausch einer Probe auf einer Seite (aus den Reitern übernommen oder Datei), Export als PDF und CSV.

**Liganden im NMR** (NMR-Inspektor → Werkzeuge): zerlegt den sichtbaren Bereich in breite und schmale Linien (Anteil mit
Basislinien-Spanne; bei DOSY D je Anteil, sonst nur Hinweis) und gibt mit internem Standard, Teilchenkonzentration und dem
Kerndurchmesser des Blatts Liganden je Partikel und je nm² (nur kugelförmige Kerne) neben dem TGA-Wert aus.
Kerndurchmesser nur für CdSe, CdS, CdTe (Yu et al. 2003) und PbS (Moreels et al. 2009) aus dem ersten Exzitonenmaximum, nur im belegten Bereich.
Dazu TEM-Durchmesserliste (Einfügen/CSV, ImageJ-Fläche → d) mit Histogramm, PXRD-Scherrer-Größe, Ligandenanteil und Belegungsdichte aus der TGA und
Teilchenkonzentration (nur CdSe, CdS, CdTe nach Yu 2003). Fluoreszenzstandards im NIR: IR-125, IR-140 (Ethanol) und IR-26 (umstritten: 0,048–0,5 %).

**Wiederholmessungen:** Dateien einer Probe gruppieren (Vorschlag aus dem Namen, nur nach Bestätigung). Kennwerte je Messung,
dann Mittelwert ± Standardabweichung (n−1) mit n; Mittelkurve ± SD im gemeinsamen Bereich (DLS über die Summenkurve neu
auf Klassen verteilt); Ausreißer nur als Hinweis (Grubbs, ab n = 4); Häkchen weg schließt aus, die Messung bleibt gelistet.

## Probenübersicht (mehrere Proben)

**Menü → Probe → Probenübersicht** (früher „Messreihe“; alte Sitzungen bleiben lesbar) zeigt eine Zeile je Probe mit den
Kennwerten aller Methoden mit Kurven, Mittelwert ± Streuung und n: **Ordner einlesen …**, Zuordnung Datei → Probe
bestätigen, **Reihe auswerten**. Klick auf eine Zahl öffnet die Messung mit denselben Einstellungen; **Auftragen** setzt
zwei Kennwerte gegeneinander (ohne Aussage über Ursachen). Wahl von Segment, Übergang und Redoxpaar kommt aus „Proben
vergleichen“; ⟳ kennzeichnet veraltete Werte. Auch MS (Basispeak), EPR (g, Kopplung), Lebensdauer (τ ohne IRF) und
CIF (Zelle, Dichte) sind enthalten, DC nicht.

**Synthesebedingungen:** eigene Spalten je Probe (Zahl mit Einheit, Text, Datum) in der Tabelle bearbeiten,
ausfüllen oder mit Überschriften aus Excel einfügen; Word-Exporte des Laborjournals (`ELN_Reaction_*.docx`),
Ansatzrechner und Nanopartikel-Blatt liefern Werte. **Auftragen** stellt sie gegen jeden Kennwert, gefärbt nach
einer dritten Spalte. Temperatur und Zeit aus dem Freitext nur nach Auswahl.

**Word-Bericht …** schreibt ausgewählte Proben als .docx: Tabelle mit Anmerkungen zu veralteten und fehlenden Werten,
je Probe Ergebniszeilen und Abbildungen im gespeicherten Abbildungsstil (ohne Peakbeschriftung), im Anhang Herkunft und
Einstellungen. Ordnerpfade stehen nur auf Wunsch darin.

**Vorlage aus den Reitern übernehmen** übernimmt die Einstellungen aus NMR (H-Zahl), IR (Schwelle,
Basislinie, ATR) und HPLC/GC (Zeitfenster, Mindestfläche, S/N). **Vorschau für diese Probe** zeigt das
Ergebnis für eine Probe, ohne etwas zu speichern. **Reihe auswerten** bearbeitet alle einbezogenen Proben.
Nach jeder Probe wird die Auswertung gesichert, wenn sie bereits gespeichert war. Ein Abbruch lässt
sich mit demselben Knopf fortsetzen. Unveränderte Dateien mit unveränderter Vorlage werden übersprungen.

Eine Probe lässt sich als Referenz markieren, von der Auswertung ausnehmen oder mit Doppelklick zum
Nachbearbeiten in die Reiter laden. Die Spalte „Offene Prüfungen“ nennt fehlende und fehlerhafte
Messungen sowie Abweichungen von der Referenz: zusätzliche oder fehlende ¹H-Signale, IR-Gruppen, neue
HPLC/GC-Peaks und einen veränderten Hauptpeak. **Berichte speichern …** legt einen neuen Ordner an. Er
enthält je Probe einen HTML-Bericht, `vergleich.csv` und `messdateien.csv`. Das Dateiverzeichnis nennt
Pfad, Größe, gekürzte SHA-256-Prüfsumme, Programmversion und Auswerteparameter. Die Dateien der Reihe
gehen mit in die Projektkopie.

**Datenpaket …** (auch Menü → Datei → Datenpaket für ein Archiv) schreibt je Probe Rohdaten, Kurven (CSV, JCAMP-DX),
Struktur, Kennwerte, Einstellungen und SHA-256-Prüfsummen als ZIP oder Ordner; vorher lässt sich jede Datei abwählen.
„Persönliches entfernen“ ändert nur die Kopien und sucht danach nach allen bekannten Zeichenketten (auch UTF-16).
Unbekannte Namen findet das nicht: eigene Begriffe eintragen und die Liste prüfen. Peakwerk lädt nichts hoch.

## Weitere Werkzeuge im Menü

**Rechner … (Strg+Umschalt+R):** Einheiten, Karplus, ESI-Addukte, Chromatographie-Kennzahlen,
Randles–Ševčík und Gitterparameter in einem Dialog. Zusätzlich stehen DSC-Kinetik,
Kristallinität, AB-System und Kendrick-Defekt zur Verfügung. Zahlen akzeptieren Komma oder Punkt;
die Ergebnisse lassen sich als Text kopieren. **¹³C-Vorhersage:** SMILES eingeben, je Kohlenstoff kommt Verschiebung ± Unsicherheit
(etwa zwei Drittel der Werte liegen darin), wahlweise für ein Lösungsmittel. Es rechnet das neuronale Netz von shiftpred (ohne Internet,
wenige ms je Molekül). Prüfung an 391 Stoffen, die nicht in den Trainingsdaten vorkommen: mittlerer Fehler 1,1 ppm, Median 0,5 ppm
(vorherige Tabelle 2,7 und 1,2 ppm); an chemisch gemischten Stoffen 1,9 ppm. Ohne Stereochemie (E/Z und Diastereomere gleich); in D2O,
für Ladungen, Metalle und seltene Umgebungen unsicherer. Kann das Netz eine Struktur nicht lesen, gilt die frühere Schalentabelle aus NMRShiftDB2.

- **Diffusion (DOSY) auswerten …:** Gradient (in % von g_max oder absolut) und Signalintensität eintragen oder aus der Zwischenablage
  einfügen; mit δ, Δ, Temperatur und Viskosität ergibt sich D (± Fehler) und der Radius nach Stokes-Einstein, dazu das Diagramm ln I gegen b.
  Bei Bruker-Pseudo-2D mit ser und difflist übernimmt der Dialog das ausgewählte Signal oder Integral, Gradienten in T/m (bzw. G/cm) und D20/P30.
  Der Integralfaktor geformter Gradienten steckt laut Bruker-AU-Programm `dosy` schon in der `difflist` und wird nicht noch einmal
  angewendet. Die kleine Δ-Korrektur für Pulsform und bipolare Pause ist Vorgabe (abschaltbar) und wird angezeigt. Integralbereiche
  zählen über der Geraden zwischen ihren Rändern; schwache Signale besser integrieren als über die Peakhöhe auswerten.
- **Kalibriergerade (UV/Vis) …:** Konzentration und Absorption; Steigung, R², Nachweis- (3,3·s/m) und Bestimmungsgrenze (10·s/m),
  auf Wunsch die Konzentration einer Probe aus ihrer Absorption. Im UV-Reiter lassen sich Konzentration und Absorption bei gewählter
  Wellenlänge sammeln; alle Punkte verwenden dieselbe Einheit und Wellenlänge und werden in der Sitzung gespeichert.
- **Ansatzrechner …** (Menü Probe): Edukte, Reagenzien, Katalysatoren, Lösungsmittel und Produkte per SMILES, Formel
  (auch Hydrate: `CuSO4·5H2O`), CAS-Nummer oder Name (PubChem nur beim Klick) oder von Hand. Je Zeile eine Vorgabe
  (Äq., mol-%, mmol, Masse, Volumen; beim Lösungsmittel auch die Zielkonzentration), der Rest folgt aus Molmasse,
  Dichte, Gehalt oder Lösungskonzentration. Limitierende Komponente, theoretische und erreichte Ausbeute, Skalieren,
  Kopieren/CSV. Reaktionsschema als SVG/PNG/Bild, optional als Abbildung im Publikationsexport; Mengentext (Deutsch
  oder Englisch) wird an die Durchführung angehängt. Kein Laborjournal; Dichten aus PubChem sind nur Vorschläge.
- **NMR bei mehreren Temperaturen …** (auch im NMR-Reiter bei „Serie“): Temperaturreihe gestapelt, Linienform für den
  Austausch A ⇌ B (ungekoppelt), k mit Unsicherheit oder nur Grenze, ΔG‡/ΔH‡/ΔS‡ über Eyring (mit Temperaturfehler),
  Koaleszenzschätzung zum Vergleich und Δδ/ΔT in ppb/K. Temperaturen sind Sollwerte, nicht kalibriert.
- **Reaktionsverfolgung …** (auch im NMR-Reiter bei „Serie“): Umsatz aus Edukt- und Produktintegral (H-Zahlen je Signal),
  gegen internen Standard oder direkt eingefügte Zeit/Wert-Paare (UV/Vis, HPLC). Aus NMR: markierte Spektren (sonst alle
  dieses Kerns), Zeiten aus `DATE` der Bruker-Ordner (= Ende der Messung; mit `audita.txt` Messungsmitte) relativ zum
  ersten Spektrum plus Versatz, alles änderbar. Fit 0., 1. und 2. Ordnung auf die Originaldaten mit k ± 95 %, t½, R²,
  Residuen und AICc; Hinweis bei zu geringem Umsatz. k ist über −d[A]/dt = k·[A]ⁿ definiert (2. Ordnung: gleiche
  Anfangskonzentrationen bzw. 2A → P); ohne c₀ sind 0./2. Ordnung als k/[A]₀ bzw. k·[A]₀ angegeben. Ergebnis
  kopieren, CSV speichern, k 1. Ordnung in s⁻¹ samt Temperatur an Arrhenius/Eyring übergeben.
- **Titration …** (1:1-Bindungskonstante K_a aus NMR, UV/Vis oder Fluoreszenz): Tabelle mit [H]0, [G]0 (M, mM, µM) oder
  zugegebenen Volumina plus Startvolumen und Stammlösungen, bis 12 Signale, Einfügen aus Excel. Aus NMR: Lage (δ) je
  ppm-Fenster aus den markierten 1D-Spektren; aus UV/Vis: Absorbanz bei gewählten Wellenlängen, ein Punkt je Spektrum.
  Exakte quadratische Lösung, globaler Fit (nur log K nichtlinear; optional Gewicht 1/σ² je Signal (σ eingegeben oder aus den Residuen) oder 1/s² je Messpunkt (Spalten s); PXRD-Peakanpassung optional mit σ = √N); K_a mit 95-%-Profilintervall, ΔG (1 M),
  Grenzverschiebungen bzw. ε·d, R², Residuen, Speziesverteilung; Warnungen, wenn die Konzentrationen K_a nicht
  festlegen (dann nur Unter- oder Obergrenze) oder die Residuen gegen 1:1 sprechen. Modell **1:2 (Wirt:Gast)** mit K1, K2
  aus der exakten Massenbilanz (Thordarson 2011), mehreren Startwerten, Profilintervallen, Vergleich zu 1:1 (AICc,
  Residuen) und Warnung, wenn eine Konstante nicht bestimmt ist.
- **Arrhenius und Eyring …:** Geschwindigkeitskonstanten (1/s) bei mindestens drei Temperaturen: Eₐ, ln A, ΔH‡, ΔS‡ und ΔG‡ (298 K). Optional u(k): 95-%-Intervalle, auf Wunsch gewichtet.
  Die Messreihe hat einen Tab für Temperatur (TE/TEMP in K, wenn verfügbar) und manuell eingetragenes k (1/s); beide erscheinen in der CSV.
- **Substanz bei PubChem suchen …:** Name oder CAS liefert Formel, Molmasse und SMILES; „SMILES übernehmen“ trägt es in die NMR- und
  IR-Ansicht ein. **Struktur aus der COD laden …:** Suche in der Crystallography Open Database, die CIF-Datei wird im Benutzerdatenordner
  gespeichert und geöffnet. Beide senden nur den eingegebenen Suchtext, und erst auf „Suchen“ (Hinweis im Dialog).
- **Englische Oberfläche:** Beim Menüpunkt „English interface (after restart)“ umschalten, gilt nach dem Neustart. Menüs, Knöpfe und
  Beschriftungen sind übersetzt, ebenso die PDF-, HTML- und CSV-Berichte (Dezimalpunkt). Auch Hinweise,
  Auswahllisten, Gruppennamen und die Kurzhilfe sind übersetzt; vereinzelte zusammengesetzte Texte, Dateiinhalte und
  gespeicherte Namen bleiben deutsch.

## Nach Word und Excel

„Bild kopieren“ (Abbildungsdialog, Rechtsklick ins Diagramm) legt das Bild in der eingestellten Größe in mm in die Zwischenablage. Jede Tabelle: Strg+C (Auswahl, sonst alles) oder Rechtsklick, als Tabelle mit Kopfzeile, Zahlen mit dem Dezimaltrennzeichen von Windows.
Excel: Datei → Exportieren → „Tabellen und Kurven als Excel …“, im Vergleich „Tabelle exportieren“, im Nanopartikel-Blatt „Excel-Datei …“.

## Sicherungen und Projektkopien

Bei Änderungen sichert Peakwerk die Auswertung einmal pro Minute lokal. Nach einem Absturz das Programm
ohne Datei starten, die Sicherung wiederherstellen und unter einem eigenen Namen speichern. **Abbrechen**
behält die Sicherung für später. **Verwerfen** löscht sie. Die Sicherung verweist auf die ursprünglichen
Messdaten. Änderungen seit der letzten Sicherung können verloren gehen.

Mit **Menü → Projekt mit Messdaten kopieren …** einen neuen Ordner anlegen. Er enthält
`Auswertung.aprog` und den Unterordner `Messdaten`. Beide zusammen verschieben oder weitergeben.
Die Kopie enthält vollständige Bruker-Experimentordner samt Metadaten und weiteren Dateien darin.
Vor der Weitergabe den Inhalt prüfen. Die aktive Auswertung bleibt beim Kopieren geöffnet.
Nach dem Hinzufügen externer Messungen für die Weitergabe eine neue Projektkopie erstellen.

## Auswerten wie zuletzt (Menü → Bearbeiten)
„Wie bei der vorigen Probe“ und „Vorlagen …“ (speichern, umbenennen, löschen, anwenden, Vorgabe für neue Dateien) übertragen
nur Einstellungen und Bereiche, nie Ergebnisse, Namen, Einwaagen oder Konzentrationen; ein Rückgängig-Schritt, beim NMR auf alle
markierten Spektren. Unpassendes wird gemeldet. Messparameter (Temperatur, Laser, Anode, Zeiteinheit …) gelten aus der Datei, wenn sie sie nennt; sonst zeigt die Meldung, was aus der Vorlage kam. Die Probenübersicht nutzt dieselben Vorlagen („Gespeicherte Vorlage …“).

## Rückgängig (Strg+Z, Wiederholen Strg+Y)
Gilt in jedem Reiter sowie in Vergleich, Messreihe und Nanopartikel-Blatt, je Bereich eigene Schritte; das Menü „Bearbeiten“
nennt den nächsten. In Textfeldern gehört Strg+Z dem Text. Laden leert die Schritte des Reiters; Dateien bleiben unberührt.

## Aufbau des Fensters

- **Seitenleiste:** die Methoden, nach Gruppen geordnet (Struktur, Optik, Trennung & Thermik, Festkörper,
  Elektrochemie & Magnetik). Darüber rechts die **Kopfzeile** mit Titel und Kurzbeschreibung der aktiven Methode sowie
  Charakterisierung, PDF, Speichern, Öffnen und **Menü** (alle Befehle; die Tastenkürzel gelten überall).
- **Unter dem Spektrum** (alle Methoden außer NMR): die wichtigsten Ergebnisse als **Kacheln** (z. B. λmax und
  Bandlücke, E1/2 und HOMO/LUMO, τ und χ², Td5 % und Rest; ein Farbpunkt zeigt gut/fraglich), darunter die Tabelle,
  kurze Hinweise und die Karte **Experimentalteil** mit „Kopieren“. Die Kacheln stehen auch im PDF-Bericht.
- **Befunde** tragen neben der Farbe immer ein Zeichen: √ passt, ! prüfen, × passt nicht, ? offen.
- **Befehlssuche (Strg+F)** oder **Menü → Befehl suchen …:** Menübefehle, Methoden und zuletzt geöffnete Dateien
  eintippen (deutsch oder englisch, „ae“ für „ä“, Wortreihenfolge egal), mit Pfeiltasten wählen, Enter, Esc.

**Beispiel:** **Hilfe → Beispiel öffnen** (oder der Knopf auf der Startseite, Strg+0) lädt echte, frei lizenzierte
Messungen (NMR, MS, PXRD, EPR, Kristallstruktur; `peakwerk/beispiel/QUELLE.md`), Quellen über den Verweis in der
Statuszeile. Erwartete Werte nach einer Installation: `docs/VALIDIERUNG.md`. Zum Behalten unter eigenem Namen speichern.

Im NMR-Bereich:

- **Links:** die geöffneten Spektren. Ist die Liste leer, ist sie eine Ablagefläche: Bruker-Ordner einfach hineinziehen
  (Ablegen funktioniert überall im Fenster, auch über dem Spektrum).
- **Mitte:** Werkzeugleiste, Spektrum, Befehlszeile; darunter die Tabellen in Reitern. Der erste Reiter
  **„Signale & Zuordnung“** ist die Hauptansicht: „Automatisch auswerten“, „Ganze Probe auswerten“ (1H und 13C
  in einem Schritt) und das SMILES-Feld stehen direkt darüber,
  je Signal zeigt die Tabelle δ, Typ, J, H, Fragment, Strukturumgebung (√ grün = passt, × rot = passt nicht),
  Literatur und typische Gruppe. Klick markiert das Signal im Spektrum, Doppelklick zoomt hin.
  Weitere Reiter: Peaks, Integrale (mit Linienzerlegung), Literatur & Bibliothek, Struktur-Details, Parameter.
- **Rechts:** schmaler Inspektor mit aufklappbaren Abschnitten – Spektrum-Infos, Verarbeitung, Experimentalteil
  (fertige Zeile zum Kopieren), Werkzeuge (Serie, T1/T2, Linienzerlegung), qNMR.
- **IR** gleich aufgebaut: Spektrum, darunter „Analysieren“ mit SMILES und die Ergebnisse (funktionelle Gruppen,
  Struktur, Banden, Hinweise), rechts Öffnen/Einfügen, Einstellungen und Vergleich & Bibliothek.

**Ordner hineinziehen:** Mit „NMR öffnen“ oder im NMR-Reiter abgelegt öffnen sofort **alle** NMR-Spektren des Ordners samt Unterordnern in der Liste links; die Statuszeile nennt andere Messungen darin. Reine NMR-Ordner öffnen auch von der Startseite ohne Rückfrage. Gemischte Ordner zeigen dort eine Fundliste (nach Methode, mit Häkchen und wählbarer Methode), in der alle NMR-Proben schon angehakt sind. Gelesen werden nur Dateianfänge, höchstens 4 Ebenen und 10 000 Dateien, Verknüpfungen, Verstecktes und nur in der Cloud liegende Inhalte bleiben unberührt. **Menü → Ordner beobachten …** (nur für diese Sitzung) meldet neue Messungen in der Statuszeile und öffnet nichts von selbst.

**Dateien hineinziehen (Tabelle öffnen):** CSV/TXT/DAT/XLSX einfach ins Fenster ziehen. Nur wenn die Datei nicht direkt lesbar ist (mehrere Spalten, unbekannter Kopf) oder die Methode unklar ist, erscheint ein Dialog mit Vorschau und vorbelegter Wahl (Trennzeichen, Dezimalzeichen, Kopfzeilen, Spalten, Methode, Einheit); Enter öffnet. Gleiche Kopfzeilen werden als Vorlage gemerkt (Datei → Spektrum öffnen → Tabellenvorlagen …). Die Originaldatei wird nicht verändert.

## Anzeige anpassen

**Menü → Ansicht → Anzeige dieser Methode …** gilt für die gerade gezeigte Methode und bleibt nach dem Neustart erhalten:
Farbe und Breite der Messkurve, Gitterlinien und ob Werte und Beschriftungen im Diagramm erscheinen. Im NMR
zusätzlich einzeln: Peakwerte, Multipletts, Gruppennamen im ganzen Spektrum, Integralklammern mit Werten,
Integralkurven sowie die Farben von Peakwerten und Integralen. „Standardwerte“ stellt die Vorgaben wieder her, „Übernehmen“ speichert.

## Molekül

Ein Eingabefeld für SMILES, InChI, CAS-Nummer, Name, PubChem-CID oder InChIKey; Molfile/SDF über Öffnen, Ziehen oder
die Zwischenablage. SMILES, InChI und Molfile liest Peakwerk lokal (RDKit). CAS-Nummer (mit Prüfziffer kontrolliert),
Name, CID und InChIKey fragt es bei PubChem ab. Gesendet wird nur die Eingabe, die Abfrage läuft im Hintergrund. Die
Treffer bleiben im Benutzerdatenordner (`pubchem/`) gespeichert und stehen danach offline bereit. Angezeigt werden
2D-Strukturbild (wahlweise mit Atomnummern), Summenformel, molare und monoisotopische Masse, kanonischer SMILES, InChI,
InChIKey, CID mit Link und CAS-Nummer. Ein Klick auf einen Wert kopiert ihn (lange Werte sind in der Mitte gekürzt, voll im
Tooltip); das Molekül lässt sich als Molfile speichern. Was als SMILES lesbar ist,
gilt als SMILES („CO“ ist Methanol). Enthält eine SDF mehrere Moleküle, stehen alle mit Nummer, Name und Formel
in der Liste zur Auswahl (bis 500).

**Stoffdaten** (bei PubChem-Treffern, im Hintergrund, 30 Tage gespeichert): Schmelz- und Siedepunkt als Median über die
Angaben bei Normaldruck mit Anzahl und Spannweite; Angaben mit Zersetzung, Sublimation oder vermindertem Druck zählen nicht
mit und werden genannt. Dazu Dichte, Flammpunkt und GHS-Einstufung; alle Originaltexte mit Quelle im Tooltip.
**Vorhersage:** Siede- und Schmelzpunkt, kritische Daten und Verdampfungsenthalpie nach Joback und Reid (1987), logP und
Molrefraktion (Crippen), TPSA, H-Brücken-Donoren/-Akzeptoren (RDKit). Salze, Metalle, Polymere und Atome ohne
Gruppenbeitrag gelten als außerhalb des Gültigkeitsbereichs. **Zustand bei 25 °C:** gemessene Werte vor vorhergesagten;
vorhergesagte mit Band ±2 mittlere Fehler, liegt 25 °C darin, steht „unsicher“. Validierung: `docs/VALIDIERUNG.md`.

**Zeichnen** (Struktureditor): Das Bindungswerkzeug (x) setzt per Klick eine Bindung oder verlängert eine Kette, Ziehen
bestimmt die Richtung (15°-Raster). Der Klick auf eine bestehende Bindung schaltet Einfach/Doppel/Dreifach. Das Atomwerkzeug
setzt Einzelatome. Über einem Atom wählen Kleinbuchstaben c/n/o/s/p/f/l/b/i/h das Element, Großbuchstaben und weitere
Hotkeys wie a, e, O, N, F erzeugen funktionelle Gruppen. Die vollständige Belegung steht unter `?` im Editor. Per Eingabe
kann ein Atom beschriftet werden. Ringe, Keile, Ketten, Periodensystem und Auswahlrechteck stehen in der Werkzeugpalette.
Strg+A wählt alles, Entf löscht, Strg+Z/Y machen Änderungen rückgängig/wiederholen und Strg+Umschalt+K räumt auf. Das Raster
ist abschaltbar. Mausrad zoomt, mittlere Maustaste verschiebt. Summenformel und Massen erscheinen laufend unter der Zeichnung.
Einfügen liest SMILES und Molfiles, auch das Molfile aus der ChemDraw-Zwischenablage. Export als Molfile, SMILES, SVG.
Valenzfehler sind rot markiert. Gut 0,4 s nach der letzten Änderung ziehen Kennungen, Stoffdaten und Vorhersagen nach.
Keilbindungen unterstützen Chiralität an tetraedrischen Zentren; E/Z-Stereochemie und CDX sind noch nicht vollständig unterstützt.

**Spektren:** ¹H (Verschiebung aus kleinem Netz und Schalentabelle, gelernt aus NMRShiftDB2, Kopplungen und Multipletts wie in der
Simulation), ¹³C (neuronales Netz, Lösungsmittel wählbar), MS-Isotopenmuster für [M]⁺, [M+H]⁺, [M+Na]⁺ und erwartete IR-Banden mit qualitativer
Bandenbreite, Intensität und charakteristischer Form. NMR zeigt zusammenhängende Lorentzlinien mit einstellbarer
Halbwertsbreite (Hz); IR zeigt eine schematische relative Absorptionskurve der erwarteten Gruppenbanden.
Die IR-Lage, -Breite und -Intensität sind Näherungen und kein berechnetes vollständiges Schwingungsspektrum.
In den ¹H- und ¹³C-Reitern stehen die vorhergesagten Verschiebungen zusätzlich direkt an den zugehörigen Atomen.
**Mit Messung vergleichen** legt das im NMR-Reiter geöffnete ¹H- oder ¹³C-Spektrum darüber und nennt je Signal den
nächsten Messpeak und die Abweichung.
Bei ausgewähltem IR-Spektrum wird die aktuelle Messkurve aus dem IR-Reiter überlagert. Messung und Vorhersage
werden separat normiert und gemeinsam als Absorption oder Transmission dargestellt.

**Referenzen:** gemessene ¹H- und ¹³C-Signale aus NMRShiftDB2 (lokal, über den InChIKey), auf Klick IR- und
Massenspektrum sowie Siede- und Schmelzpunkt aus dem NIST Chemistry WebBook (über die CAS-Nummer, nur Einzelabruf, Daten
urheberrechtlich geschützt) und MS/MS-Spektren aus MassBank (Lizenz je Spektrum angezeigt). **Im Reiter öffnen** legt IR
als Referenzkurve über die eigene Messung, MS und NMR als gespiegelte Striche darunter. Abrufe werden gespeichert und gehen
dann auch ohne Netz.

**Probenmolekül:** Das angezeigte Molekül gilt für das ganze Projekt. Es steht in der Statuszeile, füllt leere
SMILES-Felder (NMR, IR), die MS-Summenformel und die Kandidatenliste (Eingaben bleiben unangetastet), wird mit Kennungen
und bekannten Werten in der Substanzbibliothek gespeichert und erscheint in Probenbericht und Publikationsexport (Strukturbild,
Kennungen, Tabelle bekannter und vorhergesagter Werte mit Quelle).

**Struktur prüfen** (Knopf rechts oben): ein Ergebnisblatt für alle Messungen der Probe (¹H, ¹³C, 2D, MS, IR,
Kristall), sortiert nach widerspricht / offen / passt, je Zeile mit Messwert, Erwartung und Toleranz; Doppelklick springt
zum NMR-Signal, „Als Text kopieren“ übernimmt das Blatt. ¹H/¹³C werden gemeinsam optimal zugeordnet (bis 0,3 bzw.
5 ppm passt, bis doppelt so weit offen). Eine aus dem Molekül vorbelegte Summenformel zählt nicht als Messung; 2D zählt
erst mit gepickten Kreuzpeaks. Es sind Hinweise, kein Beweis und keine Prozentzahl (Abnahme: `docs/VALIDIERUNG.md`).

## NMR

- **Aus FID neu verarbeiten** (Bruker): eine in TopSpin eingestellte Phase (PHC0/PHC1) wird übernommen; jmod/APT behalten
  beide Vorzeichen, die Dateikarte sagt anhand des Lösungsmittelsignals, welche Richtung C/CH2 ist.
- **Öffnen:** Probenordner (mit den Experimentnummern 1, 2, …) oder einzelnes Experiment wählen bzw. ins Fenster ziehen.
  Liegt `pdata/1` vor, wird das TopSpin-Spektrum gelesen; sonst (oder mit „Aus FID neu verarbeiten“) wird die FID
  verarbeitet: Fensterfunktion wie in TopSpin (WDW: EM, GM, SINE, QSINE, TRAP mit LB, GB, SSB, TM1/TM2; Vorgabe und
  SI aus `pdata/1/procs`), FID-Offset nach `BC_mod` (single/quad), Zero-Filling, Fourier-Transformation, automatische
  Phase, Basislinie (Polynom vom Grad `ABSG` im Bereich `ABSF1`–`ABSF2` wie TopSpin `abs`, sonst über das ganze Spektrum).
  „Aus FID neu verarbeiten“ behält Peaks, Integrale, Multipletts, Referenzierung und Kalibrierung (die Werte werden
  neu integriert) und lässt sich mit Strg+Z zurücknehmen.
- **Befehlszeile** (unter dem Spektrum, TopSpin-Namen): `lb 1`, `gb`, `ssb`, `wdw em|gm|sine|qsine|trap|no`, `si 64k`,
  `ph0`/`ph1`, `ef`/`ft` (Fenster + FT aus der FID), `efp`/`fp` (dazu Autophase), `apk`, `abs`, `sref`, `pp`, `int`,
  `mana`, `sino`, `.all`, `help`. Ohne Wert zeigt ein Befehl den aktuellen Wert; jeder andere Name wird als Parameter
  gesucht (z. B. `ns`, `d1`).
- **Parameter** (Tab Parameter): alle Werte aus `acqus`, `acqu2s`, `procs`, `proc2s` mit Filter, nur lesen.
- **Ansehen (wie TopSpin):** Bereich ziehen = Zoom nur in x, die Höhe passt sich dem sichtbaren Bereich an;
  Doppelklick = ganzes Spektrum; Mausrad = Intensität (Basislinie bleibt stehen); Strg+Mausrad = Zoom in x;
  Esc = zurück zum Zoom. Integral und Multiplett: Bereiche nacheinander ziehen, der Mauszeiger zeigt das Werkzeug.
- **Beschriftung (wie MestReNova):** in festen Zeilen statt über den Signalen – oben die Peak-Werte (senkrecht, mit
  Führungslinien), darunter die Multipletts (Klammer, „δ Typ“, beim Hineinzoomen das Fragment je Signal), unter der
  Basislinie die Integrale (Klammer und Wert), über den Signalen die Integralkurven. Im ganzen Spektrum steht je
  Fragment ein Gruppenname über allen seinen Signalen (z. B. „para-disubstituierter Aromat“, „Isobutyl“).
  Überlappende Beschriftungen werden seitlich verteilt und nach jedem Zoom neu gesetzt. Im IR stehen die
  Bandenwerte ebenso in einer eigenen Zeile mit Führungslinie. Was davon erscheint, stellt **Menü → Ansicht → Anzeige dieser
  Methode …** ein.
- **Signaltabelle mit dem Mausrad:** über der Tabelle nach unten drehen verkleinert zuerst das Spektrum, damit mehr
  Signale sichtbar werden, danach scrollt die Tabelle. Zurück nach oben wächst das Spektrum wieder.
- **Automatische Phase** ersetzt die vorhandene Phase nur, wenn das Spektrum danach messbar weniger negative Fläche
  hat (DEPT/APT/jmod: nie so beurteilt), sonst bleibt sie („Phase war schon besser“). **TopSpin-Phase** stellt die
  gespeicherte Phase wieder her; beides lässt sich mit Strg+Z zurücknehmen.
- **Verarbeitung:** Phase 0./1. Ordnung von Hand (Pivot: größter Peak) oder automatisch, Basislinie, Referenz
  (Klick auf Peak oder automatisch auf die Mitte des Lösungsmittelsignals, Werte nach Fulmer 2010, CDCl3 = 7.26/77.16).
  Eine Referenzänderung gilt für alle Spektren der Probe mit diesem Kern (auch DEPT und 2D-Achsen).
- **Zero-Filling** (Tab Verarbeitung): Spektrumgröße SI 8k–256k oder automatisch (2 × FID); Vorgabe aus `procs`,
  SI kleiner als die FID schneidet sie ab wie in TopSpin.
- **Signal/Rauschen** (Tab Verarbeitung, wie TopSpin `sino`): größtes Signal im sichtbaren Bereich / (2 × Rauschen);
  Rauschbereich aus `NOISF1/NOISF2` oder automatisch der ruhigste Abschnitt, linearer Trend herausgerechnet.
- **Peaks**, **Integrale** (Bereich ziehen, „Automatisch“ oder „Aus TopSpin“ = Bereiche aus `pdata/1/intrng`, „Als intrng …“ speichert sie im TopSpin-Format, Wert eintragen = normieren), **Multipletts** (Bereich ziehen → s/d/t/q/dd/dt/…,
  J in Hz, H-Zahl) mit fertiger Zeile für den Experimentalteil. Doppelklick auf eine Tabellenzeile zoomt zum Signal.
- **Serie** (Tab Integrale): die Integralbereiche des aktuellen Spektrums in allen 1D-Spektren desselben Kerns,
  je Spektrum relativ zu Bereich 1 – z. B. Umsatz bei der Reaktionsverfolgung; Tabelle für Excel kopierbar.
- **Simulation 1. Ordnung** (Tab Multipletts): aus δ, Typ, J und H der Tabelle ein Spektrum aus Lorentzlinien
  (Binomialaufspaltung, Breite je Multiplett wie gemessen, Fläche = H × Integral pro H) als violette Überlagerung –
  falsche Kopplungen oder H-Zahlen fallen sofort auf. „m“ wird nicht simuliert, Dacheffekte auch nicht.
- **Halbwertsbreite** jedes Peaks in Hz (Peak-Tabelle); „–“, wenn der Peak mit einem Nachbarn überlappt.
- **Lösungsmittelfilter** beim Peakpicking (Tab Peaks, Vorgabe an): Restlösungsmittel samt 13C-Multiplett, Wasser
  und TMS werden ausgelassen (Lagen nach Fulmer 2010).
- **T1 (Inversion Recovery)**: Bruker-Pseudo-2D mit `vdlist` öffnen (wird als 1D mit Serie geladen, angezeigt die
  längste Wartezeit), Integralbereiche setzen, „T1/T2 aus der Serie“ → Fit I(t) = I0·(1 − 2A·e^(−t/T1)) je Bereich.
- **T2 (CPMG)**: Pseudo-2D mit `vclist` (Zahl der Echos); Zeit = Echos × 2·D20, Fit I(t) = I0·e^(−t/T2).
- **Linienzerlegung** (Tab Integrale, wie TopSpin `dcon`): überlappende Signale im sichtbaren Bereich als
  Lorentz/Gauß-Linien anpassen → Lage, Breite, Lorentz-Anteil und Integral je Linie; Linien im Spektrum eingezeichnet.
- **Restlösungsmittel quantifizieren** (Inspektor → Werkzeuge; CDCl3, DMSO-d6, CD3OD, Aceton-d6, C6D6): nach „Automatisch auswerten“ werden erkannte
  Fremdsignale (Ethylacetat, Dichlormethan, Aceton, Wasser, Hexan, THF, Toluol, …) über ihre Leitlinie gegen das
  Integral pro H des Produkts gerechnet: mol/mol, mol-% und – mit SMILES des Produkts – Gew.-% und Produktgehalt.
  Ist die Leitlinie so groß wie mindestens ein ganzes Produkt-H, wird sie nur als „unsicher – könnte ein Produktsignal
  sein“ gemeldet und nicht mitgerechnet (z. B. CH3-Triplett einer Butylkette statt Hexan). Überlappt eine Leitlinie
  mit einem Produktsignal, ist der Wert zu hoch (dann Linienzerlegung).
- **qNMR** (Tab Integrale): Gehalt über einen internen Standard – Integral-Nr. von Analyt und Standard,
  H-Zahl, Molmasse, Einwaage, Reinheit des Standards: P = (I_a/I_s)·(N_s/N_a)·(M_a/M_s)·(m_s/m_a)·P_s.
  Mit relativen Unsicherheiten von Integral, Einwaage und Reinheit zeigt das Programm „Gehalt ± U (k = 2)“ und den
  größten Beitrag (quadratische Fortpflanzung nach GUM; Molmassen gelten als exakt).
- **Automatisch auswerten** (Signale & Zuordnung): findet alle Signale, schneidet Lösungsmittel/TMS heraus (liegt
  CHCl3 mitten in den Aromaten, wird nur seine Linie per Linienzerlegung abgezogen), teilt zusammengewachsene
  Nachbarsignale, bestimmt Multipletts und die H-Zahlen (Einheit, bei der die Integrale ganzzahlig werden; optional
  „H gesamt“ aus der Summenformel) und schreibt die Zeile für den Experimentalteil.
- **Integral kalibrieren**: Signal wählen → „Integral kalibrieren …“, H-Zahl in der Tabelle überschreiben oder im
  Modus „Integral“ auf ein Integral im Spektrum klicken. Alle anderen Integrale und H-Zahlen folgen derselben Einheit;
  die Kalibrierung bleibt beim erneuten Auswerten und in der `.aprog`-Datei erhalten.
- **Quantitativ?** „Alles automatisch“ schätzt aus Pulswinkel und Wiederholzeit (D1 + AQ), wie stark langsam
  relaxierende H (Aromaten, T1 ≈ 3 s angenommen) unterschätzt werden, und meldet ab 10 % einen Hinweis mit dem
  nötigen D1 (z. B. 90°-Puls alle 3,5 s: ~29 % zu klein; zg30 mit D1 1 s: praktisch quantitativ).
- **CHCl3 in konzentrierten Proben**: wie viel der Linie bei 7.26 wirklich CHCl3 ist, wird aus den
  13C-Satelliten (±104,5 Hz, je 0,555 %) geschätzt; nur dieser Anteil wird abgezogen.
- **Stapelauswertung** (Menü → Werkzeuge → „NMR-Datenordner stapelweise auswerten …“): alle 1D-Experimente eines Ordners mit
  vielen Proben – Referenz auf das Lösungsmittel, Multipletts (1H) bzw. Peaks (13C, 19F, 31P), fertige
  Experimentalzeile, Restlösungsmittel in mol-% und Hinweise – als CSV für Excel (Semikolon, öffnet per Doppelklick).
  2D und DEPT/APT werden übersprungen; ein defektes Experiment steht mit Fehlertext in der Tabelle.
- **Fremdsignale** (CDCl3, DMSO-d6, CD3OD, Aceton-d6, C6D6; Fulmer 2010): Wasser, Aceton, Ethylacetat, Hexan/Fett, Toluol, THF, Silikonfett …
  stehen als „Fremdsignal?“ in der Fragmentspalte (alle Linien eines Lösungsmittels mit passender Aufspaltung nötig).
  Mit SMILES oder Literatur werden Signale ohne jede Zuordnung gelb markiert.
- **COSY-Bestätigung**: liegt ein COSY derselben Probe vor, bekommt jedes Kopplungsfragment „COSY ✓“ oder
  „COSY: kein Kreuzpeak“.
- **Mehrere Spektren** (Strg/Umschalt-Klick in der Liste): gleichen Kerns übereinander, gestapelt oder überlagert –
  z. B. 13C/DEPT-135/DEPT-90 oder Rohprodukt gegen Produkt.
- **Differenz** (Werkzeugleiste, wie TopSpin `sub`): aktuelles minus zweites ausgewähltes Spektrum, automatisch so
  skaliert, dass gemeinsame Signale verschwinden – z. B. Produkt − Edukt. Wird nicht in der Auswertung gespeichert.
- **Peaks picken** positiv, negativ oder beide (wie TopSpin `PSIGN`; bei DEPT/APT automatisch beide). Peaklisten im
  TopSpin-Format: „Aus TopSpin“ liest `pdata/1/peaklist.xml`, „Als peaklist.xml …“ speichert sie.
- **Peak-Bericht** für 13C, 19F, 31P (Tab Peaks): `¹³C NMR (126 MHz, CDCl3) δ 180.7, 141.0, …`.
- **Literatur:** Literaturdaten einfügen (`δ 7.21 (d, J = 8.1 Hz, 2H), …` oder 13C-Liste) → jedes Signal wird gesucht,
  bei 1H werden die Integrale verglichen, zusätzliche starke Signale gemeldet: *Verbindung bestätigt*,
  *Wahrscheinlich* oder *Passt nicht*.
- **NMR-Bibliothek (Tab Literatur):** „In Bibliothek aufnehmen“ speichert die Signale mit Name, Lösungsmittel und SMILES
  im Benutzerdatenordner (`nmr_bibliothek.json`). „In Bibliothek suchen“ vergleicht mit allen Einträgen desselben Kerns
  (Rangliste mit Bewertung, Doppelklick lädt den Eintrag als Literaturtext). „Import aus Textdatei“: eine Verbindung pro
  Absatz, erste Zeile = Name.
- **Zuordnung:** Multipletts/Peaks typischen Strukturgruppen nach ihrer Verschiebung zuordnen (Lösungsmittel und Wasser erkannt).
- **Alles automatisch** (NMR-Werkzeugleiste): wertet 1H und 13C der Probe mit einem Klick aus (Phase aus FID,
  Basislinie, Referenz auf das Lösungsmittel, Multipletts, Integrale, Peaks), dazu Fragmente, Strukturabgleich (SMILES)
  und bester Treffer der eigenen Bibliothek als Übersicht. Der PDF-Bericht enthält Fragmente und Strukturabgleich.
- **Fragmente (Tab Zuordnung):** Bausteine aus den 1H-Multipletts (mit 13C/DEPT, wenn vorhanden): Ethyl, Isopropyl, Ketten,
  Carbonylumfeld, Benzol-Substitutionsmuster, Heteroaromaten, Doppelbindungsgeometrie u. a. (Regeln aus AILSA, MIT).
  Doppelklick markiert die Signale. Hinweise, keine Beweise.
- **Fragmente aus NMR und IR (Menü Probe):** eine Liste je Probe mit Beleg 1H/13C und IR, Formel und Urteil
  („stimmen überein“, „nur NMR“, „nur IR“, „widerspricht“, „offen“), ohne gemeinsame Wahrscheinlichkeit; offene H, C und
  Doppelbindungsäquivalente; 31P/19F/11B mit häufigsten Klassen. Klick springt zum Signal bzw. zur Bande; auch im Probenbericht.
- **Substanz am NMR suchen (Menü Probe):** 13C-Liste (wahlweise 1H, DEPT, Summenformel) gegen die gemessenen Listen aus
  NMRShiftDB2; Rangliste mit fehlenden und überzähligen Signalen, Betriebsart Mischung, Überlagern, Übergabe an den
  Strukturvergleich. Name und Struktur auf Klick von PubChem (gesendet wird nur der InChIKey). Kein Treffer heißt „nicht in der Tabelle“.
- **Strukturabgleich (SMILES, Tab Zuordnung):** Summenformel, DBE und Gruppen gleichwertiger H/C aus dem SMILES
  (eigener Parser in `peakwerk/chem.py`, ohne RDKit). Multipletts bzw. 13C-Peaks werden den Umgebungen zugeordnet;
  Tabelle mit erwartetem Bereich, Messwert und „passt“, dazu die H-Bilanz. Das SMILES wird in der Auswertung gespeichert.
  Bei Systemen höherer Ordnung (Δν/J < 10, bis 8 H) wird statt der Regel erster Ordnung das Spinsystem bei der
  Messfrequenz angepasst (J aus Strukturregeln, angepasste Werte genannt), sonst steht „nicht beurteilt“ da.

## 2D-NMR

COSY, TOCSY, NOESY/ROESY, HSQC (auch editiert: CH2 rot, CH/CH3 blau), HMBC werden wie in TopSpin als Konturplot gezeigt
(F2 waagrecht, F1 senkrecht nach unten steigend). Liegen 1D-Spektren derselben Probe vor, dienen sie als Projektionen
oben und links, sonst die Maximalprojektion.

- **Mausrad:** Konturschwelle (wie in TopSpin), **Strg+Mausrad:** Zoom, Fenster aufziehen: Zoom, Doppelklick: ganzes Spektrum.
- **Cursor:** Fadenkreuz mit F2/F1-Position.
- **Projektionen** wählbar wie in TopSpin: 1D-Spektrum der Probe, Betrag-Maximum, positiv (`projp`), negativ (`projn`)
  oder Summe (`sum`) – z. B. im editierten HSQC nur die CH2-Signale (negativ).
- **Symmetrisieren** (homonuklear, wie TopSpin `sym`): von jedem an der Diagonale gespiegelten Punktpaar bleibt der
  kleinere Wert – t1-Rauschen und einseitige Artefakte verschwinden.
- **Kreuzpeaks picken** im sichtbaren Bereich (Linien eines Multipletts werden zusammengefasst, t1-Rauschstreifen
  und die COSY-Diagonale ausgelassen) → Tabelle (Doppelklick springt zum Peak), kopierbar.
  Mit **Volumenintegral** (wie TopSpin `int2d`): Summe über das Konturgebiet des Peaks über der Konturschwelle,
  relativ zum größten Peak – z. B. für NOESY-Abstände oder relative Mengen im HSQC.
- **NOESY/ROESY auswerten** (¹H/¹H): Kreuzpeak-Volumina mit örtlicher Basislinie und Rauschunsicherheit, Mittel beider
  Seiten der Diagonale, Deutung über das Vorzeichen, Abstände (etwa, nah/mittel/weit) über ein bekanntes Referenzpaar und
  Vergleich mit den H-Abständen einer CIF. Ein fehlender Kreuzpeak gilt nicht als Widerspruch; als Tabelle/CSV.
- **Bereichsintegrale:** Rechteck aufziehen (Zoom), „Sichtbaren Bereich integrieren“ – Summe aller Punkte im Rechteck,
  eingezeichnet und relativ zum ersten Bereich aufgelistet, in der Auswertung gespeichert.
- **Probe zuordnen (1D + 2D):** kombiniert 1H, 13C, DEPT-135/90, HSQC, HMBC und COSY einer Probe: je Kohlenstoff
  Typ (C/CH/CH2/CH3 aus DEPT, sonst aus editiertem HSQC bzw. HSQC + Integral), direkt gebundene H, HMBC-Kontakte und
  Gruppenvorschlag; je H-Signal Kohlenstoff, COSY-Partner und HMBC-Kohlenstoffe; dazu eine C/H-Bilanz.
  DEPT wird automatisch auf das 13C ausgerichtet (es zeigt kein Lösungsmittelsignal).
- Ohne `pdata/1/2rr` wird die SER verarbeitet (Betragsspektrum, Vorzeichen gehen dabei verloren).

**Erwartete Kreuzpeaks (Struktur):** legt HSQC-, HMBC- (2J/3J) bzw. COSY-Marken aus dem Molekül des Molekül-Reiters über
das gemessene Spektrum (orange, Rechteck = Streuung der vorhergesagten Verschiebungen; ohne OH/NH, ohne geminale und
Fernkopplungen).

## Auswertung speichern

**Menü → Auswertung speichern** (Strg+S) legt eine `.aprog`-Datei an: Verarbeitung, Referenz, Peaks, Integrale,
Multipletts, Literaturtext, qNMR-Eingaben, 2D-Schwellen und Kreuzpeaks, IR-Einstellungen, IR-Differenzreferenz,
Williamson–Hall-Auswahl und Tabellenwerte aus DOSY, UV-Kalibrierung und Arrhenius/Eyring. Die Spektren werden beim Öffnen wieder
aus den Bruker-Ordnern gelesen (auch wenn Ordner und Auswertung zusammen verschoben wurden). Beim Beenden fragt das
Programm nach, wenn etwas ungespeichert ist. **Strg+E** („Bild exportieren …“) öffnet den Abbildungsdialog: Breite in mm (85/170/160/frei), Schrift und Linien in pt, Achsenbereich, Farben (farbfehlsichtig sicher, Graustufen), Teilbilder (a), (b) …, Strukturformel und benannte Stile; Ausgabe SVG, PDF oder PNG mit dpi-Angabe (Enter übernimmt die letzten Einstellungen).
**Menü → Berichte → Bericht als PDF** (Strg+P) schreibt für das aktuelle 1D-Spektrum eine A4-Seite mit Kopfdaten, Spektrum,
Zeile für den Experimentalteil, Integralen, Multipletts und Peaks. **Menü → Exportieren → 1D-Spektrum als JCAMP-DX exportieren** schreibt ein `.jdx` (JCAMP-DX 5.01) für MestReNova, ACD/Labs
und Datenbanken. NMR-Spektren als JCAMP-DX (`.jdx`, `.dx`; x in Hz oder ppm) lassen sich auch öffnen –
sie landen automatisch im NMR-Teil, IR-JCAMP weiter im IR-Teil. Ebenso lassen sich 1D-FIDs und -Spektren anderer
Hersteller öffnen: JEOL Delta (`.jdf`), Varian/Agilent-Ordner (`fid` + `procpar`) und NMRPipe (`.fid`, `.ft`, `.ft1`);
FIDs werden wie bei Bruker verarbeitet (Fensterfunktion, Fourier-Transformation, Phase). 2D-Daten dieser Formate
werden abgelehnt.
„Zuletzt geöffnet“ merkt sich die letzten zehn Ordner/Dateien.

## Spektren verrechnen (UV/Vis, Fluoreszenz, Raman)

„Verrechnen …“: Probe − Faktor × Leerprobe/Lösungsmittel (nur gemeinsamer Bereich, Faktor per Regler oder Vorschlag aus gewähltem Bereich),
UV/Vis zusätzlich Streuuntergrund A = a·λ⁻ⁿ (0 ≤ n ≤ 4), Fluoreszenz innerer Filter F·10^((A_ex+A_em)/2) (1-cm-Küvette, 90°) und
Raman-Lage des Lösungsmittels. Reihenfolge: Referenz, Streuung, innerer Filter, Basislinie; Rezept in Sitzung und PDF, die Datei bleibt unverändert.

## Gemeinsame Basislinie und Bandenentfaltung

IR, Raman, UV/Vis, Fluoreszenz und PXRD bieten „Basislinie …“ mit Vorschau für arPLS, iterative
Polynome und lineare Ankerpunktinterpolation. Ausschlussbereiche werden bei der Schätzung nicht
gewichtet. Übernehmen korrigiert die Messkurve im Speicher; Rückgängig stellt die vorherige
Einstellung wieder her. Die ursprüngliche Datei bleibt unverändert.

IR, Raman und PXRD bieten „Entfalten …“ für einen gewählten Bereich. Mehrere Bandenzahlen werden
nach BIC oder AIC verglichen, einschließlich Einzelkurven, Residuum, Standardfehlern und
Flächenanteilen. ΔBIC/ΔAIC unter 2 kennzeichnet eine mehrdeutige Bandenzahl; zusammenfallende,
an Grenzen liegende oder statistisch schlecht bestimmte Banden sind als instabil markiert.
Die Peaktabelle kann kopiert werden. Einstellungen und ausgewähltes Modell werden in der Sitzung gespeichert.
Die Entfaltung setzt ein Gauß-Rauschmodell und eine gemeinsame Profilform voraus; breite, stark
überlappende oder asymmetrische Banden sind gegebenenfalls nicht eindeutig trennbar.

## IR

Am Peak steht der Kurzname (Bindung), der volle Name in Tabelle und Tooltip. **Ligandenaustausch** (Proben vergleichen, IR: erste Probe = freier
Ligand; oder Nanopartikel-Blatt, „IR freier Ligand“): S–H, COOH/Carboxylat mit Δν (Deacon und Phillips), NH₃⁺ und CH₂-Reste, je mit Bande, Beleg,
Sicherheit und Einschränkung; Kopieren und CSV. Hinweise, kein Nachweis der Bindung.

Achsen (Abschnitt „Einstellungen“): Transmission oder Absorption gegen cm⁻¹ oder µm.

CSV (auch deutsches Excel mit `;` und Dezimalkomma) oder JCAMP-DX öffnen, optional Summenformel, ATR-Korrektur und
Basislinie → Peaks mit Zuordnung und funktionelle Gruppen mit Wahrscheinlichkeit (Modell aus wrdmra/ir, 10343 Spektren,
35 Gruppen; Summenformel wird eingerechnet, schräge Grundlinie und Luft-CO₂ werden berücksichtigt). Spalte „Präzision / Trefferquote“:
Präzision und Trefferquote je Gruppe im Test, seltene oder kaum erkannte Gruppen sind „schwach belegt“.
Je Gruppe drei Antworten: vorhanden, nicht vorhanden oder **nicht entscheidbar** (mit Grund, z. B. p zwischen 0,2 und 0,5).
**Bekannte Proben:** eigene Spektren mit SMILES hinterlegen (oder Ordner mit JCAMP + Molfile) und Trefferquote/Präzision des
Modells darauf sehen; gespeichert in `ir_proben.json`, das Modell bleibt unverändert.
Originaldateien: Bruker OPUS (`.0`, `.1`, …, Absorbanzspektrum) und Thermo/Galactic SPC (`.spc`, erstes Unterspektrum), auch per Drag & Drop.
Dateien mit mehreren Messungen (PXRD-Scans, MGF/JCAMP, EPR-Spuren, OPUS-Blöcke) fragen beim Öffnen, welche gemeint
ist; Übergangenes wird genannt (`docs/FORMATE.md`).
**Referenz überlagern:** zweites Spektrum (Edukt, Literatur) in Orange, mit Korrelation und den Banden, die nur in
Probe bzw. Referenz vorkommen. **NIST-Bibliothek:** beim ersten Mal im Hintergrund herunterladen (~500 Spektren,
20–30 min), dann Bibliothekssuche mit Einschätzung (eindeutig/wahrscheinlich/unsicher).
**Darstellung:** Bandenbereiche (O–H/N–H, C–H, Dreifachbindung, C=O, C=C/Aromat, Fingerprint) sind schattiert und
abschaltbar; dicht liegende Beschriftungen werden gestaffelt, Doppelklick auf eine Peak-Zeile zoomt zur Bande.
**Einfügen:** zwei Spalten aus Excel (Tab, `;` oder `,`, auch Dezimalkomma) per Strg+V oder Knopf; sie werden als
CSV im Benutzerdatenordner (`%APPDATA%\peakwerk\peakwerk\eingefuegt`) abgelegt, damit die Auswertung sie wiederfindet.
Ergebnisse stehen in Reitern (Gruppen, Struktur, Peaks, Hinweise).
**Eigene IR-Bibliothek:** „Zur eigenen Bibliothek …“ speichert das Spektrum mit Name und optional SMILES im
Benutzerdatenordner (`ir_bibliothek.json`). „In eigener Bibliothek suchen“ liefert eine Rangliste nach Korrelation,
ein Doppelklick überlagert den Treffer als Referenz.
**Bericht und Export:** „Bericht als PDF“ (Strg+P) erzeugt auch für IR einen A4-Bericht mit Spektrum, Gruppen, Peaks
und Hinweisen. Die Peak-Tabelle lässt sich kopieren oder als CSV speichern; „Experimentalteil kopieren“ liefert
`IR (ATR): ν̃ = 1710 (s), … cm⁻¹`.
**Strukturabgleich (SMILES):** Aus dem SMILES werden die erwarteten Gruppen (C=O-Typen, O–H, N–H, C≡N, C≡C, Aromat,
C–O, NO2) bestimmt und mit den gefundenen (p ≥ 0,5) verglichen: „erwartet + gefunden“, „erwartet, aber fehlt“,
„unerwartet“. Das SMILES wird in der Auswertung gespeichert und steht im PDF-Bericht.
**Referenz abziehen:** Mit „Referenz abziehen (Differenz)“ zeigt eine grüne Kurve Probe − k·Referenz (Lösungsmittel- oder
Hintergrundabzug). Der Faktor k ist automatisch (kleinste Quadrate über den gemeinsamen Bereich) oder von Hand einstellbar.
Referenz, Faktor, automatische Skalierung und Differenzschalter werden in der Auswertung gespeichert.

CSV ohne Kopfzeile (auch `;` und Dezimalkomma): Randpunkte mit exakt 0 vor einem Sprung (Geräteartefakt) werden verworfen und gemeldet.

## MS (HRMS)

Darstellung: relative Intensität in % (Vorgabe) oder absolut; LC-MS-Chromatogramm in min (Vorgabe) oder s.

Reiter **MS** (`peakwerk/ms/`), auch ohne Spektrum nutzbar:
- **Exakte Masse & HRMS:** Summenformel oder SMILES, Ion ([M+H]+, [M+Na]+, [M+K]+, [M+NH4]+, [M]+, [M+2H]2+, [M−H]−,
  [M+Cl]−, [M]−), Methode und gemessenes m/z → berechnetes m/z (Elektronenmasse berücksichtigt), Abweichung in ppm
  (grün innerhalb der eingestellten Toleranz, standardmäßig ±5 ppm) und die Zeile für den Experimentalteil:
  `HRMS (ESI): m/z [M+Na]+ calcd for C13H18NaO2 229.1199, found 229.1201 (Δ +0.9 ppm).`
- **Isotopenmuster** des Ions (Tabelle und orange Striche im Spektrum, auf den gemessenen Peak skaliert).
- **Summenformel aus m/z:** erlaubte Elemente (z. B. `CHNOSClBr`) und Toleranz → Kandidaten für das neutrale M nach
  ppm sortiert; Regeln: DBE ganzzahlig ≥ 0; ab 200 Da (neutral) zusätzlich (H+Halogen)/C ≥ 0,2, H/C ≤ 3,1, N/C ≤ 1,3,
  O/C ≤ 1,2 (kleine Moleküle wie Harnstoff oder CCl4 lägen sonst außerhalb). Ist ein Spektrum geladen, wird
  zusätzlich das Muster M+1/M+2 verglichen (Cl, Br, S fallen so auf). Doppelklick übernimmt die Formel.
- **Massenspektrum** als CSV/TXT (m/z, Intensität; Tab, `;` oder `,`, auch Dezimalkomma), Profil oder Strichspektrum.
  Peaks werden gepickt, der stärkste wird als gemessener Wert vorgeschlagen; Doppelklick auf einen Peak übernimmt ihn.
  CSV-Dateien, die im MS-Reiter abgelegt werden, öffnen als Massenspektrum (sonst als IR).
  Originalformate: mzXML, mzML (auch `.mzML.gz`; MS1-Scans gemittelt), MGF (erstes Spektrum), JCAMP-DX
  (`MASS SPECTRUM`, Peaktabelle) und AIA-MS (`.cdf`, netCDF-3, gemittelt).
- **LC-MS** (mzXML, mzML, AIA mit Scan-Zeiten; Kern `peakwerk/ms/lcms.py`): Hat der Lauf mehr als einen MS1-Scan über eine
  Zeitspanne, erscheint über dem Spektrum das Chromatogramm (TIC, grau). **Klick** zeigt das Spektrum dieses Scans,
  **Ziehen** des blauen Bereichs mittelt über die Zeit; ein grauer Bereich kann als Untergrund abgezogen werden.
  **EIC:** m/z-Liste mit Fenster in ppm (Vorgabe 10); „EIC aus Formel“ setzt [M+H]⁺ und [M+Na]⁺ (negativer Lauf: [M−H]⁻).
  **MS2:** Reiter „MS2“ mit Zeit und Vorläufer-m/z, Doppelklick zeigt das Fragmentspektrum.
  Direkteinspritzung bleibt ein gemitteltes Spektrum (Bereich = ganzer Lauf). Zeitbereich und EIC-Massen stehen in der Sitzung.
- **MS/MS** (Reiter „MS/MS“ unter dem Spektrum; Kern `peakwerk/ms/fragments.py`): wertet das gezeigte Spektrum aus –
  MS2-Scan eines Laufs oder eine Peakliste/MGF (Vorläufer-m/z aus `PEPMASS` bzw. von Hand). Vorläuferformel aus dem
  SMILES-Feld (Probenmolekül wird eingetragen) oder dem Formelfeld. Je Peak (≥ 1 %): **mögliche** Teilformeln des
  Vorläuferions (± ppm, mindestens 1 mDa, DBE ≥ −0,5, `+` gerade-, `+•` ungeradelektronisch), Neutralverlust und bei
  bekannter Struktur eine mögliche Teilstruktur (Bruch von höchstens zwei Bindungen, ± 2 H), im Strukturbild
  hervorgehoben. Ohne Formel nur Verluste aus der m/z-Differenz. Eine Referenz (MassBank-JSON, Peakliste oder ein im
  Molekül-Reiter geladenes MassBank-Spektrum) wird gespiegelt gezeigt, mit Kosinus (Gewicht √Intensität).
  Das sind Vorschläge, keine Identifizierung: Umlagerungen (z. B. SO₂-Abspaltung mit Neuverknüpfung) fehlen, und
  Isomere erklären oft ähnlich viel. Nur einfach geladene Ionen, höchstens 100 Schweratome / 110 Bindungen.
- **Elementaranalyse (CHNS):** C/H/N/S in % aus derselben Formel, optional mit Solvat (`0.5 H2O`, `1/3 CH2Cl2`);
  gefundene Werte (auch mit Dezimalkomma) werden gegen die übliche Grenze ± 0,4 % geprüft (grün/rot), dazu die Zeile
  `Anal. calcd for C13H18O2: C 75.69, H 8.80. Found: C 75.52, H 8.91.`
- Eingaben und Spektrum werden in der `.aprog`-Auswertung gespeichert; **Bericht als PDF** (Strg+P) mit Spektrum,
  HRMS-Zeile, Isotopenmuster, Kandidaten und Peaks.

## DC-Laufmittel

Der Reiter **DC** berechnet binäre Laufmittelgemische für Kieselgel, Aluminiumoxid und RP-18.
Die Literaturwerte und Modellparameter stammen aus der Tabelle DC-Laufmitteloptimierung v5.
Die Abschätzung nach Snyder und die Selektivitätsparameter liefern bis zu 20 mischbare Alternativen.
Rezepte können als CSV geladen und Alternativen als CSV gespeichert werden.
Rf-Werte sind nicht vorhersagbar; alle Vorschläge sind experimentell zu prüfen.

## Achsen aus der Kopfzeile
Nennt eine Tabelle Größe und Einheit (z. B. „Energy (eV)“, „%T“, „Temperature (K)“, „d-spacing (Å)“, „Time (µs)“),
wird danach umgerechnet und die Achse vorgewählt; unklare Köpfe gelten als nicht erkannt. Eine eigene Achsenwahl
bleibt, „Achsen automatisch“ nimmt sie zurück.

## UV/Vis

Reiter **UV/Vis** (`peakwerk/uv/`): Spektrum als CSV/TXT (Wellenlänge in nm oder Wellenzahl in cm⁻¹, Absorption oder
%T – wird erkannt und umgerechnet; Tab, `;` oder `,`, auch Dezimalkomma). Auch Thermo/Galactic SPC (`.spc`) und
JCAMP-DX (`##DATA TYPE=UV/VIS SPECTRUM`) lassen sich öffnen.

Achsen unter „Darstellung“: Absorption A, Transmission %T, ε (nur mit Konzentration und Schichtdicke) oder normiert gegen
nm, eV oder cm⁻¹. Ausgewertet wird immer in nm und A.

- **Cary-WinUV-CSV** mit mehreren Spektren: Auswahl nach Namen (vorgewählt das erste, das keine Basislinie ist),
  weitere Spektren der Datei überlagerbar; Absorption über 3 wird als gesättigt markiert (ohne ε). Andere Leser melden
  Dateien mit mehr als zwei Zahlenspalten.
- **λmax** ab einer wählbaren Wellenlänge (Vorgabe 200 nm: darunter absorbieren Lösungsmittel und Küvette), mit
  Mindest-Prominenz; Werte im Spektrum beschriftet, Doppelklick in der Tabelle zoomt zur Bande.
- **ε nach Lambert-Beer** (ε = A / (c · d)): Konzentration in mg/mL plus Summenformel/SMILES (Molmasse aus den
  mittleren Atommassen) oder direkt in µmol/L, Schichtdicke.
- **Absorptionskante und optische Bandlücke** (Wendetangente an der langwelligen Flanke der letzten Bande, E = 1239,84/λ).
- **Tauc-Auftragung** (Auswahl „Bandlücke“): (F·hν)² für direkt, (F·hν)^½ für indirekt erlaubte Übergänge gegen hν
  in einem eigenen Diagramm; Gerade automatisch an der Kante (20–70 % der Höhe) oder durch Ziehen des Bereichs,
  Eg = Schnitt mit der Energieachse. **Festkörper:** Haken „Diffuse Reflexion“ – Datei mit %R, F(R) = (1−R)²/2R
  (Kubelka-Munk). Zeile `UV/Vis (diffuse reflectance): Eg(opt) = 2.50 eV (Tauc, direct).`
- **Experimentalteil:** `UV/Vis (MeCN): λmax (lg ε) = 254 (3.90), 310 nm (3.40).`; PDF-Bericht (Strg+P); alles in
  der `.aprog`-Auswertung. CSV-Dateien, die im UV/Vis-Reiter abgelegt werden, öffnen als UV/Vis-Spektrum.

## Fluoreszenz

Achsen: Intensität a. u. (Vorgabe) oder normiert gegen nm, eV oder cm⁻¹ (bei eV/cm⁻¹ mit Jacobi-Faktor λ²).

- **Öffnen:** Emissionsspektrum als CSV/TXT (Wellenlänge, Intensität); Streulicht der Anregung wird über „Auswerten
  ab“ (Vorgabe λex + 10 nm) ausgeschlossen.
- **Auswertung:** Emissionsmaxima mit relativer Intensität und Halbwertsbreite; das UV/Vis-Spektrum aus dem
  UV/Vis-Reiter wird grau mitgezeichnet. „λabs und A(λex) aus UV/Vis-Reiter“ übernimmt die längstwellige Bande
  (→ Stokes-Verschiebung in cm⁻¹) und die Absorption bei λex.
- **Quantenausbeute (relativ):** Φ = Φref · (F/Fref) · (fref/f) · (n²/nref²) mit Absorptanz f = 1 − 10⁻ᴬ; Standards
  nach Brouwer 2011 (Chininsulfat, Fluorescein, Rhodamin 6G/101, 9,10-Diphenylanthracen, Cumarin 153,
  Kresylviolett) mit Φ und Brechungsindex; Brechungsindex der Probe aus dem Lösungsmittel. Die Emission des
  Standards wird geladen und im selben Bereich integriert (oder F von Hand). Warnung bei A > 0,1 (innerer Filter).
- **Verdünnungsreihe:** Fläche gegen Absorptanz für Probe und Standard, Φ aus den Steigungen mit erweiterter
  Unsicherheit (95 %) und größtem Beitrag; Warnung bei A > 0,1, Krümmung und Achsenabschnitt; Excel-Export.
- **Detektorkorrektur:** Kurve (Faktor oder Empfindlichkeit) laden; laut Kopf schon korrigierte Dateien bleiben unverändert.
- **Farbe:** CIE-1931-Koordinaten (x, y) des Emissionsspektrums (380–780 nm) mit Farbfeld, in der Zeile als
  `CIE (x, y) = (0.15, 0.08)`; Normspektralwerte als Gauß-Näherung (Wyman 2013, Abweichung ≤ 0,015 an der Spektralfarbkante).
- **Anregungsspektrum:** laden, Maxima bestimmen, gegen die Banden aus dem UV/Vis-Reiter prüfen (±10 nm; ohne
  passende Absorptionsbande Hinweis auf emittierende Verunreinigung oder Aggregate), λex per Knopf auf das stärkste
  Maximum setzen; in der Zeile als `excitation maxima 382 nm`.
- **Experimentalteil:** `Fluorescence (MeCN, λex = 380 nm): λem = 470 nm, Stokes shift 5039 cm⁻¹, ΦF = 0.27
  (quinine sulfate)`; steht nach der UV/Vis-Zeile in der Charakterisierung. PDF, Speichern in der Auswertung.

## HPLC/GC

Darstellung: Zeit in min/s, Signal in der Einheit der Datei (aus dem Spaltenkopf) oder normiert auf 100.

Reiter **HPLC/GC** (`peakwerk/chrom/`): Chromatogramm als CSV/TXT/ASC (Zeit in min oder s – wird erkannt –, Signal;
Tab, `;` oder `,`, auch Dezimalkomma) oder AIA/ANDI-`.cdf` (netCDF-3, ASTM E1947).
- **Peaks** ab S/N 10 (einstellbar); Grenzen vom Maximum abwärts bis auf Rauschniveau oder bis zum Tal zum Nachbarn
  (Lotfällung), Fläche über der Geraden zwischen den Grenzpunkten (eingezeichnet und schattiert).
- **Tabelle:** tR, Beginn, Ende, Höhe, Fläche, Flächen-% (Hauptpeak fett), für Excel kopierbar; Doppelklick zoomt.
- **Zeitfenster** (Totzeit, Lösungsmittelpeak auslassen; auch „Sichtbaren Bereich als Fenster“) und Mindestfläche.
- **Chirale Phase:** Haken „chiral“ → ee aus den zwei größten Peaks, Auflösung Rs (Warnung unter 1,5) und die Zeile
  `tR (major) = 8.12 min, tR (minor) = 9.40 min, 95% ee`.
- **Experimentalteil:** `HPLC (C18, MeCN/H2O 60:40, 1 mL/min, 254 nm): tR = 5.32 min, purity 98.0% (area)`;
  PDF-Bericht (Strg+P), Einstellungen in der `.aprog`-Auswertung. Im HPLC/GC-Reiter abgelegte CSV-Dateien öffnen
  als Chromatogramm.
- **Mehrere Detektorkanäle:** Hat eine CSV/TXT mehr als zwei Spalten, wird die Signalspalte rechts unter
  „Signalspalte“ gewählt (Vorgabe: die zweite). AIA/ANDI enthält nur einen Kanal.
- **Quantifizieren …:** Substanzen mit t_R ± Zeitfenster anlegen (z. B. aus dem markierten Peak), Kalibrierpunkte aus
  dem geöffneten Standard übernehmen oder einfügen (Konz., Fläche; mit internem Standard zusätzlich Konz. und Fläche
  des ISTD). Gerade, Residuen, R², LOD 3,3·s/m, LOQ 10·s/m. Gehalt der Probe mit Verdünnungsfaktor und 95-%-Bereich
  (Miller & Miller, Gl. 5.9) in Peaktabelle und Kacheln; in die Experimentalzeile nur Werte ≥ LOQ im
  Kalibrierbereich. Lineare Regression, Gewichtung 1, 1/x oder 1/x² wählbar (relative Abweichung je Standard sichtbar).
- **Überlagerung:** weitere Chromatogramme darüberlegen, ein-/ausblenden, optional normiert oder versetzt;
  ausgewertet wird nur das geöffnete.
- **Messreihe:** „Vorlage aus den Reitern übernehmen“ nimmt die Kalibrierung mit; Gehalt je Probe steht in der
  CSV-Tabelle. Abweichende Verdünnung/ISTD-Konzentration je Probe über „Verdünnung / ISTD-Konzentration …“.

## TGA/DSC (Thermoanalyse)

Darstellung: x in °C, K oder Zeit (mit Zeitspalte); Masse in % oder mg, Wärmestrom in W/g oder mW (mit Einwaage), Exo-Richtung umkehrbar.

- **Öffnen:** CSV/TXT-Export des Geräts; Temperatur- und Masse- bzw. Wärmestromspalte werden über die Kopfzeile
  gefunden (`Temp./°C`, `Mass/mg`, `Heat Flow (mW)`, `DSC/(mW/mg)` …), sonst die ersten beiden Spalten. TGA oder DSC
  wird an Kopfzeile bzw. Kurvenform erkannt und ist umschaltbar. Nur das erste Aufheizen wird ausgewertet.
- **TGA:** Masse in % der Anfangsmasse; Stufen aus den Maxima der DTG (−dm/dT) mit Bereich, extrapoliertem Onset,
  DTG-Maximum, Massenverlust und Restmasse; Td5% und Rückstand bei Endtemperatur.
- **DSC:** endo- und exotherme Peaks (Richtung „endotherm nach oben/unten“ wählbar) mit Onset (Wendetangente ∩
  Basislinie), Peak, Ende und Enthalpie ΔH in J/g (Signal in W/g oder in mW mit Einwaage; Heizrate nötig).
- **Experimentalteil:** `TGA (N2, 10 K/min): Td5% = 245 °C; mass loss 10.0% (onset 108 °C), …; residue 30.0% at 600 °C`
  bzw. `DSC (10 K/min): endotherm onset 143.9 °C, peak 150.0 °C, ΔH = 45 J/g`; steht auch in der Charakterisierung.
- PDF-Bericht (Strg+P), Speichern in der `.aprog`-Auswertung.

## PXRD (Pulverdiffraktometrie)

Darstellung: x als 2θ, d oder Q (eingestellte Strahlung); y als Counts, normiert, Wurzel oder logarithmisch. Ausgewertet wird immer in 2θ.

- **Öffnen:** `.xy` (wird immer als Diffraktogramm geöffnet), CSV/TXT/DAT mit 2θ und Intensität.
  Gerätedateien: PANalytical `.xrdml`, Bruker `.brml`, Rigaku `.rasx` und `.ras` (Strahlung wird aus dem Kopf übernommen;
  Bruker `.raw` wird nicht gelesen, bitte als `.xy`/`.brml` exportieren).
  Nennt der Kopf einer Textdatei die Wellenlänge (Synchrotron), gilt sie; sonst »Andere Wellenlänge …«.
- **Reflexe:** Untergrund nach SNIP (gestrichelt), Lage (Schwerpunkt der oberen Hälfte), d-Wert nach Bragg für
  Cu/Co/Mo/Fe/Cr/Ag Kα1, relative Intensität, Halbwertsbreite und Kristallitgröße nach Scherrer (K einstellbar,
  Gerätebreite eines Standards wird abgezogen). Doppelklick zoomt zum Reflex.
- **Referenzvergleich:** CIF der Einkristallstruktur (Pulverdiagramm wird berechnet, siehe unten), berechnetes oder
  gemessenes Diffraktogramm laden;
  Referenzreflexe stehen als orange Striche nach unten. Ergebnis: wie viele Referenzreflexe (≥ 10 %) gefunden sind,
  mittlere Verschiebung, fehlende Reflexe und Reflexe ohne Referenz („neu“ – Fremdphase, Edukt).
- **Williamson–Hall:** Ab drei Reflexen über 10 % zeigt eine Kachel Kristallitgröße und Mikroverspannung aus β·cosθ gegen 4·sinθ
  (mit abgezogener Gerätebreite).
- **Experimentalteil:** `PXRD (Cu Kα): 2θ = 12.00 (100), 24.10 (45), …°` (zehn stärkste Reflexe); steht auch in der
  Charakterisierung. PDF-Bericht, Speichern in der `.aprog`-Auswertung (mit Referenz).
- **Phasen suchen …** (Abschnitt „Auswertung“): vergleicht mit allen CIF-Dateien eines gewählten Ordners (nur gelesen)
  und den gespeicherten COD-Dateien, auch als Gemisch bis drei Phasen. Je Phase: Punkte, getroffene starke Linien,
  erklärter Intensitätsanteil, Nullpunktversatz; nicht erklärte Reflexe werden aufgelistet. Keine Gewichtsanteile.
  Treffer lassen sich als Referenz übernehmen oder direkt verfeinern.
- **Zelle bestimmen …:** Indizierung aus bis zu 20 Reflexen: kubisch, tetragonal, hexagonal, orthorhombisch, monoklin
  (P/C); keine triklinen Zellen. Monoklin wird nur gesucht, wenn keine höhersymmetrische Zelle mit M20 ≥ 20 passt.
- **Zelle verfeinern …:** Ganzprofilanpassung ohne Strukturmodell (Pawley) mit Startzelle aus Zellbestimmung,
  Elementarzelle, Referenz- oder beliebiger CIF; Raumgruppe bestimmt Kristallsystem und Auslöschungen. Pseudo-Voigt mit
  Caglioti-Breite, Nullpunkt oder Probenhöhe, Chebyshev-Untergrund, Kα2 (abschaltbar). Ergebnis: Gitterparameter und
  Volumen mit Standardabweichung (mit Bérar-Lelann-Faktor), R_wp; R_exp und GoF nur bei Zählraten. Bild
  gemessen/berechnet/Differenz mit hkl-Strichen, Kopieren, PDF, Sitzung. Keine Rietveld-Verfeinerung.

## CV (Cyclovoltammetrie)

Darstellung: E in V/mV (um den Fc-Versatz verschoben, „vs.“ an der Achse), Strom in A…nA oder Stromdichte (mit Elektrodenfläche), IUPAC- oder US-Konvention.

- **Öffnen:** CSV/TXT mit Potential und Strom (Spalten über die Kopfzeile, mV wird erkannt) sowie Originaldateien von
  Gamry (`.DTA`, nur CV/LSV), BioLogic EC-Lab (`.mpt`, Textexport) und CH Instruments (Text), auch `.xlsx` (erstes Blatt,
  erstes Spaltenpaar) und UTF-16; die Messreihenfolge
  bleibt erhalten, Hin- und Rückläufe werden an den Umkehrpunkten getrennt. Alle Zyklen blass, der gewählte kräftig.
- **Redoxpaare:** anodische und kathodische Peaks (Strom über der Grundlinie des Abschnitts) werden zu Paaren
  zusammengefasst: Epa, Epc, E1/2, ΔEp, ipc/ipa und Einstufung reversibel (ΔEp ≤ 90 mV, ipc/ipa 0,8–1,2),
  quasireversibel oder irreversibel.
- **Bezug:** E1/2 von Ferrocen eintragen oder bei internem Ferrocen das Paar markieren → „Gewähltes Paar ist
  Ferrocen“; alle Werte dann vs Fc/Fc⁺. Andere Bezugselektroden (Ag/AgCl, SCE …) nur als Beschriftung.
- **HOMO/LUMO** (nur vs Fc/Fc⁺): aus dem ersten Oxidations- bzw. Reduktionsonset (Wendetangente), Fc-Niveau 4,8 eV
  (einstellbar, z. B. 5,1 eV); Rückwellen eines Paares zählen nicht; dazu die elektrochemische Bandlücke.
- **Experimentalteil:** `CV (0.1 M nBu4NPF6, CH2Cl2, 100 mV s⁻¹; vs Fc/Fc⁺): E1/2 = 0.00 V (ΔEp = 69 mV), Epa = 0.65 V
  (irrev.)`; steht auch in der Charakterisierung. PDF, Speichern in der Auswertung.

## Charakterisierung für den Experimentalteil

**Menü → Berichte → Charakterisierung für den Experimentalteil …** (Strg+K, `peakwerk/characterisation.py`) setzt alle fertigen
Zeilen der offenen Auswertungen zu einem Absatz zusammen, in der üblichen Reihenfolge Probe, ¹H, ¹³C, ¹⁹F, ³¹P, IR,
UV/Vis, HRMS, Elementaranalyse, HPLC/GC (je Kern das gewählte Spektrum, DEPT/APT und Differenzspektren nicht). Oben im Fenster
stehen die Probenangaben: **Ausbeute** (Masse und theoretische Stoffmenge; Molmasse aus der Formel im MS-Reiter oder
dem SMILES), **Aussehen**, **Smp.**, **Rf** mit Laufmittel – sie werden in der Auswertung gespeichert. Der Text ist vor
dem Kopieren bearbeitbar:
`Yield: 85% (175 mg, 0.85 mmol); colourless solid; mp 75–77 °C; Rf = 0.30 (PE/EtOAc 4:1); ¹H NMR (500 MHz, CDCl3) δ 7.22 …;
¹³C NMR (126 MHz, CDCl3) δ 180.7, …; HRMS (ESI): m/z …; Anal. calcd for C13H18O2: C 75.69, H 8.80. Found: C 75.52, H 8.91.`

## Lebensdauer

Darstellung: Zeit in ns/µs/ms, Counts logarithmisch, linear oder auf 1 normiert.

Reiter **Lebensdauer** (`peakwerk/decay/`): Abklingkurve (TCSPC, Zeit/Counts als CSV/TXT; Sekunden werden in ns
umgerechnet, µs/ms für Phosphoreszenz wählbar), logarithmisch mit Residuen.
- **Fit** mit 1–3 Exponentialtermen, Poisson-gewichtet, χ²; ohne IRF als Tail-Fit ab dem Maximum, mit IRF
  (Streulicht-Messung) als Reconvolution mit IRF-Verschiebung. Fitbereich über Felder oder durch Ziehen.
- **Gestreckte Exponentialfunktion** (Modell „Gestreckt (β)“): I = I0·exp(−(t/τ)^β), 0,1 ≤ β ≤ 1, mit ⟨τ⟩ = (τ/β)·Γ(1/β)
  ± Standardfehler; „Modelle vergleichen“ stellt χ², AICc und BIC aller Modelle nebeneinander (kein Modell wird als richtig
  ausgegeben). Ohne IRF ist t = 0 das Maximum; kr/knr aus ⟨τ⟩ sind nur Näherungen.
- **Ergebnis:** τ, Amplituden, Intensitätsanteile, Amplituden- und Intensitätsmittel; mit Φ die Raten kr = Φ/τ und
  knr = (1−Φ)/τ. „Aus Fluoreszenz übernehmen“ holt Φ, Emissionsmaximum, λex und Lösungsmittel.
- **Stern-Volmer** (Knopf im Abschnitt „Probe & Raten“): Löschreihe [Q] (mmol/L) gegen τ oder I eintragen, Gerade
  τ0/τ bzw. I0/I = 1 + KSV·[Q] mit Diagramm, R² und Hinweis bei Achsenabschnitt ≠ 1; kq = KSV/τ0 (τ0 aus der Reihe
  oder bei Intensitäten aus dem aktuellen Fit). Ergebnis hängt an der Experimentalzeile und wird gespeichert.
- **Experimentalteil:** `τ1 = 0.49 ns (16%), τ2 = 3.99 ns (84%), τav = 1.89 ns (λex = 375 nm); kr = 2.1 × 10^8 s−1, …`
  – auch im Charakterisierungsabsatz und im Probenbericht.

## EPR

Darstellung: Feld in mT, G oder g-Wert (mit der eingestellten Mikrowellenfrequenz), Signal a. u. oder normiert.

Reiter **EPR** (`peakwerk/epr/`): Ableitungsspektrum als CSV/TXT (Feld in mT oder G – Werte über 1000 gelten als G –,
Signal). Direkt lesbar sind auch Bruker BES3T (`.DSC`/`.DTA`) und ESP/WinEPR (`.par`/`.spc`); die Mikrowellenfrequenz kommt
aus dem Kopf.
- **Linien** aus Maximum/Minimum-Paaren (Schwelle mindestens 6× Rauschen), Mitte am Nulldurchgang,
  g = 71,4477 · ν(GHz) / B(mT), Linienbreite ΔBpp; Mikrowellenfrequenz aus dem Messprotokoll eintragen.
- **Hyperfein-Multiplett:** giso aus der Mitte, A aus dem mittleren Linienabstand (mT und MHz), Kernspin I = (n−1)/2
  bei einem Kern; Hinweis bei ungleichen Abständen. Doppelintegral als relatives Maß der Spinzahl.
- **g unter dem Mauszeiger** für anisotrope Pulverspektren (g∥, g⊥ ablesen).
- **Experimentalteil:** `EPR (X-band, 9.43 GHz, toluene, 298 K): giso = 2.0057, A = 1.57 mT (44.1 MHz, 3 lines, I = 1)`.

## Raman

Reiter **Raman** (`peakwerk/raman/`): Spektrum als CSV/TXT (Raman-Verschiebung in cm⁻¹, Intensität), Thermo/Galactic SPC (`.spc`) oder
JCAMP-DX (`##DATA TYPE=RAMAN SPECTRUM`).

Achsen: Intensität oder normiert gegen Verschiebung (cm⁻¹) oder, mit Laserwellenlänge, Wellenlänge (nm).

- **Basislinie** (SNIP, gegen Fluoreszenzuntergrund; Fensterbreite einstellbar), Rohspektrum und Basislinie blass.
- **Banden** mit relativer Intensität (vs/s/m/w), Halbwertsbreite und typischer Zuordnung (S–S, C–S, C≡C/C≡N, C=C,
  Ringatmung, M–O/M–N, Gitterschwingungen …); Doppelklick zoomt.
- **Kohlenstoffmaterialien:** D-, G- und 2D-Bande mit ID/IG und I2D/IG (Höhenverhältnisse).
- **IR-Vergleich:** zu jeder Raman-Bande die nächste Bande aus dem ausgewerteten IR-Reiter (±10 cm⁻¹, Spalte „IR“);
  fallen bei mindestens vier Banden in beiden Spektren kaum welche zusammen, Hinweis auf ein Inversionszentrum
  (Alternativverbot) – nur Lagevergleich, kein Beweis.
- **Experimentalteil:** `Raman (λexc = 532 nm, solid): ν̃ = 473 (vs), 218 (s), 152 (m) cm−1.` – steht nach der IR-Zeile.

## CD

Reiter **CD** (`peakwerk/cd/`): Circulardichroismus als CSV/TXT (nm, CD in mdeg, ΔA oder Δε).

Achse wählbar: mdeg (Vorgabe), Δε oder molare Elliptizität [θ]; die letzten beiden brauchen Konzentration und Schichtdicke.

- **Umrechnung** in Δε = θ/(32 980·c·d) bzw. ΔA/(c·d) mit Konzentration (µmol/L) und Schichtdicke; molare
  Elliptizität [θ] = 3298,2·Δε.
- **Cotton-Effekte** (positive und negative Extrema) und **Nulldurchgänge** (Exziton-Couplet).
- **Dissymmetriefaktor** g_abs = Δε/ε, wenn im UV/Vis-Reiter das Absorptionsspektrum derselben Lösung offen ist.
- **Experimentalteil:** `CD (MeCN, c = 1.0 × 10^−4 M): λ (Δε) = 260 (+11.9), 290 (−7.9) nm.` – steht nach der UV/Vis-Zeile.

## DLS (Partikelgröße)

Reiter **DLS** (`peakwerk/dls/`): Export der dynamischen Lichtstreuung als CSV/TXT mit Spaltenköpfen wie beim
Malvern Zetasizer (`Size Classes (d.nm)`, `Intensity (Percent)`, `Volume (Percent)`, `Number (Percent)`,
`Correlation Delay Times (µs)`, `Correlation Data`); Verteilung und Korrelogramm dürfen in einer Datei stehen.

Darstellung als Histogramm (Fehlerbalken aus „Std Dev“), Kurve oder beides, dazu angepasste Gauß- (linear in d) oder
Lognormalkurve mit R², Beschriftung „d = … nm“ (Mittelwert Σ d·p / Σ p) und Summenkurve.

- **Histogramm** der Größenverteilung über logarithmischer Durchmesserachse, wählbar nach Intensität, Volumen oder
  Anzahl (soweit in der Datei); D10/D50/D90 als Linien.
- **Kennzahlen:** gewichteter Mittelwert, Modus, D10/D50/D90 (Summenkurve über logarithmische Klassengrenzen) und
  Span = (D90 − D10)/D50, für jede Gewichtung in der Tabelle.
- **Kumulantenanalyse** (ISO 22412) von g2(τ): Z-Average über Stokes-Einstein und PDI; Temperatur, Viskosität,
  Brechungsindex, Wellenlänge und Streuwinkel einstellbar (Vorgabe Wasser, 25 °C, 633 nm, 173°). Dispersionsmittel wählbar (Wasser, Toluol,
  n-Hexan, n-Heptan, Cyclohexan, Methanol, Ethanol; η und n bei 10–60 °C aus Stoffdaten, überschreibbar, nur für die Kumulanten).
- **Zetasizer-Tabellenexport** (Blöcke „Size | Mean | Std Dev“ nebeneinander, „Number %“ u. a.): wird zusammengesetzt und
  nach Größe sortiert, Standardabweichung als Fehlerbalken. Ohne Intensitätsverteilung kein Z-Average/PDI.
- **Experimentalteil:** `DLS (25 °C, 173°, 633 nm): Z-average 100 nm, PDI 0.20; intensity-weighted mean 105 nm, mode 106 nm, D10/D50/D90 = 68/100/148 nm, span 0.80.` – steht nach der PXRD-Zeile.

## Kristall (CIF)

### Verfeinerungen vergleichen ab 1.6.0

Im Kristallmodul die Referenz **A** öffnen. Unter **Verfeinerungen vergleichen** mit
**Läufe hinzufügen** eine oder mehrere CIF-, RES- oder INS-Dateien auswählen.
Die Auswahlliste wechselt den Vergleichslauf **B**. Die geladene Referenz bleibt unverändert.
**Entfernen** nimmt nur den gewählten Eintrag aus der Liste.

- Die Tabelle zeigt verfügbare Kennzahlen mit Differenz B − A. Ein Strich bedeutet fehlende Angaben.
  Vor der Interpretation Reflexsatz, Schwellen, Gewichtung und Modellumfang prüfen.
  Ein kleinerer R-Wert allein entscheidet nicht über das bessere Modell.
- Der Atomvergleich berücksichtigt Nebenlagen. Er ordnet Namen ohne Beachtung der Großschreibung zu.
  Für SHELX-Speziallagen rechnet der Vergleich den Besetzungsfaktor anhand der Symmetrie
  in die Platzbesetzung um. Die Originaldaten bleiben unverändert.
  Mehrdeutige Namen werden markiert. Geänderte Namen erscheinen als entfernt oder neu.
  Bei passenden Zellen und gleichen Symmetrieoperationen zeigt er Positionsänderungen ab 0,0005 Å
  mit periodischen Zellgrenzen in der Referenzzelle. Für die Zelle gilt eine numerische Toleranz
  von 0,2 % zuzüglich 0,005 Å bzw. Grad. Die Modelle müssen denselben Ursprung und dieselbe
  Aufstellung haben. Es erfolgt keine automatische Überlagerung.
- Die Sitzung merkt sich Dateipfade und Auswahl. Der CSV-Export enthält den vollständigen
  aktuellen Vergleich, der Kristall-PDF-Bericht bis zu 50 Atomänderungen. Eine neue
  Referenz setzt die Liste zurück.

### Elektronendichte ab 1.5.0

Zuerst die passende CIF-, INS- oder RES-Datei öffnen. Unter **Elektronendichte** die Reflexdatei
laden oder sie auf das Programm ziehen. **Fo** zeigt die ungewichtete Fourier-Karte,
**Fo − Fc** die Differenzkarte. Die Achsen zeigen Bruchkoordinaten, auch bei schiefwinkligen Zellen.
Mit dem Schieber durch die Schnitte blättern. **CCP4 speichern** exportiert das ganze Volumen.
Rot kennzeichnet negative, Blau positive Werte. Der Nullreflex fehlt, die Karte hat Mittelwert null.

- FCF LIST 6 liefert Fo², Fc und berechnete Phasen. Bei LIST 4 ergänzt das Atommodell die Phasen.
  Auch CIF-Reflextabellen mit der Endung .hkl werden erkannt. Die ungewichtete Karte kann von den
  Restdichtewerten der Verfeinerung abweichen. Die FCF-Werte müssen auf gemeinsamer Skala vorliegen. Vorhandene Zellparameter werden verglichen.
- HKLF 4 liefert Intensitäten. Das Programm berechnet Fc und Phasen mit Gemmi aus dem Modell
  und passt die Fo-Skala durch ungewichtete kleinste Quadrate an Fc an. Äquivalente Intensitäten
  werden gemittelt, negative Mittelwerte auf null gesetzt. Systematische Auslöschungen entfallen.
  Zuordnung, Indizierung und Ursprung selbst prüfen. Keine Zwillings-, Extinktions- oder anomale Korrektur.
- Grenze von 32 MB, 300 000 verwendeten Reflexen und 16 Millionen Gitterpunkten.
  Sitzungen merken sich Reflexdatei und Schnitt. Beim Wiederöffnen muss die Datei noch verfügbar sein.
- **SHELX starten** übergibt eine geöffnete INS/RES und eine ausgewählte HKL als
  `struktur.ins` und `struktur.hkl` in einem neuen Unterordner an ein separat installiertes
  SHELXT oder SHELXL. Die Steueranweisungen müssen zum gewählten Programm passen.
  Ergebnisse und `lauf.log` dort prüfen und die gewünschte Struktur anschließend öffnen.

### Kristallprüfung ab 1.4.0

Bei RES- und INS-Dateien mit Q-Peaks zeigt der Reiter **Q-Peaks** die Bruchkoordinaten und Höhen in e/Å³.
Ein Doppelklick markiert den Peak in der Struktur. Die Rauten zeigen die gespeicherten Positionen einmal,
auch bei einer Packung. Peaks zählen weder als Atome noch als Bindungspartner.

**Prüfung** und PDF zeigen Auffälligkeiten zuerst. Die lokale Prüfung ersetzt keinen offiziellen checkCIF-Bericht.
Sie vergleicht Raumgruppenangaben und Symmetrieoperationen. Andere Aufstellungen und Ursprünge sind möglich.
Bei passenden Platznamen wie C2A und C2B in verschiedenen Gruppen derselben Baugruppe fällt eine
Besetzungssumme außerhalb von 1 ± 0,02 auf. Auch ausgeblendete Nebenlagen werden auf Besetzung und
nicht positiv definite oder stark gestreckte Ellipsoide (Umax/Umin über 4) geprüft.
Für das aktuelle Strukturmodell gelten als Orientierung bei ausgewählten Hauptgruppenelementen
Bindungslängen außerhalb von 75–120 % der Kovalenzradiensumme und Winkel unter 75°.
Kleine Ringe oder Mehrfachbindungen können solche Werte erklären.

### Abbildungen für Publikationen ab 1.3.0

- Unter **Ansicht → Stil** stehen Ellipsoide für 30, 50, 70 und 90 % Aufenthaltswahrscheinlichkeit
  zur Wahl. Die Halbachsen skalieren mit der Wurzel des entsprechenden χ²-Quantils für drei
  Freiheitsgrade. Isotrope H-Atome behalten ihren festen Darstellungsradius.
- Unter **Ansicht → Beschriftung** die Namen einblenden und direkt im Bild verschieben.
  Die Position bleibt relativ zum Atom erhalten. Abgerückte Namen erhalten eine Hinweislinie.
- Unter **Abbildung** die Farbe für ein Element oder für ausgewählte Atome ändern. Für eine
  einzelne Bindung beide Enden anklicken und „Einzelne Bindung …“ wählen. Einstellungen für
  Atomnamen und Bindungspaare gelten auch für deren Symmetriekopien. Individuelle Werte haben
  Vorrang vor allgemeinen Vorgaben. Die Sitzung speichert auch die Blickrichtung.
- **Bild speichern** exportiert PNG mit bis zu sechsfacher Kantenlänge (maximal 80 Megapixel),
  SVG oder eine einseitige PDF-Abbildung. PNG und SVG sind auf Wunsch transparent. Die Abbildung
  enthält die aktive Messung. Für ein Bild ohne Markierungen zuerst ins Leere klicken.
- **Bildunterschrift** erstellt aus der Ansicht einen kopierbaren deutschen Text. Er steht auch
  im Kristallbericht. Die separate Bilddatei bleibt für die freie Platzierung im Manuskript ohne Textabsatz.

### RMSD zu anderer Struktur ab 2.10.0

Mit **RMSD zu anderer Struktur …** eine zweite CIF-, RES- oder INS-Datei wählen. Die Atome der asymmetrischen Einheit (ohne H)
werden nach Bezeichnung, Elementfolge oder Bindungsnachbarschaft zugeordnet; die Atompaare lassen sich von Hand ändern.
Das Fenster zeigt RMSD, jedes Atompaar und seinen Abstand, fehlende und mehrdeutige Zuordnungen sowie eine farbige Überlagerung mit optionaler Inversion.
Bei symmetrischen Molekülen und Ringen ist die greedy Zuordnung nicht kanonisch. „Zwei Verfeinerungen vergleichen …“ zeigt zusätzlich die
zehn größten Abweichungen gemeinsamer Bindungslängen und Winkel einschließlich kombinierter Standardabweichung, sofern CIF-Werte vorliegen.

### Kristallpackung und Kontakte ab 1.2.0

1. **Kristallpackung** aktivieren und für a, b und c jeweils eine bis drei Zellen wählen.
   „Elementarzelle“ blendet das Gitter ein. Die Größenbegrenzung für Wiederholungen liegt bei
   4000 Atomen. Bei Überschreitung zeigt Peakwerk eine Zelle und einen Hinweis. Beim Überfahren
   eines Atoms erscheint die Symmetrieoperation einschließlich Zellverschiebung.
2. **Kontakte und H-Brückennetze** öffnen. Ein Doppelklick zeigt den Kontakt vergrößert.
   In der Liste lässt sich ein Netz auswählen. „Netz anzeigen“ markiert dessen Brücken im Bild.
   „Messung merken“ übernimmt den ausgewählten Kontakt mit den Symmetrieangaben in den Bericht.
3. Die Sitzung speichert die Zellzahlen und das gewählte Netz. Der Kristall-PDF enthält alle
   Kontakte des gewählten Ausschnitts, auch wenn gerade ein Netz oder Atomfilter aktiv ist.

Die Suche vergleicht getrennte Bindungsgraphen im **endlichen Ausschnitt**. Die Netznummern
bezeichnen Molekülgruppen, die über intermolekulare H-Brücken verbunden sind. An den Rändern
enden die Netze. Die separate Tabelle „Wasserstoffbrücken“ bezieht sich weiterhin auf die
asymmetrische Einheit und berücksichtigt auch Akzeptoren außerhalb des Ausschnitts.
Fehlende H-Atome werden nicht ergänzt. Die Treffer sind geometrische Hinweise.

| Vorschlag | Suchkriterien |
|---|---|
| Kurzkontakt | Abstand bis zur Summe der hinterlegten Van-der-Waals-Radien |
| Halogenbrücke | C–X···A mit X = Cl, Br oder I und A = N, O oder S, Winkel ≥ 150°, X···A innerhalb der Radiensumme |
| C–H···π | H bis Ringzentrum ≤ 3,2 Å, Winkel ≥ 120°, seitlicher Versatz ≤ 1,5 Å, C-haltiger Ring mit 5–8 Atomen und RMS ≤ 0,10 Å |
| H-Brücke | D und A aus N, O, F, S, Cl oder Br, D···A ≤ 3,2 Å, Winkel D–H···A ≥ 120° |

Die Kontakttabelle gibt bei H-Brücken H···A an. H- und Halogenbrücken erscheinen jeweils
einmal unter ihrem eigenen Typ. Die Auswahl der Grenzwerte ist eine Suchheuristik.

### Strukturansicht und Auswertung

Reiter **Kristall (CIF)** (`peakwerk/cif/`): CIF aus SHELXL/Olex2 oder SHELX-Datei `.res`/`.ins` öffnen oder
ablegen (`.cif`, `.res` und `.ins` landen immer hier).
- **Symmetrie ab 1.0.1** · Operationen aus der CIF haben Vorrang. Fehlen sie, verwendet Peakwerk
  [Gemmi](https://github.com/project-gemmi/gemmi) für das Hall-Symbol, den Hermann-Mauguin-Namen
  oder die IT-Nummer. Bei alleiniger Nummer gilt die Referenzaufstellung. Die Kristall- und PXRD-Ansicht
  nennen die abgeleitete Aufstellung. Prüfe sie bei alternativer Achsenwahl oder verschobenem Ursprung.
  Fehlen sämtliche Angaben, zeigt Peakwerk einen Hinweis und verwendet nur die Identität.
- **Besetzung** · Plätze mit Besetzung null bleiben beim Einlesen erhalten und werden in Struktur,
  Kontakten und PXRD ausgelassen. Bei fehlender Besetzung gilt weiterhin 1. Ein explizites Uiso von null bleibt null.
- **Ringe und π–π** · Ab Version 1.1.0 listet der Reiter Ringe mit drei bis acht Atomen ohne innere
  Querbindung aus B, C, N, O, Si, P, S und Se. Er zeigt das kartesische Zentrum sowie die mittlere
  quadratische Abweichung (RMS) und die größte Abweichung von der Ausgleichsebene. Bei Ringen auf
  Symmetrieelementen zuerst „Moleküle vervollständigen“ aktivieren. Doppelklick markiert Ring oder Kontakt.
- **Kontaktvorschläge** · Für kohlenstoffhaltige Ringe ab fünf Atomen mit RMS ≤ 0,10 Å prüft Peakwerk
  Symmetriebilder einschließlich benachbarter Zellen (bis zwei Zellen je Richtung um das nächste Bild).
  Die geometrischen Suchgrenzen sind 2,8–4,2 Å Höhe, maximal 2,5 Å seitlicher Versatz, 5 Å Zentrumsabstand,
  30° Ebenenwinkel und mindestens 2 Å zwischen den Ringatomen beider Ringe. Höhe und Versatz beziehen
  sich auf die erste Ringebene. Auch nichtaromatische Ringe können diese Kriterien erfüllen.
  Die Markierung des zweiten Rings zeigt dessen transformierte Lage als Umriss.
- **Ebenenvergleich** · Mindestens drei nicht kollineare Atome anklicken, „Ebene A setzen“, zweite
  Gruppe auswählen und „Mit B vergleichen“. Der kleinere Ebenenwinkel liegt zwischen 0° und 90°.
  Die aktive Messung erscheint im Bild und im Bildexport. „Messung merken“ übernimmt sie in die
  Sitzung und den Kristallbericht. Dieser enthält auch die Ring- und Kontakttabellen.
- **Atomfilter** · Element, maximale Besetzung und minimales Ueq bzw. Uiso schränken die Ansicht ein.
  Die Tabellen bleiben vollständig. Der Filter wird mit der Sitzung gespeichert. Doppelklick auf einen
  Ring oder Kontakt hebt den Filter auf, damit alle beteiligten Atome sichtbar sind.
- **SHELX `.res`/`.ins`:** CELL, ZERR (Z), LATT (Inversion und Zentrierung), SYMM, SFAC/UNIT (Formel), FVAR und die
  Kodierung 10·m + p (feste Werte, freie Variablen; auch für U-Werte), RESI (Atome heißen wie im SHELXL-CIF `C1_2`), Fortsetzungszeilen mit `=`; Q-Peaks werden separat angezeigt, R1, wR2
  und GooF aus den REM-Zeilen nach HKLF gelesen. Ueq anisotroper Atome als Mittel von U11/U22/U33 (genähert).
- **Strukturbild** (Reiter „Struktur“): Kugel-Stab-Modell in Elementfarben, Bindungen aus den Kovalenzradien
  (Cordero 2008, + 0,45 Å), Elementarzelle mit a, b, c; Ziehen dreht, Mausrad zoomt, Doppelklick zeigt alles.
  „Moleküle vervollständigen“ ergänzt über die Symmetrie fortgesetzte Molekülteile (z. B. Molekül auf einem
  Inversionszentrum, ergänzte Atome heller umrandet und mit ' benannt). Erreicht ein Bindungsweg dasselbe
  Atom in einer Nachbarzelle, begrenzt Peakwerk das periodische Netz auf eine Zelle. Bindungen über den
  Rand dieser Ansicht hinaus sind darin nicht dargestellt. Wasserstoff, Beschriftung und Zelle
  abschaltbar. Das Bild steht im PDF und im Probenbericht.
- **Bindungen & Winkel** ohne H (mit mindestens einem Atom der asymmetrischen Einheit), ohne Standardabweichungen –
  für die Publikation die `_geom`-Tabellen aus SHELXL verwenden.
- **Kristalldaten** als Tabelle: Formel, M, Kristallsystem, Raumgruppe, Zelle mit Standardabweichungen, V, Z, T,
  Strahlung, μ, Dcalc, Reflexe, Rint, R1, wR2, GooF, Flack, CCDC.
- **Absatz** im Zeitschriftenstil (nur Winkel ≠ 90°): `Crystal data for 3a (C20H24N2O2, M = 324.41 g/mol): monoclinic,
  space group P21/c (no. 14), a = 10.1234(4) Å, … Final R1 = 0.0412 (I > 2σ(I)), wR2 = 0.1023 (all data), GooF = 1.045. CCDC 2345678.`
- **Prüfung:** Summenformel gegen MS-Formel/SMILES (Vielfaches bei Z′ ≠ 1, Überschuss als mögliches Lösungsmittel oder
  Gegenion); Hinweise bei R1 > 0,10, wR2 > 0,25, GooF außerhalb 0,8–1,5, |Flack| > 0,3 und fehlender CCDC-Nummer.
- Im Probenbericht als eigene Seite mit Strukturbild.
- **Berechnetes Pulverdiagramm** („Als PXRD-Referenz verwenden“ oder CIF/.res im PXRD-Reiter als Referenz laden):
  alle hkl bis zum Messbereich, Strukturfaktor über alle symmetrieäquivalenten Lagen (Auslöschungen ergeben sich
  daraus), Lorentz-Polarisation, Flächenhäufigkeit; wird beim Wechsel der Anode neu berechnet. Formfaktor nach
  Cromer-Mann mit anomaler Dispersion f′/f″ für die gewählte Wellenlänge (Cromer-Liberman). Lagen exakt, Intensitäten
  genähert (ohne Absorption und Textur; NaCl: 111/200/220/222 = 9/100/60/18, ICDD 05-0628: 13/100/55/15).

## Drehwert

Im Charakterisierungsdialog (Zeile „Drehwert“): gemessener Winkel α, Konzentration c (g/100 mL), Küvettenlänge l (dm),
Lösungsmittel und Temperatur → [α] = 100·α/(l·c) als `[α]D²⁰ = +12.3 (c 1.00, CHCl3)` im Kopf des Absatzes; wird in
der `.aprog`-Auswertung gespeichert.

## Evans-Methode

Im Charakterisierungsdialog (Zeile „Evans“): Verschiebung Δδ des Referenzsignals (Koaxialröhrchen), Konzentration
(mmol/L), Lösungsmittel, Temperatur → χM = 3·Δδ·10⁻⁶/(4π·c) (supraleitender Magnet), diamagnetische Korrektur
−M/2·10⁻⁶ aus der Molmasse, μeff = 2,828·√(χM·T): `μeff = 5.92 μB (Evans method, CD2Cl2, 298 K)`.

## Probenbericht (alle Methoden)

**Menü → Berichte → Probenbericht (alle Methoden) als PDF …** (Strg+Umschalt+P): ein PDF für die ganze Probe – vorn der
Charakterisierungsabsatz und die Befunde der Gesamtprüfung, danach je Methode mit Daten (NMR, IR, MS/EA, UV/Vis,
HPLC/GC, TGA/DSC, PXRD, Fluoreszenz, CV, Lebensdauer, EPR, Raman, CD, CIF, DLS) eine Seite mit Spektrum/Kurve, Experimentalzeile und Ergebnistabelle.
Dateiname-Vorschlag ist der Probenname. Diagramme stehen in allen PDF-Berichten verlustfrei und mit rund 450 dpi
im Dokument, damit Linien und Multipletts auch beim Hineinzoomen scharf bleiben.

## Probe gesamt prüfen (alle Methoden)

**Menü → Probe → Probe gesamt prüfen …** (`peakwerk/crosscheck.py`) prüft die offenen NMR-Daten gegen die IR-Gruppen:
C=O ↔ 13C 160–220 ppm, C≡N ↔ 115–125 ppm, breite O–H/N–H ↔ austauschbares 1H, Aromat ↔ 1H 6,5–8,5 ppm. Mit SMILES
kommen Summenformel/DBE, H-Bilanz und IR-Strukturabgleich dazu; ist im MS-Reiter ein m/z eingetragen, wird die
HRMS-Abweichung gegen die Toleranz des MS-Reiters geprüft und eine dort eingetragene Formel mit der aus dem SMILES verglichen. Eingegebene
Elementaranalyse-Werte müssen innerhalb ± 0,4 % liegen. Ist im TGA/DSC-Reiter eine TGA offen, wird die erste
Stufe unter 250 °C mit dem Solvat der Elementaranalyse verglichen (± 1,5 Gew.-%; ohne Solvat: „entspricht n H2O“);
eine DSC-Messung prüft den ersten Schmelzonset gegen den Smp. aus der Charakterisierung (± 3 °C). Ausgabe: Befunde mit „stimmt überein“, „Hinweis“ oder
„Widerspruch“.

## Quellen und Lizenzen der mitgelieferten Daten

- **IR-Gruppenmodell:** trainiert mit Spektren aus dem NIST Chemistry WebBook und dem Chemotion Repository (Jung,
  Tremouilhac, Punjabi, Huang u. a. 2024, *Chemotion IR*, KIT, https://doi.org/10.22000/OGoEQGlsZGElrgst,
  [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/)) sowie Zenodo, Harvard Dataverse und RADAR4Chem. Das
  Modell enthält Gewichte, keine Spektren. Einzelheiten: `peakwerk/ir/data/QUELLEN.md`.
- **NMR-Tabellen und Referenzsignale:** abgeleitet aus nmrshiftdb2 (Steinbeck, Kuhn, Schlörer u. a.,
  https://nmrshiftdb.nmr.uni-koeln.de). Einzelheiten: `peakwerk/nmr/data/QUELLEN.md`.
- **¹³C-Vorhersagenetz:** shiftpred 1.2.0, MIT-Lizenz, Copyright (c) 2026 Christoph Steinbeck
  (https://github.com/steinbeck/shiftpred); trainiert mit nmrshiftdb2 und NMRexp (https://doi.org/10.5281/zenodo.17296666, CC BY 4.0).
- **NMR-Gruppenregeln:** aus AILSA, MIT-Lizenz, Copyright (c) 2026 Christoph Steinbeck (`peakwerk/nmr/vendor/LICENSE`).
- **Beispielprojekt:** `peakwerk/beispiel/LIZENZEN.txt`.

## Entwicklung

Für den lokalen Windows-Build PyInstaller in einer Umgebung ohne fremde DLL-Verzeichnisse im `PATH` starten.
Insbesondere kann PyInstaller aus Anaconda eine inkompatible `icuuc.dll` einpacken. Dann scheitert der
Start beim Import von `QtCore`. Nach dem Build die gepackte EXE wie im [Windows-Workflow](.github/workflows/windows.yml) testen.

```bash
pip install -e .[dev]
pytest                    # alles (gut 10 Minuten)
pytest -m "not slow"      # ohne die Tests mit dem ganzen Hauptfenster
python -m peakwerk
```

**Rust-Teil:** Die automatische Phasenkorrektur (ACME, `peakwerk/nmr/phase/acme.py`) gibt es auch als Rust-Port
in `rust/phase-rs` (PyO3, mit [rust-anything](https://crates.io/crates/rust-anything) übertragen und gegen das
Python-Original geprüft: bitgleiche Phasen, etwa 2–3x schneller). Bauen (Rust und die Visual Studio Build Tools
mit Windows SDK nötig):

```powershell
cargo build --release --manifest-path rust/phase-rs/Cargo.toml
Copy-Item rust/phase-rs/target/release/phase_rs.dll rust/phase-rs/python/phase_rs/_native.pyd
```

Ist `rust/phase-rs/python` im Suchpfad (pytest setzt ihn, für `python -m peakwerk` eine `.pth`-Datei in der venv),
nimmt das Programm den Rust-Port, sonst die Python-Fassung. Neu aufzeichnen und prüfen nach Änderungen am
Original: `rust-anything record rust/phase-rs`, dann `rust-anything gate rust/phase-rs`.

`tests/test_refdata.py` prüft die Fragmenterkennung an sauberen Literaturspektren aus der
[BMRB-Metabolomics-Datenbank](https://bmrb.io/metabolomics/) (Ethanol, Alanin, Valin, p-Kresol, Acetophenon …).
Die Daten liegen nicht im Repository: die BMRB-Einträge (im Test aufgeführt) als ZIP laden, je in einen Ordner
`../aprogram_refdata/<name>` (bzw. `../peakwerk_refdata`) entpacken oder `PEAKWERK_REFDATA` (oder `APROGRAM_REFDATA`) setzen; ohne die Daten wird der Test übersprungen.

Aufbau: `peakwerk/nmr/core.py`, `core2d.py` und `literature.py` rechnen (ohne GUI, getestet), `peakwerk/nmr/view.py` (mit `view2d.py`) und
`peakwerk/ir/view.py` sind die Oberflächen, `peakwerk/app.py` das Hauptfenster.
**Neue Analysemethode:** Widget mit `title` und `open_path(path)` schreiben und in `MODULES` in `app.py` eintragen.
`peakwerk/ir/vendor/` ist eine unveränderte Kopie aus wrdmra/ir (siehe README dort).
