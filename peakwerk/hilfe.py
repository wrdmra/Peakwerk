"""Kurzhilfe je Methode (F1 bzw. Menü Hilfe). Ein Eintrag je Klasse in ``app.MODULES``; Texte nach den README-Abschnitten."""

from __future__ import annotations

HILFE: dict[str, str] = {
    "NmrView": """Die NMR-Auswertung verarbeitet 1D- und 2D-Spektren zur Untersuchung von Molekülstrukturen.
Öffne einen Bruker-Probenordner mit Experimentnummern oder ein einzelnes Experiment; vorhandenes pdata/1 wird gelesen, sonst die FID verarbeitet.
Für 1D-Spektren lassen sich Phase, Basislinie, Referenz, Zero-Filling, Peaks, Integrale und Multipletts auswerten.
Die automatische Auswertung ergänzt Fragmente und Strukturabgleich; COSY, TOCSY, NOESY/ROESY, HSQC und HMBC erscheinen als 2D-Konturplot.
Im 2D-Spektrum Kreuzpeaks picken oder Bereichsintegrale bestimmen; mehrere Spektren gleichen Kerns lassen sich vergleichen.
Befehle sind unter anderem lb, gb, ssb, wdw, si, ph0/ph1, ef/ft, efp/fp, apk, abs, sref, pp, int, mana, sino und help.
Bereich ziehen zoomt, Doppelklick zeigt das ganze Spektrum; Strg+Mausrad zoomt im 2D-Spektrum.""",
    "IrView": """Die IR-Auswertung findet Banden und funktionelle Gruppen im Infrarotspektrum.
Öffne CSV- oder JCAMP-DX-Dateien sowie Bruker-OPUS-Dateien (.0, .1, …) und Thermo/Galactic-SPC-Dateien (.spc).
Optional lassen sich Summenformel, ATR-Korrektur und Basislinie berücksichtigen; Ergebnisse zeigen Peaks, Gruppen, Struktur und Hinweise.
Ein zweites Spektrum kann als Referenz überlagert und mit Korrelation sowie nur in Probe oder Referenz vorkommenden Banden verglichen werden.
Der PDF-Bericht wird mit Strg+P erstellt; die Peak-Tabelle lässt sich kopieren oder als CSV speichern.""",
    "MsView": """Die MS-Auswertung bestimmt exakte Massen, Isotopenmuster und mögliche Summenformeln.
Öffne Massenspektren als CSV/TXT, mzXML, mzML, MGF, JCAMP-DX oder AIA-MS-CDF; auch mzML.gz wird unterstützt.
Gib Summenformel oder SMILES, Ion, Methode und gemessenes m/z für die HRMS-Abweichung in ppm ein.
Peaks werden gepickt; die Formelsuche sortiert Kandidaten nach ppm und kann mit geladenem Spektrum Isotopenmuster vergleichen.
Bei LC-MS stehen TIC, EIC und MS2 zur Auswertung von Scan-Zeit, m/z-Fenstern und Fragmenten bereit.
Eingaben und Spektrum werden in der .aprog-Auswertung gespeichert; der PDF-Bericht mit Strg+P enthält Spektrum und Ergebnisse.""",
    "UvView": """Die UV/Vis-Auswertung bestimmt Absorptionsbanden, Extinktionskoeffizienten und optische Bandlücken.
Öffne CSV/TXT, Thermo/Galactic-SPC (.spc) oder JCAMP-DX im UV/Vis-Format.
Das Programm erkennt Wellenlänge oder Wellenzahl sowie Extinktion oder %T; λmax lässt sich ab einer wählbaren Wellenlänge bestimmen.
Mit Konzentration und Schichtdicke werden ε nach Lambert-Beer, Absorptionskante und Bandlücke berechnet; Tauc-Auswertung ist ebenfalls möglich.
Für Festkörper kann diffuse Reflexion mit Kubelka-Munk ausgewertet werden; Ergebnisse und Spektrum bleiben in der .aprog-Auswertung.
Der PDF-Bericht wird mit Strg+P erstellt.""",
    "ChromView": """Die HPLC/GC-Auswertung findet Peaks und berechnet Retentionszeiten und Flächenanteile im Chromatogramm.
Öffne CSV/TXT/ASC-Dateien oder AIA/ANDI-CDF-Dateien; Zeit in Minuten oder Sekunden wird erkannt.
Peaks werden anhand des Signal-Rausch-Verhältnisses erkannt und ihre Grenzen, Flächen und Flächen-% in einer Tabelle angezeigt.
Zeitfenster, Totzeit und Mindestfläche lassen sich festlegen; bei chiraler Phase werden ee und Auflösung Rs bestimmt.
Die Tabelle kann für Excel kopiert werden; der PDF-Bericht wird mit Strg+P erstellt und Einstellungen werden in der .aprog-Auswertung gespeichert.""",
    "ThermalView": """Die Thermoanalyse wertet thermogravimetrische TGA- und DSC-Messungen aus.
Öffne CSV- oder TXT-Exporte des Geräts; Temperatur-, Masse- und Wärmestromspalten werden anhand der Kopfzeile erkannt.
TGA zeigt Massenverluste, Stufen, Onsets, DTG-Maxima, Td5% und Rückstand bei Endtemperatur.
DSC bestimmt endo- und exotherme Peaks mit Onset, Peak, Ende und Enthalpie; die Heizrate ist für ΔH erforderlich.
Der PDF-Bericht wird mit Strg+P erstellt; die Auswertung wird in der .aprog-Datei gespeichert.""",
    "XrdView": """Die PXRD-Auswertung untersucht Pulverdiffraktogramme und vergleicht Reflexe mit Referenzen.
Öffne .xy, CSV/TXT/DAT-Dateien oder PANalytical .xrdml, Bruker .brml und Rigaku .rasx/.ras-Dateien.
Reflexe werden mit Untergrundkorrektur bestimmt; angezeigt werden 2θ, d-Wert, relative Intensität, Halbwertsbreite und Scherrer-Kristallitgröße.
Vergleiche Referenzreflexe aus CIF oder einem berechneten beziehungsweise gemessenen Diffraktogramm mit den gefundenen Reflexen.
Der PDF-Bericht wird mit Strg+P erstellt; Auswertung und Referenz werden in der .aprog-Datei gespeichert.""",
    "PlView": """Die Fluoreszenzauswertung bestimmt Emissionsmaxima, Stokes-Verschiebung und relative Quantenausbeute.
Öffne ein Emissionsspektrum als CSV/TXT mit Wellenlänge und Intensität.
Die Maxima werden mit relativer Intensität und Halbwertsbreite ausgewertet; Streulicht der Anregung wird ab dem gewählten Bereich ausgeschlossen.
Ein UV/Vis-Spektrum kann zum Vergleich eingeblendet werden; Standards ermöglichen die relative Quantenausbeute, und das Emissionsspektrum liefert CIE-Koordinaten.
Anregungsspektren lassen sich mit UV/Vis-Banden vergleichen; Ergebnisse werden in der Auswertung gespeichert und als PDF berichtet.""",
    "CvView": """Die CV-Auswertung analysiert Cyclovoltammogramme und ordnet anodische und kathodische Redoxpeaks.
Öffne CSV/TXT-Dateien sowie Gamry-DTA, BioLogic-EC-Lab-MPT oder CH-Instruments-Textdateien.
Die Messreihenfolge bleibt erhalten; Hin- und Rückläufe werden getrennt und Redoxpaare mit Epa, Epc, E1/2 und ΔEp ausgewertet.
Ein Ferrocen-Paar kann als Bezug dienen; daraus lassen sich HOMO, LUMO und die elektrochemische Bandlücke bestimmen.
Der PDF-Bericht wird mit Strg+P erstellt; die Auswertung wird gespeichert.""",
    "DecayView": """Die Lebensdauerauswertung passt Exponentialmodelle an zeitaufgelöste Abklingkurven an.
Öffne TCSPC-Zeit- und Counts-Daten als CSV/TXT; Sekunden werden in ns umgerechnet, µs und ms sind für Phosphoreszenz wählbar.
Passe 1–3 Exponentialterme Poisson-gewichtet an, mit oder ohne IRF; den Fitbereich kannst du über Felder oder durch Ziehen festlegen.
Ergebnisse umfassen Lebensdauern, Amplituden, Intensitätsanteile und Mittelwerte; mit Φ werden kr und knr berechnet.
Stern-Volmer-Reihen können aus τ oder Intensität bestimmt werden; Ergebnisse werden gespeichert und erscheinen auch im Charakterisierungsabsatz und Probenbericht.""",
    "EprView": """Die EPR-Auswertung bestimmt g-Werte, Linienbreiten und Hyperfeinstruktur aus Ableitungsspektren.
Öffne CSV/TXT-Dateien oder Bruker BES3T (.DSC/.DTA) und ESP/WinEPR (.par/.spc); die Mikrowellenfrequenz wird aus dem Dateikopf gelesen.
Linien werden aus Maximum-Minimum-Paaren erkannt; aus Feld und Frequenz werden g-Wert und Linienbreite ΔBpp berechnet.
Für Hyperfein-Multipletts werden giso und Kernkopplung A bestimmt; das Doppelintegral dient als relatives Maß der Spinzahl.""",
    "RamanView": """Die Raman-Auswertung bestimmt Banden und ihre Intensitäten in Raman-Spektren.
Öffne CSV/TXT-Dateien, Thermo/Galactic-SPC (.spc) oder JCAMP-DX im Raman-Format.
Eine SNIP-Basislinie korrigiert den Fluoreszenzuntergrund; Banden werden mit relativer Intensität, Halbwertsbreite und Zuordnung angezeigt.
Bei Kohlenstoffmaterialien werden D-, G- und 2D-Banden sowie ID/IG und I2D/IG bestimmt.
Ein ausgewertetes IR-Spektrum kann zum Lagevergleich herangezogen werden; die Experimentalteil-Zeile fasst Raman-Banden zusammen.""",
    "CdView": """Die CD-Auswertung analysiert Circulardichroismus und Cotton-Effekte.
Öffne CSV/TXT-Dateien mit Wellenlänge und CD in mdeg, ΔA oder Δε.
Mit Konzentration und Schichtdicke werden Δε und die molare Elliptizität berechnet; positive und negative Extrema sowie Nulldurchgänge werden bestimmt.
Ist das Absorptionsspektrum derselben Lösung im UV/Vis-Reiter geöffnet, wird daraus der Dissymmetriefaktor g_abs berechnet.""",
    "CifView": """Das Kristallmodul zeigt Kristallstrukturen aus Struktur- und Verfeinerungsdateien und unterstützt deren Prüfung.
Öffne CIF-, RES- oder INS-Dateien; für Elektronendichtekarten können passende Reflexdateien wie FCF oder HKL geladen werden.
Prüfe Q-Peaks, Strukturauffälligkeiten und Verfeinerungen; für Karten stehen Fo und Fo − Fc zur Verfügung.
Die Ansicht lässt sich als PNG, SVG oder einseitige PDF-Abbildung speichern; der Kristallbericht kann ebenfalls als PDF erstellt werden.
Bei Elektronendichtekarten exportiert „CCP4 speichern“ das ganze Volumen.""",
    "DlsView": """Die DLS-Auswertung analysiert Partikelgrößenverteilungen und Korrelationsdaten aus dynamischer Lichtstreuung.
Öffne CSV/TXT-Exporte mit Größenklassen, Intensitäts-, Volumen- oder Anzahlverteilung und optionalen Korrelogrammdaten.
Das Histogramm zeigt die Größenverteilung auf logarithmischer Achse; D10, D50, D90, gewichteter Mittelwert, Modus und Span werden berechnet.
Die Kumulantenanalyse von g2(τ) bestimmt Z-Average und PDI nach ISO 22412; Messparameter wie Temperatur und Viskosität sind einstellbar.
Der Experimentalteil enthält eine DLS-Zeile, die nach der PXRD-Zeile steht.""",
}


def hilfe_text(widget) -> str:
    """Hilfetext der Methode, zu der das Widget gehört (leer, wenn es keinen gibt)."""
    return HILFE.get(type(widget).__name__, "")
