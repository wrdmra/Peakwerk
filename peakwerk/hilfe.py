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
Das Programm erkennt Wellenlänge oder Wellenzahl sowie Absorption oder %T; λmax lässt sich ab einer wählbaren Wellenlänge bestimmen.
Mit Konzentration und Schichtdicke werden ε nach Lambert-Beer, Absorptionskante und Bandlücke berechnet; Tauc-Auswertung ist ebenfalls möglich.
Für Festkörper kann diffuse Reflexion mit Kubelka-Munk ausgewertet werden; Ergebnisse und Spektrum bleiben in der .aprog-Auswertung.
Der PDF-Bericht wird mit Strg+P erstellt.""",
    "ChromView": """Die HPLC/GC-Auswertung findet Peaks und berechnet Retentionszeiten und Flächenanteile im Chromatogramm.
Öffne CSV/TXT/ASC-Dateien oder AIA/ANDI-CDF-Dateien; Zeit in Minuten oder Sekunden wird erkannt.
Peaks werden anhand des Signal-Rausch-Verhältnisses erkannt und ihre Grenzen, Flächen und Flächen-% in einer Tabelle angezeigt.
Zeitfenster, Totzeit und Mindestfläche lassen sich festlegen; bei chiraler Phase werden ee und Auflösung Rs bestimmt.
„Quantifizieren …“ legt je Substanz eine Kalibriergerade an (extern oder mit internem Standard) und gibt den Gehalt der Probe mit 95-%-Bereich aus.
Weitere Chromatogramme lassen sich überlagern; bei mehreren Signalspalten ist der Detektorkanal wählbar.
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
Die Verdünnungsreihe liefert Φ aus den Steigungen mit Unsicherheit; eine Korrekturkurve des Detektors lässt sich laden.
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
    "DcView": """Der DC-Reiter vergleicht binäre Laufmittelgemische für Kieselgel, Aluminiumoxid und RP-18.
Wähle Lösungsmittel, Volumenanteile und optional das Gesamtvolumen; die Anteile werden normiert.
Bis zu 20 mischbare Alternativen werden nach Ähnlichkeit sortiert; Ausschlüsse und ein Chlorfilter sind einstellbar.
Doppelklick übernimmt eine Alternative, CSV lädt Rezepte oder speichert die Ergebnistabelle.
Alle Berechnungen sind Abschätzungen nach Snyder. Rf-Werte lassen sich nicht vorhersagen; Vorschläge experimentell prüfen.""",
    "MolView": """Der Molekül-Reiter zeigt eine Struktur mit Summenformel, molarer und monoisotopischer Masse, InChI und InChIKey.
Eingabe: SMILES, InChI oder Molfile werden lokal gelesen; CAS-Nummer, Name, PubChem-CID oder InChIKey fragt Peakwerk bei PubChem ab.
Gesendet wird nur die Eingabe; Ergebnisse bleiben gespeichert (offline nutzbar).
Ein Klick auf einen Wert kopiert ihn; Molfile/SDF öffnen (erstes Molekül) und als Molfile speichern.
Stoffdaten: gemessene Werte aus PubChem (Median, Quellen im Tooltip), sonst Vorhersage nach Joback (±2 mittlere Fehler).
Zeichnen: Klick erzeugt oder verlängert eine Bindung, Ziehen bestimmt die Richtung. Über Atomen wirken Element- und Gruppen-Hotkeys; ? zeigt die Belegung.
Spektren: ¹H, ¹³C, MS, IR vorhergesagt; Verschiebungen stehen im ¹H-/¹³C-Reiter auch direkt an den Atomen.
„Mit Messung vergleichen“ überlagert das Spektrum aus dem NMR- oder IR-Reiter.
Referenzen: gemessene NMR-Signale (NMRShiftDB2, lokal), NIST-IR/MS und MassBank-MS/MS auf Klick; „Im Reiter öffnen“ zeigt sie neben der eigenen Messung. Das Molekül füllt leere SMILES-/Formelfelder der anderen Reiter.
Was als SMILES lesbar ist, gilt als SMILES: „CO“ ist Methanol, nicht Kohlenmonoxid.""",
    "DlsView": """Die DLS-Auswertung analysiert Partikelgrößenverteilungen und Korrelationsdaten aus dynamischer Lichtstreuung.
Öffne CSV/TXT-Exporte mit Größenklassen, Intensitäts-, Volumen- oder Anzahlverteilung und optionalen Korrelogrammdaten.
Das Histogramm zeigt die Größenverteilung auf logarithmischer Achse; D10, D50, D90, gewichteter Mittelwert, Modus und Span werden berechnet.
Die Kumulantenanalyse von g2(τ) bestimmt Z-Average und PDI nach ISO 22412; Messparameter wie Temperatur und Viskosität sind einstellbar.
Der Experimentalteil enthält eine DLS-Zeile, die nach der PXRD-Zeile steht.""",
}


def hilfe_text(widget) -> str:
    """Hilfetext der Methode, zu der das Widget gehört (leer, wenn es keinen gibt)."""
    from . import i18n
    return (HELP_EN if i18n.LANG == "en" else HILFE).get(type(widget).__name__, "")

HELP_EN = {
    "NmrView": """NMR analysis processes 1D and 2D spectra for studying molecular structures.
Open a Bruker sample folder with experiment numbers or a single experiment; existing pdata/1 is read, otherwise the FID is processed.
For 1D spectra, evaluate phase, baseline, reference, zero-filling, peaks, integrals and multiplets.
Automatic analysis adds fragments and structure matching; COSY, TOCSY, NOESY/ROESY, HSQC and HMBC are shown as 2D contour plots.
Pick cross-peaks or determine region integrals in 2D spectra; multiple spectra of the same nucleus can be compared.
Commands include lb, gb, ssb, wdw, si, ph0/ph1, ef/ft, efp/fp, apk, abs, sref, pp, int, mana, sino and help.
Drag to zoom; double-click shows the entire spectrum; Ctrl+mouse wheel zooms in 2D spectra.""",
    "IrView": """IR analysis finds bands and functional groups in infrared spectra.
Open CSV or JCAMP-DX, Bruker OPUS (.0, .1, …), or Thermo/Galactic SPC (.spc) files.
Molecular formula, ATR correction and baseline can optionally be considered; results show peaks, groups, structure and notes.
Overlay a second spectrum as a reference and compare correlation and bands found only in the sample or reference.
Create a PDF report with Ctrl+P; the peak table can be copied or saved as CSV.""",
    "MsView": """MS analysis determines exact masses, isotope patterns and possible molecular formulas.
Open mass spectra as CSV/TXT, mzXML, mzML, MGF, JCAMP-DX or AIA-MS-CDF; mzML.gz is also supported.
Enter a molecular formula or SMILES, ion, method and measured m/z for the HRMS error in ppm.
Peaks are picked; formula search ranks candidates by ppm and can compare isotope patterns to a loaded spectrum.
For LC-MS, TIC, EIC and MS2 support analysis of scan time, m/z windows and fragments.
Inputs and spectra are saved in the .aprog analysis; the PDF report (Ctrl+P) includes the spectrum and results.""",
    "UvView": """UV/Vis analysis determines absorption bands, extinction coefficients and optical band gaps.
Open CSV/TXT, Thermo/Galactic SPC (.spc) or JCAMP-DX in UV/Vis format.
The program recognises wavelength or wavenumber and absorbance or %T; λmax can be determined above a selectable wavelength.
Concentration and path length give ε using Lambert–Beer, absorption edge and band gap; Tauc analysis is also available.
For solids, diffuse reflectance can be analysed using Kubelka–Munk; results and spectrum are retained in the .aprog analysis.
Create the PDF report with Ctrl+P.""",
    "ChromView": """HPLC/GC analysis finds peaks and calculates retention times and area fractions in a chromatogram.
Open CSV/TXT/ASC or AIA/ANDI CDF files; time in minutes or seconds is recognised.
Peaks are detected from the signal-to-noise ratio and their boundaries, areas and area percentages are displayed in a table.
Time window, dead time and minimum area can be specified; for chiral phases, ee and resolution Rs are calculated.
"Quantify …" sets up a calibration line per substance (external or internal standard) and reports the sample content with its 95% interval.
Further chromatograms can be overlaid; with several signal columns the detector channel can be chosen.
The table can be copied to Excel; create a PDF report with Ctrl+P, and settings are saved in the .aprog analysis.""",
    "ThermalView": """Thermal analysis evaluates thermogravimetric TGA and DSC measurements.
Open CSV or TXT instrument exports; temperature, mass and heat-flow columns are recognised by their headers.
TGA shows mass losses, steps, onsets, DTG maxima, Td5% and residue at the final temperature.
DSC determines endothermic and exothermic peaks with onset, peak, end and enthalpy; ΔH requires the heating rate.
Create a PDF report with Ctrl+P; analysis is saved in the .aprog file.""",
    "XrdView": """PXRD analysis examines powder diffraction patterns and compares reflections with references.
Open .xy, CSV/TXT/DAT, PANalytical .xrdml, Bruker .brml or Rigaku .rasx/.ras files.
Reflections are determined with background correction; 2θ, d spacing, relative intensity, full width at half maximum and Scherrer crystallite size are displayed.
Compare reference reflections from CIF or a calculated or measured diffraction pattern with the detected reflections.
Create a PDF report with Ctrl+P; analysis and reference are saved in the .aprog file.""",
    "PlView": """Fluorescence analysis determines emission maxima, Stokes shift and relative quantum yield.
Open an emission spectrum as CSV/TXT with wavelength and intensity.
Maxima are analysed with relative intensity and full width at half maximum; excitation stray light is excluded above the selected region.
Display a UV/Vis spectrum for comparison; standards allow relative quantum yield and the emission spectrum yields CIE coordinates.
The dilution series gives Φ from the slopes with uncertainty; a detector correction curve can be loaded.
Compare excitation spectra with UV/Vis bands; results are saved in the analysis and reported as PDF.""",
    "CvView": """CV analysis evaluates cyclic voltammograms and assigns anodic and cathodic redox peaks.
Open CSV/TXT or Gamry DTA, BioLogic EC-Lab MPT or CH Instruments text files.
Measurement order is retained; forward and reverse scans are separated and redox pairs are evaluated with Epa, Epc, E1/2 and ΔEp.
A ferrocene pair can be used as reference to determine HOMO, LUMO and the electrochemical band gap.
Create a PDF report with Ctrl+P; the analysis is saved.""",
    "DecayView": """Lifetime analysis fits exponential models to time-resolved decay curves.
Open TCSPC time and count data as CSV/TXT; seconds are converted to ns, while µs and ms are selectable for phosphorescence.
Fit 1–3 exponential terms with Poisson weighting, with or without IRF; set the fitting interval in fields or by dragging.
Results include lifetimes, amplitudes, intensity fractions and averages; Φ provides kr and knr.
Stern–Volmer series can be determined from τ or intensity; results are saved and included in the characterisation paragraph and sample report.""",
    "EprView": """EPR analysis determines g values, linewidths and hyperfine structure from derivative spectra.
Open CSV/TXT or Bruker BES3T (.DSC/.DTA) and ESP/WinEPR (.par/.spc); microwave frequency is read from the header.
Lines are identified from maximum–minimum pairs; field and frequency yield g values and linewidth ΔBpp.
For hyperfine multiplets, giso and nuclear coupling A are determined; double integration provides a relative measure of spin count.""",
    "RamanView": """Raman analysis determines bands and intensities in Raman spectra.
Open CSV/TXT, Thermo/Galactic SPC (.spc) or JCAMP-DX in Raman format.
A SNIP baseline corrects the fluorescence background; bands are displayed with relative intensity, full width at half maximum and assignment.
Carbon materials are evaluated for D, G and 2D bands and ID/IG and I2D/IG.
An analysed IR spectrum can be used to compare positions; the experimental-section sentence summarises Raman bands.""",
    "CdView": """CD analysis evaluates circular dichroism and Cotton effects.
Open CSV/TXT files with wavelength and CD in mdeg, ΔA or Δε.
Using concentration and path length, Δε and molar ellipticity are calculated; positive and negative extrema and zero crossings are determined.
If an absorption spectrum of the same solution is open in UV/Vis, the dissymmetry factor g_abs is calculated.""",
    "CifView": """The crystal module displays crystal structures from structure and refinement files and supports their assessment.
Open CIF, RES or INS files; suitable reflection files such as FCF or HKL can be loaded for electron density maps.
Check Q peaks, structural alerts and refinements; Fo and Fo − Fc maps are available.
Save the view as PNG, SVG or single-page PDF; the crystal report can also be created as PDF.
For electron density maps, “Save CCP4” exports the whole volume.""",
    "DcView": """The TLC tab compares binary eluent mixtures for silica gel, alumina and RP-18.
Choose solvents, volume ratios and optional total volume; ratios are normalised.
Up to 20 miscible alternatives are sorted by similarity; exclusions and a chlorinated-solvent filter can be configured.
Double-click an alternative to adopt it; CSV loads recipes or saves the results table.
All calculations are Snyder estimates. Rf values cannot be predicted; test suggestions experimentally.""",
    "MolView": """The molecule tab shows a structure with molecular formula, molar and monoisotopic mass, InChI and InChIKey.
Input: SMILES, InChI or molfile are read locally; for a CAS number, name, PubChem CID or InChIKey Peakwerk asks PubChem.
Only the input is sent; results are stored (usable offline).
A click on a value copies it; open molfile/SDF (first molecule) and save as molfile.
Substance data: measured values from PubChem (median, sources in the tooltip), otherwise a Joback prediction (±2 mean errors).
Draw: click to create or extend a bond, drag to set its direction. Element and group hotkeys work over atoms; ? shows the key map.
Spectra: predicted ¹H, ¹³C, MS, IR; shifts also appear on atoms in the ¹H/¹³C tabs.
“Compare with measurement” overlays the spectrum from the NMR or IR tab.
References: measured NMR signals (NMRShiftDB2, local), NIST IR/MS and MassBank MS/MS on click; “Open in tab” shows them next to your own measurement. The molecule fills empty SMILES/formula fields in the other tabs.
Anything readable as SMILES counts as SMILES: “CO” is methanol, not carbon monoxide.""",
    "DlsView": """DLS analysis evaluates particle size distributions and correlation data from dynamic light scattering.
Open CSV/TXT exports with size bins, intensity, volume or number distributions and optional correlogram data.
The histogram shows size distribution on a logarithmic axis; D10, D50, D90, weighted mean, mode and span are calculated.
Cumulants analysis of g2(τ) determines Z-average and PDI according to ISO 22412; temperature and viscosity can be configured.
The experimental section includes a DLS sentence after the PXRD sentence.""",
}
