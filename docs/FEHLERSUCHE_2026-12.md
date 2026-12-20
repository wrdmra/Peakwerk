# Fehlersuche Dezember 2026 (nach v2.10.0)

Schwerpunkt: Code seit v2.10.0 (ChatGPT/DeepSeek-Blöcke), danach Stichproben im Rest.
Ausgangslage: 869 Tests grün, 2 übersprungen. Ende: 880 grün, 2 übersprungen (11 neue Tests).

## Behoben

| Datei:Zeile | Fehler | Korrektur | Test |
|---|---|---|---|
| `peakwerk/nmr/dosy.py:95` | TopSpin-difflist ohne Einheit (Normalfall, G/cm) wurde abgelehnt („Gradienteneinheit fehlt“) → DOSY mit echten Daten nicht auswertbar | Vorgabe G/cm, angegebene Einheit hat Vorrang | `test_werkzeuge_messdaten.py::test_dosy_topspin_difflist_ohne_einheit_und_bipolar` |
| `peakwerk/nmr/dosy.py:112` | Bipolare Pulsprogramme (ledbpgp2s, dstebpgp3s): δ = 2·P30, gerechnet wurde P30 → D um Faktor ≈ 4 zu groß | δ verdoppelt, wenn PULPROG „bp“ enthält | wie oben |
| `peakwerk/nmr/dosy.py:42` | NaN in Gradient/Intensität machte den Fit unbrauchbar | nur endliche positive Punkte | wie oben |
| `peakwerk/ir/view.py:259` | „Entfalten“ bei unlesbarer Datei: TypeError (None entpackt) | leerer Dialog wie ohne Datei | `test_deconvolution_view.py::test_ir_entfalten_mit_unlesbarer_datei` |
| `peakwerk/ir/view.py:281`, `peakwerk/app.py:1347`, `peakwerk/nmr/view.py:600` | `tr(f"{name}: {e}")` – nie übersetzbar | nur die Fehlermeldung übersetzen | `test_i18n.py::test_f_strings_haben_vorlagen` |
| `peakwerk/deconvolution_view.py:20` | Entfalten-Dialog zeigte den geerbten Peakfit-Hinweis | eigener Hinweis | (Text, EN in `i18n_en.py`) |
| `peakwerk/cv/view.py:183` | Strom in nA/pA wurde als A gelesen → D aus Randles–Ševčík um 10¹⁸/10²⁴ falsch | Einheit aus der Spaltenüberschrift (µA, nA, pA, mA), Kopf auch in cp1252 (fiel erst auf CI unter Python 3.12 auf) | `test_anbindung_cv.py::test_stromeinheit_der_csv` |
| `peakwerk/ms/kendrick.py:24–45` | Homologe Reihen fassten Massen mit gleichem KMD, aber verschiedenem Rest z* zusammen (z. B. ganzzahlige Folgemassen) | Gruppierung nach (z*, KMD) | `test_ms_kendrick.py::test_ganzzahlige_folgemassen_sind_keine_reihe` |
| `peakwerk/app.py:1506` | Qt-Standardknöpfe (Close, Cancel, Yes/No, Kontextmenüs) englisch, z. B. im Autoindex-Dialog | `qtbase_de` laden, außer bei englischer Oberfläche | `test_i18n.py::test_qt_eigene_knoepfe_deutsch` |
| `peakwerk/i18n_en.py:898` | ~50 `tr(f"…")`-Texte ohne Vorlage, u. a. Wärmestrom-Achse (`thermal/view.py:194`) | Vorlagen ergänzt | `test_i18n.py::test_f_strings_haben_vorlagen` (prüft künftig alle) |
| `tools/build_hose.py:38` | Explizit gezeichnete H-Atome (SDF) wurden nicht gezählt → falsche Schlüssel für diese Moleküle | `GetTotalNumHs(includeNeighbors=True)`, Tabelle neu gebaut | Holdout 10 %: MAE 3,05 → 2,99 ppm (RDKit nur im Werkzeug, kein pytest) |

## Bewusst offen

- `peakwerk/nmr/hose.py:71` – ¹³C-Vorhersage schwach für Moleküle, die in NMRShiftDB2 fehlen oder dünn belegt sind: Ethanol-CH₂ 34 ± 16 ppm (Lit. 58; Schale 1 trifft nichts, Rückfall auf Schale 0), Toluol-ortho 121,9 ± 7,2 (n = 4; Lit. 129). Strengere Auswahl (MIN_N 3/5, Abbruch bei steigender Streuung) im Holdout geprüft: nie besser. Streuung wird angezeigt. Ethylacetat, Acetophenon, Cyclohexanon im Rahmen (≤ 2,5 ppm, C4 Cyclohexanon 6 ppm).
- `peakwerk/xrd/autoindex.py:181` – M20 mit zusätzlichem Faktor (indizierte/alle Linien); bei voll indizierten Mustern gleich de Wolff, sonst strenger. Absicht laut Modulkopf, so belassen.
- `peakwerk/lookup_view.py:43` – Online-Suche blockiert bis 10 s (als shortcut markiert).
- `peakwerk/cif/compare.py:7` – gemmi wird beim Start importiert (vor v2.10.0, gemessen 15 ms).
- UV/PL haben Basislinie, aber kein „Entfalten“ (Auftrag nannte IR/Raman/XRD).
- `peakwerk/deconvolution_view.py:47` – Dialog 900 px hoch, auf kleinen Bildschirmen knapp.
- Kosmetik: PDF-Fußzeile links, LaTeX zentriert; Spaltenkopf „Atom A“ im Strukturvergleich abgeschnitten.

## Geprüft

- Volle Suite vor und nach den Korrekturen; `compileall peakwerk`.
- Alle 16 Ansichten offscreen per Knopf-Durchlauf (jeder Knopf, Restore mit altem und leerem Zustand): keine Ausnahme.
- Rechner: alle Einträge gegen Handrechnung (ESI-Addukte, k/α/Rs/N, Randles–Ševčík, D aus Steigung, d-Werte, Kissinger synthetisch 100,0 kJ/mol, AB-System, Karplus, Stokes–Einstein, KMD).
- Fachlich gelesen: Stejskal–Tanner, Stokes–Einstein, Kissinger/Ozawa, Randles–Ševčík, Karplus, Kendrick, Auslöschungsregeln, M20, BIC der Entfaltung, arPLS, Snyder (DC).
- Berichtskopf: PDF gerendert, LaTeX-Maskierung, DOCX per pandoc gelesen.
- Strukturvergleich (Saccharose gegen sich: RMSD 0, 23 Paare; fremde CIF → Meldung).
- Hintergrund-Threads (Autoindex über Queue/QTimer), Schreibzugriffe (nur Dialog/AppData).

## Nicht geprüft

- DOSY mit echtem Bruker-Datensatz (keiner vorhanden; nur synthetisch nach TopSpin-Konvention).
- LaTeX nicht kompiliert (kein TeX installiert); DOCX nicht in Word geöffnet.
- Unbenutzte Importe (pyflakes/ruff nicht installiert).
- Bedienung mit echter Maus/Bildschirm; nur offscreen mit Screenshots.
