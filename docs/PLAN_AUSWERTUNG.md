# Plan: automatische Auswertung von NMR und IR

Ziel: Spektren öffnen, richtig darstellen und mit einem Klick auswerten. Dabei werden die Signale
**Fragmenten im Molekül** zugeordnet und mit **Literatur- oder eigenen Daten** verglichen. Das gilt für NMR
(Bruker) und für IR (CSV/JCAMP).

Was es schon gibt, steht in `README.md`. Dazu gehören Verarbeitung, Peaks, Integrale, Multipletts,
automatische Analyse, Literaturabgleich aus Text, Gruppenzuordnung nach Verschiebung, 2D-Probenzuordnung sowie
IR-Analyse mit Gruppenmodell, Referenzüberlagerung und NIST-Suche.
Dieser Plan ergänzt nur, was fehlt.

## Arbeitsweise (für Orchestrator und Worker)

- Es gibt zwei **Spuren**: Spur NMR (N…) und Spur IR (I…). Innerhalb einer Spur geht die Arbeit der Reihe nach.
  Eine NMR- und eine IR-Aufgabe dürfen gleichzeitig laufen, sofern ihre Dateien sich nicht überschneiden.
- **Gemeinsame Dateien** darf immer nur ein Worker zur selben Zeit ändern: `aprogram/app.py`, `aprogram/session.py`,
  `pyproject.toml`, `.github/workflows/*`.
  Der Orchestrator hält Aufgaben zurück, die eine dieser Dateien brauchen, solange eine andere Aufgabe sie bearbeitet.
- `README.md` und dieser Plan werden **nur vom Orchestrator** gepflegt. Die Worker schreiben in ihren Bericht,
  was im README ergänzt werden soll.
- Die Worker legen neue Tests in **eigenen Dateien** an (z. B. `tests/test_fragments.py`, `tests/test_ir_library.py`)
  und ändern `tests/test_gui.py` nicht.
- Die Worker committen **nicht**. Wenn ein Worker fertig ist, macht der Orchestrator Folgendes:
  1. Er lässt die ganze Testsuite laufen: `.venv/Scripts/python -m pytest -q`.
  2. Er prüft den Diff.
  3. Er ergänzt `README.md`.
  4. Er committet nur die Dateien dieser Aufgabe, mit der Zeile `Co-Authored-By` aus `CLAUDE.md`.
  5. Er pusht nach `origin/main` und hakt die Aufgabe hier ab.
- Schlägt ein Test fehl, geht die Aufgabe mit der Fehlermeldung an denselben Worker zurück.
  Nach zwei Fehlversuchen wird sie übersprungen und unten unter „Offen“ mit Grund notiert.
- Rechenkerne kommen ohne GUI in eigene Module (`aprogram/nmr/*.py`, `aprogram/ir/*.py`, außerhalb von `vendor/`)
  und werden mit echten Testdaten aus `tests/data` getestet. Die Oberfläche bekommt einen kurzen Offscreen-Test.

## Spur NMR

- [x] **N1 – Fragmente aus Kopplungspartnern (1H).** Neues Modul `aprogram/nmr/fragments.py`.
  - **Eingabe:** die Multipletts (δ, Typ, J, H-Zahl), z. B. aus `core.auto_analyse`.
  - **Kopplungspartner:** Multipletts mit gleicher Kopplung (±0,4 Hz), deren Aufspaltung zur H-Zahl des Partners passt
    (n+1-Regel).
  - **Erkannte Fragmente:**
    - Ethyl (q 2H ↔ t 3H)
    - Isopropyl (sept 1H ↔ d 6H)
    - Isobutyl (d 6H ↔ m 1H ↔ d 2H)
    - CH3–CH (d 3H ↔ q 1H)
    - tert-Butyl (s 9H, 0,9–1,5 ppm)
    - OCH3 (s 3H, 3,3–4,0) und Acetyl/Ar-CH3 (s 3H, 2,0–2,7)
    - para-disubstituierter Aromat (2 × d 2H, J 7,5–9)
    - Phenyl (5H, 7,1–7,5)
    - Vinyl (dd mit J ≈ 10/17)
    - Aldehyd (9,4–10,2), COOH/OH/NH (breit)
  - **Ausgabe:** `Fragment(name, mult_indices, evidence)`.
  - **Oberfläche (Tab Zuordnung):** Tabelle der Fragmente; Doppelklick markiert die Signale im Spektrum.
    Die Fragmentnamen werden an die Multiplett-Beschriftung geschrieben.
  - **Abnahme:** Im Ibuprofen-1H (`tests/data/ibuprofen_1h`) werden Isobutyl, CH3–CH und der
    para-disubstituierte Aromat gefunden. Es gibt keine falschen Fragmente.
  - Dateien: `aprogram/nmr/fragments.py`, `aprogram/nmr/view.py`, `tests/test_fragments.py`.

- [x] **N2 – Strukturabgleich mit SMILES.** Neues gemeinsames Modul `aprogram/chem.py`.
  - **SMILES lesen:**
    - Bevorzugt mit RDKit, aber nur wenn `pip install rdkit` unter Python 3.14 in `.venv` klappt und PyInstaller es
      bündeln kann (`.github/workflows/windows.yml` prüfen).
    - Sonst ein kleiner eigener Parser für den organischen Teil (C, H, N, O, S, P, F, Cl, Br, I, Ringe, Verzweigungen,
      aromatische Kleinbuchstaben; ohne Stereo).
  - **Daraus berechnen:**
    - Summenformel und DBE
    - Gruppen gleichwertiger H und C über eine einfache Symmetrie (Morgan-artige Klassen)
    - erwarteter Verschiebungsbereich je H-/C-Umgebung aus einer Regeltabelle (Nachbaratome, Hybridisierung)
  - **Zuordnung:** Gemessene Multipletts bzw. 13C-Peaks werden den Umgebungen über
    `scipy.optimize.linear_sum_assignment` zugeordnet. Die Kosten setzen sich zusammen aus dem Abstand zum Bereich,
    der Abweichung der H-Zahl und der Aufspaltung (Zahl der Nachbar-H).
  - **Oberfläche:** Feld „Struktur (SMILES)“ im Tab Zuordnung.
    - Tabelle: Umgebung (z. B. „CH3 an CH“), erwartet, gemessen, passt/passt nicht.
    - Bilanz: Zahl der Signale und H gemessen gegen erwartet.
    - Die SMILES-Angabe wird in der Auswertung gespeichert (`session.py`).
  - **Abnahme:** Ibuprofen `CC(C)Cc1ccc(cc1)C(C)C(=O)O` gegen das 1H und das 13C:
    - alle Signale zugeordnet, H-Bilanz 18 bzw. 17 sichtbar plus COOH
    - 13C: 11 Umgebungen erwartet
  - Dateien: `aprogram/chem.py`, `aprogram/nmr/structure.py`, `aprogram/nmr/view.py`, `aprogram/session.py`,
    ggf. `pyproject.toml`, `tests/test_chem.py`, `tests/test_structure.py`.

- [x] **N3 – Eigene NMR-Vergleichsbibliothek.** Neues Modul `aprogram/nmr/library.py`.
  - Speicherort: JSON-Datei im Benutzerdatenordner. Den Pfad gibt die Oberfläche vor
    (`QStandardPaths.AppDataLocation`), der Kern bekommt ihn als Argument.
  - **„In Bibliothek aufnehmen“:** Name, Lösungsmittel, Kern, Signale (Multipletts bzw. 13C-Liste), optional SMILES.
  - **„In Bibliothek suchen“:** Das aktuelle Spektrum wird mit `literature.match` gegen alle Einträge desselben Kerns
    verglichen. Ergebnis ist eine Rangliste mit Bewertung (bestätigt/wahrscheinlich/passt nicht).
    Ein Doppelklick lädt den Eintrag als Literaturtext.
  - **Import:** mehrere Literaturzeilen aus einer Textdatei (eine Verbindung pro Absatz, erste Zeile = Name).
  - **Abnahme:** Ibuprofen aufnehmen und danach suchen ergibt Platz 1 „bestätigt“. Ein falscher Eintrag landet dahinter.
  - Dateien: `aprogram/nmr/library.py`, `aprogram/nmr/view.py`, `tests/test_nmr_library.py`.

- [x] **N4 – Komplettauswertung mit einem Klick.** Knopf „Alles automatisch“ in der Werkzeugleiste.
  - **Ablauf:**
    1. Phase (falls aus der FID verarbeitet), Basislinie und Referenz auf das Lösungsmittel
    2. automatische Multiplett- und Integralanalyse
    3. Fragmente (N1), Strukturabgleich (N2, wenn SMILES gesetzt), Bibliothekssuche (N3, wenn Einträge vorhanden)
  - **Ergebnis:** eine Übersicht mit der Zeile für den Experimentalteil, den Fragmenten, dem Strukturabgleich und dem
    besten Bibliothekstreffer.
  - Der PDF-Bericht (`write_pdf`) bekommt Abschnitte für Fragmente und Strukturabgleich.
  - Bei Proben mit 1H und 13C werden beide ausgewertet.
  - **Abnahme:** Für den Ordner `tests/data` liefert ein Klick die Ibuprofen-Zeile, die drei Fragmente und ein PDF
    mit den neuen Abschnitten.
  - Dateien: `aprogram/nmr/view.py`, `tests/test_auto_all.py`.

## Spur IR

- [x] **I1 – Darstellung und Einfügen.**
  - **Bandenbereiche** schattiert und abschaltbar: O–H/N–H 3200–3650, C–H 2800–3100, Dreifachbindung 2100–2270,
    C=O 1650–1820, C=C/Aromat 1450–1650, Fingerprint unter 1500.
  - **Beschriftungen** werden treppenartig versetzt, wenn sie zu dicht liegen (wie im NMR).
  - **Peak-Tabelle:** Doppelklick zoomt zur Bande.
  - **Einfügen aus der Zwischenablage** (Strg+V oder Knopf): zwei Spalten aus Excel, auch mit `;` und Dezimalkomma.
    Die Daten werden in eine temporäre CSV geschrieben und dann wie gewohnt geöffnet.
  - **Abnahme:** Offscreen-Test mit einer synthetischen CSV sowie Einfügen aus der Zwischenablage mit Semikolon und
    Komma.
  - Dateien: `aprogram/ir/view.py`, `tests/test_ir_view.py`.

- [x] **I2 – Eigene IR-Bibliothek.** Neues Modul `aprogram/ir/library.py`.
  - Speichert Spektren als Raster (`irlib.to_grid`) mit Namen und optional SMILES im Benutzerdatenordner.
  - Suche über `irlib.similarity`, Ergebnis als Rangliste.
  - „Als Referenz überlagern“ für einen Treffer.
  - **Abnahme:** Zwei synthetische Spektren aufnehmen; die Suche mit einem leicht verrauschten ersten Spektrum
    liefert es auf Platz 1.
  - Dateien: `aprogram/ir/library.py`, `aprogram/ir/view.py`, `tests/test_ir_library.py`.

- [x] **I3 – IR-Bericht und Export.**
  - PDF-Bericht für das IR-Spektrum mit Bild, Peaks, Gruppen und Hinweisen. Er hängt sich an den bestehenden Eintrag
    „Bericht als PDF“ in `app.py` an, je nach aktivem Tab.
  - Die Peak-Tabelle lässt sich als CSV exportieren und kopieren.
  - Eine Zeile für den Experimentalteil: `IR (ATR): ν̃ = 2955 (m), 1710 (s), … cm⁻¹`.
  - **Abnahme:** PDF beginnt mit `%PDF-` und ist größer als 20 kB; die Experimentalzeile enthält die Hauptbanden.
  - Dateien: `aprogram/ir/view.py`, `aprogram/app.py`, `tests/test_ir_report.py`.

- [x] **I4 – Strukturabgleich IR mit SMILES** (erst nach N2, nutzt `aprogram/chem.py`).
  - Aus dem SMILES werden die erwarteten funktionellen Gruppen bestimmt: C=O (Säure, Ester, Keton, Aldehyd, Amid),
    O–H, N–H, C≡N, C≡C, Aromat, C–O, NO2.
  - Abgleich mit den gefundenen Gruppen (`res["groups"]`, p ≥ 0,5) in einer Tabelle:
    erwartet + gefunden / erwartet, aber fehlt / gefunden, aber nicht erwartet.
  - Das SMILES-Feld des IR-Tabs wird in der Auswertung gespeichert.
  - **Abnahme:** Eine synthetische Säure-CSV (breit 2500–3300, 1710) passt zum SMILES `CC(=O)O` und meldet beim
    SMILES `CCO` „C=O unerwartet“.
  - Dateien: `aprogram/ir/structure.py`, `aprogram/ir/view.py`, `aprogram/session.py`, `tests/test_ir_structure.py`.

## Gemeinsam

- [x] **X1 – Probe gesamt prüfen (NMR + IR)** (erst nach N1, N2, I4). Neues Modul `aprogram/crosscheck.py` und ein
  Menüpunkt „Probe gesamt prüfen …“.
  - **Prüfungen:**
    - C=O im IR ↔ 13C 160–220 ppm
    - breite O–H/N–H-Bande ↔ austauschbares 1H-Signal
    - Aromat im IR ↔ 1H 6,5–8,5 ppm
    - C≡N ↔ 13C 115–125 ppm
    - Summenformel/DBE aus dem SMILES ↔ NMR-H-Bilanz
  - **Ausgabe:** Liste von Befunden mit „stimmt überein“ oder „Widerspruch“.
  - **Abnahme:** Ibuprofen-NMR plus synthetisches Säure-IR ohne Widerspruch; mit IR ohne C=O ein Widerspruch.
  - Dateien: `aprogram/crosscheck.py`, `aprogram/app.py`, `tests/test_crosscheck.py`.

## Offen

(Hier trägt der Orchestrator übersprungene Aufgaben mit Grund ein.)

Keine Aufgabe übersprungen. Hinweise:
- N2: Ibuprofen hat 10 (nicht 11) 13C-Umgebungen; der Test prüft 10. Die frühere „CDCl3-Linie bei 76,7 ppm“
  kam vom nicht referenzierten Spektrum; `core.drop_solvent` folgt jetzt dem gemessenen Lösungsmittelsignal (erledigt).
- I2–I4, X1: IR-Seite jetzt zusätzlich mit fünf echten NIST-Gasphasenspektren geprüft (`tests/test_ir_real.py`).
  Dabei gefunden und behoben: Benzonitril ergab „C≡C unerwartet“, weil Nitril- und Alkinbande zusammenfallen.
  Breite O–H-Banden aus der kondensierten Phase sind nicht getestet, weil passende freie Spektren fehlen.
