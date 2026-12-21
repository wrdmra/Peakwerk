# Peakwerk-Roadmap: Molekül-Arbeitsplatz

Planungsstand 20. Dezember 2026 · Ausgangspunkt Release v2.10.0 mit allen Punkten bis 3.21.0
(abgeschlossene Planung: [ROADMAP_2026.md](ROADMAP_2026.md)).

**Ziel:** Peakwerk wird schrittweise zur All-in-one-Suite. Im Mittelpunkt steht ein Molekül. Man gibt es ein
(SMILES, CAS-Nummer, Name, PubChem-CID, InChI/InChIKey oder Zeichnung) und sieht sofort:

- Struktur und Kenndaten,
- **bekannte Messdaten** aus offenen Datenbanken, jeweils mit Quelle,
- **vorhergesagte** Werte, wenn nichts bekannt ist (¹H, ¹³C, Siedepunkt, Schmelzpunkt, Aggregatzustand),
- den direkten Vergleich mit den eigenen Messungen.

Bekannte Werte haben immer Vorrang vor Vorhersagen. Jede Vorhersage zeigt ihre Unsicherheit.

| Schritt | Schwerpunkt | Ergebnis im Labor |
| --- | --- | --- |
| M1 | Molekül-Reiter: Eingabe und Strukturbild | CAS-Nummer einfügen → Struktur, Formel, Masse und Kennungen erscheinen. |
| M2 | Bekannte Stoffdaten aus PubChem | Schmelz- und Siedepunkt, Dichte und Aussehen mit Quelle, auch offline aus dem Zwischenspeicher. |
| M3 | Eigenschaften vorhersagen | Siede- und Schmelzpunkt geschätzt, dazu der Aggregatzustand bei 25 °C mit Unsicherheit. |
| M4 | Spektren vorhersagen und vergleichen | ¹H- und ¹³C-Spektrum aus der Struktur, mit einem Klick über die eigene Messung gelegt. |
| M5 | Struktureditor | Moleküle zeichnen und ändern; SMILES oder Molfile aus ChemDraw einfügen. |
| M6 | Bekannte Spektren | Gemessene NMR-, IR- und MS-Referenzspektren zum Molekül laden. |
| M7 | Molekül als Mittelpunkt der Probe | Kandidaten, Substanzbibliothek, Projekt und Bericht nutzen dasselbe Molekül. |

Nach M4 bietet sich ein Release an (Vorschlag 3.0.0). Danach folgen M5–M7.

## Grundsatzentscheidung vor M1: RDKit als Laufzeitabhängigkeit

Bisher hat Peakwerk einen eigenen SMILES-Leser (`chem.py`) und kein Strukturbild. Für 2D-Koordinaten, Zeichnung,
InChI, Molfile und Deskriptoren ist RDKit der Standard (BSD-Lizenz, Wheels für Python 3.12 und 3.14 vorhanden,
Hooks in `pyinstaller-hooks-contrib`). Ein eigenes Layout wäre ein großes Projekt mit vielen Fehlerquellen.

- Nur lazy importieren; `test_start_ohne_scipy` um RDKit erweitern.
- Vor dem Einbau im GitHub-Build prüfen: Rauchtest mit Strukturbild, Größenzuwachs messen (erwartet etwa 40 MB).
- `chem.py` bleibt für die bestehenden Rechenwege (Fragmente, ¹³C-Schlüssel, Simulation). Keine Doppelpflege:
  neue Funktionen nutzen RDKit, alte werden nur bei Bedarf umgestellt.
- Fällt RDKit im Build aus, ist M1 ohne Strukturbild möglich. Dann wird neu entschieden.

## M1 · Molekül-Reiter: Eingabe und Strukturbild

- Neuer Reiter „Molekül“ (`peakwerk/mol/`, `core.py` ohne GUI, `view.py`), eingetragen in `MODULES`.
- Ein Eingabefeld erkennt den Typ selbst:
  - **Lokal, ohne Netz:** SMILES, InChI, Molfile oder SDF (auch aus der Zwischenablage).
  - **Über PubChem PUG REST:** CAS-Nummer (mit Prüfziffer prüfen), Name, CID, InChIKey.
  - Mehrdeutige Treffer zur Auswahl anzeigen.
- Anzeige:
  - 2D-Strukturbild (RDKit, SVG), mit Atomnummern auf Wunsch,
  - Summenformel, molare Masse, monoisotopische Masse,
  - kanonischer SMILES, InChI, InChIKey, CID, CAS,
  - Kopieren als SMILES, Molfile oder Bild.
- Netzabfragen in einem Thread mit Zeitlimit; Fehlermeldung statt Einfrieren. Dabei den bekannten
  `shortcut` in `lookup_view.py` (blockiert bis 10 s) gleich mit beheben.
- Zwischenspeicher im Benutzerdatenordner (JSON je InChIKey).
- Projektdatei: `state()`/`restore()`. Alte `.aprog` ohne Molekül müssen laden.
- **Abnahme:** 20 Stoffe über CAS, Name und SMILES. Formel und Masse stimmen mit PubChem überein. Ungültige
  CAS-Nummer und fehlendes Netz geben eine Meldung. Tests ohne Netz über eingespeiste Antworten (wie `lookup.py`).

## M2 · Bekannte Stoffdaten aus PubChem

- Quelle: PUG View (`/rest/pug_view/data/compound/<CID>/JSON?heading=…`). Abschnitte:
  - Melting Point, Boiling Point, Density, Vapor Pressure,
  - Solubility, Flash Point, Physical Description,
  - GHS-Einstufung (Piktogramme, H-Sätze).
- PubChem liefert Freitext aus vielen Quellen („135 °C“, „275 °F“, „decomposes“, Bereiche, Druckangaben).
  - Zahlen und Einheiten auslesen, in °C umrechnen.
  - Jeden Wert mit Originaltext und Quelle zeigen.
  - Bei mehreren Angaben Median und Spannweite angeben.
  - Siedepunkte bei vermindertem Druck kennzeichnen.
- Zwischenspeicher mit Abrufdatum. Offline wird der gespeicherte Stand angezeigt.
- Nutzungsregeln von PubChem einhalten: höchstens 5 Anfragen pro Sekunde, kein Massenabruf. Lizenz und Quelle
  der Einzelwerte im Hinweistext nennen.
- **Abnahme:** 30 Stoffe mit bekanntem Schmelz- und Siedepunkt. Die ausgelesenen Werte stimmen mit der
  PubChem-Seite überein. Fahrenheit, Bereiche, „decomposes“ und Werte unter vermindertem Druck sind getestet.

## M3 · Eigenschaften vorhersagen

- **Siede- und Schmelzpunkt:** Gruppenbeiträge nach Joback und Reid (1987).
  - Laut Originalarbeit liegt der mittlere Fehler beim Siedepunkt bei etwa 13 K, beim Schmelzpunkt bei etwa 23 K.
  - Für den Siedepunkt zusätzlich die Korrektur nach Stein und Brown (1994) prüfen.
  - Übernommen wird die genauere Methode laut eigener Messung.
- **Weitere Kennwerte:**
  - kritische Daten und Verdampfungsenthalpie (Joback),
  - logP und Molrefraktion (Crippen, RDKit),
  - TPSA, H-Brücken-Donoren und -Akzeptoren.
- **Aggregatzustand bei 25 °C und 1 bar:**
  - Bekannte Werte aus M2 haben Vorrang.
  - Sonst aus der Vorhersage, mit Unsicherheitsband (±2 MAE).
  - Liegt 25 °C im Band, wird „unsicher“ angezeigt statt einer falschen Sicherheit.
- Werte außerhalb des Gültigkeitsbereichs kennzeichnen: Salze, Metallkomplexe, Polymere und Moleküle mit fehlenden
  Gruppenbeiträgen.
- **Abnahme:** 200 Stoffe mit Messwerten aus M2. MAE und Fehlerverteilung je Eigenschaft stehen in
  `docs/VALIDIERUNG.md`. Mindestens 90 % der eindeutigen Fälle erhalten den richtigen Aggregatzustand.

## M4 · Spektren vorhersagen und vergleichen

- **¹³C:** vorhandene Schalentabelle `nmr/hose.py` (NMRShiftDB2, Holdout-MAE 2,99 ppm).
- **¹H:** neue Schalentabelle aus den rund 18 000 ¹H-Spektren in NMRShiftDB2.
  - Gebaut wie `tools/build_hose.py`.
  - Ersetzt die Bereichstabelle in `nmr/simulate.py`, nur wenn der Holdout-Test genauer ist.
  - Kopplungen und Multipletts weiter aus `simulate.py`.
  - Lösungsmittel wählbar, wo die Daten es hergeben.
- **MS:** Isotopenmuster für [M]⁺, [M+H]⁺ und [M+Na]⁺ (vorhanden in `ms/`).
- **IR:** erwartete Gruppenbanden (vorhanden in `ir/structure.py`).
- **Vergleich mit der eigenen Messung:**
  - Knopf „Mit Messung vergleichen“ legt die Vorhersage über das geöffnete Spektrum.
  - Abweichungen je Signal werden angezeigt.
- Lizenz der NMRShiftDB2-Daten für die Weitergabe im Installer prüfen und im Hinweistext nennen.
- **Abnahme:** ¹H-Holdout-MAE gegen die heutige Bereichstabelle. Ethylacetat, Acetophenon, Toluol und Cyclohexanon
  gegen Literaturwerte. Überlagerung mit einem echten Spektrum aus `tests/data`.

## M5 · Struktureditor

- **Eigener Editor auf `QGraphicsScene`:**
  - Atom setzen und Element per Taste wählen (C, N, O, S, P, F, Cl, Br, I, H).
  - Bindung ziehen; Einfach-, Doppel- und Dreifachbindung umschalten.
  - Ringvorlagen (3–8, Benzol), Ladung, Löschen, Rückgängig.
  - „Aufräumen“ per RDKit-2D-Koordinaten.
- Ein eingebettetes Web-Werkzeug (Ketcher) wurde verworfen. Es bräuchte QtWebEngine, das ist etwa 100 MB groß und im
  PyInstaller-Build heikel.
- Austausch:
  - SMILES und Molfile aus der Zwischenablage. ChemDraw legt beim Kopieren auch ein Molfile ab; das binäre CDX wird
    nicht gelesen.
  - Export als Molfile, SMILES und SVG.
- Jede Änderung aktualisiert Formel, Masse, Eigenschaften und Vorhersagen (verzögert, nicht bei jedem Mausklick).
- **Abnahme:** 10 Strukturen zeichnen, darunter Aromaten, Ladungen und Ringe. Der SMILES stimmt mit der
  RDKit-Kanonisierung überein. Ein aus ChemDraw kopiertes Molfile ist am Nutzer-PC geprüft.

## M6 · Bekannte Spektren

- **NMRShiftDB2:** gemessene ¹H- und ¹³C-Verschiebungen zum Molekül (lokal über InChIKey, aus dem Tabellenbau).
- **NIST Chemistry WebBook:** IR- und Massenspektren als JCAMP über die CAS-Nummer, dazu Phasenübergangsdaten (Tboil,
  Tfus).
  - Nutzungsbedingungen vorher prüfen; nur Einzelabruf auf Klick, kein Massenabruf.
- **MassBank:** MS/MS-Referenzspektren über die offene Schnittstelle. Die Lizenz je Spektrum (CC) wird angezeigt.
- Geladene Referenzen öffnen sich direkt im passenden Reiter, als Referenz neben der eigenen Messung.
- **Nicht geplant:**
  - SDBS: keine Schnittstelle, die Nutzungsbedingungen verbieten den automatischen Abruf.
  - Reaxys und SciFinder: kostenpflichtig.
  - ChemSpider: API-Schlüssel nötig, später möglich.
  - CAS Common Chemistry: Zugang auf Antrag, später möglich.
- **Abnahme:** Für 10 Stoffe Referenzspektren laden und mit den Quellen vergleichen. Ohne Netz und bei fehlenden
  Spektren gibt es eine klare Meldung.

## M7 · Molekül als Mittelpunkt der Probe

- Probe oder Charge bekommt ein Molekül. NMR, IR, MS, UV, XRD und CIF zeigen es an und nutzen es für die Zuordnung,
  die Kandidaten und den Strukturvergleich.
- Die Substanzbibliothek (`substances.py`) speichert das Molekül mit Kennungen und bekannten Daten.
- Bericht und Publikationsexport: Strukturbild, Kennungen und eine Tabelle mit bekannten und vorhergesagten Werten,
  jeweils mit Quelle.
- **Abnahme:** Ein Projekt mit Molekül und drei Messungen speichern, am zweiten PC öffnen. Bericht, Kandidaten und
  Vergleich zeigen dasselbe Molekül.

## Regeln für alle Schritte

- Jeder Schritt einzeln: umsetzen, Tests, volle Suite, lokal committen, Stand hier abhaken.
- Push, GitHub-Build und Release nur auf Wunsch.
- Tests laufen ohne Netz; Netzantworten werden eingespeist.
- Startzeit unverändert halten (RDKit und Netz nur lazy).
- Vorhersagen und ausgelesene Werte werden gegen echte Daten geprüft. Ergebnisse stehen in `docs/VALIDIERUNG.md`.
- Jede Datenquelle wird mit Lizenz und Abrufdatum angezeigt. Nichts wird in Messdatenordner geschrieben.

## Stand

- [x] M1 (20. Dezember 2026): Reiter `peakwerk/mol/`, RDKit lazy (Starttest), PubChem-Abfrage im Hintergrund, Speicher
  `pubchem/` im Benutzerdatenordner, PubChem/COD-Dialog blockiert nicht mehr. Abnahme live: 20 Eingaben (10 CAS, 6 Namen,
  2 SMILES, CID, InChIKey) – Formel und exakte Masse gleich PubChem; molare Masse gleich bis auf PubChems Rundung
  (Cholesterin 386,7 statt 386,66). Gefunden dabei: erster numpy-Import hing im Hintergrund-Thread → RDKit-Teile werden im
  Hauptthread geladen.
- [x] M2 (20. Dezember 2026): `peakwerk/mol/pubchem.py`, Stoffdaten im Reiter (gemessen vor vorhergesagt, Quellen im
  Tooltip, 30 Tage gespeichert). Abnahme 30 Stoffe live: alle mit Tm/Tb, alle innerhalb ±5 °C der Tabellenwerte.
- [x] M3 (20. Dezember 2026): `peakwerk/mol/predict.py`; Stein-Brown übernommen (MAE Tb 16,8 K, Tm 29,8 K an 226
  Stoffen). Aggregatzustand: 98 % der festen Aussagen richtig, aber 45 % „unsicher“ (Details `docs/VALIDIERUNG.md`).
- [x] M4 (20. Dezember 2026): `peakwerk/mol/spectra.py`, Reiter „Spektren“ mit Vergleich. ¹H-Schalentabelle
  Holdout-MAE 0,24 ppm gegen 0,35 ppm (bereiche.json) → in `nmr/simulate.py` übernommen. Schwach: einzelne ¹³C-Werte
  (Toluol ortho, Cyclohexanon C4); NMRShiftDB2-Lizenzname vor Release klären.
- [x] M5 (20. Dezember 2026): `peakwerk/mol/editor.py`, Reiter „Zeichnen“; 10 Strukturen = RDKit-SMILES. Offen: Molfile
  aus echtem ChemDraw am Nutzer-PC prüfen.
- [x] M6 (20. Dezember 2026): `peakwerk/mol/references.py`, Reiter „Referenzen“; NMRShiftDB2 lokal (2 MB, 43 400
  Verbindungen), NIST-IR/MS/Phasendaten und MassBank auf Klick, Öffnen im passenden Reiter. 10 Stoffe live geprüft.
  Vor Release: Lizenzname NMRShiftDB2 (Datei enthält Signallisten).
- [x] M7 (20. Dezember 2026): `peakwerk/probe.py`; Probenmolekül verteilt sich auf die Reiter, Substanzbibliothek,
  Bericht und Publikationsexport; Projekt-Test mit drei Messungen in anderem Ordner.
