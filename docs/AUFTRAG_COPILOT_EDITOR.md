# Auftrag für Copilot: Struktureditor überarbeiten (Bedienung wie ChemDraw)

## Nachprüfung der Bedienung (ChemDraw 25 und Bildschirmaufnahme)

- Ein Klick auf eine freie Stelle mit dem Bindungswerkzeug erzeugt eine Bindung mit zwei C-Atomen. Ein Klick auf ein Atom verlängert das Gerüst; Ziehen bestimmt die Richtung. Das Atomwerkzeug dient dagegen zur Einzelatomplatzierung.
- Der Hotspot bezeichnet ein Atom oder eine Bindung. Die Zuordnung der Tasten hängt vom Hotspot ab. Pfeiltasten ermöglichen die Navigation in der Struktur; die Leertaste wählt eine Struktur aus.
- Die neueren Hotkeys unterscheiden Groß- und Kleinbuchstaben. Beispielsweise sind `o` und `O` für Sauerstoff bzw. Methoxy vorgesehen, `n` und `N` für Stickstoff bzw. Nitro, `p` und `P` für Phosphor bzw. Phenyl.
- Die aktuellen Ziffern-Hotkeys über einem Atom umfassen Kettenverlängerung (0/1), Carbonyl (2), Phenyl (3/a), Keile (4/5), Cyclohexyl/Cyclopentyl (6/7), Methyliden (8) und Dimethyl (9). `z` erzeugt eine Alkin-Gruppe. Die Ziffern über einer Bindung haben andere Funktionen.
- `m`, `e`, `A`, `E`, `F`, `y`, `H`, `Q` entsprechen u. a. Methyl, Ethyl, Acetyl, Methylester, CF3, Boc, Cbz und Fmoc. In Peakwerk werden Gruppen als chemische Teilstrukturen gezeichnet, damit SMILES, Formel und Masse korrekt auswertbar sind.
- Die Bildschirmaufnahme zeigt bei ca. 4–12 s einen Benzolring mit sukzessiver Kettenverlängerung und Doppelbindung, bei 16–32 s Änderungen von Elementen über Hotspots und Periodensystem und bei 36–42 s die Beschriftung sowie Gesamtauswahl. Das Raster, die Elementpalette und die aktuelle Summenformel/Masse helfen bei diesem Ablauf.
- Peakwerk implementiert diese Kernabläufe mit eigener Werkzeugpalette. Die kontextabhängigen Gruppenvarianten, Tastaturnavigation und Auswahl sind vereinfacht; Reaktionszeichnungen und freie Textobjekte sind noch nicht Bestandteil des Editors.

Quellen: [ChemDraw 25 User Guide, Abschnitt Hotkeys und Fixed Bonds](https://chemistry.beloit.edu/classes/programs/ChemDraw_25_manual.pdf) und [Revvity, ChemDraw Tips and Tricks](https://revvitysignals.com/sites/default/files/2025-01/rs-ebook-ChemDraw-Tips-and-Tricks%20%282%29.pdf).

## Kurzrecherche zur ChemDraw-Bedienung

- Die Werkzeugpalette ist vertikal und bietet Auswahl, Radierer, Bindungsarten, Atom-/Textwerkzeuge und Ringvorlagen.
- Bindungswerkzeuge verwenden einheitliche Standardlängen und zeigen beim Ziehen eine Vorschau bis zum nächsten Atom.
- Das Ziehen mit einer Bindung wird in Winkelschritten gerastert; 30° ist das üblichste Raster für organische Gerüste.
- Ein Klick auf eine bestehende Bindung erhöht die Bindungsordnung in der Reihenfolge Einfach → Doppel → Dreifach.
- Ringwerkzeuge legen Polygone als Cyclopropan bis Cyclooctan an; Benzol wird als ringförmige Struktur mit eingezeichneten Doppelbindungen dargestellt.
- Ein Ring auf einem Atom wird mit diesem geteilt (spiro); ein Ring auf einer Bindung verschmilzt mit ihr (anelliert) und wird außen gelegt.
- Über einem Atom ändern C, N, O, S, P, F, H das Element; l/b/i stehen für Chlor, Brom und Iod.
- Über einem Atom setzen +/− die Ladung; Entfernen löscht das markierte Atom oder die markierte Bindung.
- Ziffern 1/2/3 auf einer hervorgehobenen Bindung setzen die Bindungsordnung direkt.
- Atome und Bindungen werden beim Überfahren hervorgehoben; Auswahl erfolgt mit Rechteck/Lasso und Verschieben per Ziehen.
- Atomlabels werden für Heteroatome und Ladungen angezeigt; Kohlenstoff-Label und implizite Endkohlenstoffe werden weggelassen.
- Leertaste oder mittlere Maustaste ermöglicht das Verschieben der Zeichenfläche; das Mausrad vergrößert oder verkleinert.
- „Clean up Structure“ berechnet die 2D-Geometrie neu und richtet das Molekül optisch aus.
- Quellen: [ChemDraw User Guide (PDF)](http://chemistry.beloit.edu/classes/programs/ChemDraw_25_manual.pdf) und [Revvity: ChemDraw Tips and Tricks](https://revvitysignals.com/sites/default/files/2024-02/rs-e-book-chemdraw-tips-and-tricks-eBook-02132024.pdf).

Projekt: Peakwerk, PySide6-Desktopprogramm, Python 3.14 in `.venv`, Windows. Lies zuerst `CLAUDE.md` im Projektordner
(Regeln: Kommentare, Oberfläche und Commit-Texte auf Deutsch, Tests vor jedem Commit, keine neuen Abhängigkeiten ohne
PyInstaller-Prüfung, RDKit nur lazy laden).

## Ausgangslage

- Editor: `peakwerk/mol/editor.py` (~800 Zeilen). Datenmodell `Structure` (Atome, Bindungen, Undo/Redo, Ringe,
  `to_rdkit`, `smiles`, `molblock`, `from_smiles`, `from_molblock`, `clean`) ist brauchbar und **bleibt**.
  Die Oberfläche (`_View`, `StructureEditor`, `_build_toolbar`, `_press/_move/_release`, `_key`, `_redraw`) wird neu gebaut.
- Eingebaut als Unterreiter „Zeichnen“ in `peakwerk/mol/view.py` (`self.editor`, Signal `changed(object)` → `_edited`).
  Diese Schnittstelle muss erhalten bleiben: `StructureEditor.changed` (Molecule oder None, verzögert ~400 ms),
  `molecule()`, `set_molecule(m)` (ohne `changed` auszulösen), `paste()`, `copy_smiles()`, `export_molfile/smiles/svg`.
- Tests: `tests/test_mol_editor.py` (24 Tests), `tests/test_mol_view.py`. Bestehende Tests an neue Bedienung anpassen,
  das Datenmodell-Verhalten (SMILES-Ergebnisse) muss gleich bleiben.

## Problem (Rückmeldung des Nutzers)

Sieht schlecht aus und ist umständlich: Textknöpfe „3 4 5 6 7 8 Ph“, „Zeichnen“, „Radierer“, „+“, „−“ in zwei
Reihen; Zeichnung klein und ohne Gefühl für Bindungslängen. Ziel: Bedienung und Aussehen wie ChemDraw.

## Aufgabe 1 (klein, zuerst): Bild-Klick kopiert nicht mehr

In `peakwerk/mol/view.py` Zeile `self.image.mousePressEvent = lambda e: self.copy_image()` entfernen (Klick auf das
Strukturbild soll nichts kopieren). `copy_image` darf bleiben, falls woanders genutzt (sonst löschen). Hilfetext in
`peakwerk/hilfe.py` anpassen: „Ein Klick auf einen Wert oder das Bild kopiert ihn“ → „Ein Klick auf einen Wert kopiert
ihn“, englisch entsprechend („A click on a value copies it“). README-Abschnitt „## Molekül“ prüfen. Klick auf Werte
(`CopyLabel`) kopiert weiterhin.

## Aufgabe 2: Recherche ChemDraw-Bedienung

Kurz recherchieren (ChemDraw-Handbuch/Hilfe von Revvity, „ChemDraw User Guide“, Abschnitte Bond tools, Ring tools,
Hotkeys) und das Ergebnis in 10–20 Stichpunkten oben in diese Datei schreiben. Erwartet (bitte gegen die Quelle prüfen):

- Linke senkrechte Werkzeugleiste mit **Symbolen**, nicht Text: Auswahl (Lasso/Rechteck), Radierer, Einfach-, Doppel-,
  Dreifachbindung, Keil (fett/gestrichelt), Kette, Text/Atomlabel, Ladung +/−, Ringvorlagen.
- **Ringvorlagen als gezeichnete Ringe**: Cyclopropan bis Cyclooctan als Polygone, Benzol mit Doppelbindungen,
  Cyclohexan zusätzlich in Sesselform optional. Je Knopf ein kleines Symbolbild des Rings.
- Klick ins Leere mit Bindungswerkzeug: Bindung in Standardlänge im 30°-Raster; Klick auf Atom: neue Bindung in die
  freie Richtung (Zickzack-Kette); Ziehen: Richtung frei, eingerastet auf 15°/30°.
- Klick auf Bindung mit Bindungswerkzeug: Ordnung erhöhen (1→2→3); Doppelbindung im Ring nach innen versetzt.
- Ring auf Atom: Ring teilt das Atom (spiro); Ring auf Bindung: Ring teilt die Bindung (anelliert), nach außen gelegt.
- Hotkeys beim Überfahren eines Atoms: C, N, O, S, P, F, H, l = Cl, b = Br, i = I, +/− Ladung, Entf löscht;
  Ziffer 1/2/3 auf Bindung setzt die Ordnung.
- Hover-Hervorhebung (Atom als Punkt/Kreis, Bindung als Schatten); Auswahlrechteck, verschieben, Strg+A, Entf.
- Atomlabels nur für Heteroatome/Ladungen, implizite H am Label (OH, NH2), C ohne Label; Endkohlenstoffe ohne Label.
- Mausrad zoomt, Leertaste/mittlere Taste verschiebt, „Aufräumen“ (Clean Structure) berechnet 2D-Koordinaten.

## Aufgabe 3: Editor-Oberfläche neu bauen

- Linke senkrechte Werkzeugleiste (`QToolBar`, vertikal, `setIconSize` ~28 px) mit **Symbolen**, die per `QPainter`
  zur Laufzeit gezeichnet werden (keine Bilddateien nötig): Bindungen (einfach/doppelt/dreifach/Keile), Radierer,
  Auswahl, Ladung, und **Ringe 3–8 als Polygone sowie Benzol mit eingezeichneten Doppelbindungen**. Tooltips deutsch
  mit Tastenkürzel. Aktives Werkzeug sichtbar markiert (checkable, `QActionGroup`).
- Elementleiste oben, kompakt: C H N O S P F Cl Br I und „…“ (Periodensystem-Dialog optional, nicht nötig).
- Oben rechts kleine Aktionsleiste: Rückgängig, Wiederholen, Aufräumen, Leeren, Einfügen, Kopieren, Export-Menü (ein
  Knopf mit Menü statt drei Knöpfe).
- Zeichenfläche: weißer Hintergrund, Bindungslänge konstant (z. B. 30 px bei Zoom 1), Linienstärke ~1,5 px,
  Atomlabels in Arial/Segoe 11–12 pt mit weißem Hintergrund (Bindung endet vor dem Label), Doppelbindungen im Ring
  innen versetzt, sonst symmetrisch; Keile als gefülltes/gestricheltes Dreieck. Farben nur für Heteroatome (N blau,
  O rot, S gelb-dunkel, Halogene grün) wie in `core.svg` (RDKit-Standard).
- Hover-Vorschau: unter der Maus Atom/Bindung hervorheben; beim Ziehen gestrichelte Vorschau der neuen Bindung bzw. des
  Rings an der Stelle, an der er eingesetzt würde.
- Zoom mit Mausrad, Verschieben mit mittlerer Taste, „Einpassen“ nach Laden/Aufräumen.
- Valenzfehler: Atom rot umrandet, Tooltip mit Grund (bleibt wie bisher in `valence_errors`).
- Stereo: Keilbindungen im Modell speichern (`Structure` um Bindungsstereo erweitern) und an RDKit übergeben
  (`SetBondDir`/`AssignChiralTypesFromBondDirs`), damit SMILES mit `@`/`@@` entsteht. Falls zu groß: als zweiter
  Schritt mit `# shortcut: keine Keile, wenn Stereo gebraucht wird` markieren.

## Grenzen

- Nicht ändern: `peakwerk/ir/vendor/`, Rust-Teil, andere Reiter. Nur `peakwerk/mol/editor.py`, `peakwerk/mol/view.py`
  (Aufgabe 1 und ggf. Einbau), `peakwerk/hilfe.py`, `peakwerk/i18n_en.py` (englische Texte für alle neuen `tr()`-Texte;
  `tests/test_i18n.py` prüft das), `README.md` (Abschnitt Molekül/Zeichnen), Tests.
- Keine neue Abhängigkeit (kein Ketcher/JSME-Webview). Alles mit PySide6 + RDKit.
- Startzeit: RDKit erst bei Bedarf importieren (`tests/test_gui.py::test_start_ohne_scipy`).

## Prüfen und abschließen

1. `.venv/Scripts/python -m pytest -q tests/test_mol_editor.py tests/test_mol_view.py tests/test_i18n.py tests/test_hilfe.py`
2. Bildschirmfoto der Zeichenfläche offscreen erzeugen (siehe Muster in den Tests: `QT_QPA_PLATFORM=offscreen`,
   `QT_QPA_FONTDIR=C:/Windows/Fonts`, `widget.grab().save(...)`) mit Aspirin, Naphthalin und einem Keil.
3. Zehn Strukturen über die Bedienung zeichnen (Ethanol, Benzol, Pyridin, Cyclohexanon, Essigsäure, Acetat-Anion,
   Ammonium, Acetylen, Naphthalin, Chlorbenzol): SMILES = RDKit-Kanonisierung (als Test).
4. Volle Suite `.venv/Scripts/python -m pytest -q` (~6 min), alles grün.
5. Lokal auf `main` committen (deutscher Commit-Text). Nicht pushen, kein Release.
6. Kurzer Bericht: was umgesetzt, was nicht, Bildschirmfotos, Testergebnis.
