# aprogram – Spektrenauswertung für den Laboralltag

Desktop-Programm (Windows) für NMR- und IR-Spektren. Baut auf [wrdmra/nmr](https://github.com/wrdmra/nmr)
(Bruker-Verarbeitung) und [wrdmra/ir](https://github.com/wrdmra/ir) (IR-Analyse) auf.

## Herunterladen

Unter **Actions → Windows-Build → letzter Lauf → Artifacts** liegt `aprogram-windows.zip`
(bei Versionen `v…` auch unter **Releases**). Entpacken, `aprogram\aprogram.exe` starten – keine Installation nötig.

## NMR

- **Öffnen:** Probenordner (mit den Experimentnummern 1, 2, …) oder einzelnes Experiment wählen bzw. ins Fenster ziehen.
  Liegt `pdata/1` vor, wird das TopSpin-Spektrum gelesen; sonst (oder mit „Aus FID neu verarbeiten“) wird die FID
  verarbeitet: Exponentialfenster (LB), Zero-Filling, Fourier-Transformation, automatische Phase, Basislinie.
- **Ansehen:** Fenster aufziehen = Zoom, Doppelklick = ganzes Spektrum, Mausrad = Intensität, Strg+Mausrad = Zoom in x.
- **Verarbeitung:** Phase 0./1. Ordnung von Hand (Pivot: größter Peak) oder automatisch, Basislinie, Referenz
  (Klick auf Peak oder automatisch auf das Lösungsmittelsignal).
- **Peaks**, **Integrale** (Bereich ziehen, Wert eintragen = normieren), **Multipletts** (Bereich ziehen → s/d/t/q/dd/dt/…,
  J in Hz, H-Zahl) mit fertiger Zeile für den Experimentalteil.
- **Automatisch analysieren** (Tab Multipletts): findet alle Signale, schneidet Lösungsmittel/TMS heraus, bestimmt
  Multipletts und die H-Zahlen (Einheit, bei der die Integrale ganzzahlig werden; optional „H gesamt“ aus der
  Summenformel) und schreibt die Zeile für den Experimentalteil.
- **Literatur:** Literaturdaten einfügen (`δ 7.21 (d, J = 8.1 Hz, 2H), …` oder 13C-Liste) → jedes Signal wird gesucht,
  bei 1H werden die Integrale verglichen, zusätzliche starke Signale gemeldet: *Verbindung bestätigt*,
  *Wahrscheinlich* oder *Passt nicht*.
- **Zuordnung:** Multipletts/Peaks typischen Strukturgruppen nach ihrer Verschiebung zuordnen (Lösungsmittel und Wasser erkannt).

## 2D-NMR

COSY, TOCSY, NOESY/ROESY, HSQC (auch editiert: CH2 rot, CH/CH3 blau), HMBC werden wie in TopSpin als Konturplot gezeigt
(F2 waagrecht, F1 senkrecht nach unten steigend). Liegen 1D-Spektren derselben Probe vor, dienen sie als Projektionen
oben und links, sonst die Maximalprojektion.

- **Mausrad:** Konturschwelle (wie in TopSpin), **Strg+Mausrad:** Zoom, Fenster aufziehen: Zoom, Doppelklick: ganzes Spektrum.
- **Cursor:** Fadenkreuz mit F2/F1-Position.
- **Kreuzpeaks picken** im sichtbaren Bereich (Linien eines Multipletts werden zusammengefasst, t1-Rauschstreifen
  und die COSY-Diagonale ausgelassen) → Tabelle (Doppelklick springt zum Peak), kopierbar.
- **Probe zuordnen (1D + 2D):** kombiniert 1H, 13C, DEPT-135/90, HSQC, HMBC und COSY einer Probe: je Kohlenstoff
  Typ (C/CH/CH2/CH3 aus DEPT, sonst aus editiertem HSQC bzw. HSQC + Integral), direkt gebundene H, HMBC-Kontakte und
  Gruppenvorschlag; je H-Signal Kohlenstoff, COSY-Partner und HMBC-Kohlenstoffe; dazu eine C/H-Bilanz.
  DEPT wird automatisch auf das 13C ausgerichtet (es zeigt kein Lösungsmittelsignal).
- Ohne `pdata/1/2rr` wird die SER verarbeitet (Betragsspektrum, Vorzeichen gehen dabei verloren).

## IR

CSV (auch deutsches Excel mit `;` und Dezimalkomma) oder JCAMP-DX öffnen, optional Summenformel, ATR-Korrektur und
Basislinie → Peaks mit Zuordnung und funktionelle Gruppen mit Wahrscheinlichkeit (Modell aus wrdmra/ir).

## Entwicklung

```bash
pip install -e .[dev]
pytest
python -m aprogram
```

Aufbau: `aprogram/nmr/core.py`, `core2d.py` und `literature.py` rechnen (ohne GUI, getestet), `aprogram/nmr/view.py` (mit `view2d.py`) und
`aprogram/ir/view.py` sind die Oberflächen, `aprogram/app.py` das Hauptfenster.
**Neue Analysemethode:** Widget mit `title` und `open_path(path)` schreiben und in `MODULES` in `app.py` eintragen.
`aprogram/ir/vendor/` ist eine unveränderte Kopie aus wrdmra/ir (siehe README dort).
